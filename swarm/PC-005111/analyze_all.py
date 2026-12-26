#!/usr/bin/env python3
"""Comprehensive Time-of-Emergence (ToE) and meltwater-shift (ΔToE) analysis for PC-005111.

Integrates five open-data pillars (all saved as compact JSON under data/ for offline repro):
  1. Multi-model CMIP6 Omon tos (AWS S3 cmip6-pds): historical + ssp126/245/370/585 + piControl
  2. CMIP6 extended runs to 2300 (ACCESS-CM2, ACCESS-ESM1-5, CanESM5, MRI-ESM2-0) + large ensembles
  3. CESM2-LENS 100-member ensemble (50 cmip6 + 50 smbb, historical 1950-2014 + SSP3-7.0 2015-2100)
  4. SOFIA Tier-1 antwater (0.1 Sv) vs piControl:
       - 8 standardized 1x1 ocean-masked tas GCMs (ACCESS-ESM1-5, CanESM5, CESM2, FOCI,
         GFDL-CM4, GFDL-ESM4, GISS-E2-1-G, HadGEM3-GC31-LL)
       - 3 direct TRUE-SST coupled GCMs (ACCESS-CM2 3m, CanESM5 3m, CanESM5-1 1m)
       - ACCESS-CM2 3-member antwater-lh (exact latent-heat-of-fusion amplification)
       - Exact same-model CanESM5 SST/tas ratio calibration
  5. Direct paired scenario+meltwater validation:
       CanESM5-1 sofia-ssp{126,585}-ismip6-water vs ESGF CMIP6 ssp{126,585} (r1i1p1f1, areacello)

Produces:
  - submission/PC-005111/results_summary.json
  - submission/PC-005111/fig1_cmip6_baseline.png
  - submission/PC-005111/fig2_sofia_validation.png
  - submission/PC-005111/fig3_delta_toe_and_lens.png
"""
import argparse
import glob
import json
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WINDOWS = [10, 15, 20, 30, 40]  # 40 yr is refinement beyond 30 yr
SO_BOXES = ["so_40", "so_45", "so_50", "so_40_70", "so_45_65", "so_60"]
EW_VARS = ["n3_m_n4", "eq_ew", "e150_w120", "sepac_kang"]
ALL_VARS = SO_BOXES + ["glob"] + EW_VARS
SCENARIOS = ["ssp126", "ssp245", "ssp370", "ssp585"]
GT_PER_SV = 31536.0  # 1 Sv = 1e6 m3/s * 365*86400 s/yr * 1000 kg/m3 / 1e12 kg/Gt


# ---------------------------------------------------------------------------
# Core numerical helpers
# ---------------------------------------------------------------------------

def rolling_ols_trend(years: np.ndarray, vals: np.ndarray, L: int) -> tuple[np.ndarray, np.ndarray]:
    """Rolling L-year OLS slope (K/yr) indexed by window end year."""
    n = len(vals)
    if n < L:
        return np.array([]), np.array([])
    x = np.arange(L, dtype=np.float64)
    xm = x - x.mean()
    denom = float(np.sum(xm * xm))
    end_y = years[L - 1 :]
    slopes = np.full(n - L + 1, np.nan, dtype=np.float64)
    for i in range(n - L + 1):
        y = vals[i : i + L]
        if np.all(np.isfinite(y)):
            slopes[i] = float(np.sum(xm * (y - y.mean())) / denom)
    return end_y, slopes


def detrend_linear(vals: np.ndarray) -> np.ndarray:
    idx = np.where(np.isfinite(vals))[0]
    if len(idx) < 5:
        return vals.copy()
    t = idx.astype(np.float64)
    y = vals[idx]
    p = np.polyfit(t, y, 1)
    out = vals.copy()
    out[idx] = y - np.polyval(p, t)
    return out


def persistent_toe(years: np.ndarray, metric: np.ndarray, threshold: float,
                   start_year: int = 2015, end_year: int | None = None) -> float | None:
    """First year t >= start_year such that metric(tau) > threshold for ALL tau in [t, end_year]."""
    m = years >= start_year
    if end_year is not None:
        m &= years <= end_year
    yy = years[m]
    vv = metric[m]
    if len(yy) == 0 or not np.any(np.isfinite(vv)):
        return None
    ok = np.isfinite(vv) & (vv > threshold)
    if not ok[-1]:
        return None
    j = len(ok) - 1
    while j > 0 and ok[j - 1]:
        j -= 1
    return float(yy[j])


def persistent_toe_ratio(years: np.ndarray, num: np.ndarray, den: np.ndarray,
                         ratio_thr: float = 1.0, min_den: float = 0.002,
                         start_year: int = 2015, end_year: int | None = None) -> float | None:
    """First year t >= start_year such that num >= ratio_thr * den (and den > min_den) through end_year."""
    m = years >= start_year
    if end_year is not None:
        m &= years <= end_year
    yy = years[m]
    diff = num[m] - ratio_thr * den[m]
    ok = np.isfinite(diff) & np.isfinite(den[m]) & (den[m] > min_den) & (diff >= 0.0)
    if len(ok) == 0 or not ok[-1]:
        return None
    j = len(ok) - 1
    while j > 0 and ok[j - 1]:
        j -= 1
    return float(yy[j])


def censored_stats(values: list[float | None], censor_year: int = 2100) -> dict:
    """Right-censored summary (None = > censor_year)."""
    n = len(values)
    if n == 0:
        return {"n": 0, "n_emerged": 0, "frac_emerged": 0.0, "median": None, "q25": None, "q75": None, "q05": None, "q95": None}
    arr = np.array([float("inf") if v is None else float(v) for v in values], dtype=np.float64)
    em = np.isfinite(arr)
    def q(p):
        v = float(np.quantile(arr, p))
        return None if not np.isfinite(v) else round(v, 2)
    return {
        "n": n,
        "n_emerged": int(em.sum()),
        "frac_emerged": round(float(em.mean()), 4),
        "median": q(0.50),
        "q25": q(0.25),
        "q75": q(0.75),
        "q05": q(0.05),
        "q95": q(0.95),
        "emerged_mean": round(float(arr[em].mean()), 2) if em.any() else None,
        "censor_year": censor_year,
    }


def model_family(model: str) -> str:
    if model.startswith("CanESM5"): return "CCCma-CanESM5"
    if model.startswith("EC-Earth3"): return "EC-Earth3"
    if model.startswith("CESM2"): return "NCAR-CESM2"
    if model.startswith("CMCC-"): return "CMCC"
    if model.startswith("CNRM-"): return "CNRM"
    if model.startswith("INM-CM"): return "INM"
    if model.startswith("NorESM2"): return "NorESM2"
    if model.startswith("MPI-ESM1-2"): return "MPI-ESM1-2"
    if model.startswith("MIROC"): return "MIROC"
    if model.startswith("FGOALS"): return "FGOALS"
    if model in ("HadGEM3-GC31-LL", "UKESM1-0-LL", "KACE-1-0-G", "ACCESS-CM2"): return "HadGEM-UM-family"
    return model


def swart_ssp585_flux_sv(years: np.ndarray, subtract_baseline: bool = False) -> np.ndarray:
    """Swart et al. 2023 GMD Eq. (A1) & Table A2 generalized logistic fit (Sv)."""
    t = np.maximum(years.astype(np.float64) - 2015.0, 0.0)
    A, K, B, v, Q = 518.0, 3410.0, 0.21, 3.85e-5, 14.8
    log_denom = (1.0 / v) * np.log1p(Q * np.exp(-B * t))
    frac = np.where(log_denom > 500.0, 0.0, np.exp(-np.minimum(log_denom, 500.0)))
    gt_yr = (1.0 / 0.55) * (A + (K - A) * frac)
    sv = gt_yr / GT_PER_SV
    if subtract_baseline:
        sv = np.maximum(sv - sv[0], 0.0)
    return np.where(years < 2015, 0.0, sv)


def build_meltwater_trajectories(years: np.ndarray) -> dict[str, np.ndarray]:
    t = np.maximum(years.astype(np.float64) - 2015.0, 0.0)
    r = np.clip(t / 85.0, 0.0, 1.0)
    return {
        "F0_zero": np.zeros_like(t),
        "F1_sofia_ssp126_0p015": np.where(years >= 2015, 0.015, 0.0),
        "F1b_ramp_0p015": r * 0.015,
        "F2a_ismip6_damped_0p0325": (r ** 2) * 0.0325,  # 0.05 * (1-0.35) Vaňková 2026 basal-melt damping
        "F2b_mod_ramp_0p05": (r ** 2) * 0.05,
        "F3a_sofia_ssp585_anom": swart_ssp585_flux_sv(years, subtract_baseline=True),
        "F3b_sofia_ssp585_raw": swart_ssp585_flux_sv(years, subtract_baseline=False),
        "F4_high_mici_0p25": (r ** 2.5) * 0.25,
        "F5_extreme_0p50": (r ** 2) * 0.50,
    }


def convolve_step_response(years: np.ndarray, F_sv: np.ndarray, S_per_sv: np.ndarray) -> np.ndarray:
    """Duhamel discrete convolution: ΔT(t) = sum_{s<=t} S(t-s) ΔF(s).
    Exact limits: F=0 -> 0; F=c*H(t-t0) -> c*S(t-t0).
    """
    dF = np.zeros_like(F_sv, dtype=np.float64)
    dF[0] = F_sv[0]
    dF[1:] = np.diff(F_sv)
    n = len(years)
    nS = len(S_per_sv)
    out = np.zeros(n, dtype=np.float64)
    for s in range(n):
        if dF[s] == 0.0:
            continue
        kmax = min(n - s, nS)
        out[s : s + kmax] += dF[s] * S_per_sv[:kmax]
        if n - s > nS:
            out[s + nS :] += dF[s] * S_per_sv[-1]
    return out


def extract_var_from_dict(d: dict, var: str) -> np.ndarray:
    ann = d["annual"]
    if var == "n3_m_n4":
        return np.array([np.nan if (a is None or b is None) else float(a) - float(b) for a, b in zip(ann["nino3"], ann["nino4"])])
    if var == "eq_ew":
        return np.array([np.nan if (a is None or b is None) else float(a) - float(b) for a, b in zip(ann["epac_eq"], ann["wpac_eq"])])
    if var == "e150_w120":
        return np.array([np.nan if (a is None or b is None) else float(a) - float(b) for a, b in zip(ann["epac_150"], ann["wpac_120"])])
    return np.array([np.nan if x is None else float(x) for x in ann[var]])


def fit_step_kernel(diff_per_sv: np.ndarray, t_len: int = 100) -> dict:
    """Build edge-artifact-free empirical step-response kernel (centered 15-yr mean clamped to
    yr 71-100 mean at late times) plus 1-exponential fit (tau bounded [5, 80] yr)."""
    t = np.arange(1, len(diff_per_sv) + 1, dtype=np.float64)
    ok = np.isfinite(diff_per_sv)
    late_mean = float(np.nanmean(diff_per_sv[-30:])) if len(diff_per_sv) >= 30 else float(np.nanmean(diff_per_sv))
    mid_mean = float(np.nanmean(diff_per_sv[20:50])) if len(diff_per_sv) >= 50 else late_mean
    early_mean = float(np.nanmean(diff_per_sv[:20])) if len(diff_per_sv) >= 20 else late_mean
    emp = np.nan_to_num(diff_per_sv.copy(), nan=late_mean)
    # 15-yr centered moving average (zero polynomial edge ringing!) with flat late-mean anchor
    n = len(emp)
    half = 7
    emp_s = np.empty(n, dtype=np.float64)
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        emp_s[i] = float(np.mean(emp[lo:hi]))
    # Smoothly hold yr 71-100 asymptotic level across last 10 years to suppress endpoint noise
    if n >= 30:
        for i in range(n - 10, n):
            alpha = (i - (n - 10)) / 9.0
            emp_s[i] = (1.0 - alpha) * emp_s[i] + alpha * late_mean
    if n < t_len:
        emp_s = np.pad(emp_s, (0, t_len - n), mode="constant", constant_values=late_mean)
    else:
        emp_s = emp_s[:t_len]
    try:
        popt, _ = curve_fit(
            lambda tt, a, tau: a * (1.0 - np.exp(-tt / tau)),
            t[ok], diff_per_sv[ok],
            p0=[late_mean, 20.0],
            bounds=([-200.0, 5.0], [200.0, 80.0]),
            maxfev=5000,
        )
        a_fit, tau_fit = float(popt[0]), float(popt[1])
        exp_curve = a_fit * (1.0 - np.exp(-np.arange(1, t_len + 1, dtype=np.float64) / tau_fit))
        rmse = float(np.sqrt(np.nanmean((a_fit * (1.0 - np.exp(-t[ok] / tau_fit)) - diff_per_sv[ok]) ** 2)))
    except Exception:
        a_fit, tau_fit, rmse = late_mean, 20.0, float("nan")
        exp_curve = late_mean * (1.0 - np.exp(-np.arange(1, t_len + 1, dtype=np.float64) / 20.0))
    return {
        "early_0_20": round(early_mean, 4),
        "mid_20_50": round(mid_mean, 4),
        "late_70_100": round(late_mean, 4),
        "a_exp": round(a_fit, 4),
        "tau_exp_yr": round(tau_fit, 2),
        "fit_rmse": round(rmse, 4),
        "kernel_emp": [round(float(x), 5) for x in emp_s],
        "kernel_exp": [round(float(x), 5) for x in exp_curve],
    }


def load_all_sofia(sofia_dir: str) -> dict:
    """Load:
      - tas_8: 8 standardized 1x1 ocean-masked tas GCMs
      - sst_3: 3 direct TRUE-SST coupled GCMs (ACCESS-CM2 3m, CanESM5 3m, CanESM5-1 1m)
      - sst_lh: ACCESS-CM2 3m antwater-lh TRUE-SST
      - canesm5_sst_over_tas: exact same-model ratio
      - access_lh_over_fw: exact 3-member latent-heat ratio
    """
    regs = SO_BOXES + ["glob", "nino3", "nino4", "wpac_eq", "epac_eq"] + EW_VARS
    tas_8 = {}
    for af in sorted(glob.glob(os.path.join(sofia_dir, "sofia_tas__*__antwater.json"))):
        pf = af.replace("__antwater.json", "__piControl.json")
        if not os.path.exists(pf):
            continue
        da, dp = json.load(open(af)), json.load(open(pf))
        m = da["model"]
        m_res = {}
        for rn in regs:
            va = extract_var_from_dict(da, rn)
            vp = extract_var_from_dict(dp, rn)
            if not np.any(np.isfinite(va)) or not np.any(np.isfinite(vp)):
                continue
            nmin = min(len(va), len(vp), 100)
            m_res[rn] = fit_step_kernel((va[:nmin] - float(np.nanmean(vp[:nmin]))) / 0.1)
        if m_res:
            tas_8[m] = m_res

    sst_3 = {}
    sst_lh = {}
    # 1. ACCESS-CM2 (3 members each: piControl, antwater, antwater-lh)
    ac_p = [os.path.join(sofia_dir, f"access_cm2_sst__piControl__e{i}.json") for i in (1, 2, 3)]
    ac_a = [os.path.join(sofia_dir, f"access_cm2_sst__antwater__e{i}.json") for i in (1, 2, 3)]
    ac_l = [os.path.join(sofia_dir, f"access_cm2_sst__antwater-lh__e{i}.json") for i in (1, 2, 3)]
    if all(os.path.exists(p) for p in ac_p + ac_a):
        dp = [json.load(open(p)) for p in ac_p]
        da = [json.load(open(p)) for p in ac_a]
        m_res = {}
        for rn in regs:
            # Member-paired difference!
            diffs = [(extract_var_from_dict(da[i], rn)[:100] - float(np.nanmean(extract_var_from_dict(dp[i], rn)[:100]))) / 0.1 for i in range(3)]
            m_res[rn] = fit_step_kernel(np.nanmean(np.vstack(diffs), axis=0))
        sst_3["ACCESS-CM2_3m"] = m_res
        if all(os.path.exists(p) for p in ac_l):
            dl = [json.load(open(p)) for p in ac_l]
            ml_res = {}
            for rn in regs:
                diffs = [(extract_var_from_dict(dl[i], rn)[:100] - float(np.nanmean(extract_var_from_dict(dp[i], rn)[:100]))) / 0.1 for i in range(3)]
                ml_res[rn] = fit_step_kernel(np.nanmean(np.vstack(diffs), axis=0))
            sst_lh["ACCESS-CM2_LH_3m"] = ml_res

    # 2. CanESM5 (3 members antwater vs r1i1p2f1 piControl 150yr)
    c5_p = os.path.join(sofia_dir, "canesm5_tos__piControl__r1i1p2f1.json")
    c5_a = [os.path.join(sofia_dir, f"canesm5_tos__antwater__r{r}i1p2f1.json") for r in (1, 2, 3)]
    if os.path.exists(c5_p) and all(os.path.exists(p) for p in c5_a):
        dp = json.load(open(c5_p))
        da = [json.load(open(p)) for p in c5_a]
        m_res = {}
        for rn in regs:
            pmean = float(np.nanmean(extract_var_from_dict(dp, rn)[:150]))
            diffs = [(extract_var_from_dict(d, rn)[:100] - pmean) / 0.1 for d in da]
            m_res[rn] = fit_step_kernel(np.nanmean(np.vstack(diffs), axis=0))
        sst_3["CanESM5_3m"] = m_res

    # 3. CanESM5-1 (1 member antwater vs r1i1p1f1 piControl 100yr)
    c51_p = os.path.join(sofia_dir, "canesm51__piControl_areacello.json")
    c51_a = os.path.join(sofia_dir, "canesm51__sofia-antwater_areacello.json")
    if os.path.exists(c51_p) and os.path.exists(c51_a):
        dp, da = json.load(open(c51_p)), json.load(open(c51_a))
        m_res = {}
        for rn in regs:
            pmean = float(np.nanmean(extract_var_from_dict(dp, rn)[:100]))
            diff = (extract_var_from_dict(da, rn)[:100] - pmean) / 0.1
            m_res[rn] = fit_step_kernel(diff)
        sst_3["CanESM5-1_1m"] = m_res

    # Same-model calibration ratios
    can_ratio = {}
    if "CanESM5_3m" in sst_3 and "canesm5" in tas_8:
        for rn in regs:
            s_v = sst_3["CanESM5_3m"][rn]["late_70_100"]
            t_v = tas_8["canesm5"][rn]["late_70_100"]
            can_ratio[rn] = round(s_v / t_v, 3) if abs(t_v) > 0.02 else None

    ac_lh_ratio = {}
    if "ACCESS-CM2_3m" in sst_3 and "ACCESS-CM2_LH_3m" in sst_lh:
        for rn in regs:
            f_v = sst_3["ACCESS-CM2_3m"][rn]["late_70_100"]
            l_v = sst_lh["ACCESS-CM2_LH_3m"][rn]["late_70_100"]
            ac_lh_ratio[rn] = round(l_v / f_v, 3) if abs(f_v) > 0.02 else None

    return {"tas_8": tas_8, "sst_3": sst_3, "sst_lh": sst_lh,
            "canesm5_sst_over_tas": can_ratio, "access_lh_over_fw": ac_lh_ratio}


def load_cmip6_single(series_dir: str) -> tuple[dict, dict]:
    runs, pic = {}, {}
    for p in sorted(glob.glob(os.path.join(series_dir, "*.json"))):
        if p.endswith("_ext.json"):
            continue
        d = json.load(open(p))
        m, e = d["model"], d["exp"]
        if e == "piControl":
            pic[m] = d
        else:
            runs.setdefault(m, {}).setdefault(e, {})[d["member"]] = d
    return runs, pic


def stitch(hist_d: dict, ssp_d: dict, var: str) -> tuple[np.ndarray, np.ndarray]:
    yh = np.array(hist_d["years"], dtype=int)
    vh = extract_var_from_dict(hist_d, var)
    ys = np.array(ssp_d["years"], dtype=int)
    vs = extract_var_from_dict(ssp_d, var)
    mh = yh <= 2014
    ms = ys >= 2015
    yrs = np.concatenate([yh[mh], ys[ms]])
    vals = np.concatenate([vh[mh], vs[ms]])
    order = np.argsort(yrs)
    return yrs[order], vals[order]


# ---------------------------------------------------------------------------
# Main analysis
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cmip6-dir", default="./.tmp/so-pacific/cmip6_series")
    ap.add_argument("--sofia-dir", default="./.tmp/so-pacific/sofia_series")
    ap.add_argument("--lens-dir", default="./.tmp/so-pacific/cesm2lens")
    ap.add_argument("--outdir", default="submission/PC-005111")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    summary = {"meta": {}, "picontrol_noise": {}, "cmip6_baseline": {}, "areacello_qc": {},
               "sofia": {}, "canesm51_direct": {}, "cesm2lens": {}, "extended_2300": {},
               "meltwater_delta_toe": {}, "limiting_checks": {}, "variance_decomp": {}}

    # 1. CMIP6 single-member + piControl
    runs, pic = load_cmip6_single(args.cmip6_dir)
    model_members = {}
    for m, ed in sorted(runs.items()):
        if "historical" not in ed:
            continue
        hm = list(ed["historical"].keys())
        all4 = [mem for mem in hm if all(s in ed and mem in ed[s] for s in SCENARIOS)]
        if all4:
            mem0 = all4[0]
            chosen = {e: mem0 for e in ["historical"] + SCENARIOS}
        else:
            mem0 = hm[0]
            chosen = {"historical": mem0}
            for s in SCENARIOS:
                if s in ed:
                    chosen[s] = mem0 if mem0 in ed[s] else list(ed[s].keys())[0]
        model_members[m] = chosen

    all4_models = sorted([m for m, c in model_members.items() if all(s in c for s in SCENARIOS)])
    summary["meta"]["cmip6_models_all"] = sorted(model_members.keys())
    summary["meta"]["cmip6_models_all4_ssps"] = all4_models
    summary["meta"]["cmip6_model_members"] = model_members
    summary["meta"]["cmip6_picontrol_models"] = sorted(pic.keys())
    summary["meta"]["n_unique_families_all4"] = len({model_family(m) for m in all4_models})

    # Area weighting QC: flag cos_lat models with 1850-1900 global SST > 19.4 C or < 17.0 C
    flagged_area = []
    area_table = {}
    for m in sorted(model_members.keys()):
        hd = runs[m]["historical"][model_members[m]["historical"]]
        g = extract_var_from_dict(hd, "glob")
        y = np.array(hd["years"], dtype=int)
        g_pi = float(np.nanmean(g[(y >= 1850) & (y <= 1900)]))
        asrc = hd.get("area_source", "?")
        is_flagged = (asrc != "areacello") and (abs(g_pi - 18.2) > 1.2)
        if is_flagged:
            flagged_area.append(m)
        area_table[m] = {"area_source": asrc, "grid_label": hd.get("grid_label"), "shape": [hd.get("ny"), hd.get("nx")],
                         "glob_1850_1900_C": round(g_pi, 2), "flagged_nonuniform_coslat": is_flagged}
    summary["areacello_qc"] = {"flagged_models": flagged_area, "per_model": area_table}

    # 2. piControl noise
    pic_sig_ann = {v: {} for v in ALL_VARS}
    pic_sig_b = {v: {L: {} for L in WINDOWS} for v in ALL_VARS}
    pic_drift = {v: {} for v in ALL_VARS}
    for m, d in sorted(pic.items()):
        yrs = np.array(d["years"], dtype=int)
        for v in ALL_VARS:
            raw = extract_var_from_dict(d, v)
            ok = np.isfinite(raw)
            if ok.sum() < 80:
                continue
            pic_drift[v][m] = round(float(np.polyfit(yrs[ok], raw[ok], 1)[0]) * 100.0, 4)
            det = detrend_linear(raw)
            pic_sig_ann[v][m] = float(np.nanstd(det, ddof=1))
            for L in WINDOWS:
                _, sl = rolling_ols_trend(yrs, det, L)
                sl_ok = sl[np.isfinite(sl)]
                if len(sl_ok) >= 30:
                    pic_sig_b[v][L][m] = float(np.std(sl_ok, ddof=1))

    pic_sig_ann_med = {v: float(np.median(list(pic_sig_ann[v].values()))) for v in ALL_VARS if pic_sig_ann[v]}
    pic_sig_b_med = {v: {L: float(np.median(list(pic_sig_b[v][L].values()))) for L in WINDOWS if pic_sig_b[v][L]} for v in ALL_VARS}
    summary["picontrol_noise"] = {
        "n_models": len(pic),
        "sigma_ann_median_K": {v: round(pic_sig_ann_med[v], 4) for v in ALL_VARS if v in pic_sig_ann_med},
        "sigma_ann_iqr_K": {v: [round(float(np.quantile(list(pic_sig_ann[v].values()), 0.25)), 4),
                                round(float(np.quantile(list(pic_sig_ann[v].values()), 0.75)), 4)]
                            for v in ALL_VARS if pic_sig_ann[v]},
        "sigma_trend_median_K_per_dec": {
            v: {str(L): round(pic_sig_b_med[v][L] * 10.0, 4) for L in WINDOWS if L in pic_sig_b_med[v]}
            for v in ALL_VARS
        },
        "drift_abs_median_K_per_century": {
            v: round(float(np.median(np.abs(list(pic_drift[v].values())))), 4)
            for v in ALL_VARS if pic_drift[v]
        },
    }

    # 3. CMIP6 stitched baseline arrays (1850-2100)
    years_full = np.arange(1850, 2101, dtype=int)
    bm = (years_full >= 1850) & (years_full <= 1900)
    cmip_data = {}
    for s in SCENARIOS:
        cmip_data[s] = {v: {} for v in ALL_VARS}
        for m, ch in model_members.items():
            if s not in ch:
                continue
            hd, sd = runs[m]["historical"][ch["historical"]], runs[m][s][ch[s]]
            for v in ALL_VARS:
                yy, vv = stitch(hd, sd, v)
                arr = np.full(len(years_full), np.nan, dtype=np.float64)
                ok = (yy >= 1850) & (yy <= 2100)
                arr[yy[ok] - 1850] = vv[ok]
                cmip_data[s][v][m] = arr

    def complete_2100_models(s: str) -> list[str]:
        """Models with finite values across 1850-2100 (avoids 2099->2100 step discontinuity in MMM)."""
        return sorted(m for m in cmip_data[s]["so_40"]
                      if np.isfinite(cmip_data[s]["so_40"][m][years_full == 2100][0])
                      and np.isfinite(cmip_data[s]["eq_ew"][m][years_full == 2100][0]))

    summary["meta"]["incomplete_2099_models"] = {
        s: sorted(set(cmip_data[s]["so_40"]) - set(complete_2100_models(s))) for s in SCENARIOS
    }

    def get_sb(m, v, L): return pic_sig_b[v][L].get(m, pic_sig_b_med[v][L])
    def get_sa(m, v): return pic_sig_ann[v].get(m, pic_sig_ann_med[v])

    for s in SCENARIOS:
        models_s = sorted(cmip_data[s]["so_40"].keys())
        s_res = {"n_models": len(models_s), "so_pos_trend": {}, "so_pos_anom": {}, "so_catchup": {},
                 "ew_grad_anom": {}, "ew_grad_trend": {}, "mmm_summary": {}, "qc_excl_flagged": {}}

        for box in SO_BOXES:
            s_res["so_pos_trend"][box] = {}
            for L in WINDOWS:
                s_res["so_pos_trend"][box][str(L)] = {}
                for k in (0, 1, 2):
                    toes = []
                    for m in models_s:
                        vals = cmip_data[s][box][m]
                        last = int(np.where(np.isfinite(vals))[0][-1])
                        ey, sl = rolling_ols_trend(years_full[: last + 1], vals[: last + 1], L)
                        toes.append(persistent_toe(ey, sl, k * get_sb(m, box, L), 2015, int(years_full[last])))
                    s_res["so_pos_trend"][box][str(L)][f"k{k}"] = censored_stats(toes, 2100)
            for bname, b0, b1 in [("1850_1900", 1850, 1900), ("1981_2014", 1981, 2014)]:
                bm_loc = (years_full >= b0) & (years_full <= b1)
                for k in (1, 2):
                    toes = []
                    for m in models_s:
                        vals = cmip_data[s][box][m]
                        last = int(np.where(np.isfinite(vals))[0][-1])
                        anom = vals[: last + 1] - float(np.nanmean(vals[bm_loc]))
                        toes.append(persistent_toe(years_full[: last + 1], anom, k * get_sa(m, box), 2015, int(years_full[last])))
                    s_res["so_pos_anom"][f"{box}_{bname}_k{k}"] = censored_stats(toes, 2100)

        for box in ["so_40", "so_45", "so_50", "so_40_70", "so_60"]:
            s_res["so_catchup"][box] = {}
            for L in [15, 20, 30, 40]:
                s_res["so_catchup"][box][str(L)] = {}
                for ratio in (0.8, 0.9, 1.0):
                    toes = []
                    for m in models_s:
                        vs, vg = cmip_data[s][box][m], cmip_data[s]["glob"][m]
                        last = int(np.where(np.isfinite(vs) & np.isfinite(vg))[0][-1])
                        ey, ss = rolling_ols_trend(years_full[: last + 1], vs[: last + 1], L)
                        _, sg = rolling_ols_trend(years_full[: last + 1], vg[: last + 1], L)
                        toes.append(persistent_toe_ratio(ey, ss, sg, ratio, 0.002, 2015, int(years_full[last])))
                    s_res["so_catchup"][box][str(L)][f"r{ratio}"] = censored_stats(toes, 2100)

        for ev in EW_VARS:
            for k in (1, 2):
                tr, ts = [], []
                for m in models_s:
                    vals = cmip_data[s][ev][m]
                    last = int(np.where(np.isfinite(vals))[0][-1])
                    anom = vals[: last + 1] - float(np.nanmean(vals[bm]))
                    sig = get_sa(m, ev)
                    tr.append(persistent_toe(years_full[: last + 1], anom, k * sig, 2015, int(years_full[last])))
                    sm = savgol_filter(np.nan_to_num(anom, nan=0.0), 31, 3) if len(anom) >= 31 else anom
                    ts.append(persistent_toe(years_full[: last + 1], sm, k * sig, 2015, int(years_full[last])))
                s_res["ew_grad_anom"][f"{ev}_raw_k{k}"] = censored_stats(tr, 2100)
                s_res["ew_grad_anom"][f"{ev}_smooth_k{k}"] = censored_stats(ts, 2100)
            s_res["ew_grad_trend"][ev] = {}
            for L in [15, 20, 30, 40]:
                s_res["ew_grad_trend"][ev][str(L)] = {}
                for k in (0, 1, 2):
                    toes = []
                    for m in models_s:
                        vals = cmip_data[s][ev][m]
                        last = int(np.where(np.isfinite(vals))[0][-1])
                        ey, sl = rolling_ols_trend(years_full[: last + 1], vals[: last + 1], L)
                        toes.append(persistent_toe(ey, sl, k * get_sb(m, ev, L), 2015, int(years_full[last])))
                    s_res["ew_grad_trend"][ev][str(L)][f"k{k}"] = censored_stats(toes, 2100)

        # MMM summary (strictly complete 1850-2100 models to avoid year-2100 step artifact!)
        mmm_ms = complete_2100_models(s)
        clean_ms = [m for m in mmm_ms if m not in flagged_area]
        s_res["n_models_mmm_complete2100"] = len(mmm_ms)
        for v in ["so_40", "so_45", "so_50", "so_40_70", "glob"] + EW_VARS:
            mat = np.vstack([cmip_data[s][v][m] - np.nanmean(cmip_data[s][v][m][bm]) for m in mmm_ms])
            mmm = np.nanmean(mat, axis=0)
            fams = {}
            for i, m in enumerate(mmm_ms):
                fams.setdefault(model_family(m), []).append(mat[i])
            mmm_fam = np.nanmean(np.vstack([np.nanmean(np.vstack(lst), axis=0) for lst in fams.values()]), axis=0)
            mmm_clean = np.nanmean(np.vstack([cmip_data[s][v][m] - np.nanmean(cmip_data[s][v][m][bm]) for m in clean_ms]), axis=0)
            ey20, sl20 = rolling_ols_trend(years_full, mmm, 20)
            m81 = (years_full >= 2081) & (years_full <= 2100)
            m70 = (years_full >= 2070) & (years_full <= 2100)
            s_res["mmm_summary"][v] = {
                "dT_2081_2100_K": round(float(np.nanmean(mmm[m81])), 4),
                "dT_2081_2100_iqr_K": [round(float(np.nanquantile(np.nanmean(mat[:, m81], axis=1), 0.25)), 4),
                                       round(float(np.nanquantile(np.nanmean(mat[:, m81], axis=1), 0.75)), 4)],
                "dT_2081_2100_fam_K": round(float(np.nanmean(mmm_fam[m81])), 4),
                "dT_2081_2100_clean_K": round(float(np.nanmean(mmm_clean[m81])), 4),
                "rate_2070_2100_K_per_dec": round(float(np.polyfit(years_full[m70], mmm[m70], 1)[0]) * 10.0, 4),
                "toe_anom_k1": persistent_toe(years_full, mmm, pic_sig_ann_med[v], 2015, 2100),
                "toe_anom_k2": persistent_toe(years_full, mmm, 2.0 * pic_sig_ann_med[v], 2015, 2100),
                "toe_trend20_k0": persistent_toe(ey20, sl20, 0.0, 2015, 2100),
                "toe_trend20_k1": persistent_toe(ey20, sl20, pic_sig_b_med[v][20], 2015, 2100),
                "toe_trend20_k1_from1980": persistent_toe(ey20, sl20, pic_sig_b_med[v][20], 1980, 2100),
                "toe_trend20_k2": persistent_toe(ey20, sl20, 2.0 * pic_sig_b_med[v][20], 2015, 2100),
                "toe_trend20_k2_from1980": persistent_toe(ey20, sl20, 2.0 * pic_sig_b_med[v][20], 1980, 2100),
            }
        mmm_so = np.nanmean(np.vstack([cmip_data[s]["so_40"][m] - np.nanmean(cmip_data[s]["so_40"][m][bm]) for m in mmm_ms]), axis=0)
        mmm_gl = np.nanmean(np.vstack([cmip_data[s]["glob"][m] - np.nanmean(cmip_data[s]["glob"][m][bm]) for m in mmm_ms]), axis=0)
        ey20, sl_so = rolling_ols_trend(years_full, mmm_so, 20)
        _, sl_gl = rolling_ols_trend(years_full, mmm_gl, 20)
        s_res["mmm_summary"]["so40_over_glob_rate20"] = {
            str(yr): (round(float(sl_so[ey20 == yr][0] / sl_gl[ey20 == yr][0]), 3) if abs(sl_gl[ey20 == yr][0]) > 0.002 else None)
            for yr in (2030, 2050, 2070, 2090, 2100)
        }
        s_res["mmm_summary"]["so40_over_glob_rate20"]["catchup_r1p0"] = persistent_toe_ratio(ey20, sl_so, sl_gl, 1.0, 0.002, 2015, 2100)
        s_res["mmm_summary"]["so40_over_glob_rate20"]["catchup_r0p8"] = persistent_toe_ratio(ey20, sl_so, sl_gl, 0.8, 0.002, 2015, 2100)
        summary["cmip6_baseline"][s] = s_res

    # 4. Extended 2015-2300 runs
    for p in sorted(glob.glob(os.path.join(args.cmip6_dir, "*_ext.json"))):
        d = json.load(open(p))
        m, e = d["model"], d["exp"]
        if m not in model_members or "historical" not in model_members[m]:
            continue
        hd = runs[m]["historical"][model_members[m]["historical"]]
        for box in ("so_40", "so_45"):
            yy, vs = stitch(hd, d, box)
            _, vg = stitch(hd, d, "glob")
            ey30, ss = rolling_ols_trend(yy, vs, 30)
            _, sg = rolling_ols_trend(yy, vg, 30)
            summary["extended_2300"][f"{m}__{e}__{box}"] = {
                "end_year": int(yy[-1]),
                "catchup_r1p0_30yr": persistent_toe_ratio(ey30, ss, sg, 1.0, 0.001, 2015, int(yy[-1])),
                "catchup_r0p9_30yr": persistent_toe_ratio(ey30, ss, sg, 0.9, 0.001, 2015, int(yy[-1])),
                "catchup_r0p8_30yr": persistent_toe_ratio(ey30, ss, sg, 0.8, 0.001, 2015, int(yy[-1])),
                "ratio_2100": round(float(ss[ey30 == 2100][0] / sg[ey30 == 2100][0]), 3) if np.any(ey30 == 2100) and sg[ey30 == 2100][0] > 0.001 else None,
                "ratio_2150": round(float(ss[ey30 == 2150][0] / sg[ey30 == 2150][0]), 3) if np.any(ey30 == 2150) and sg[ey30 == 2150][0] > 0.001 else None,
                "ratio_2200": round(float(ss[ey30 == 2200][0] / sg[ey30 == 2200][0]), 3) if np.any(ey30 == 2200) and sg[ey30 == 2200][0] > 0.001 else None,
            }

    # 5. SOFIA multi-model kernels (ALL 3 suites!)
    sofia = load_all_sofia(args.sofia_dir)
    for kname in ("tas_8", "sst_3", "sst_lh"):
        kd = sofia[kname]
        s_out = {"n_models": len(kd), "models": sorted(kd.keys()), "late_70_100_K_per_0p1Sv": {}, "tau_exp_yr": {}}
        for rn in SO_BOXES + ["glob", "nino3", "nino4", "wpac_eq", "epac_eq"] + EW_VARS:
            vals = [kd[m][rn]["late_70_100"] * 0.1 for m in sorted(kd) if rn in kd[m]]
            taus = [kd[m][rn]["tau_exp_yr"] for m in sorted(kd) if rn in kd[m]]
            if vals:
                s_out["late_70_100_K_per_0p1Sv"][rn] = {
                    "mean": round(float(np.mean(vals)), 4),
                    "median": round(float(np.median(vals)), 4),
                    "sd": round(float(np.std(vals, ddof=1)), 4) if len(vals) > 1 else 0.0,
                    "min": round(float(np.min(vals)), 4),
                    "max": round(float(np.max(vals)), 4),
                    "n_neg": int(sum(v < 0 for v in vals)),
                    "per_model": {m: round(kd[m][rn]["late_70_100"] * 0.1, 4) for m in sorted(kd) if rn in kd[m]},
                }
                s_out["tau_exp_yr"][rn] = {"median": round(float(np.median(taus)), 1),
                                           "per_model": {m: kd[m][rn]["tau_exp_yr"] for m in sorted(kd) if rn in kd[m]}}
        summary["sofia"][kname] = s_out
    summary["sofia"]["canesm5_sst_over_tas"] = sofia["canesm5_sst_over_tas"]
    summary["sofia"]["access_lh_over_fw"] = sofia["access_lh_over_fw"]

    # 6. Direct paired CanESM5-1 validation (sofia-ssp{126,585}-ismip6-water vs cmip6-ssp{126,585}, exact areacello!)
    for sc in ("ssp126", "ssp585"):
        fm = os.path.join(args.sofia_dir, f"canesm51__sofia-{sc}-ismip6-water_areacello.json")
        fc = os.path.join(args.sofia_dir, f"canesm51__cmip6-{sc}_areacello.json")
        if not (os.path.exists(fm) and os.path.exists(fc)):
            continue
        dmw, dct = json.load(open(fm)), json.load(open(fc))
        y = np.array(dmw["years"], dtype=int)
        F_raw = np.where(y >= 2015, 0.015, 0.0) if sc == "ssp126" else swart_ssp585_flux_sv(y, subtract_baseline=False)
        F_anom = np.where(y >= 2015, 0.015, 0.0) if sc == "ssp126" else swart_ssp585_flux_sv(y, subtract_baseline=True)
        sc_out = {}
        for rn in ["so_40", "so_45", "so_50", "so_60", "glob"] + EW_VARS:
            obs = extract_var_from_dict(dmw, rn) - extract_var_from_dict(dct, rn)
            p_raw = p_anom = None
            if "CanESM5-1_1m" in sofia["sst_3"] and rn in sofia["sst_3"]["CanESM5-1_1m"]:
                S = np.array(sofia["sst_3"]["CanESM5-1_1m"][rn]["kernel_emp"])
                p_raw = convolve_step_response(y, F_raw, S)
                p_anom = convolve_step_response(y, F_anom, S)
            sc_out[rn] = {
                "obs_2041_2070_K": round(float(obs[(y >= 2041) & (y <= 2070)].mean()), 4),
                "obs_2081_2100_K": round(float(obs[y >= 2081].mean()), 4),
                "pred_raw_2041_2070_K": round(float(p_raw[(y >= 2041) & (y <= 2070)].mean()), 4) if p_raw is not None else None,
                "pred_raw_2081_2100_K": round(float(p_raw[y >= 2081].mean()), 4) if p_raw is not None else None,
                "pred_anom_2081_2100_K": round(float(p_anom[y >= 2081].mean()), 4) if p_anom is not None else None,
                "ratio_obs_over_pred_raw_2081_2100": round(float(obs[y >= 2081].mean() / p_raw[y >= 2081].mean()), 3) if (p_raw is not None and abs(p_raw[y >= 2081].mean()) > 0.05) else None,
            }
        summary["canesm51_direct"][sc] = sc_out

    # 7. CESM2-LENS 100-member ensemble
    lens_ssp_files = sorted(glob.glob(os.path.join(args.lens_dir, "cesm2lens_ssp370_*.json")))
    lens_hist_files = sorted(glob.glob(os.path.join(args.lens_dir, "cesm2lens_hist_*.json")))
    lens_data = {}
    if lens_ssp_files and lens_hist_files:
        h_all, s_all = {}, {}
        yh = ys = None
        for p in lens_hist_files:
            d = json.load(open(p)); yh = np.array(d["years"], dtype=int); h_all.update(d["members"])
        for p in lens_ssp_files:
            d = json.load(open(p)); ys = np.array(d["years"], dtype=int); s_all.update(d["members"])
        mids = sorted(set(h_all) & set(s_all))
        yl = np.concatenate([yh[yh <= 2014], ys[ys >= 2015]])
        lens_vars = ["so_40", "so_40_60", "so_45", "so_50", "glob"] + EW_VARS
        for v in lens_vars:
            rows = []
            for mid in mids:
                if v == "n3_m_n4":
                    vh = np.array(h_all[mid]["nino3"]) - np.array(h_all[mid]["nino4"])
                    vs = np.array(s_all[mid]["nino3"]) - np.array(s_all[mid]["nino4"])
                elif v == "eq_ew":
                    vh = np.array(h_all[mid]["epac_eq"]) - np.array(h_all[mid]["wpac_eq"])
                    vs = np.array(s_all[mid]["epac_eq"]) - np.array(s_all[mid]["wpac_eq"])
                elif v == "e150_w120":
                    vh = np.array(h_all[mid]["epac_150"]) - np.array(h_all[mid]["wpac_120"])
                    vs = np.array(s_all[mid]["epac_150"]) - np.array(s_all[mid]["wpac_120"])
                else:
                    vh, vs = np.array(h_all[mid][v]), np.array(s_all[mid][v])
                rows.append(np.concatenate([vh[yh <= 2014], vs[ys >= 2015]]))
            lens_data[v] = (yl, np.vstack(rows))

        b0, b1 = int(yl[0]), min(int(yl[0]) + 30, 1980)
        base_m = (yl >= b0) & (yl <= b1)
        l_res = {"n_members": len(mids), "years": [int(yl[0]), int(yl[-1])], "baseline": f"{b0}-{b1}",
                 "internal_sigma": {}, "toe_forced": {}, "toe_single_member": {}, "convergence_vs_M": {}}
        for v in lens_vars:
            yy, mat = lens_data[v]
            fmean = mat.mean(axis=0)
            resid = mat - fmean[None, :]
            sig_hist = float(np.std(resid[:, (yy >= 1950) & (yy <= 2014)], ddof=1))
            sig_fut = float(np.std(resid[:, (yy >= 2050) & (yy <= 2100)], ddof=1))
            sig_b = {}
            for L in [10, 15, 20, 30, 40]:
                ey, _ = rolling_ols_trend(yy, fmean, L)
                sl_res = np.vstack([rolling_ols_trend(yy, resid[i], L)[1] for i in range(resid.shape[0])])
                sig_b[str(L)] = round(float(np.std(sl_res[:, (ey >= max(1950 + L - 1, int(yy[0]) + L - 1)) & (ey <= 2014)], ddof=1)) * 10.0, 4)
            l_res["internal_sigma"][v] = {
                "sigma_ann_1950_2014_K": round(sig_hist, 4),
                "sigma_ann_2050_2100_K": round(sig_fut, 4),
                "sigma_trend_K_per_dec": sig_b,
            }
            anom_f = fmean - float(np.mean(fmean[base_m]))
            ey20, sl20_f = rolling_ols_trend(yy, fmean, 20)
            sig20 = float(sig_b["20"]) / 10.0
            l_res["toe_forced"][v] = {
                "anom_k1": persistent_toe(yy, anom_f, sig_hist, 2015, 2100),
                "anom_k2": persistent_toe(yy, anom_f, 2.0 * sig_hist, 2015, 2100),
                "trend20_k0": persistent_toe(ey20, sl20_f, 0.0, 2015, 2100),
                "trend20_k1": persistent_toe(ey20, sl20_f, sig20, 2015, 2100),
                "trend20_k2": persistent_toe(ey20, sl20_f, 2.0 * sig20, 2015, 2100),
                "dT_2081_2100_vs_base_K": round(float(anom_f[yy >= 2081].mean()), 4),
            }
            t_t20 = [persistent_toe(ey20, rolling_ols_trend(yy, mat[i], 20)[1], sig20, 2015, 2100) for i in range(mat.shape[0])]
            t_a1 = [persistent_toe(yy, mat[i] - float(np.mean(mat[i, base_m])), sig_hist, 2015, 2100) for i in range(mat.shape[0])]
            l_res["toe_single_member"][v] = {"trend20_k1": censored_stats(t_t20, 2100), "anom_k1": censored_stats(t_a1, 2100)}
            if v in ("so_40_60", "so_40", "n3_m_n4", "eq_ew"):
                rng = np.random.default_rng(42)
                conv = {}
                for M in [1, 3, 5, 10, 20, 30, 50, 100]:
                    if M > mat.shape[0]: continue
                    n_rep = 1 if M == mat.shape[0] else 200
                    t_list = []
                    for _ in range(n_rep):
                        idx = np.arange(mat.shape[0]) if M == mat.shape[0] else rng.choice(mat.shape[0], size=M, replace=False)
                        em = mat[idx].mean(axis=0)
                        if v in ("so_40_60", "so_40"):
                            ey, sl = rolling_ols_trend(yy, em, 20)
                            t_list.append(persistent_toe(ey, sl, sig20, 2015, 2100))
                        else:
                            t_list.append(persistent_toe(yy, em - float(np.mean(em[base_m])), sig_hist, 2015, 2100))
                    conv[str(M)] = censored_stats(t_list, 2100)
                l_res["convergence_vs_M"][v] = conv

        yy, m_so = lens_data["so_40_60"]
        _, m_gl = lens_data["glob"]
        ey20, sl_so = rolling_ols_trend(yy, m_so.mean(axis=0), 20)
        _, sl_gl = rolling_ols_trend(yy, m_gl.mean(axis=0), 20)
        l_res["catchup_so40_60_forced_20yr"] = {
            "r1p0": persistent_toe_ratio(ey20, sl_so, sl_gl, 1.0, 0.002, 2015, 2100),
            "r0p8": persistent_toe_ratio(ey20, sl_so, sl_gl, 0.8, 0.002, 2015, 2100),
            "ratio_2050": round(float(sl_so[ey20 == 2050][0] / sl_gl[ey20 == 2050][0]), 3),
            "ratio_2080": round(float(sl_so[ey20 == 2080][0] / sl_gl[ey20 == 2080][0]), 3),
            "ratio_2100": round(float(sl_so[ey20 == 2100][0] / sl_gl[ey20 == 2100][0]), 3),
        }
        summary["cesm2lens"] = l_res

    # 8. Meltwater-induced ΔToE (TRUE-SST 3-model ensemble for SO/glob + 8-model tas for ice-free tropical Pacific!)
    trajs = build_meltwater_trajectories(years_full)
    sst_k = sofia["sst_3"]
    tas_k = sofia["tas_8"]
    if sst_k and tas_k:
        # Exact limiting checks
        km0 = sorted(sst_k.keys())[0]
        S0 = np.array(sst_k[km0]["so_40"]["kernel_emp"])
        zero_err = float(np.max(np.abs(convolve_step_response(years_full, trajs["F0_zero"], S0))))
        step01 = np.where(years_full >= 2015, 0.1, 0.0)
        c01 = convolve_step_response(years_full, step01, S0)[years_full >= 2015]
        step_err = float(np.max(np.abs(c01 - 0.1 * S0[: len(c01)])))
        summary["limiting_checks"] = {
            "zero_meltwater_max_dT_K": zero_err,
            "zero_meltwater_exact_dToE": 0.0,
            "step_0p1Sv_convolution_max_err_K": step_err,
        }

        # Dual noise scales: CMIP6 piControl median σ AND CESM2-LENS 100m σ (side-by-side!)
        sig_ann_pic = {v: pic_sig_ann_med[v] for v in ALL_VARS if v in pic_sig_ann_med}
        sig_b20_pic = {v: pic_sig_b_med[v][20] for v in ALL_VARS if v in pic_sig_b_med and 20 in pic_sig_b_med[v]}
        sig_ann_lens = {v: (summary["cesm2lens"]["internal_sigma"][v]["sigma_ann_1950_2014_K"]
                            if (summary.get("cesm2lens") and v in summary["cesm2lens"]["internal_sigma"])
                            else pic_sig_ann_med[v])
                        for v in ALL_VARS if v in pic_sig_ann_med}
        sig_b20_lens = {v: (summary["cesm2lens"]["internal_sigma"][v]["sigma_trend_K_per_dec"]["20"] / 10.0
                            if (summary.get("cesm2lens") and v in summary["cesm2lens"]["internal_sigma"])
                            else pic_sig_b_med[v][20])
                        for v in ALL_VARS if v in pic_sig_b_med and 20 in pic_sig_b_med[v]}
        # Keep primary = CMIP6 piControl median σ (multi-model consistent!) and report CESM2-LENS explicitly alongside
        sig_ann = sig_ann_pic
        sig_b20 = sig_b20_pic
        summary["meta"]["primary_noise_source_for_dToE"] = "CMIP6_piControl_median (34 models); CESM2-LENS_100m reported side-by-side"

        # Scenarios: (scenario, flux_traj, lh_mult_on, bg_damp, gamma_itcz)
        specs = [
            ("ssp126", "F0_zero", False, 1.0, 1.0),
            ("ssp126", "F1_sofia_ssp126_0p015", False, 1.0, 1.0),
            ("ssp126", "F1b_ramp_0p015", False, 1.0, 1.0),
            ("ssp245", "F0_zero", False, 1.0, 1.0),
            ("ssp245", "F2a_ismip6_damped_0p0325", False, 1.0, 1.0),
            ("ssp245", "F2b_mod_ramp_0p05", False, 1.0, 1.0),
            ("ssp245", "F2b_mod_ramp_0p05", True, 1.0, 1.0),
            ("ssp245", "F2b_mod_ramp_0p05", False, 1.0, 1.5),
            ("ssp370", "F0_zero", False, 1.0, 1.0),
            ("ssp370", "F2a_ismip6_damped_0p0325", False, 1.0, 1.0),
            ("ssp370", "F2b_mod_ramp_0p05", False, 1.0, 1.0),
            ("ssp370", "F3a_sofia_ssp585_anom", False, 1.0, 1.0),
            ("ssp370", "F3a_sofia_ssp585_anom", True, 1.0, 1.0),
            ("ssp585", "F0_zero", False, 1.0, 1.0),
            ("ssp585", "F2a_ismip6_damped_0p0325", False, 1.0, 1.0),
            ("ssp585", "F3a_sofia_ssp585_anom", False, 1.0, 1.0),
            ("ssp585", "F3a_sofia_ssp585_anom", False, 0.64, 1.0),  # CanESM5-1 warm-background damping check
            ("ssp585", "F3a_sofia_ssp585_anom", True, 1.0, 1.0),   # ACCESS-CM2 antwater-lh factor
            ("ssp585", "F3b_sofia_ssp585_raw", False, 1.0, 1.0),
            ("ssp585", "F4_high_mici_0p25", False, 1.0, 1.0),
            ("ssp585", "F4_high_mici_0p25", True, 1.0, 1.0),
            ("ssp585", "F3a_sofia_ssp585_anom", False, 1.0, 1.5),  # Dong 2026 ITCZ bias check
            ("ssp585", "F3a_sofia_ssp585_anom", False, 1.0, 2.0),
            ("ssp585", "F4_high_mici_0p25", False, 1.0, 1.5),
            ("ssp585", "F5_extreme_0p50", False, 1.0, 1.0),
        ]

        lh_r = sofia["access_lh_over_fw"]

        def _summ(lst, n_cens=0):
            if not lst:
                return {"median": None, "min": None, "max": None, "n_uncens": 0, "n_cens_gt2100": n_cens}
            return {"median": round(float(np.median(lst)), 2), "min": round(float(np.min(lst)), 2),
                    "max": round(float(np.max(lst)), 2), "mean": round(float(np.mean(lst)), 2),
                    "n_uncens": len(lst), "n_cens_gt2100": n_cens}

        for s, tname, lh_on, eta_bg, g_itcz in specs:
            ms = complete_2100_models(s)
            F = trajs[tname]
            lbl = f"{s}__{tname}__lh{int(lh_on)}__bg{eta_bg:.2f}__g{g_itcz:.1f}"

            mmm = {v: np.mean(np.vstack([cmip_data[s][v][m] - np.mean(cmip_data[s][v][m][bm]) for m in ms]), axis=0)
                   for v in ("so_40", "glob", "n3_m_n4", "eq_ew", "e150_w120", "sepac_kang")}

            ey20, sl_so0 = rolling_ols_trend(years_full, mmm["so_40"], 20)
            t0_so_k1 = persistent_toe(ey20, sl_so0, sig_b20["so_40"], 1980, 2100)
            t0_so_k2 = persistent_toe(ey20, sl_so0, 2.0 * sig_b20["so_40"], 1980, 2100)
            t0_so_k0 = persistent_toe(ey20, sl_so0, 0.0, 2015, 2100)
            t0_ew_a1 = persistent_toe(years_full, mmm["eq_ew"], sig_ann["eq_ew"], 2015, 2100)
            t0_ew_a1_lens = persistent_toe(years_full, mmm["eq_ew"], sig_ann_lens["eq_ew"], 2015, 2100)
            t0_ew_a05 = persistent_toe(years_full, mmm["eq_ew"], 0.5 * sig_ann["eq_ew"], 2015, 2100)
            t0_n34_a1 = persistent_toe(years_full, mmm["n3_m_n4"], sig_ann["n3_m_n4"], 2015, 2100)
            t0_n34_a05 = persistent_toe(years_full, mmm["n3_m_n4"], 0.5 * sig_ann["n3_m_n4"], 2015, 2100)
            t0_e150_a1 = persistent_toe(years_full, mmm["e150_w120"], sig_ann["e150_w120"], 2015, 2100)
            t0_se_a1 = persistent_toe(years_full, mmm["sepac_kang"], sig_ann["sepac_kang"], 2015, 2100)
            # Also trend-20 k=1 for eq_ew & n3_m_n4
            _, sl_ew0 = rolling_ols_trend(years_full, mmm["eq_ew"], 20)
            _, sl_n34_0 = rolling_ols_trend(years_full, mmm["n3_m_n4"], 20)
            t0_ew_t20 = persistent_toe(ey20, sl_ew0, sig_b20["eq_ew"], 2015, 2100)
            t0_n34_t20 = persistent_toe(ey20, sl_n34_0, sig_b20["n3_m_n4"], 2015, 2100)

            # Use 3 TRUE-SST kernels for SO40! Track persistent AND surge-reversal dip years (2015-2100)!
            d_so_k1, d_so_k2, d_so_k0, dt_so_sst, dt_so_tas, dip_yrs_k1 = [], [], [], [], [], []
            c_so_k1 = c_so_k2 = 0
            for km in sorted(sst_k):
                lh_f = (lh_r.get("so_40") or 1.10) if lh_on else 1.0
                dso = eta_bg * lh_f * convolve_step_response(years_full, F, np.array(sst_k[km]["so_40"]["kernel_emp"]))
                dt_so_sst.append(float(dso[years_full == 2100][0]))
                _, sl1 = rolling_ols_trend(years_full, mmm["so_40"] + dso, 20)
                t1 = persistent_toe(ey20, sl1, sig_b20["so_40"], 1980, 2100)
                t1_2 = persistent_toe(ey20, sl1, 2.0 * sig_b20["so_40"], 1980, 2100)
                dip_yrs_k1.append(int(np.sum((ey20 >= 2015) & (sl1 <= sig_b20["so_40"]))))
                if t0_so_k1 is not None:
                    if t1 is None: c_so_k1 += 1
                    else: d_so_k1.append(t1 - t0_so_k1)
                if t0_so_k2 is not None:
                    if t1_2 is None: c_so_k2 += 1
                    else: d_so_k2.append(t1_2 - t0_so_k2)
                t1_0 = persistent_toe(ey20, sl1, 0.0, 2015, 2100)
                if t0_so_k0 is not None and t1_0 is not None:
                    d_so_k0.append(t1_0 - t0_so_k0)

            # Also track 8-model unscaled tas upper bound for SO40
            d_so_tas_k1 = []
            c_so_tas_k1 = 0
            for km in sorted(tas_k):
                lh_f = (lh_r.get("so_40") or 1.10) if lh_on else 1.0
                dso = eta_bg * lh_f * convolve_step_response(years_full, F, np.array(tas_k[km]["so_40"]["kernel_emp"]))
                dt_so_tas.append(float(dso[years_full == 2100][0]))
                _, sl1 = rolling_ols_trend(years_full, mmm["so_40"] + dso, 20)
                t1 = persistent_toe(ey20, sl1, sig_b20["so_40"], 1980, 2100)
                if t0_so_k1 is not None:
                    if t1 is None: c_so_tas_k1 += 1
                    else: d_so_tas_k1.append(t1 - t0_so_k1)

            # Use 8-model ocean-masked tas for ICE-FREE tropical Pacific (piControl σ primary!)
            d_ew1, d_ew1_lens, d_ew05, d_n34_1, d_n34_05, d_e150_1, d_se1, d_ew_t20, d_n34_t20 = [], [], [], [], [], [], [], [], []
            c_ew1 = c_ew1_lens = c_n34_1 = c_e150_1 = c_se1 = c_ew_t20 = c_n34_t20 = 0
            dt_ew, dt_n34, dt_se = [], [], []
            for km in sorted(tas_k):
                def _app(var_k, base_arr, thr, t0, lst, c_ref):
                    lf = (lh_r.get(var_k) or 1.0) if lh_on else 1.0
                    dv = eta_bg * lf * g_itcz * convolve_step_response(years_full, F, np.array(tas_k[km][var_k]["kernel_emp"]))
                    if t0 is not None:
                        t1 = persistent_toe(years_full, base_arr + dv, thr, 2015, 2100)
                        if t1 is None: c_ref[0] += 1
                        else: lst.append(t1 - t0)
                    return float(dv[years_full == 2100][0])

                cc = [c_ew1]; dt_ew.append(_app("eq_ew", mmm["eq_ew"], sig_ann["eq_ew"], t0_ew_a1, d_ew1, cc)); c_ew1 = cc[0]
                cc = [c_ew1_lens]; _app("eq_ew", mmm["eq_ew"], sig_ann_lens["eq_ew"], t0_ew_a1_lens, d_ew1_lens, cc); c_ew1_lens = cc[0]
                _app("eq_ew", mmm["eq_ew"], 0.5 * sig_ann["eq_ew"], t0_ew_a05, d_ew05, [0])
                cc = [c_n34_1]; dt_n34.append(_app("n3_m_n4", mmm["n3_m_n4"], sig_ann["n3_m_n4"], t0_n34_a1, d_n34_1, cc)); c_n34_1 = cc[0]
                _app("n3_m_n4", mmm["n3_m_n4"], 0.5 * sig_ann["n3_m_n4"], t0_n34_a05, d_n34_05, [0])
                cc = [c_e150_1]; _app("e150_w120", mmm["e150_w120"], sig_ann["e150_w120"], t0_e150_a1, d_e150_1, cc); c_e150_1 = cc[0]
                cc = [c_se1]; dt_se.append(_app("sepac_kang", mmm["sepac_kang"], sig_ann["sepac_kang"], t0_se_a1, d_se1, cc)); c_se1 = cc[0]
                # Trend-20 versions
                lf_e = (lh_r.get("eq_ew") or 1.0) if lh_on else 1.0
                dv_e = eta_bg * lf_e * g_itcz * convolve_step_response(years_full, F, np.array(tas_k[km]["eq_ew"]["kernel_emp"]))
                if t0_ew_t20 is not None:
                    _, sle = rolling_ols_trend(years_full, mmm["eq_ew"] + dv_e, 20)
                    te = persistent_toe(ey20, sle, sig_b20["eq_ew"], 2015, 2100)
                    if te is None: c_ew_t20 += 1
                    else: d_ew_t20.append(te - t0_ew_t20)
                lf_n = (lh_r.get("n3_m_n4") or 1.0) if lh_on else 1.0
                dv_n = eta_bg * lf_n * g_itcz * convolve_step_response(years_full, F, np.array(tas_k[km]["n3_m_n4"]["kernel_emp"]))
                if t0_n34_t20 is not None:
                    _, sln = rolling_ols_trend(years_full, mmm["n3_m_n4"] + dv_n, 20)
                    tn = persistent_toe(ey20, sln, sig_b20["n3_m_n4"], 2015, 2100)
                    if tn is None: c_n34_t20 += 1
                    else: d_n34_t20.append(tn - t0_n34_t20)

            # Pairwise CMIP6-model × SOFIA-kernel spread (smoothed single-model forced proxy)
            pw_so, pw_ew = [], []
            cpw_so = cpw_ew = 0
            for m in ms:
                if not np.isfinite(cmip_data[s]["so_40"][m][years_full == 2100][0]):
                    continue
                so_sm = savgol_filter(np.nan_to_num(cmip_data[s]["so_40"][m] - np.nanmean(cmip_data[s]["so_40"][m][bm]), nan=0.0), 21, 3)
                ey, sl0 = rolling_ols_trend(years_full, so_sm, 20)
                t0m = persistent_toe(ey, sl0, get_sb(m, "so_40", 20), 2015, 2100)
                if t0m is not None:
                    for km in sorted(sst_k):
                        lf = (lh_r.get("so_40") or 1.10) if lh_on else 1.0
                        dso = eta_bg * lf * convolve_step_response(years_full, F, np.array(sst_k[km]["so_40"]["kernel_emp"]))
                        _, sl1 = rolling_ols_trend(years_full, so_sm + dso, 20)
                        t1m = persistent_toe(ey, sl1, get_sb(m, "so_40", 20), 2015, 2100)
                        if t1m is None: cpw_so += 1
                        else: pw_so.append(t1m - t0m)
                ew_sm = savgol_filter(np.nan_to_num(cmip_data[s]["eq_ew"][m] - np.nanmean(cmip_data[s]["eq_ew"][m][bm]), nan=0.0), 31, 3)
                t0e = persistent_toe(years_full, ew_sm, sig_ann["eq_ew"], 2015, 2100)
                if t0e is not None:
                    for km in sorted(tas_k):
                        lf = (lh_r.get("eq_ew") or 1.0) if lh_on else 1.0
                        dew = eta_bg * lf * g_itcz * convolve_step_response(years_full, F, np.array(tas_k[km]["eq_ew"]["kernel_emp"]))
                        t1e = persistent_toe(years_full, ew_sm + dew, sig_ann["eq_ew"], 2015, 2100)
                        if t1e is None: cpw_ew += 1
                        else: pw_ew.append(t1e - t0e)

            # Primary MMM = raw; also compute Hawkins-Sutton-style 31-yr SavGol smooth forced MMM
            # for noise-free equatorial Pacific gradient ΔToE!
            eq_sm = savgol_filter(mmm["eq_ew"], 31, 3)
            e150_sm = savgol_filter(mmm["e150_w120"], 31, 3)
            n34_sm = savgol_filter(mmm["n3_m_n4"], 31, 3)
            t0_ew_sm1 = persistent_toe(years_full, eq_sm, sig_ann["eq_ew"], 2015, 2100)
            t0_n34_sm1 = persistent_toe(years_full, n34_sm, sig_ann["n3_m_n4"], 2015, 2100)
            eq_rate_late = float(np.polyfit(years_full[years_full >= 2070], eq_sm[years_full >= 2070], 1)[0])
            d_ew_sm1, d_ew_rate_eq, d_n34_sm1 = [], [], []
            c_ew_sm1 = c_n34_sm1 = 0
            for km in sorted(tas_k):
                lf_e = (lh_r.get("eq_ew") or 1.0) if lh_on else 1.0
                S_e = np.array(tas_k[km]["eq_ew"]["kernel_emp"])
                dv_e = eta_bg * lf_e * g_itcz * convolve_step_response(years_full, F, S_e)
                if t0_ew_sm1 is not None:
                    t1s = persistent_toe(years_full, eq_sm + dv_e, sig_ann["eq_ew"], 2015, 2100)
                    if t1s is None: c_ew_sm1 += 1
                    else: d_ew_sm1.append(t1s - t0_ew_sm1)
                if eq_rate_late > 0.001:
                    # Equilibrium-scaled asymptotic delay = |ΔT_eq_limit| / (dT/dt_forced)
                    dT_eq_lim = eta_bg * lf_e * g_itcz * tas_k[km]["eq_ew"]["late_70_100"] * float(F[-1])
                    d_ew_rate_eq.append(-dT_eq_lim / eq_rate_late)
                lf_n = (lh_r.get("n3_m_n4") or 1.0) if lh_on else 1.0
                dv_n = eta_bg * lf_n * g_itcz * convolve_step_response(years_full, F, np.array(tas_k[km]["n3_m_n4"]["kernel_emp"]))
                if t0_n34_sm1 is not None:
                    t1n = persistent_toe(years_full, n34_sm + dv_n, sig_ann["n3_m_n4"], 2015, 2100)
                    if t1n is None: c_n34_sm1 += 1
                    else: d_n34_sm1.append(t1n - t0_n34_sm1)

            summary["meltwater_delta_toe"][lbl] = {
                "scenario": s, "trajectory": tname, "lh_on": lh_on, "bg_damp": eta_bg, "gamma_itcz": g_itcz,
                "F_2050_Sv": round(float(F[years_full == 2050][0]), 4),
                "F_2100_Sv": round(float(F[years_full == 2100][0]), 4),
                "dT_2100_K": {
                    "so40_sst3": _summ(dt_so_sst), "so40_tas8_upper": _summ(dt_so_tas),
                    "eq_ew_tas8": _summ(dt_ew), "n3_m_n4_tas8": _summ(dt_n34), "sepac_tas8": _summ(dt_se),
                },
                "mmm_base_toe": {
                    "so40_trend20_k0": t0_so_k0, "so40_trend20_k1_from1980": t0_so_k1, "so40_trend20_k2_from1980": t0_so_k2,
                    "eq_ew_anom_k1_pic": t0_ew_a1, "eq_ew_smooth_k1_pic": t0_ew_sm1,
                    "eq_ew_anom_k1_lens": t0_ew_a1_lens, "eq_ew_anom_k0p5_pic": t0_ew_a05,
                    "n3_m_n4_anom_k1_pic": t0_n34_a1, "n3_m_n4_smooth_k1_pic": t0_n34_sm1, "n3_m_n4_anom_k0p5_pic": t0_n34_a05,
                    "eq_ew_trend20_k1_pic": t0_ew_t20, "n3_m_n4_trend20_k1_pic": t0_n34_t20,
                    "e150_w120_anom_k1_pic": t0_e150_a1, "sepac_anom_k1_pic": t0_se_a1,
                    "eq_ew_smooth_rate_2070_2100_K_per_dec": round(eq_rate_late * 10.0, 4),
                },
                "so40_dip_yrs_below_1sig_2015_2100": dip_yrs_k1,
                "mmm_dToE_yr": {
                    "so40_sst3_trend20_k0": _summ(d_so_k0),
                    "so40_sst3_trend20_k1": _summ(d_so_k1, c_so_k1),
                    "so40_sst3_trend20_k2": _summ(d_so_k2, c_so_k2),
                    "so40_tas8_trend20_k1": _summ(d_so_tas_k1, c_so_tas_k1),
                    "eq_ew_tas8_anom_k1": _summ(d_ew1, c_ew1),
                    "eq_ew_tas8_smooth_k1": _summ(d_ew_sm1, c_ew_sm1),
                    "eq_ew_tas8_eq_limit_rate_extrap": _summ(d_ew_rate_eq),
                    "eq_ew_tas8_anom_k1_lens": _summ(d_ew1_lens, c_ew1_lens),
                    "eq_ew_tas8_anom_k0p5": _summ(d_ew05),
                    "eq_ew_tas8_trend20_k1": _summ(d_ew_t20, c_ew_t20),
                    "n3_m_n4_tas8_anom_k1": _summ(d_n34_1, c_n34_1),
                    "n3_m_n4_tas8_smooth_k1": _summ(d_n34_sm1, c_n34_sm1),
                    "n3_m_n4_tas8_anom_k0p5": _summ(d_n34_05),
                    "n3_m_n4_tas8_trend20_k1": _summ(d_n34_t20, c_n34_t20),
                    "e150_w120_tas8_anom_k1": _summ(d_e150_1, c_e150_1),
                    "sepac_tas8_anom_k1": _summ(d_se1, c_se1),
                },
                "pairwise_dToE_yr": {
                    "so40_sst3_trend20_k1": {
                        "median": round(float(np.median(pw_so)), 1) if pw_so else None,
                        "p05_p95": [round(float(np.quantile(pw_so, 0.05)), 1), round(float(np.quantile(pw_so, 0.95)), 1)] if pw_so else None,
                        "n_uncens": len(pw_so), "n_cens_gt2100": cpw_so,
                    },
                    "eq_ew_tas8_anom_k1": {
                        "median": round(float(np.median(pw_ew)), 1) if pw_ew else None,
                        "p05_p95": [round(float(np.quantile(pw_ew, 0.05)), 1), round(float(np.quantile(pw_ew, 0.95)), 1)] if pw_ew else None,
                        "n_uncens": len(pw_ew), "n_cens_gt2100": cpw_ew,
                    },
                },
            }

        # Variance decomposition of ΔT_eq_ew(2100) and ΔT_so40(2100) across (flux, SOFIA kernel, LH)
        f_list = ["F1_sofia_ssp126_0p015", "F2a_ismip6_damped_0p0325", "F2b_mod_ramp_0p05", "F3a_sofia_ssp585_anom", "F4_high_mici_0p25"]
        grid_so = np.zeros((len(f_list), len(sst_k)))
        for i, fn in enumerate(f_list):
            F = trajs[fn]
            for j, km in enumerate(sorted(sst_k)):
                grid_so[i, j] = float(convolve_step_response(years_full, F, np.array(sst_k[km]["so_40"]["kernel_emp"]))[years_full == 2100][0])
        grid_ew = np.zeros((len(f_list), len(tas_k)))
        for i, fn in enumerate(f_list):
            F = trajs[fn]
            for j, km in enumerate(sorted(tas_k)):
                grid_ew[i, j] = float(convolve_step_response(years_full, F, np.array(tas_k[km]["eq_ew"]["kernel_emp"]))[years_full == 2100][0])
        def _anova(G):
            tot = float(np.var(G))
            v_flux = float(np.var(G.mean(axis=1)))
            v_kern = float(np.var(G.mean(axis=0)))
            return {"total_sd_K": round(np.sqrt(tot), 4), "frac_flux_scenario": round(v_flux / tot, 3),
                    "frac_sofia_kernel": round(v_kern / tot, 3), "frac_interaction": round(max(0.0, 1.0 - (v_flux + v_kern) / tot), 3)}
        summary["variance_decomp"] = {"dT_so40_2100_sst3": _anova(grid_so), "dT_eq_ew_2100_tas8": _anova(grid_ew)}

    out_json = os.path.join(args.outdir, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote {out_json} ({os.path.getsize(out_json)/1e3:.1f} KB)")

    make_figures(years_full, cmip_data, sofia, lens_data, summary, args.outdir)


def make_figures(years_full, cmip_data, sofia, lens_data, summary, outdir):
    bm = (years_full >= 1850) & (years_full <= 1900)
    cols = {"ssp126": "#1f77b4", "ssp245": "#2ca02c", "ssp370": "#ff7f0e", "ssp585": "#d62728"}

    # Figure 1: CMIP6 multi-model baseline (4 panels)
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.2), constrained_layout=True)
    # Figure 1 panels (a,b,c,d): complete 1850-2100 models only
    ax = axes[0, 0]
    for s in SCENARIOS:
        ms = sorted(m for m in cmip_data[s]["so_40"] if np.isfinite(cmip_data[s]["so_40"][m][years_full == 2100][0]))
        so = np.mean(np.vstack([cmip_data[s]["so_40"][m] - np.mean(cmip_data[s]["so_40"][m][bm]) for m in ms]), axis=0)
        gl = np.mean(np.vstack([cmip_data[s]["glob"][m] - np.mean(cmip_data[s]["glob"][m][bm]) for m in ms]), axis=0)
        ax.plot(years_full, so, color=cols[s], lw=2.0, label=f"{s} SO≤40°S (n={len(ms)})")
        ax.plot(years_full, gl, color=cols[s], lw=1.2, ls="--", alpha=0.75)
    ax.set_xlim(1950, 2100); ax.axhline(0, color="k", lw=0.6)
    ax.set_ylabel("SST anomaly vs 1850–1900 (K)")
    ax.set_title("(a) CMIP6 MMM: Southern Ocean (solid) vs Global Ocean (dashed)")
    ax.legend(fontsize=7.5, frameon=False)

    ax = axes[0, 1]
    for s in SCENARIOS:
        ms = sorted(m for m in cmip_data[s]["so_40"] if np.isfinite(cmip_data[s]["so_40"][m][years_full == 2100][0]))
        so = np.mean(np.vstack([cmip_data[s]["so_40"][m] - np.mean(cmip_data[s]["so_40"][m][bm]) for m in ms]), axis=0)
        gl = np.mean(np.vstack([cmip_data[s]["glob"][m] - np.mean(cmip_data[s]["glob"][m][bm]) for m in ms]), axis=0)
        ey, ss = rolling_ols_trend(years_full, so, 20)
        _, sg = rolling_ols_trend(years_full, gl, 20)
        ax.plot(ey, np.where(sg > 0.004, ss / sg, np.nan), color=cols[s], lw=2.0, label=s)
    ax.axhline(1.0, color="k", ls=":", lw=1.2, label="Catch-up (ratio = 1.0)")
    ax.set_xlim(2015, 2100); ax.set_ylim(0.0, 1.3)
    ax.set_ylabel("20-yr trend ratio (SO≤40°S / Global)")
    ax.set_title("(b) Southern Ocean warming lag vs global ocean")
    ax.legend(fontsize=8, frameon=False)

    ax = axes[1, 0]
    for s in SCENARIOS:
        ms = sorted(m for m in cmip_data[s]["n3_m_n4"] if np.isfinite(cmip_data[s]["n3_m_n4"][m][years_full == 2100][0]))
        ew = np.vstack([cmip_data[s]["n3_m_n4"][m] - np.mean(cmip_data[s]["n3_m_n4"][m][bm]) for m in ms])
        ax.plot(years_full, np.mean(ew, axis=0), color=cols[s], lw=2.0, label=s)
        if s in ("ssp126", "ssp585"):
            ax.fill_between(years_full, np.percentile(ew, 25, axis=0), np.percentile(ew, 75, axis=0), color=cols[s], alpha=0.14)
    ax.axhline(summary["picontrol_noise"]["sigma_ann_median_K"]["n3_m_n4"], color="k", ls=":", lw=1.1, label=f"1σ CMIP6 piC ({summary['picontrol_noise']['sigma_ann_median_K']['n3_m_n4']:.2f} K)")
    if summary.get("cesm2lens"):
        sig = summary["cesm2lens"]["internal_sigma"]["n3_m_n4"]["sigma_ann_1950_2014_K"]
        ax.axhline(sig, color="gray", ls="--", lw=1.0, label=f"1σ CESM2-LENS ({sig:.2f} K)")
    ax.set_xlim(1950, 2100); ax.axhline(0, color="k", lw=0.6)
    ax.set_ylabel("Δ(Niño3 − Niño4) (K)")
    ax.set_title("(c) Equatorial Pacific gradient: Niño3 − Niño4")
    ax.legend(fontsize=7.2, frameon=False)

    ax = axes[1, 1]
    for s in SCENARIOS:
        ms = sorted(m for m in cmip_data[s]["eq_ew"] if np.isfinite(cmip_data[s]["eq_ew"][m][years_full == 2100][0]))
        ew = np.vstack([cmip_data[s]["eq_ew"][m] - np.mean(cmip_data[s]["eq_ew"][m][bm]) for m in ms])
        ax.plot(years_full, np.mean(ew, axis=0), color=cols[s], lw=2.0, label=s)
        if s in ("ssp126", "ssp585"):
            ax.fill_between(years_full, np.percentile(ew, 25, axis=0), np.percentile(ew, 75, axis=0), color=cols[s], alpha=0.14)
    ax.axhline(summary["picontrol_noise"]["sigma_ann_median_K"]["eq_ew"], color="k", ls=":", lw=1.1, label=f"1σ CMIP6 piC ({summary['picontrol_noise']['sigma_ann_median_K']['eq_ew']:.2f} K)")
    if summary.get("cesm2lens"):
        sig = summary["cesm2lens"]["internal_sigma"]["eq_ew"]["sigma_ann_1950_2014_K"]
        ax.axhline(sig, color="gray", ls="--", lw=1.0, label=f"1σ CESM2-LENS ({sig:.2f} K)")
    ax.set_xlim(1950, 2100); ax.axhline(0, color="k", lw=0.6)
    ax.set_ylabel("Δ(EastEq − WestEq) (K)")
    ax.set_title("(d) Basin-wide gradient: 160°W–90°W minus 110°E–180°E")
    ax.legend(fontsize=7.5, frameon=False)
    fig.savefig(os.path.join(outdir, "fig1_cmip6_baseline.png"), dpi=150)
    plt.close(fig)

    # Figure 2: SOFIA 8-model tas vs 3-model TRUE-SST + latent heat + box dependence
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.0), constrained_layout=True)
    t = np.arange(1, 101)
    ax = axes[0, 0]
    for m in sorted(sofia["tas_8"]):
        ax.plot(t, 0.1 * np.array(sofia["tas_8"][m]["so_40"]["kernel_emp"]), color="tab:blue", alpha=0.25, lw=1)
    ax.plot(t, np.mean([0.1 * np.array(sofia["tas_8"][m]["so_40"]["kernel_emp"]) for m in sofia["tas_8"]], axis=0),
            color="tab:blue", lw=2.3, label="8-model tas mean")
    for m in sorted(sofia["sst_3"]):
        ax.plot(t, 0.1 * np.array(sofia["sst_3"][m]["so_40"]["kernel_emp"]), color="tab:red", lw=1.5, ls="--", label=f"SST: {m}")
    if "ACCESS-CM2_LH_3m" in sofia["sst_lh"]:
        ax.plot(t, 0.1 * np.array(sofia["sst_lh"]["ACCESS-CM2_LH_3m"]["so_40"]["kernel_emp"]), color="k", lw=1.8, ls=":", label="SST+LH: ACCESS-CM2")
    ax.axhline(0, color="k", lw=0.6); ax.set_xlabel("Years after 0.1 Sv step"); ax.set_ylabel("ΔT SO≤40°S (K / 0.1 Sv)")
    ax.set_title("(a) SOFIA 0.1 Sv: tas (air) vs true SST vs latent heat")
    ax.legend(fontsize=7, frameon=False)

    ax = axes[0, 1]
    t8 = sofia["tas_8"]
    names = sorted(t8.keys())
    x = np.arange(len(names))
    v_n34 = [t8[m]["n3_m_n4"]["late_70_100"] * 0.1 for m in names]
    v_eq = [t8[m]["eq_ew"]["late_70_100"] * 0.1 for m in names]
    ax.bar(x - 0.18, v_n34, width=0.35, color="#ff7f0e", label=f"Niño3 − Niño4 ({sum(v < 0 for v in v_n34)}/8 < 0)")
    ax.bar(x + 0.18, v_eq, width=0.35, color="#1f77b4", label=f"EastEq − WestEq ({sum(v < 0 for v in v_eq)}/8 < 0)")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels([n.upper() for n in names], rotation=30, ha="right", fontsize=7.5)
    ax.set_ylabel("ΔGradient (K per 0.1 Sv, yr 71–100)")
    ax.set_title("(b) Equatorial Pacific gradient sign depends on W anchor")
    ax.legend(fontsize=7.5, frameon=False)

    ax = axes[1, 0]
    cr = sofia["canesm5_sst_over_tas"]
    regs_p = ["so_60", "so_50", "so_45", "so_40", "glob", "sepac_kang", "wpac_eq", "nino3", "nino4", "eq_ew"]
    vals_p = [cr[r] if cr.get(r) is not None else np.nan for r in regs_p]
    ax.bar(np.arange(len(regs_p)), vals_p, color=["#1f77b4"] * 5 + ["#d62728"] * 5)
    ax.axhline(1.0, color="k", ls="--", lw=1)
    ax.set_xticks(np.arange(len(regs_p))); ax.set_xticklabels(regs_p, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("SST / tas ratio (CanESM5 0.1 Sv)")
    ax.set_title("(c) Sea-ice clamping drives SO tas >> SST (2.3–8.5×)")

    ax = axes[1, 1]
    lhr = sofia["access_lh_over_fw"]
    regs_l = ["so_40", "so_60", "glob", "sepac_kang", "epac_eq", "eq_ew", "e150_w120"]
    vals_l = [lhr[r] if lhr.get(r) is not None else np.nan for r in regs_l]
    ax.bar(np.arange(len(regs_l)), vals_l, color="#2ca02c")
    ax.axhline(1.0, color="k", ls="--", lw=1)
    ax.set_xticks(np.arange(len(regs_l))); ax.set_xticklabels(regs_l, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("antwater-lh / antwater ratio")
    ax.set_title("(d) Latent heat ratio (ACCESS-CM2 3m SST)", fontsize=10.5)
    fig.savefig(os.path.join(outdir, "fig2_sofia_validation.png"), dpi=150)
    plt.close(fig)

    # Figure 3: CESM2-LENS convergence & meltwater ΔToE summary
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.4), constrained_layout=True)
    ax = axes[0]
    if summary.get("cesm2lens"):
        for v, col, lbl in [("so_40_60", "#1f77b4", "SO 40–60°S trend20 k=1"),
                            ("eq_ew", "#d62728", "EastEq−WestEq anom k=1"),
                            ("n3_m_n4", "#ff7f0e", "Niño3−Niño4 anom k=1")]:
            cv = summary["cesm2lens"]["convergence_vs_M"].get(v, {})
            if not cv: continue
            Ms = sorted(int(k) for k in cv)
            meds = [cv[str(m)]["median"] for m in Ms]
            q05 = [cv[str(m)]["q05"] for m in Ms]
            q95 = [cv[str(m)]["q95"] for m in Ms]
            ok = [i for i, z in enumerate(meds) if z is not None]
            if ok:
                ax.plot([Ms[i] for i in ok], [meds[i] for i in ok], "-o", color=col, lw=2, ms=4, label=lbl)
                ok2 = [i for i in ok if q05[i] is not None and q95[i] is not None]
                if ok2:
                    ax.fill_between([Ms[i] for i in ok2], [q05[i] for i in ok2], [q95[i] for i in ok2], color=col, alpha=0.18)
        ax.set_xscale("log"); ax.set_xlabel("Ensemble size M (members)")
        ax.set_ylabel("Emergence year (ToE, SSP3-7.0)")
        ax.set_title("(a) CESM2-LENS 100-member ToE convergence vs M")
        ax.legend(fontsize=7.5, frameon=False)
    else:
        ax.text(0.5, 0.5, "CESM2-LENS pending", ha="center", va="center")

    ax = axes[1]
    labels_plot = [
        ("ssp370__F2a_ismip6_damped_0p0325__lh0__bg1.00__g1.0", "SSP370\n0.033 Sv"),
        ("ssp370__F2b_mod_ramp_0p05__lh0__bg1.00__g1.0", "SSP370\n0.05 Sv"),
        ("ssp370__F3a_sofia_ssp585_anom__lh0__bg1.00__g1.0", "SSP370\n0.166 Sv"),
        ("ssp585__F3a_sofia_ssp585_anom__lh0__bg1.00__g1.0", "SSP585\n0.166 Sv"),
        ("ssp585__F3a_sofia_ssp585_anom__lh1__bg1.00__g1.0", "SSP585\n+LH"),
        ("ssp585__F3a_sofia_ssp585_anom__lh0__bg1.00__g1.5", "SSP585\n1.5× ITCZ"),
        ("ssp585__F3a_sofia_ssp585_anom__lh0__bg1.00__g2.0", "SSP585\n2.0× ITCZ"),
    ]
    xs, ys_med, ys_lo, ys_hi, ys_eq, tl = [], [], [], [], [], []
    for i, (k, tlabel) in enumerate(labels_plot):
        if k in summary["meltwater_delta_toe"]:
            md = summary["meltwater_delta_toe"][k]["mmm_dToE_yr"]
            sm = md["eq_ew_tas8_smooth_k1"]
            eql = md["eq_ew_tas8_eq_limit_rate_extrap"]
            xs.append(i); tl.append(tlabel)
            ys_med.append(sm["median"] if sm["median"] is not None else np.nan)
            ys_lo.append((sm["median"] - sm["min"]) if (sm["median"] is not None and sm["min"] is not None) else 0.0)
            ys_hi.append((sm["max"] - sm["median"]) if (sm["median"] is not None and sm["max"] is not None) else 0.0)
            ys_eq.append(eql["median"] if eql["median"] is not None else np.nan)
    if xs:
        xarr = np.array(xs, dtype=float)
        ax.bar(xarr - 0.18, ys_med, width=0.34, color="#1f77b4", label="Transient smooth-MMM ΔToE (range)")
        ax.errorbar(xarr - 0.18, ys_med, yerr=[ys_lo, ys_hi], fmt="none", ecolor="navy", elinewidth=1.1, capsize=3)
        ax.bar(xarr + 0.18, ys_eq, width=0.34, color="#d62728", alpha=0.85, label="Equil.-scaled |ΔT_eq|/(dT/dt)")
        ax.set_xticks(xarr); ax.set_xticklabels(tl, fontsize=7.2)
        ax.set_ylabel("Median meltwater delay ΔToE (yr)")
        ax.set_title("(b) EastEq−WestEq ΔToE (8 SOFIA tas, piC 1σ)")
        ax.axhline(0, color="k", lw=0.6)
        ax.legend(fontsize=7.0, frameon=False)
    fig.savefig(os.path.join(outdir, "fig3_delta_toe_and_lens.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
