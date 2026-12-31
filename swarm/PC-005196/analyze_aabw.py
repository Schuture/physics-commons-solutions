#!/usr/bin/env python3
"""Offline reproducible analysis & figure generation for PC-005196:
Forcing thresholds, collapse floor, transient path dependence, and lag separation
of the Antarctic Bottom Water (AABW) abyssal overturning cell in the UKESM1.2
TerraFIRMA overshoot ensemble (+ SOFIA EC-Earth3 and CanESM5-1 context).

Reproduce (1 core, offline, ~27 s):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 analyze_aabw.py
"""
import argparse
import json
import os
import warnings
import numpy as np
from scipy.optimize import curve_fit, minimize
from scipy.signal import coherence, csd, lfilter
from scipy.stats import pearsonr, spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
MSV_TO_GTYR = 31.5576  # 1 mSv = 1e6 kg/s = 31.5576 Gt/yr (365.25 d; 31.104 Gt/yr for 360-d)


# ---------------------------------------------------------------------------
# UNESCO 1980 (Fofonoff & Millard 1983) seawater equation of state
# ---------------------------------------------------------------------------
def sigma0_eos80(T, S):
    """Surface-referenced potential density anomaly sigma_0 [kg m^-3] at p=0."""
    rw = (999.842594 + 6.793952e-2 * T - 9.095290e-3 * T**2
          + 1.001685e-4 * T**3 - 1.120083e-6 * T**4 + 6.536332e-9 * T**5)
    A = (8.24493e-1 - 4.0899e-3 * T + 7.6438e-5 * T**2
         - 8.2467e-7 * T**3 + 5.3875e-9 * T**4)
    B = -5.72466e-3 + 1.0227e-4 * T - 1.6546e-6 * T**2
    C = 4.8314e-4
    return (rw + A * S + B * (S**1.5) + C * (S**2)) - 1000.0


def sigma_p_eos80(T, S, p_dbar):
    """UNESCO 1980 in-situ density anomaly [kg m^-3] at pressure p_dbar (potential T)."""
    rho0 = sigma0_eos80(T, S) + 1000.0
    p = p_dbar / 10.0  # bar
    kw = (19652.21 + 148.4206 * T - 2.327105 * T**2
          + 1.360477e-2 * T**3 - 5.155288e-5 * T**4)
    k0 = (kw
          + (54.6746 - 0.603459 * T + 1.09987e-2 * T**2 - 6.1670e-5 * T**3) * S
          + (7.944e-2 + 1.6483e-2 * T - 5.3009e-4 * T**2) * (S**1.5))
    aw = 3.239908 + 1.43713e-3 * T + 1.16092e-4 * T**2 - 5.77905e-7 * T**3
    bw = 8.50935e-5 - 6.12293e-6 * T + 5.2787e-8 * T**2
    A1 = (aw + (2.2838e-3 - 1.0981e-5 * T - 1.6078e-6 * T**2) * S
          + 1.91075e-4 * (S**1.5))
    B1 = bw + (-9.9348e-7 + 2.0816e-8 * T + 9.1697e-10 * T**2) * S
    K = k0 + A1 * p + B1 * (p**2)
    return (rho0 / (1.0 - p / K)) - 1000.0


def verify_eos80():
    # Exact Fofonoff & Millard (1983), UNESCO Tech. Papers Mar. Sci. 44 check values
    assert abs(sigma0_eos80(5.0, 35.0) - 27.67547) < 1e-5
    assert abs(sigma0_eos80(0.0, 35.0) - 28.10633) < 1e-5
    assert abs(sigma0_eos80(25.0, 35.0) - 23.34306) < 1e-5
    assert abs(sigma_p_eos80(5.0, 35.0, 10000.0) - 69.48914) < 1e-5
    assert abs(sigma_p_eos80(25.0, 35.0, 10000.0) - 62.53817) < 1e-5


def safe_nanmean(arr, axis=0):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(arr, axis=axis)


def block_bootstrap_mean_ci(x, L=20, B=4000, seed=5196):
    """Circular moving-block bootstrap (exact equal observation weights 1/n)."""
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 3:
        return float(np.mean(x)) if n else np.nan, np.nan, np.nan
    Lb = min(L, max(1, n // 2))
    rng = np.random.default_rng(seed)
    n_blk = int(np.ceil(n / Lb))
    means = np.empty(B)
    offsets = np.arange(Lb)
    for b in range(B):
        starts = rng.integers(0, n, size=n_blk)
        idx = (starts[:, None] + offsets[None, :]).ravel()[:n] % n
        means[b] = np.mean(x[idx])
    return float(np.mean(x)), float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def block_bootstrap_diff_ci(x, y, L=20, B=4000, seed=5197):
    """Circular moving-block bootstrap for mean(x) - mean(y)."""
    x = np.asarray(x, dtype=np.float64); x = x[np.isfinite(x)]
    y = np.asarray(y, dtype=np.float64); y = y[np.isfinite(y)]
    nx, ny = len(x), len(y)
    Lx = min(L, max(1, nx // 2))
    Ly = min(L, max(1, ny // 2))
    nbx = int(np.ceil(nx / Lx))
    nby = int(np.ceil(ny / Ly))
    rng = np.random.default_rng(seed + 200)
    diffs = np.empty(B)
    ox, oy = np.arange(Lx), np.arange(Ly)
    for b in range(B):
        ix = (rng.integers(0, nx, size=nbx)[:, None] + ox[None, :]).ravel()[:nx] % nx
        iy = (rng.integers(0, ny, size=nby)[:, None] + oy[None, :]).ravel()[:ny] % ny
        diffs[b] = np.mean(x[ix]) - np.mean(y[iy])
    return float(np.mean(x) - np.mean(y)), float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))


def rolling_mean(x, w):
    if w <= 1 or len(x) < w:
        return x.copy()
    out = np.full_like(x, np.nan, dtype=np.float64)
    half = w // 2
    for i in range(len(x)):
        lo = max(0, i - half)
        hi = min(len(x), i + w - half)
        vals = x[lo:hi]
        if np.any(np.isfinite(vals)):
            out[i] = np.nanmean(vals)
    return out


def peak_xcorr_lag(x, y, max_lag=65, smooth=5):
    xs = rolling_mean(x, smooth)
    ys = rolling_mean(y, smooth)
    ok = np.isfinite(xs) & np.isfinite(ys)
    xs, ys = xs[ok], ys[ok]
    best = (-2.0, 0)
    for lag in range(0, min(max_lag + 1, len(xs) - 10)):
        a = xs[:len(xs) - lag] if lag > 0 else xs
        b = ys[lag:]
        r = float(np.corrcoef(a, b)[0, 1])
        if r > best[0]:
            best = (r, lag)
    return best


def partial_corr(y, x, covariates):
    """Pearson partial correlation between y and x controlling for linear covariates."""
    X = np.column_stack([np.ones(len(y))] + [np.asarray(c, dtype=np.float64) for c in covariates])
    by, *_ = np.linalg.lstsq(X, y, rcond=None)
    bx, *_ = np.linalg.lstsq(X, x, rcond=None)
    ry = y - X @ by
    rx = x - X @ bx
    return float(pearsonr(rx, ry)[0])


def causal_exp_filter(x, tau, delay=0, x0=0.0):
    """Causal pure delay + 1st-order exponential relaxation filter (1-yr step)."""
    n = len(x)
    xd = np.empty(n, dtype=np.float64)
    for i in range(n):
        xd[i] = x[i - delay] if i >= delay else x0
    alpha = 1.0 - np.exp(-1.0 / max(tau, 0.5))
    out = np.empty(n, dtype=np.float64)
    val = float(x0)
    for i in range(n):
        val = (1.0 - alpha) * val + alpha * xd[i]
        out[i] = val
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=os.path.join(SCRIPT_DIR, "data"))
    ap.add_argument("--out-dir", default=SCRIPT_DIR)
    args = ap.parse_args()

    verify_eos80()
    s1_dir = os.path.join(args.data_dir, "stage1")
    s2_dir = os.path.join(args.data_dir, "stage2")
    fig_dir = os.path.join(args.out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    # 0. Verify SHA-256 manifests if present
    provenance = {}
    for st, dpath in [("stage1", s1_dir), ("stage2", s2_dir)]:
        mpath = os.path.join(dpath, "manifest.json")
        if os.path.exists(mpath):
            with open(mpath) as fp:
                mf = json.load(fp)
            nf = sum(len(v["files"]) for v in mf.values())
            nb = sum(f["bytes"] for v in mf.values() for f in v["files"])
            provenance[st] = {"n_exps": len(mf), "n_files": nf, "bytes": nb, "gb": round(nb / 1e9, 2)}
    if "stage1" in provenance and "stage2" in provenance:
        provenance["total_files"] = provenance["stage1"]["n_files"] + provenance["stage2"]["n_files"]
        provenance["total_gb"] = round((provenance["stage1"]["bytes"] + provenance["stage2"]["bytes"]) / 1e9, 2)

    # Load all Stage 1 runs
    s1_exps = [
        "esm-piControl", "esm-hist", "esm-up2p0",
        "esm-up2p0-gwl2p0", "esm-up2p0-gwl3p0", "esm-up2p0-gwl4p0",
        "esm-up2p0-gwl5p0", "esm-up2p0-gwl6p0",
        "esm-up2p0-gwl2p0-50y-dn1p0", "esm-up2p0-gwl2p0-50y-dn2p0",
        "esm-up2p0-gwl3p0-50y-dn2p0",
        "esm-up2p0-gwl4p0-50y-dn1p0", "esm-up2p0-gwl4p0-50y-dn2p0",
        "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0",
    ]
    s2_exps = [e for e in s1_exps if os.path.exists(os.path.join(s2_dir, f"{e}_r1i1p1f1.npz"))]
    def _load_npz(path):
        with np.load(path) as f:
            return {k: f[k] for k in f.files}

    s1 = {e: _load_npz(os.path.join(s1_dir, f"{e}_r1i1p1f1.npz")) for e in s1_exps}
    s2 = {e: _load_npz(os.path.join(s2_dir, f"{e}_r1i1p1f1.npz")) for e in s2_exps}

    pic1, pic2 = s1["esm-piControl"], s2["esm-piControl"]
    T0 = float(np.mean(pic1["tas_tas_glo"]))
    OFFSET_EFF = 1.55  # Naughten et al. (2026) fresh-bias adjustment [C]
    lev = pic1["lev"]
    rlat = pic1["rlat"]

    # 1. piControl summary & drifts
    pic_stats = {}
    y_pic = pic1["msftyz_years"]
    pic_keys = [
        "glo_aabw_80_60_z1000", "glo_aabw_80_60_z1500", "glo_aabw_80_60_z2000",
        "glo_aabw_60_40_z2000", "glo_aabw_50_30_z2000", "glo_aabw_50_30_z2500",
        "glo_aabw_30S_z2000", "glo_aabw_32S_z2500", "glo_aabw_40S_z2500",
        "glo_aabw_30_0_z2500", "glo_aabw_30_0_z3000", "glo_aabw_30S_z2000_jja",
        "glo_aabw_80_60_z1500_jja", "atl_aabw_30S_z2500", "ip_aabw_30S_z2500",
        "amoc_26p5N_z500", "glo_deacon_65_40_up",
    ]
    for k in pic_keys:
        v = pic1[f"msftyz_{k}"]
        ok = np.isfinite(v)
        sl = float(np.polyfit(y_pic[ok], v[ok], 1)[0] * 100.0)
        b100 = [float(np.nanmean(v[i:i+100])) for i in range(0, len(v), 100)]
        pic_stats[k] = {
            "mean": float(np.nanmean(v)), "sd": float(np.nanstd(v)),
            "min": float(np.nanmin(v)), "max": float(np.nanmax(v)),
            "trend_per_cen": sl,
            "block100_min": min(b100), "block100_max": max(b100),
        }
    pic_stats["tas_glo"] = {
        "mean": T0, "sd": float(np.std(pic1["tas_tas_glo"])),
        "trend_per_cen": float(np.polyfit(pic1["tas_years"], pic1["tas_tas_glo"], 1)[0] * 100.0),
    }
    pic_stats["thetaoga"] = {
        "mean": float(np.mean(pic1["thetaoga_val"])),
        "trend_per_cen": float(np.polyfit(pic1["thetaoga_years"], pic1["thetaoga_val"], 1)[0] * 100.0),
    }
    pic_stats["soga"] = {
        "mean": float(np.mean(pic1["soga_val"])),
        "trend_per_cen": float(np.polyfit(pic1["soga_years"], pic1["soga_val"], 1)[0] * 100.0),
    }
    s2_pic_keys = [
        "friver_aa60", "friver_aa77", "friver_ross_cavity", "friver_fris_cavity",
        "fsitherm_aa60", "fsitherm_aa60_neg",
        "tob_ross_cavity", "sob_ross_cavity", "tob_fris_cavity", "sob_fris_cavity",
        "tob_ross_shelf", "sob_ross_shelf", "tob_fris_shelf", "sob_fris_shelf",
        "tob_abyss_so", "sob_abyss_so", "tob_abyss_aabw", "sob_abyss_aabw",
        "bolus_bolus_30S_z2000", "bolus_bolus_50_30_z2000",
    ]
    for k in s2_pic_keys:
        if k in pic2:
            pic_stats[k] = {"mean": float(np.nanmean(pic2[k])), "sd": float(np.nanstd(pic2[k]))}
    pic_stats["friver_aa60_Gt_yr"] = float(pic_stats["friver_aa60"]["mean"] * MSV_TO_GTYR)
    if "friver_aa77" in pic_stats:
        pic_stats["friver_aa77_Gt_yr"] = float(pic_stats["friver_aa77"]["mean"] * MSV_TO_GTYR)

    pic_rs_s0 = sigma0_eos80(pic2["tob_ross_shelf"], pic2["sob_ross_shelf"])
    pic_ab_s0 = sigma0_eos80(pic2["tob_abyss_so"], pic2["sob_abyss_so"])
    pic_rs_s2 = sigma_p_eos80(pic2["tob_ross_shelf"], pic2["sob_ross_shelf"], 2000.0)
    pic_ab_s2 = sigma_p_eos80(pic2["tob_abyss_so"], pic2["sob_abyss_so"], 2000.0)
    pic_stats["ds0_ross_shelf_minus_abyss"] = {"mean": float(np.nanmean(pic_rs_s0 - pic_ab_s0)), "sd": float(np.nanstd(pic_rs_s0 - pic_ab_s0))}
    pic_stats["ds2_ross_shelf_minus_abyss"] = {"mean": float(np.nanmean(pic_rs_s2 - pic_ab_s2)), "sd": float(np.nanstd(pic_rs_s2 - pic_ab_s2))}

    # Helper to build aligned dict for any Stage 1+2 experiment
    def get_joined(exp):
        d1 = s1[exp]
        d = {
            "y": d1["msftyz_years"],
            "dT": d1["tas_tas_glo"] - T0,
            "a80": d1["msftyz_glo_aabw_80_60_z1500"],
            "a80_jja": d1["msftyz_glo_aabw_80_60_z1500_jja"],
            "a60": d1["msftyz_glo_aabw_60_40_z2000"],
            "a50": d1["msftyz_glo_aabw_50_30_z2000"],
            "a30": d1["msftyz_glo_aabw_30S_z2000"],
            "a30_jja": d1["msftyz_glo_aabw_30S_z2000_jja"],
            "a32_z25": d1["msftyz_glo_aabw_32S_z2500"],
            "a30_0_z3": d1["msftyz_glo_aabw_30_0_z3000"],
            "atl": d1["msftyz_atl_aabw_30S_z2500"],
            "ip": d1["msftyz_ip_aabw_30S_z2500"],
            "amoc": d1["msftyz_amoc_26p5N_z500"],
            "deac": d1["msftyz_glo_deacon_65_40_up"],
            "soga": d1["soga_val"],
            "thetaoga": d1["thetaoga_val"],
        }
        if exp in s2:
            d2 = s2[exp]
            yy = np.intersect1d(np.intersect1d(d["y"], d2["tob_years"]),
                                np.intersect1d(d2["friver_years"], d2["fsitherm_years"]))
            i1 = np.searchsorted(d["y"], yy)
            it = np.searchsorted(d2["tob_years"], yy)
            ifr = np.searchsorted(d2["friver_years"], yy)
            ifs = np.searchsorted(d2["fsitherm_years"], yy)
            out = {k: v[i1] for k, v in d.items()}
            out["friv"] = d2["friver_aa60"][ifr]
            if "friver_aa77" in d2:
                out["friv_aa77"] = d2["friver_aa77"][ifr]
            out["friv_ross"] = d2["friver_ross_shelf"][ifr]
            out["friv_fris"] = d2["friver_fris_shelf"][ifr]
            out["fsi_net"] = d2["fsitherm_aa60"][ifs]
            out["brine"] = d2["fsitherm_aa60_neg"][ifs]
            for nm in ["ross_cavity", "fris_cavity", "ross_shelf", "fris_shelf", "abyss_so", "abyss_aabw"]:
                out[f"T_{nm}"] = d2[f"tob_{nm}"][it]
                out[f"S_{nm}"] = d2[f"sob_{nm}"][it]
                out[f"s0_{nm}"] = sigma0_eos80(d2[f"tob_{nm}"][it], d2[f"sob_{nm}"][it])
                out[f"s2_{nm}"] = sigma_p_eos80(d2[f"tob_{nm}"][it], d2[f"sob_{nm}"][it], 2000.0)
            out["ds0_rs"] = out["s0_ross_shelf"] - out["s0_abyss_so"]
            out["ds2_rs"] = out["s2_ross_shelf"] - out["s2_abyss_so"]
            out["ds0_rc"] = out["s0_ross_cavity"] - out["s0_abyss_so"]
            out["ds0_fs"] = out["s0_fris_shelf"] - out["s0_abyss_so"]
            out["ds0_fc"] = out["s0_fris_cavity"] - out["s0_abyss_so"]
            out["ds0_rs_aa"] = out["s0_ross_shelf"] - out["s0_abyss_aabw"]
            if "bolus_years" in d2:
                yb = d2["bolus_years"]
                bm = np.isin(yy, yb)
                arr_b = np.full(len(yy), np.nan)
                arr_b[bm] = d2["bolus_bolus_30S_z2000"][np.searchsorted(yb, yy[bm])]
                out["bolus_30S"] = arr_b
                arr_b5 = np.full(len(yy), np.nan)
                arr_b5[bm] = d2["bolus_bolus_50_30_z2000"][np.searchsorted(yb, yy[bm])]
                out["bolus_50_30"] = arr_b5
            return out
        return d

    # 1b. Exact vertical decomposition of total (msftyz) vs GM bolus (msftyzmpa) vs resolved Eulerian at 30S
    mz2 = lev >= 2000.0
    z2_idx = np.where(mz2)[0]
    eulerian_bolus_30S = {}
    bolus_runs = [e for e in s2_exps if "bolus_prof_30S" in s2[e]]
    pic_eul_ann_min = np.nan
    for exp in bolus_runs:
        d1, d2 = s1[exp], s2[exp]
        yy = np.intersect1d(d1["msftyz_years"], d2["bolus_years"])
        i1 = np.searchsorted(d1["msftyz_years"], yy)
        i2 = np.searchsorted(d2["bolus_years"], yy)
        tot = d1["msftyz_prof_30S"][i1].astype(np.float64)
        bol = d2["bolus_prof_30S"][i2].astype(np.float64)
        eul = tot - bol
        windows = [("all", slice(None))] if exp == "esm-piControl" else [("last100", slice(-100, None)), ("end20", slice(-20, None))]
        rec = {"n_yr": int(len(yy))}
        for wname, sl in windows:
            pt = safe_nanmean(tot[sl], axis=0)
            pb = safe_nanmean(bol[sl], axis=0)
            pe = safe_nanmean(eul[sl], axis=0)
            it = int(z2_idx[np.nanargmin(pt[mz2])])
            ib = int(z2_idx[np.nanargmin(pb[mz2])])
            ie = int(z2_idx[np.nanargmin(pe[mz2])])
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                ann_t = np.nanmin(tot[sl][:, mz2], axis=1)
                ann_b = np.nanmin(bol[sl][:, mz2], axis=1)
                ann_e = np.nanmin(eul[sl][:, mz2], axis=1)
            if exp == "esm-piControl":
                pic_eul_ann_min = float(np.nanmean(ann_e))
            wrec = {
                "mean_prof_min_tot": float(pt[it]), "z_tot_m": float(lev[it]),
                "mean_prof_min_bol": float(pb[ib]), "z_bol_m": float(lev[ib]),
                "bol_at_z_tot": float(pb[it]), "eul_at_z_tot": float(pe[it]),
                "mean_prof_min_eul": float(pe[ie]), "z_eul_m": float(lev[ie]),
                "ann_min_tot": float(np.nanmean(ann_t)),
                "ann_min_bol": float(np.nanmean(ann_b)),
                "ann_min_eul": float(np.nanmean(ann_e)),
            }
            if exp != "esm-piControl" and np.isfinite(pic_eul_ann_min):
                wrec["eul_ann_min_pct_vs_pic"] = float(100.0 * (wrec["ann_min_eul"] / pic_eul_ann_min - 1.0))
            rec[wname] = wrec
        if exp in ("esm-up2p0-gwl2p0", "esm-up2p0-gwl3p0", "esm-up2p0-gwl4p0", "esm-up2p0-gwl5p0", "esm-up2p0-gwl6p0") and len(yy) >= 200:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                a_t2 = np.nanmin(tot[-200:, mz2], axis=1)
                a_b2 = np.nanmin(bol[-200:, mz2], axis=1)
                a_e2 = np.nanmin(eul[-200:, mz2], axis=1)
            y2 = yy[-200:].astype(np.float64)
            rec["last200_trend_per_cen"] = {
                "tot_Sv_per_cen": float(np.polyfit(y2, a_t2, 1)[0] * 100.0),
                "eul_Sv_per_cen": float(np.polyfit(y2, a_e2, 1)[0] * 100.0),
                "bol_Sv_per_cen": float(np.polyfit(y2, a_b2, 1)[0] * 100.0),
            }
        eulerian_bolus_30S[exp] = rec

    # 2. Branch summary table (all 13 non-control runs)
    branch_summary = {}
    for exp in s1_exps[1:]:
        d = get_joined(exp)
        rec = {
            "yr_start": int(d["y"][0]), "yr_end": int(d["y"][-1]), "n_yr": int(len(d["y"])),
            "dT_start10": float(np.mean(d["dT"][:10])), "dT_end10": float(np.mean(d["dT"][-10:])),
            "a30_start10": float(np.mean(d["a30"][:10])), "a30_end10": float(np.mean(d["a30"][-10:])),
            "a30_end20": float(np.mean(d["a30"][-20:])),
            "a30_end10_pct_of_pic": float(100.0 * (np.mean(d["a30"][-10:]) / pic_stats["glo_aabw_30S_z2000"]["mean"] - 1.0)),
            "a50_start10": float(np.mean(d["a50"][:10])), "a50_end10": float(np.mean(d["a50"][-10:])),
            "a80_start10": float(np.mean(d["a80"][:10])), "a80_end10": float(np.mean(d["a80"][-10:])),
            "a30_jja_end10": float(np.nanmean(d["a30_jja"][-10:])),
            "atl_end10": float(np.mean(d["atl"][-10:])), "ip_end10": float(np.mean(d["ip"][-10:])),
            "amoc_start10": float(np.mean(d["amoc"][:10])), "amoc_end10": float(np.mean(d["amoc"][-10:])),
            "deac_end10": float(np.mean(d["deac"][-10:])),
            "soga_start": float(d["soga"][0]), "soga_end": float(d["soga"][-1]),
            "thetaoga_start": float(d["thetaoga"][0]), "thetaoga_end": float(d["thetaoga"][-1]),
        }
        if exp in s2:
            rec["friv_start10"] = float(np.nanmean(d["friv"][:10]))
            rec["friv_end10"] = float(np.nanmean(d["friv"][-10:]))
            if "friv_aa77" in d:
                rec["friv_aa77_mean"] = float(np.nanmean(d["friv_aa77"]))
                rec["friv_aa77_end10"] = float(np.nanmean(d["friv_aa77"][-10:]))
            rec["brine_end10"] = float(np.nanmean(d["brine"][-10:]))
            rec["T_rc_end10"] = float(np.nanmean(d["T_ross_cavity"][-10:]))
            rec["T_fc_end10"] = float(np.nanmean(d["T_fris_cavity"][-10:]))
            rec["T_ab_end10"] = float(np.nanmean(d["T_abyss_so"][-10:]))
            rec["S_ab_end10"] = float(np.nanmean(d["S_abyss_so"][-10:]))
            rec["ds0_rs_end10"] = float(np.nanmean(d["ds0_rs"][-10:]))
            if "bolus_30S" in d:
                rec["bolus_30S_end20"] = float(np.nanmean(d["bolus_30S"][-20:]))
                rec["bolus_30S_last100"] = float(np.nanmean(d["bolus_30S"][-100:]))
                rec["bolus_50_30_end20"] = float(np.nanmean(d["bolus_50_30"][-20:]))
        branch_summary[exp] = rec

    # 2b. Decadal esm-up2p0 progression (1850-1960) & 4dn2 2290-2304 salinity-memory check
    d_up_full = get_joined("esm-up2p0")
    up2p0_decadal = []
    for y0 in range(1850, 1960, 10):
        m = (d_up_full["y"] >= y0) & (d_up_full["y"] < y0 + 10)
        up2p0_decadal.append({
            "decade": f"{y0}-{y0+9}",
            "dT": float(np.mean(d_up_full["dT"][m])),
            "a80": float(np.mean(d_up_full["a80"][m])),
            "a30": float(np.mean(d_up_full["a30"][m])),
        })
    d_4d_full = get_joined("esm-up2p0-gwl4p0-50y-dn2p0")
    m_2290 = (d_4d_full["y"] >= 2290) & (d_4d_full["y"] <= 2304)
    dn2_2290_2304_check = {
        "years": "2290-2304",
        "dT_mean": float(np.mean(d_4d_full["dT"][m_2290])),
        "friv_aa60_mSv": float(np.nanmean(d_4d_full["friv"][m_2290])),
        "brine_aa60_mSv": float(np.nanmean(d_4d_full["brine"][m_2290])),
        "a80_Sv": float(np.mean(d_4d_full["a80"][m_2290])),
        "a30_Sv": float(np.mean(d_4d_full["a30"][m_2290])),
        "dS_ross_cav_vs_pic": float(np.nanmean(d_4d_full["S_ross_cavity"][m_2290]) - pic_stats["sob_ross_cavity"]["mean"]),
        "dS_fris_cav_vs_pic": float(np.nanmean(d_4d_full["S_fris_cavity"][m_2290]) - pic_stats["sob_fris_cavity"]["mean"]),
        "dS_ross_shelf_vs_pic": float(np.nanmean(d_4d_full["S_ross_shelf"][m_2290]) - pic_stats["sob_ross_shelf"]["mean"]),
        "dS_fris_shelf_vs_pic": float(np.nanmean(d_4d_full["S_fris_shelf"][m_2290]) - pic_stats["sob_fris_shelf"]["mean"]),
        "dS_ross_shelf_min_vs_pic": float(np.nanmin(d_4d_full["S_ross_shelf"]) - pic_stats["sob_ross_shelf"]["mean"]),
    }

    # 3. Exponential relaxation fits on zero-emission stabilization branches (gwl2..6)
    stab_fits = {}
    for metric in ["a30", "a50", "atl", "ip"]:
        stab_fits[metric] = {}
        pic_m = pic_stats[{"a30": "glo_aabw_30S_z2000", "a50": "glo_aabw_50_30_z2000", "atl": "atl_aabw_30S_z2500", "ip": "ip_aabw_30S_z2500"}[metric]]["mean"]
        for exp in ["esm-up2p0-gwl2p0", "esm-up2p0-gwl3p0", "esm-up2p0-gwl4p0", "esm-up2p0-gwl5p0", "esm-up2p0-gwl6p0"]:
            d = get_joined(exp)
            t = (d["y"] - d["y"][0]).astype(np.float64)
            v = d[metric]
            try:
                popt, pcov = curve_fit(lambda x, ainf, da, tau: ainf + da * np.exp(-x / tau),
                                       t, v, p0=[-2.7 if metric == "a30" else v[-20:].mean(), v[0] - v[-20:].mean(), 70.0],
                                       bounds=([-15.0, -25.0, 5.0], [0.0, 5.0, 1500.0]), maxfev=10000)
                perr = np.sqrt(np.diag(pcov))
                pred = popt[0] + popt[1] * np.exp(-t / popt[2])
                r2 = float(1.0 - np.sum((v - pred)**2) / np.sum((v - np.mean(v))**2))
                stab_fits[metric][exp] = {
                    "A_inf": float(popt[0]), "A_inf_se": float(perr[0]),
                    "dA": float(popt[1]), "tau_yr": float(popt[2]), "tau_se": float(perr[2]),
                    "R2": r2, "loss_pct_vs_pic": float(100.0 * (popt[0] / pic_m - 1.0)),
                    "last100_mean": float(np.mean(v[-100:])),
                    "last100_ci": list(block_bootstrap_mean_ci(v[-100:], L=20, B=4000, seed=100 + len(exp))[1:]),
                }
            except Exception as e:
                stab_fits[metric][exp] = {"err": str(e)}

    # 4. Propagation lags (80-60S -> 30S, 50-30S, 60-40S) including UNFORCED full 800-yr piControl!
    lags = {}
    for exp in ["esm-piControl", "esm-up2p0", "esm-up2p0-gwl2p0-50y-dn2p0"]:
        if exp == "esm-piControl":
            d = {
                "a80": pic1["msftyz_glo_aabw_80_60_z1500"],
                "a60": pic1["msftyz_glo_aabw_60_40_z2000"],
                "a50": pic1["msftyz_glo_aabw_50_30_z2000"],
                "a30": pic1["msftyz_glo_aabw_30S_z2000"],
                "atl": pic1["msftyz_atl_aabw_30S_z2500"],
                "ip": pic1["msftyz_ip_aabw_30S_z2500"],
            }
        else:
            d = get_joined(exp)
        r30, l30 = peak_xcorr_lag(d["a80"], d["a30"], max_lag=65, smooth=5)
        r50, l50 = peak_xcorr_lag(d["a80"], d["a50"], max_lag=65, smooth=5)
        r60, l60 = peak_xcorr_lag(d["a80"], d["a60"], max_lag=65, smooth=5)
        rec_l = {"lag_60_40": [l60, r60], "lag_50_30": [l50, r50], "lag_30S": [l30, r30]}
        if exp == "esm-piControl":
            r30_11, l30_11 = peak_xcorr_lag(d["a80"], d["a30"], max_lag=65, smooth=11)
            r_atl, l_atl = peak_xcorr_lag(d["a80"], d["atl"], max_lag=65, smooth=5)
            r_ip, l_ip = peak_xcorr_lag(d["a80"], d["ip"], max_lag=65, smooth=5)
            s8_5 = rolling_mean(d["a80"], 5); s3_5 = rolling_mean(d["a30"], 5)
            ok0 = np.isfinite(s8_5) & np.isfinite(s3_5)
            rec_l["n_yr"] = int(len(d["a80"]))
            rec_l["lag0_30S_r_s5"] = float(np.corrcoef(s8_5[ok0], s3_5[ok0])[0, 1])
            rec_l["lag_30S_s11"] = [l30_11, r30_11]
            rec_l["lag_atl_30S"] = [l_atl, r_atl]
            rec_l["lag_ip_30S"] = [l_ip, r_ip]
        # Full latitudinal northward propagation wave (65S -> 60S -> 50S -> 40S -> 32S -> 30S -> 30-0S)
        lat_wave = {}
        d1_w = s1[exp]
        for lbl_w, kw in [("65S", "msftyz_glo_aabw_65S_z1000"), ("60S", "msftyz_glo_aabw_60S_z1500"),
                          ("50S", "msftyz_glo_aabw_50S_z2000"), ("40S", "msftyz_glo_aabw_40S_z2000"),
                          ("32S", "msftyz_glo_aabw_32S_z2000"), ("30S", "msftyz_glo_aabw_30S_z2000"),
                          ("30_0S", "msftyz_glo_aabw_30_0_z2500")]:
            rw, lw = peak_xcorr_lag(d1_w["msftyz_glo_aabw_80_60_z1500"], d1_w[kw], max_lag=80, smooth=5)
            lat_wave[lbl_w] = [lw, rw]
        rec_l["latitudinal_wave_s5"] = lat_wave
        lags[exp] = rec_l

    # 4b. Integrated meridian-section cell metrics (non-point-minimum robustness) & shelf salinity recovery rates
    integrated_cell = {}
    for k_ic in ["msftyz_glo_aabw_60_30_z2000_min_int", "msftyz_glo_aabw_area_lt_neg2",
                 "msftyz_glo_aabw_area_lt_neg4", "msftyz_glo_aabw_area_lt_neg6"]:
        pic_ic = float(np.nanmean(pic1[k_ic]))
        rec_ic = {"piControl": pic_ic}
        for e_ic in ["esm-up2p0-gwl2p0", "esm-up2p0-gwl3p0", "esm-up2p0-gwl4p0", "esm-up2p0-gwl5p0", "esm-up2p0-gwl6p0"]:
            v_ic = float(np.nanmean(s1[e_ic][k_ic][-100:]))
            rec_ic[e_ic] = {"last100": v_ic, "pct_vs_pic": float(100.0 * (v_ic / pic_ic - 1.0))}
        integrated_cell[k_ic] = rec_ic

    shelf_salinity_recovery = {}
    for e_sr in ["esm-up2p0-gwl2p0-50y-dn2p0", "esm-up2p0-gwl4p0-50y-dn2p0"]:
        y_sr = s2[e_sr]["sob_years"]
        srs = s2[e_sr]["sob_ross_shelf"]
        imin = int(np.nanargmin(srs))
        sl50 = float(np.polyfit(y_sr[-50:], srs[-50:], 1)[0] * 100.0)
        shelf_salinity_recovery[e_sr] = {
            "S_rs_min": float(srs[imin]), "yr_min": int(y_sr[imin]),
            "S_rs_end10": float(np.nanmean(srs[-10:])),
            "last50_rate_psu_per_cen": sl50,
        }

    # 5. Matched-dT transient-state differences (both 30S AND 80-60S) with block-bootstrap 95% CIs
    transient_dT = {}
    d_up = get_joined("esm-up2p0")
    d_2d1 = get_joined("esm-up2p0-gwl2p0-50y-dn1p0")
    d_2d = get_joined("esm-up2p0-gwl2p0-50y-dn2p0")
    d_3d2 = get_joined("esm-up2p0-gwl3p0-50y-dn2p0")
    d_4d = get_joined("esm-up2p0-gwl4p0-50y-dn2p0")
    d_4d1 = get_joined("esm-up2p0-gwl4p0-50y-dn1p0")
    for tc in [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0]:
        hw = 0.25
        row = {}
        for nm, dd in [("up2p0", d_up), ("2dn1", d_2d1), ("2dn2", d_2d), ("3dn2", d_3d2), ("4dn2", d_4d), ("4dn1", d_4d1)]:
            m = np.abs(dd["dT"] - tc) <= hw
            if np.sum(m) >= 5:
                mu, lo, hi = block_bootstrap_mean_ci(dd["a30"][m], L=10, B=4000, seed=int(1000 + tc * 100))
                mu8, lo8, hi8 = block_bootstrap_mean_ci(dd["a80"][m], L=10, B=4000, seed=int(2000 + tc * 100))
                row[nm] = {"n": int(np.sum(m)), "yr_min": int(dd["y"][m][0]), "yr_max": int(dd["y"][m][-1]),
                           "a30": [mu, lo, hi], "a80": [mu8, lo8, hi8],
                           "atl": float(np.mean(dd["atl"][m])), "ip": float(np.mean(dd["ip"][m])),
                           "amoc": float(np.mean(dd["amoc"][m]))}
        if "up2p0" in row and "4dn2" in row:
            m1 = np.abs(d_up["dT"] - tc) <= hw
            m2 = np.abs(d_4d["dT"] - tc) <= hw
            row["diff_4dn2_minus_up2p0_a30"] = list(block_bootstrap_diff_ci(d_4d["a30"][m2], d_up["a30"][m1], L=10, B=4000, seed=int(3000 + tc * 100)))
            row["diff_4dn2_minus_up2p0_a80"] = list(block_bootstrap_diff_ci(d_4d["a80"][m2], d_up["a80"][m1], L=10, B=4000, seed=int(3500 + tc * 100)))
        if "2dn2" in row and "4dn2" in row:
            m1 = np.abs(d_2d["dT"] - tc) <= hw
            m2 = np.abs(d_4d["dT"] - tc) <= hw
            row["diff_4dn2_minus_2dn2_a30"] = list(block_bootstrap_diff_ci(d_4d["a30"][m2], d_2d["a30"][m1], L=10, B=4000, seed=int(3700 + tc * 100)))
            row["diff_4dn2_minus_2dn2_a80"] = list(block_bootstrap_diff_ci(d_4d["a80"][m2], d_2d["a80"][m1], L=10, B=4000, seed=int(3900 + tc * 100)))
        if tc == 0.0 and "4dn2" in row:
            row["diff_4dn2_minus_piControl_a30"] = float(row["4dn2"]["a30"][0] - pic_stats["glo_aabw_30S_z2000"]["mean"])
            row["diff_4dn2_minus_piControl_a80"] = float(row["4dn2"]["a80"][0] - pic_stats["glo_aabw_80_60_z1500"]["mean"])
        transient_dT[f"{tc:+.1f}"] = row

    # Block-length sensitivity L=5, 10, 20 at dT=0.0 C and dT=+1.0 C
    for tc_lbl, tc_val, sbase in [("0p0", 0.0, 4100), ("1p0", 1.0, 4000)]:
        l_sens = {}
        m1 = np.abs(d_up["dT"] - tc_val) <= 0.25
        m2 = np.abs(d_4d["dT"] - tc_val) <= 0.25
        for Ltest in [5, 10, 20]:
            l_sens[f"L={Ltest}"] = list(block_bootstrap_diff_ci(d_4d["a30"][m2], d_up["a30"][m1], L=Ltest, B=4000, seed=sbase + Ltest))
        transient_dT[f"block_len_sensitivity_dT{tc_lbl}_4dn2_minus_up"] = l_sens

    # Window half-width sensitivity (hw = 0.15, 0.25, 0.35 C) & Atlantic/Indo-Pacific breakdown
    window_width_sens = {}
    basin_matched_dT = {}
    for tc in [0.0, 0.5, 1.0, 1.5, 2.0]:
        wrec = {}
        for hw_t in [0.15, 0.25, 0.35]:
            mu = np.abs(d_up["dT"] - tc) <= hw_t
            m4 = np.abs(d_4d["dT"] - tc) <= hw_t
            wrec[f"pm{hw_t:.2f}"] = {
                "n_up": int(np.sum(mu)), "n_4dn2": int(np.sum(m4)),
                "a80_diff": float(d_4d["a80"][m4].mean() - d_up["a80"][mu].mean()),
                "a30_diff": float(d_4d["a30"][m4].mean() - d_up["a30"][mu].mean()),
            }
        window_width_sens[f"{tc:+.1f}"] = wrec
        mu25 = np.abs(d_up["dT"] - tc) <= 0.25
        m425 = np.abs(d_4d["dT"] - tc) <= 0.25
        basin_matched_dT[f"{tc:+.1f}"] = {
            "atl_up": float(d_up["atl"][mu25].mean()), "atl_4dn2": float(d_4d["atl"][m425].mean()),
            "atl_diff": float(d_4d["atl"][m425].mean() - d_up["atl"][mu25].mean()),
            "ip_up": float(d_up["ip"][mu25].mean()), "ip_4dn2": float(d_4d["ip"][m425].mean()),
            "ip_diff": float(d_4d["ip"][m425].mean() - d_up["ip"][mu25].mean()),
        }

    # Quasi-stationary comparison around +1.5 to +2.0 C (approached from below vs from above)
    d_g2 = get_joined("esm-up2p0-gwl2p0")
    d_42 = get_joined("esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0")
    quasi_stationary = {}
    for lbl_q, dd_q, s_q in [("gwl2p0_last100", d_g2, 5100), ("4dn2_gwl2p0_last100", d_42, 5101), ("4dn1_last100", d_4d1, 5102)]:
        quasi_stationary[lbl_q] = {
            "dT_mean": float(dd_q["dT"][-100:].mean()),
            "a30": list(block_bootstrap_mean_ci(dd_q["a30"][-100:], L=20, B=4000, seed=s_q)),
            "a80": list(block_bootstrap_mean_ci(dd_q["a80"][-100:], L=20, B=4000, seed=s_q + 10)),
        }
    quasi_stationary["diff_4dn2_gwl2p0_minus_gwl2p0_a30"] = list(
        block_bootstrap_diff_ci(d_42["a30"][-100:], d_g2["a30"][-100:], L=20, B=4000, seed=5120))
    quasi_stationary["diff_4dn1_minus_gwl2p0_a30"] = list(
        block_bootstrap_diff_ci(d_4d1["a30"][-100:], d_g2["a30"][-100:], L=20, B=4000, seed=5121))

    # Direct Kostov et al. (2026) Fig. 15 comparison: SO abyss (60-30S) anomalies at dT=0.0 +/- 0.25 C & end10
    pic_T_ab = float(np.nanmean(pic2["tob_abyss_so"]))
    pic_S_ab = float(np.nanmean(pic2["sob_abyss_so"]))
    pic_s2_ab = float(np.nanmean(pic_ab_s2))
    kostov_abyss = {"piControl_SO_abyss": {"T_C": pic_T_ab, "S_psu": pic_S_ab, "sigma2_kgm3": pic_s2_ab}}
    for nm_k, dd_k in [("2dn2", d_2d), ("4dn2", d_4d)]:
        m0 = np.abs(dd_k["dT"] - 0.0) <= 0.25
        kostov_abyss[nm_k] = {
            "at_dT0p0": {
                "n_yr": int(np.sum(m0)),
                "dT_abyss_C": float(np.nanmean(dd_k["T_abyss_so"][m0]) - pic_T_ab),
                "dS_abyss_psu": float(np.nanmean(dd_k["S_abyss_so"][m0]) - pic_S_ab),
                "dsigma2_abyss_kgm3": float(np.nanmean(dd_k["s2_abyss_so"][m0]) - pic_s2_ab),
            },
            "end10": {
                "dT_gmst_C": float(np.mean(dd_k["dT"][-10:])),
                "dT_abyss_C": float(np.nanmean(dd_k["T_abyss_so"][-10:]) - pic_T_ab),
                "dS_abyss_psu": float(np.nanmean(dd_k["S_abyss_so"][-10:]) - pic_S_ab),
                "dsigma2_abyss_kgm3": float(np.nanmean(dd_k["s2_abyss_so"][-10:]) - pic_s2_ab),
            },
        }

    # 5b. Quantitative Lag Separation & Kostov-style Single-State Inertia Benchmarks
    def stitch(segs):
        ys, dts, a8s, a3s = [], [], [], []
        for e, y0, y1 in segs:
            d = s1[e]
            y = d["msftyz_years"]
            m = (y >= y0) & (y <= y1)
            ys.append(y[m]); dts.append(d["tas_tas_glo"][m] - T0)
            a8s.append(d["msftyz_glo_aabw_80_60_z1500"][m]); a3s.append(d["msftyz_glo_aabw_30S_z2000"][m])
        return np.concatenate(ys), np.concatenate(dts), np.concatenate(a8s), np.concatenate(a3s)

    train_trajs = {
        "up2p0":  (stitch([("esm-up2p0", 1850, 2139)]), 0),
        "gwl2p0": (stitch([("esm-up2p0", 1850, 1943), ("esm-up2p0-gwl2p0", 1944, 2444)]), 94),
        "gwl3p0": (stitch([("esm-up2p0", 1850, 1991), ("esm-up2p0-gwl3p0", 1992, 2411)]), 142),
        "gwl4p0": (stitch([("esm-up2p0", 1850, 2043), ("esm-up2p0-gwl4p0", 2044, 2544)]), 194),
        "gwl5p0": (stitch([("esm-up2p0", 1850, 2081), ("esm-up2p0-gwl5p0", 2082, 2394)]), 232),
        "gwl6p0": (stitch([("esm-up2p0", 1850, 2136), ("esm-up2p0-gwl6p0", 2137, 2639)]), 287),
    }
    test_trajs = {
        "2dn1": (stitch([("esm-up2p0", 1850, 1943), ("esm-up2p0-gwl2p0", 1944, 1993), ("esm-up2p0-gwl2p0-50y-dn1p0", 1994, 2053)]), 144),
        "2dn2": (stitch([("esm-up2p0", 1850, 1943), ("esm-up2p0-gwl2p0", 1944, 1993), ("esm-up2p0-gwl2p0-50y-dn2p0", 1994, 2127)]), 144),
        "3dn2": (stitch([("esm-up2p0", 1850, 1991), ("esm-up2p0-gwl3p0", 1992, 2043), ("esm-up2p0-gwl3p0-50y-dn2p0", 2044, 2126)]), 194),
        "4dn2": (stitch([("esm-up2p0", 1850, 2043), ("esm-up2p0-gwl4p0", 2044, 2094), ("esm-up2p0-gwl4p0-50y-dn2p0", 2095, 2342)]), 245),
        "4dn1": (stitch([("esm-up2p0", 1850, 2043), ("esm-up2p0-gwl4p0", 2044, 2095), ("esm-up2p0-gwl4p0-50y-dn1p0", 2096, 2406)]), 246),
        "4to2": (stitch([("esm-up2p0", 1850, 2043), ("esm-up2p0-gwl4p0", 2044, 2094), ("esm-up2p0-gwl4p0-50y-dn2p0", 2095, 2232), ("esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", 2233, 2394)]), 383),
    }
    pic_a80 = pic_stats["glo_aabw_80_60_z1500"]["mean"]

    # Model A0: Zero-forcing causal filter fit SOLELY on unforced 800-yr esm-piControl (a80 -> a30)
    a80_pic = pic1["msftyz_glo_aabw_80_60_z1500"].astype(np.float64)
    a30_pic = pic1["msftyz_glo_aabw_30S_z2000"].astype(np.float64)
    best_p0 = (1e9, None)
    for delay in range(0, 50, 1):
        def _loss_p0(p):
            c0, c1, tau = p
            pr = c0 + c1 * causal_exp_filter(a80_pic, tau, delay=delay, x0=pic_a80)
            return float(np.mean((pr[80:] - a30_pic[80:])**2))
        r = minimize(_loss_p0, x0=[0.0, 2.5, 25.0], bounds=[(-15.0, 10.0), (0.1, 8.0), (1.0, 200.0)])
        if r.fun < best_p0[0]:
            best_p0 = (r.fun, (float(r.x[0]), float(r.x[1]), float(r.x[2]), int(delay)))
    c0_p0, c1_p0, tau_p0, delay_p0 = best_p0[1]
    pr_pic0 = c0_p0 + c1_p0 * causal_exp_filter(a80_pic, tau_p0, delay=delay_p0, x0=pic_a80)
    r2_p0 = float(1.0 - np.sum((a30_pic[80:] - pr_pic0[80:])**2) / np.sum((a30_pic[80:] - a30_pic[80:].mean())**2))
    (yu, dtu, a8u, a3u), _ = train_trajs["up2p0"]
    p3u_pic0 = c0_p0 + c1_p0 * causal_exp_filter(a8u, tau_p0, delay=delay_p0, x0=pic_a80)
    mu_1p0 = np.abs(dtu - 1.0) <= 0.25
    pic0_up_dT1p0_pred = float(p3u_pic0[mu_1p0].mean())

    # Model A0-NP: Physical non-negative smooth-ridge FIR deconvolution (h>=0) & cross-spectral coherence on unforced 800-yr piControl
    a8c, a3c = a80_pic - a80_pic.mean(), a30_pic - a30_pic.mean()
    K_fir = 70
    X_fir = np.column_stack([a8c[K_fir - l:len(a8c) - l] for l in range(K_fir + 1)])
    y_fir = a3c[K_fir:]
    D2_fir = np.diff(np.eye(K_fir + 1), n=2, axis=0)
    Q_fir = X_fir.T @ X_fir + 2000.0 * (D2_fir.T @ D2_fir)
    c_fir = X_fir.T @ y_fir
    h_fir = minimize(lambda h: float(0.5 * h @ Q_fir @ h - c_fir @ h),
                     x0=np.full(K_fir + 1, 0.01), jac=lambda h: Q_fir @ h - c_fir,
                     bounds=[(0.0, None)] * (K_fir + 1), method="L-BFGS-B").x
    pred_fir = X_fir @ h_fir
    r2_fir = float(1.0 - np.sum((y_fir - pred_fir)**2) / np.sum((y_fir - y_fir.mean())**2))
    h_tot = float(np.sum(h_fir))
    com_fir = float(np.sum(np.arange(K_fir + 1) * h_fir) / h_tot)
    pad_u = np.concatenate([np.full(K_fir, a80_pic.mean()), a8u]) - a80_pic.mean()
    p3u_fir = a30_pic.mean() + np.array([np.dot(h_fir, pad_u[i:i + K_fir + 1][::-1]) for i in range(len(a8u))])
    freqs_c, coh_c = coherence(a8c, a3c, fs=1.0, nperseg=256)
    _, Pxy_c = csd(a8c, a3c, fs=1.0, nperseg=256)
    coh_bands = {}
    for b_lbl, p_lo, p_hi in [("60_100y", 60.0, 100.0), ("100_180y", 100.0, 180.0)]:
        mb = (freqs_c >= 1.0 / p_hi) & (freqs_c <= 1.0 / p_lo)
        ib = int(np.where(mb)[0][np.argmax(coh_c[mb])])
        per_b = float(1.0 / freqs_c[ib])
        lag_b = float((-np.angle(Pxy_c[ib]) / (2.0 * np.pi)) * per_b)
        if lag_b < 0:
            lag_b += per_b
        coh_bands[b_lbl] = {"period_yr": per_b, "coh2": float(coh_c[ib]), "phase_lag_yr": lag_b}
    pic_nonparam = {
        "fir_R2": r2_fir, "fir_centroid_yr": com_fir,
        "fir_frac_0_15y": float(h_fir[:16].sum() / h_tot),
        "fir_frac_25_70y": float(h_fir[25:].sum() / h_tot),
        "fir_zero_shot_up2p0_dT1p0_pred": float(p3u_fir[mu_1p0].mean()),
        "coherence": coh_bands,
    }

    # Model A: Out-of-sample causal basin filter a80 -> a30 (fit ONLY on warming + zero-emission runs)
    best_a = (1e9, None)
    for delay in range(0, 45, 2):
        def _loss_a(p):
            c0, c1, tau = p
            errs = [c0 + c1 * causal_exp_filter(a8, tau, delay=delay, x0=pic_a80)[sl:] - a3[sl:]
                    for (_, _, a8, a3), sl in train_trajs.values()]
            return float(np.mean(np.concatenate(errs)**2))
        r = minimize(_loss_a, x0=[0.0, 2.8, 60.0], bounds=[(-5.0, 5.0), (0.5, 6.0), (5.0, 250.0)])
        if r.fun < best_a[0]:
            best_a = (r.fun, (float(r.x[0]), float(r.x[1]), float(r.x[2]), int(delay)))
    c0_a, c1_a, tau_a, delay_a = best_a[1]
    oos_eval = {}
    for grp, dset in [("train", train_trajs), ("oos_test", test_trajs)]:
        oos_eval[grp] = {}
        for k, ((y, dt, a8, a3), sl) in dset.items():
            pred = c0_a + c1_a * causal_exp_filter(a8, tau_a, delay=delay_a, x0=pic_a80)
            oos_eval[grp][k] = {
                "rmse_Sv": float(np.sqrt(np.mean((a3[sl:] - pred[sl:])**2))),
                "bias_Sv": float(np.mean(pred[sl:] - a3[sl:])),
                "obs_end10": float(np.mean(a3[-10:])),
                "pred_end10": float(np.mean(pred[-10:])),
            }
    (yu, dtu, a8u, a3u), _ = train_trajs["up2p0"]
    (y4, dt4, a84, a34), sl4 = test_trajs["4dn2"]
    p3u_oos = c0_a + c1_a * causal_exp_filter(a8u, tau_a, delay=delay_a, x0=pic_a80)
    p34_oos = c0_a + c1_a * causal_exp_filter(a84, tau_a, delay=delay_a, x0=pic_a80)
    matched_lag_decomp = {}
    for tc in [0.0, 0.5, 1.0, 1.5, 2.0]:
        mu = np.abs(dtu - tc) <= 0.25
        m4 = (np.arange(len(y4)) >= sl4) & (np.abs(dt4 - tc) <= 0.25)
        g8 = float(a84[m4].mean() - a8u[mu].mean())
        g3_obs = float(a34[m4].mean() - a3u[mu].mean())
        g3_pred = float(p34_oos[m4].mean() - p3u_oos[mu].mean())
        matched_lag_decomp[f"{tc:+.1f}"] = {
            "a80_up": float(a8u[mu].mean()), "a80_4dn2": float(a84[m4].mean()), "a80_diff": g8,
            "a30_obs_up": float(a3u[mu].mean()), "a30_obs_4dn2": float(a34[m4].mean()), "a30_obs_diff": g3_obs,
            "a30_lagpred_up": float(p3u_oos[mu].mean()), "a30_lagpred_4dn2": float(p34_oos[m4].mean()),
            "a30_lagpred_diff": g3_pred, "residual_diff": float(g3_obs - g3_pred),
        }

    # Model B: Single-state lag-inertia models (no multiple equilibria; Kostov et al. 2026 Appendix E style)
    seven_trajs = {k: train_trajs[k] for k in ["up2p0", "gwl2p0", "gwl3p0", "gwl4p0"]}
    seven_trajs.update({k: test_trajs[k] for k in ["2dn2", "4dn2", "4dn1"]})

    def _loss_sig_a80(p):
        tau, a_lo, a_hi, t0, w = p
        errs = []
        for (y, dt, a8, a3), sl in seven_trajs.values():
            te = causal_exp_filter(dt, tau, delay=0, x0=0.0)
            pred = a_lo + (a_hi - a_lo) / (1.0 + np.exp(-np.clip((te - t0) / w, -40, 40)))
            errs.append(pred[sl:] - a8[sl:])
        return float(np.mean(np.concatenate(errs)**2))

    r_s80 = minimize(_loss_sig_a80, x0=[60.0, -5.5, -1.4, 0.5, 0.25],
                     bounds=[(5.0, 500.0), (-10.0, -2.0), (-2.5, -0.5), (-1.0, 3.0), (0.05, 2.0)])
    ty80, tp80 = [], []
    s80_branches = {}
    for k, ((y, dt, a8, a3), sl) in seven_trajs.items():
        te = causal_exp_filter(dt, r_s80.x[0], delay=0, x0=0.0)
        pred = r_s80.x[1] + (r_s80.x[2] - r_s80.x[1]) / (1.0 + np.exp(-np.clip((te - r_s80.x[3]) / r_s80.x[4], -40, 40)))
        ty80.append(a8[sl:]); tp80.append(pred[sl:])
        s80_branches[k] = {"rmse_Sv": float(np.sqrt(np.mean((a8[sl:] - pred[sl:])**2))),
                           "obs_end10": float(a8[-10:].mean()), "pred_end10": float(pred[-10:].mean())}
    ty80, tp80 = np.concatenate(ty80), np.concatenate(tp80)
    r2_s80 = float(1.0 - np.sum((ty80 - tp80)**2) / np.sum((ty80 - ty80.mean())**2))

    def _loss_lin_a30(p):
        tau, c0, c1 = p
        errs = [c0 + c1 * causal_exp_filter(dt, tau, delay=0, x0=0.0)[sl:] - a3[sl:]
                for (y, dt, a8, a3), sl in seven_trajs.values()]
        return float(np.mean(np.concatenate(errs)**2))

    r_l30 = minimize(_loss_lin_a30, x0=[150.0, -10.0, 2.0], bounds=[(5.0, 1000.0), (-15.0, 0.0), (0.0, 10.0)])

    def _loss_sig_a30(p):
        tau, a_lo, a_hi, t0, w = p
        errs = []
        for (y, dt, a8, a3), sl in seven_trajs.values():
            te = causal_exp_filter(dt, tau, delay=0, x0=0.0)
            pred = a_lo + (a_hi - a_lo) / (1.0 + np.exp(-np.clip((te - t0) / w, -40, 40)))
            errs.append(pred[sl:] - a3[sl:])
        return float(np.mean(np.concatenate(errs)**2))

    r_s30 = minimize(_loss_sig_a30, x0=[100.0, -11.0, -2.7, 0.9, 0.3],
                     bounds=[(5.0, 500.0), (-15.0, -5.0), (-4.0, -1.0), (-1.0, 3.0), (0.05, 2.0)])
    ty30, tp30 = [], []
    s30_branches = {}
    s30_preds_plot = {}
    for k, ((y, dt, a8, a3), sl) in seven_trajs.items():
        te = causal_exp_filter(dt, r_s30.x[0], delay=0, x0=0.0)
        pred = r_s30.x[1] + (r_s30.x[2] - r_s30.x[1]) / (1.0 + np.exp(-np.clip((te - r_s30.x[3]) / r_s30.x[4], -40, 40)))
        ty30.append(a3[sl:]); tp30.append(pred[sl:])
        s30_branches[k] = {"rmse_Sv": float(np.sqrt(np.mean((a3[sl:] - pred[sl:])**2))),
                           "obs_end10": float(a3[-10:].mean()), "pred_end10": float(pred[-10:].mean())}
        s30_preds_plot[k] = (y[sl:], a3[sl:], pred[sl:],
                             (c0_a + c1_a * causal_exp_filter(a8, tau_a, delay=delay_a, x0=pic_a80))[sl:])
    ty30, tp30 = np.concatenate(ty30), np.concatenate(tp30)
    r2_s30 = float(1.0 - np.sum((ty30 - tp30)**2) / np.sum((ty30 - ty30.mean())**2))

    # Model C: Identifiability test across ALL 12 CO2-overshoot branches (n=3,526 yr)
    # Compare 1-tau lag (5p) vs 2-tau fast+centennial lag (7p, no bistability) vs global-opt hysteretic bistable relay (5p)
    all12_trajs = {**train_trajs, **test_trajs}
    k12 = list(all12_trajs.keys())
    Tmax12 = max(len(all12_trajs[k][0][1]) for k in k12)
    DT12 = np.zeros((12, Tmax12)); A8_12 = np.zeros((12, Tmax12)); A3_12 = np.zeros((12, Tmax12))
    M12 = np.zeros((12, Tmax12), dtype=bool)
    for i12, k in enumerate(k12):
        _, dt_k, a8_k, a3_k = all12_trajs[k][0]; sl_k = all12_trajs[k][1]; nk = len(dt_k)
        DT12[i12, :nk] = dt_k; A8_12[i12, :nk] = a8_k; A3_12[i12, :nk] = a3_k; M12[i12, sl_k:nk] = True

    def _ef_mat(X, tau):
        a = 1.0 - np.exp(-1.0 / max(tau, 0.5))
        return lfilter([a], [1.0, -(1.0 - a)], X, axis=1)

    def _pred_1tau(p):
        tau, a_lo, a_hi, t0, w = p
        te = _ef_mat(DT12, tau)
        return a_lo + (a_hi - a_lo) / (1.0 + np.exp(-np.clip((te - t0) / w, -40, 40)))

    def _pred_2tau(p):
        tau1, tau2, f1, a_lo, a_hi, t0, w = p
        te = f1 * _ef_mat(DT12, tau1) + (1.0 - f1) * _ef_mat(DT12, tau2)
        return a_lo + (a_hi - a_lo) / (1.0 + np.exp(-np.clip((te - t0) / w, -40, 40)))

    relay_pairs = [(float(tu), float(td)) for tu in np.linspace(0.3, 1.5, 13)
                   for td in np.linspace(-0.8, 0.4, 13) if td <= tu]
    ST_rel = np.zeros((len(relay_pairs), 12, Tmax12), dtype=np.float64)
    st_cur = np.zeros((len(relay_pairs), 12), dtype=bool)
    tu_v = np.array([p[0] for p in relay_pairs])[:, None]
    td_v = np.array([p[1] for p in relay_pairs])[:, None]
    for tt in range(Tmax12):
        dt_t = DT12[:, tt][None, :]
        st_cur = np.where((~st_cur) & (dt_t > tu_v), True, st_cur)
        st_cur = np.where(st_cur & (dt_t < td_v), False, st_cur)
        ST_rel[:, :, tt] = st_cur

    def _fit_relay_fast(Y, mask, taus):
        best = (1e9, None, None)
        ym = Y[mask]; nm = len(ym); sy = ym.sum()
        for tau in taus:
            a = 1.0 - np.exp(-1.0 / tau)
            F = lfilter([a], [1.0, -(1.0 - a)], ST_rel, axis=2)
            Fm = F[:, mask]
            s1f = Fm.sum(axis=1); s2f = (Fm * Fm).sum(axis=1); sfy = Fm @ ym
            det = nm * s2f - s1f * s1f + 1e-12
            b0 = (s2f * sy - s1f * sfy) / det
            b1 = (nm * sfy - s1f * sy) / det
            mse = np.mean((ym[None, :] - (b0[:, None] + b1[:, None] * Fm))**2, axis=1)
            idx = int(np.argmin(mse))
            if mse[idx] < best[0]:
                pred_best = b0[idx] + b1[idx] * F[idx]
                best = (float(mse[idx]), (tau, relay_pairs[idx][0], relay_pairs[idx][1], float(b0[idx]), float(b0[idx] + b1[idx])), pred_best)
        return best[1], best[2]

    identifiability = {}
    i2_12, i4_12 = k12.index("2dn2"), k12.index("4dn2")
    m_no2 = M12.copy(); m_no2[i2_12] = False
    m_no4 = M12.copy(); m_no4[i4_12] = False
    for lbl_id, Y_id, is_80 in [("a80", A8_12, True), ("a30", A3_12, False)]:
        rec_id = {}
        for mname, fn, x0, bnds in [
            ("single_state_1tau_5p", _pred_1tau,
             [40.0 if is_80 else 250.0, -6.0 if is_80 else -11.0, -1.4 if is_80 else -2.7, 0.5 if is_80 else 0.9, 0.25],
             [(3, 600), (-15, -2), (-4, -0.5), (-1, 3), (0.04, 2.0)]),
            ("single_state_2tau_7p", _pred_2tau,
             [15.0, 250.0, 0.5, -6.0 if is_80 else -11.0, -1.4 if is_80 else -2.7, 0.5, 0.25],
             [(2, 120), (80, 800), (0.05, 0.95), (-15, -2), (-4, -0.5), (-1, 3), (0.04, 2.0)]),
        ]:
            def _fmask(mm):
                return minimize(lambda p: float(np.mean((fn(p)[mm] - Y_id[mm])**2)), x0=x0, bounds=bnds, method="L-BFGS-B").x
            pa = _fmask(M12); pra = fn(pa)
            p_n2 = _fmask(m_no2); p_n4 = _fmask(m_no4)
            rec_id[mname] = {
                "rmse_all12": float(np.sqrt(np.mean((Y_id[M12] - pra[M12])**2))),
                "R2_all12": float(1.0 - np.sum((Y_id[M12] - pra[M12])**2) / np.sum((Y_id[M12] - Y_id[M12].mean())**2)),
                "loco_oos_2dn2_rmse": float(np.sqrt(np.mean((Y_id[i2_12, M12[i2_12]] - fn(p_n2)[i2_12, M12[i2_12]])**2))),
                "loco_oos_4dn2_rmse": float(np.sqrt(np.mean((Y_id[i4_12, M12[i4_12]] - fn(p_n4)[i4_12, M12[i4_12]])**2))),
                "params": [float(z) for z in pa],
            }
        taus_r = [8, 15, 30, 60] if is_80 else [30, 60, 100, 160]
        pr_par, pr_all = _fit_relay_fast(Y_id, M12, taus_r)
        _, pr_n2 = _fit_relay_fast(Y_id, m_no2, taus_r)
        _, pr_n4 = _fit_relay_fast(Y_id, m_no4, taus_r)
        rec_id["hysteretic_bistable_relay_5p"] = {
            "rmse_all12": float(np.sqrt(np.mean((Y_id[M12] - pr_all[M12])**2))),
            "R2_all12": float(1.0 - np.sum((Y_id[M12] - pr_all[M12])**2) / np.sum((Y_id[M12] - Y_id[M12].mean())**2)),
            "loco_oos_2dn2_rmse": float(np.sqrt(np.mean((Y_id[i2_12, M12[i2_12]] - pr_n2[i2_12, M12[i2_12]])**2))),
            "loco_oos_4dn2_rmse": float(np.sqrt(np.mean((Y_id[i4_12, M12[i4_12]] - pr_n4[i4_12, M12[i4_12]])**2))),
            "tau_yr": pr_par[0], "T_up_C": pr_par[1], "T_dn_C": pr_par[2],
            "a_strong_Sv": pr_par[3], "a_weak_Sv": pr_par[4],
        }
        identifiability[lbl_id] = rec_id

    # 2D (lev, rlat) streamfunction snapshot verification (archived 20-yr snap_glo)
    m_hi_2d = (rlat >= -80.0) & (rlat <= -60.0)
    m_mid_2d = (rlat >= -55.0) & (rlat <= -20.0)
    m_eq_2d = (rlat >= -20.0) & (rlat <= 20.0)
    snap_2d = {}
    for lbl_s, exp_s, dec_s in [
        ("piControl_all", "esm-piControl", None),
        ("up2p0_1880_1899", "esm-up2p0", 1880),
        ("up2p0_1900_1919", "esm-up2p0", 1900),
        ("up2p0_1920_1939", "esm-up2p0", 1920),
        ("gwl2p0_2420_2439", "esm-up2p0-gwl2p0", 2420),
        ("2dn2_2080_2099", "esm-up2p0-gwl2p0-50y-dn2p0", 2080),
        ("2dn2_2100_2119", "esm-up2p0-gwl2p0-50y-dn2p0", 2100),
        ("4dn2_2260_2279", "esm-up2p0-gwl4p0-50y-dn2p0", 2260),
        ("4dn2_2300_2319", "esm-up2p0-gwl4p0-50y-dn2p0", 2300),
        ("4dn2_2320_2339", "esm-up2p0-gwl4p0-50y-dn2p0", 2320),
    ]:
        ds = s1[exp_s]
        g2 = safe_nanmean(ds["snap_glo"], axis=0) if dec_s is None else ds["snap_glo"][int(np.where(ds["snap_decades"] == dec_s)[0][0])]
        sub_m = g2[np.ix_(mz2, m_mid_2d)]
        iz_m, il_m = np.unravel_index(int(np.nanargmin(sub_m)), sub_m.shape)
        snap_2d[lbl_s] = {
            "min_80_60S": float(np.nanmin(g2[np.ix_(lev >= 1500.0, m_hi_2d)])),
            "min_55_20S": float(sub_m[iz_m, il_m]),
            "lat_55_20S": float(rlat[m_mid_2d][il_m]),
            "z_55_20S_m": float(lev[mz2][iz_m]),
            "min_20S_20N": float(np.nanmin(g2[np.ix_(mz2, m_eq_2d)])),
        }

    lag_separation = {
        "picontrol_unforced_a80_to_a30": {
            "c0": c0_p0, "c1": c1_p0, "tau_yr": tau_p0, "delay_yr": delay_p0,
            "picontrol_rmse_Sv": float(np.sqrt(best_p0[0])), "picontrol_R2": r2_p0,
            "zero_shot_up2p0_a30_at_dT1p0_pred": pic0_up_dT1p0_pred,
            "zero_shot_up2p0_a30_at_dT1p0_obs": float(a3u[mu_1p0].mean()),
        },
        "picontrol_nonparametric_fir_coherence": pic_nonparam,
        "causal_a80_to_a30_oos": {
            "train_exps": list(train_trajs.keys()),
            "c0": c0_a, "c1": c1_a, "tau_yr": tau_a, "delay_yr": delay_a,
            "train_rmse_Sv": float(np.sqrt(best_a[0])),
            "eval": oos_eval,
            "matched_dT_4dn2_minus_up2p0": matched_lag_decomp,
        },
        "single_state_lag_inertia": {
            "linear_dT_to_a30": {
                "tau_yr": float(r_l30.x[0]), "c0": float(r_l30.x[1]), "c1": float(r_l30.x[2]),
                "rmse_Sv": float(np.sqrt(r_l30.fun)),
            },
            "sigmoid_lagged_dT_to_a80": {
                "tau_yr": float(r_s80.x[0]), "a_lo": float(r_s80.x[1]), "a_hi": float(r_s80.x[2]),
                "T_mid_C": float(r_s80.x[3]), "width_C": float(r_s80.x[4]),
                "rmse_Sv": float(np.sqrt(r_s80.fun)), "pooled_R2": r2_s80,
                "branches": s80_branches,
            },
            "sigmoid_lagged_dT_to_a30": {
                "tau_yr": float(r_s30.x[0]), "a_lo": float(r_s30.x[1]), "a_hi": float(r_s30.x[2]),
                "T_mid_C": float(r_s30.x[3]), "width_C": float(r_s30.x[4]),
                "rmse_Sv": float(np.sqrt(r_s30.fun)), "pooled_R2": r2_s30,
                "branches": s30_branches,
            },
        },
        "bistability_vs_inertia_identifiability_all12": identifiability,
        "snap_glo_2d_check": snap_2d,
    }

    # 6. Crossing timings (a80_5 = -2.0/-2.5/-3.0 Sv, Ross/FRIS cavity tob = -1.9 C)
    def first_crossing(yy, arr, thresh, direction="up", smooth=5):
        s = rolling_mean(arr, smooth)
        for i in range(1, len(yy)):
            if not (np.isfinite(s[i - 1]) and np.isfinite(s[i])):
                continue
            if direction == "up" and s[i - 1] <= thresh and s[i] > thresh:
                return int(yy[i]), float(s[i])
            if direction == "down" and s[i - 1] >= thresh and s[i] < thresh:
                return int(yy[i]), float(s[i])
        return None

    crossings = {}
    for exp in ["esm-up2p0", "esm-up2p0-gwl2p0", "esm-up2p0-gwl2p0-50y-dn2p0",
                "esm-up2p0-gwl3p0", "esm-up2p0-gwl4p0", "esm-up2p0-gwl4p0-50y-dn1p0",
                "esm-up2p0-gwl4p0-50y-dn2p0", "esm-up2p0-gwl5p0", "esm-up2p0-gwl6p0"]:
        d = get_joined(exp)
        rec = {}
        for thr in [-2.0, -2.5, -3.0]:
            dirn = "down" if "dn2p0" in exp else "up"
            c = first_crossing(d["y"], d["a80"], thr, dirn, smooth=5)
            if c:
                idx = int(np.searchsorted(d["y"], c[0]))
                rec[f"a80_5_{thr:.1f}"] = {
                    "yr": c[0], "dT": float(d["dT"][idx]),
                    "ds0_rs": float(rolling_mean(d["ds0_rs"], 5)[idx]),
                    "ds2_rs": float(rolling_mean(d["ds2_rs"], 5)[idx]),
                    "S_rs": float(d["S_ross_shelf"][idx]),
                    "S_fs": float(d["S_fris_shelf"][idx]),
                    "friv": float(rolling_mean(d["friv"], 5)[idx]),
                    "brine": float(rolling_mean(d["brine"], 5)[idx]),
                }
        rc_tip = first_crossing(d["y"], d["T_ross_cavity"], -1.9, "down" if "dn" in exp else "up", smooth=5)
        fc_tip = first_crossing(d["y"], d["T_fris_cavity"], -1.9, "down" if "dn" in exp else "up", smooth=5)
        if rc_tip:
            idx = int(np.searchsorted(d["y"], rc_tip[0]))
            rec["ross_cav_m1p9"] = {"yr": rc_tip[0], "dT": float(d["dT"][idx]), "S_rc": float(d["S_ross_cavity"][idx])}
        if fc_tip:
            idx = int(np.searchsorted(d["y"], fc_tip[0]))
            rec["fris_cav_m1p9"] = {"yr": fc_tip[0], "dT": float(d["dT"][idx]), "S_fc": float(d["S_fris_cavity"][idx])}
        crossings[exp] = rec

    # 6b. Run-by-run cavity tipping vs overturning weakening ordering (Review Round 2 Point 2)
    cavity_ordering = {}
    for exp in ["esm-up2p0", "esm-up2p0-gwl2p0", "esm-up2p0-gwl3p0",
                "esm-up2p0-gwl4p0", "esm-up2p0-gwl5p0", "esm-up2p0-gwl6p0"]:
        d = get_joined(exp)
        y = d["y"]
        a30 = d["a30"]
        a30_5 = rolling_mean(a30, 5)
        a30_10 = rolling_mean(a30, 10)
        a30_20 = rolling_mean(a30, 20)
        yy_eb = np.intersect1d(s1[exp]["msftyz_years"], s2[exp]["bolus_years"])
        i1_eb = np.searchsorted(s1[exp]["msftyz_years"], yy_eb)
        i2_eb = np.searchsorted(s2[exp]["bolus_years"], yy_eb)
        tot_p = s1[exp]["msftyz_prof_30S"][i1_eb].astype(np.float64)
        bol_p = s2[exp]["bolus_prof_30S"][i2_eb].astype(np.float64)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            eul30 = np.nanmin((tot_p - bol_p)[:, mz2], axis=1)
            bol30 = np.nanmin(bol_p[:, mz2], axis=1)
        eul30_5 = rolling_mean(eul30, 5)
        eul30_20 = rolling_mean(eul30, 20)
        trc5 = rolling_mean(d["T_ross_cavity"], 5)
        tfc5 = rolling_mean(d["T_fris_cavity"], 5)
        frc5 = rolling_mean(s2[exp]["tob_ross_cav_frac_gt_m1p9"], 5)
        rc_start = float(np.nanmean(d["T_ross_cavity"][:5]))
        fc_start = float(np.nanmean(d["T_fris_cavity"][:5]))
        rec_o = {
            "yr_start": int(y[0]), "yr_end": int(y[-1]),
            "T_rc_start5_C": rc_start, "T_fc_start5_C": fc_start,
            "T_rc_max5_C": float(np.nanmax(trc5)), "T_fc_max5_C": float(np.nanmax(tfc5)),
            "ross_already_tipped_at_branch": bool(rc_start > -1.9),
            "fris_already_tipped_at_branch": bool(fc_start > -1.9),
            "ross_first_gt_m1p5_yr": int(y[np.where(trc5 > -1.5)[0][0]]) if np.any(trc5 > -1.5) else None,
            "ross_first_frac_gt_0p75_yr": int(y[np.where(frc5 > 0.75)[0][0]]) if np.any(frc5 > 0.75) else None,
            "fris_first_gt_m1p5_yr": int(y[np.where(tfc5 > -1.5)[0][0]]) if np.any(tfc5 > -1.5) else None,
        }
        rc_first = first_crossing(y, d["T_ross_cavity"], -1.9, "up", smooth=5)
        if rc_first:
            i = int(np.searchsorted(y, rc_first[0]))
            ie = int(np.searchsorted(yy_eb, rc_first[0]))
            rec_o["ross_first_m1p9"] = {
                "yr": rc_first[0], "dT_C": float(d["dT"][i]),
                "a30_Sv": float(a30[i]), "a30_5yr_Sv": float(a30_5[i]),
                "a30_10yr_Sv": float(a30_10[i]), "a30_20yr_Sv": float(a30_20[i]),
                "eul30_Sv": float(eul30[ie]), "eul30_5yr_Sv": float(eul30_5[ie]),
                "eul30_20yr_Sv": float(eul30_20[ie]),
            }
        if not rec_o["ross_already_tipped_at_branch"]:
            sust_idx = [i for i in range(len(y)) if np.all(trc5[i:] > -1.9)]
            if sust_idx:
                i = sust_idx[0]
                ie_s = int(np.searchsorted(yy_eb, y[i]))
                rec_o["ross_sustained_m1p9"] = {
                    "yr": int(y[i]), "dT_C": float(d["dT"][i]),
                    "a30_Sv": float(a30[i]), "a30_5yr_Sv": float(a30_5[i]), "a30_10yr_Sv": float(a30_10[i]),
                    "eul30_Sv": float(eul30[ie_s]), "eul30_5yr_Sv": float(eul30_5[ie_s]),
                    "eul30_20yr_Sv": float(eul30_20[ie_s]),
                }
        fc_first = first_crossing(y, d["T_fris_cavity"], -1.9, "up", smooth=5)
        if fc_first:
            i = int(np.searchsorted(y, fc_first[0]))
            rec_o["fris_first_m1p9"] = {
                "yr": fc_first[0], "dT_C": float(d["dT"][i]),
                "a30_Sv": float(a30[i]), "a30_5yr_Sv": float(a30_5[i]), "a30_10yr_Sv": float(a30_10[i]),
            }
        floor_yr = {}
        for thr, lbl_t in [(-3.5, "m3p5"), (-3.2, "m3p2"), (-3.0, "m3p0")]:
            i10 = np.where(a30_10 >= thr)[0]
            i20 = np.where(a30_20 >= thr)[0]
            floor_yr[f"{lbl_t}_10yr"] = int(y[i10[0]]) if len(i10) else None
            floor_yr[f"{lbl_t}_20yr"] = int(y[i20[0]]) if len(i20) else None
        for thr, lbl_t in [(-3.0, "eul_m3p0"), (-2.5, "eul_m2p5")]:
            ie20 = np.where(eul30_20 >= thr)[0]
            floor_yr[f"{lbl_t}_20yr"] = int(yy_eb[ie20[0]]) if len(ie20) else None
        fit_e = stab_fits["a30"].get(exp)
        if fit_e and "A_inf" in fit_e and exp != "esm-up2p0-gwl5p0":
            tau_e, dA_e = fit_e["tau_yr"], abs(fit_e["dA"])
            floor_yr["exp_3tau_yr"] = float(y[0] + 3.0 * tau_e)
            floor_yr["exp_within_0p25Sv_yr"] = float(y[0] + (tau_e * np.log(dA_e / 0.25) if dA_e > 0.25 else 0.0))
        rec_o["a30_floor_yr"] = floor_yr
        if exp == "esm-up2p0" and "a80_5_-2.5" in crossings[exp]:
            y80 = crossings[exp]["a80_5_-2.5"]["yr"]
            rec_o["a80_m2p5_lead_yr"] = {
                "before_ross_first_m1p9": int(rec_o["ross_first_m1p9"]["yr"] - y80),
                "before_ross_sustained_m1p9": int(rec_o["ross_sustained_m1p9"]["yr"] - y80),
                "before_fris_first_m1p9": int(rec_o["fris_first_m1p9"]["yr"] - y80),
            }
        if exp == "esm-up2p0-gwl2p0" and "ross_first_m1p9" in rec_o:
            yrc = rec_o["ross_first_m1p9"]["yr"]
            m_plat = (y >= 2150) & (y <= 2285)
            rec_o["pre_ross_2150_2285_a30_mean_Sv"] = float(np.mean(a30[m_plat]))
            rec_o["pre_ross_2150_2285_a30_sd_Sv"] = float(np.std(a30[m_plat]))
            m_pre = (y >= 2192) & (y < 2292)
            m_post = (y >= 2300) & (y < 2400)
            me_pre = (yy_eb >= 2192) & (yy_eb < 2292)
            me_post = (yy_eb >= 2300) & (yy_eb < 2400)
            rec_o["post_vs_pre_ross_tipping"] = {
                "pre_yrs": "2192-2291", "post_yrs": "2300-2399",
                "a30_pre_Sv": float(np.mean(a30[m_pre])), "a30_post_Sv": float(np.mean(a30[m_post])),
                "a30_diff_post_minus_pre": list(block_bootstrap_diff_ci(a30[m_post], a30[m_pre], L=20, B=4000, seed=5201)),
                "a80_pre_Sv": float(np.mean(d["a80"][m_pre])), "a80_post_Sv": float(np.mean(d["a80"][m_post])),
                "a80_diff_post_minus_pre": list(block_bootstrap_diff_ci(d["a80"][m_post], d["a80"][m_pre], L=20, B=4000, seed=5202)),
                "eul30_pre_Sv": float(np.mean(eul30[me_pre])), "eul30_post_Sv": float(np.mean(eul30[me_post])),
                "eul30_diff_post_minus_pre": list(block_bootstrap_diff_ci(eul30[me_post], eul30[me_pre], L=20, B=4000, seed=5203)),
                "bol30_pre_Sv": float(np.mean(bol30[me_pre])), "bol30_post_Sv": float(np.mean(bol30[me_post])),
                "bol30_diff_post_minus_pre": list(block_bootstrap_diff_ci(bol30[me_post], bol30[me_pre], L=20, B=4000, seed=5204)),
            }
            rec_o["a30_floor_lead_before_ross_yr"] = {
                "vs_20yr_m3p0": int(yrc - floor_yr["m3p0_20yr"]),
                "vs_20yr_m3p2": int(yrc - floor_yr["m3p2_20yr"]),
                "vs_exp_3tau": float(yrc - floor_yr["exp_3tau_yr"]),
                "vs_exp_within_0p25Sv": float(yrc - floor_yr["exp_within_0p25Sv_yr"]),
            }
        cavity_ordering[exp] = rec_o

    # 7. Universal density-coordinate collapse test across ALL 12 CO2-only overshoot branches
    #    (esm-hist with realistic ozone+aerosols is evaluated separately out-of-sample!)
    forced_s2 = [e for e in s2_exps if e not in ("esm-piControl", "esm-hist")]
    cool_set = {"esm-up2p0-gwl2p0-50y-dn2p0", "esm-up2p0-gwl3p0-50y-dn2p0", "esm-up2p0-gwl4p0-50y-dn2p0"}
    pool_keys = [
        "y", "dT", "friv", "brine", "S_ross_shelf",
        "ds0_rs", "ds2_rs", "ds0_rc", "ds0_fs", "ds0_fc", "ds0_rs_aa",
        "a80", "a30", "s0_ross_shelf", "s2_ross_shelf", "s0_abyss_so",
        "T_ross_shelf", "S_abyss_so", "T_abyss_so",
    ]
    pool = {k: [] for k in pool_keys}
    pool_cool = []
    for e in forced_s2:
        d = get_joined(e)
        for k in pool_keys:
            pool[k].append(d[k])
        pool_cool.append(np.full(len(d["y"]), e in cool_set, dtype=bool))
    for k in pool_keys:
        pool[k] = np.concatenate(pool[k])
    pool_cool = np.concatenate(pool_cool)
    ok = np.isfinite(pool["a80"]) & np.isfinite(pool["ds0_rs"]) & np.isfinite(pool["ds0_fc"]) & np.isfinite(pool["dT"])

    # Spike-masked friver check
    friv_clean = []
    for e in forced_s2:
        fr = get_joined(e)["friv"]
        med = np.array([np.median(fr[max(0, i-3):min(len(fr), i+4)]) for i in range(len(fr))])
        mad = np.median(np.abs(fr - med)) + 1e-9
        fc = np.where((fr - med) > max(10.0, 6.0 * mad), np.nan, fr)
        friv_clean.append(fc)
    friv_clean = np.concatenate(friv_clean)

    def collapse_rms(x, edges, y):
        sq_diffs = []
        tot_w = 0
        bins_out = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = ok & np.isfinite(x) & (x >= lo) & (x < hi)
            mu = m & (~pool_cool)
            mc = m & pool_cool
            nu, nc = int(np.sum(mu)), int(np.sum(mc))
            val_u = float(np.mean(y[mu])) if nu >= 3 else np.nan
            val_c = float(np.mean(y[mc])) if nc >= 3 else np.nan
            if nu >= 5 and nc >= 5:
                w = min(nu, nc)
                sq_diffs.append(w * (val_u - val_c)**2)
                tot_w += w
            if nu + nc >= 5:
                bins_out.append({"lo": float(lo), "hi": float(hi), "n_noncool": nu, "n_cool": nc,
                                 "mean_noncool": val_u, "mean_cool": val_c})
        rms = float(np.sqrt(np.sum(sq_diffs) / tot_w)) if tot_w > 0 else np.nan
        return rms, tot_w, bins_out

    def fit_sigmoid_r2(xk, yk, rp):
        try:
            xstd = np.std(xk)
            p0 = [-6.0, -1.4, np.median(xk), xstd * 0.3] if rp < 0 else [-1.4, -6.0, np.median(xk), xstd * 0.3]
            popt, _ = curve_fit(lambda x, a1, a2, x0, w: a1 + (a2 - a1) / (1.0 + np.exp(-np.clip((x - x0) / w, -40, 40))),
                                xk, yk, p0=p0, maxfev=15000)
            pred = popt[0] + (popt[1] - popt[0]) / (1.0 + np.exp(-np.clip((xk - popt[2]) / popt[3], -40, 40)))
            return float(1.0 - np.sum((yk - pred)**2) / np.sum((yk - np.mean(yk))**2)), [float(z) for z in popt]
        except Exception:
            return np.nan, []

    collapse_metrics = {}
    cand_edges = {
        "dT": [-1.0, 0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.5, 7.2],
        "ds0_rs": [-0.45, -0.25, -0.15, -0.05, 0.0, 0.05, 0.10, 0.25],
        "ds2_rs": [-0.45, -0.25, -0.15, -0.05, 0.0, 0.05, 0.10, 0.25],
        "ds0_rc": [-0.65, -0.40, -0.25, -0.15, -0.05, 0.0, 0.05, 0.10, 0.25],
        "ds0_fs": [-0.70, -0.40, -0.25, -0.15, -0.05, 0.0, 0.05, 0.10, 0.25],
        "S_ross_shelf": [34.10, 34.30, 34.45, 34.52, 34.58, 34.65, 34.80],
        "friv": [0.0, 12.0, 18.0, 25.0, 40.0, 60.0, 160.0],
        "brine": [-600.0, -540.0, -500.0, -450.0, -350.0, -250.0, -50.0],
    }
    for k, edges in cand_edges.items():
        rms, tw, bouts = collapse_rms(pool[k], edges, pool["a80"])
        rp = float(pearsonr(pool[k][ok], pool["a80"][ok])[0])
        rs = float(spearmanr(pool[k][ok], pool["a80"][ok])[0])
        sig_r2, sig_p = fit_sigmoid_r2(pool[k][ok], pool["a80"][ok], rp)
        collapse_metrics[k] = {"rms_gap_Sv": rms, "n_matched_w": int(tw), "pearson_r": rp, "spearman_rho": rs, "sigmoid_R2": sig_r2, "sigmoid_params": sig_p, "bins": bouts}

    # 7b. Circularity & quantile-bin sensitivity checks (reproducing every audit metric directly)
    circ_bin = {}
    for k in ["dT", "ds0_rs", "s0_ross_shelf", "ds2_rs", "s2_ross_shelf"]:
        xk = pool[k][ok]
        yk = pool["a80"][ok]
        rp = float(pearsonr(xk, yk)[0])
        sig_r2, _ = fit_sigmoid_r2(xk, yk, rp)
        q10_edges = np.quantile(xk, np.linspace(0, 1, 11)); q10_edges[-1] += 1e-6
        q12_edges = np.quantile(xk, np.linspace(0, 1, 13)); q12_edges[-1] += 1e-6
        rms10, w10, _ = collapse_rms(pool[k], q10_edges, pool["a80"])
        rms12, w12, _ = collapse_rms(pool[k], q12_edges, pool["a80"])
        rec = {"sigmoid_R2": sig_r2, "q10_rms_Sv": rms10, "q10_w": int(w10), "q12_rms_Sv": rms12, "q12_w": int(w12)}
        if k != "dT":
            rec["partial_r_given_dT_yr_all"] = partial_corr(yk, xk, [pool["dT"][ok], pool["y"][ok]])
            mc = ok & pool_cool
            mu = ok & (~pool_cool)
            rec["partial_r_given_dT_yr_cool"] = partial_corr(pool["a80"][mc], pool[k][mc], [pool["dT"][mc], pool["y"][mc]])
            rec["partial_r_given_dT_yr_noncool"] = partial_corr(pool["a80"][mu], pool[k][mu], [pool["dT"][mu], pool["y"][mu]])
        circ_bin[k] = rec

    # 7c. Out-of-sample realistic-forcing validation on esm-hist (ozone+aerosols vs idealized up2p0)
    hist_oos = {}
    if "esm-hist" in s2:
        dh = get_joined("esm-hist")
        for tc in [0.0, 0.5, 1.0]:
            mh = np.abs(dh["dT"] - tc) <= 0.25
            mu = np.abs(d_up["dT"] - tc) <= 0.25
            hist_oos[f"{tc:+.1f}"] = {
                "hist_n": int(np.sum(mh)),
                "hist_a80": float(dh["a80"][mh].mean()), "hist_a30": float(dh["a30"][mh].mean()),
                "hist_S_rs": float(dh["S_ross_shelf"][mh].mean()),
                "hist_ds0_rs": float(dh["ds0_rs"][mh].mean()), "hist_ds2_rs": float(dh["ds2_rs"][mh].mean()),
                "up2p0_a80": float(d_up["a80"][mu].mean()), "up2p0_a30": float(d_up["a30"][mu].mean()),
                "up2p0_S_rs": float(d_up["S_ross_shelf"][mu].mean()),
                "up2p0_ds0_rs": float(d_up["ds0_rs"][mu].mean()), "up2p0_ds2_rs": float(d_up["ds2_rs"][mu].mean()),
            }
        # Out-of-sample prediction of esm-hist a80 using the overshoot-fitted ds0_rs sigmoid
        p_ds0 = collapse_metrics["ds0_rs"]["sigmoid_params"]
        pred_h = p_ds0[0] + (p_ds0[1] - p_ds0[0]) / (1.0 + np.exp(-np.clip((dh["ds0_rs"] - p_ds0[2]) / p_ds0[3], -40, 40)))
        hist_oos["ds0_sigmoid_oos_mean_pred_a80"] = float(np.mean(pred_h))
        hist_oos["ds0_sigmoid_oos_mean_obs_a80"] = float(np.mean(dh["a80"]))
        hist_oos["hist_last10"] = {
            "dT": float(dh["dT"][-10:].mean()), "a80": float(dh["a80"][-10:].mean()),
            "a30": float(dh["a30"][-10:].mean()), "S_rs": float(dh["S_ross_shelf"][-10:].mean()),
            "ds0_rs": float(dh["ds0_rs"][-10:].mean()), "ds2_rs": float(dh["ds2_rs"][-10:].mean()),
        }

    ok_fc = ok & np.isfinite(friv_clean)
    friv_spike_check = {
        "n_spikes_removed": int(np.sum(ok & ~np.isfinite(friv_clean))),
        "pearson_raw": float(pearsonr(pool["friv"][ok], pool["a80"][ok])[0]),
        "pearson_clean": float(pearsonr(friv_clean[ok_fc], pool["a80"][ok_fc])[0]),
    }

    # 8. Exact EOS-80 linearized decomposition of ds0_rs change
    eos_decomp = {}
    T_rs0 = float(np.nanmean(pic2["tob_ross_shelf"]))
    S_rs0 = float(np.nanmean(pic2["sob_ross_shelf"]))
    T_ab0 = float(np.nanmean(pic2["tob_abyss_so"]))
    S_ab0 = float(np.nanmean(pic2["sob_abyss_so"]))
    alpha_rs = -(sigma0_eos80(T_rs0 + 0.05, S_rs0) - sigma0_eos80(T_rs0 - 0.05, S_rs0)) / 0.1
    beta_rs = (sigma0_eos80(T_rs0, S_rs0 + 0.01) - sigma0_eos80(T_rs0, S_rs0 - 0.01)) / 0.02
    alpha_ab = -(sigma0_eos80(T_ab0 + 0.05, S_ab0) - sigma0_eos80(T_ab0 - 0.05, S_ab0)) / 0.1
    beta_ab = (sigma0_eos80(T_ab0, S_ab0 + 0.01) - sigma0_eos80(T_ab0, S_ab0 - 0.01)) / 0.02
    eos_decomp["coeffs"] = {"alpha_rs": float(alpha_rs), "beta_rs": float(beta_rs),
                            "beta_over_alpha_rs": float(beta_rs / alpha_rs),
                            "alpha_ab": float(alpha_ab), "beta_ab": float(beta_ab)}
    for exp in ["esm-up2p0", "esm-up2p0-gwl2p0", "esm-up2p0-gwl2p0-50y-dn2p0", "esm-up2p0-gwl3p0", "esm-up2p0-gwl4p0", "esm-up2p0-gwl4p0-50y-dn2p0", "esm-up2p0-gwl5p0", "esm-up2p0-gwl6p0"]:
        d = get_joined(exp)
        dTrs = float(np.nanmean(d["T_ross_shelf"][-10:]) - T_rs0)
        dSrs = float(np.nanmean(d["S_ross_shelf"][-10:]) - S_rs0)
        dTab = float(np.nanmean(d["T_abyss_so"][-10:]) - T_ab0)
        dSab = float(np.nanmean(d["S_abyss_so"][-10:]) - S_ab0)
        exact_ds = float(np.nanmean(d["ds0_rs"][-10:]) - np.nanmean(pic_rs_s0 - pic_ab_s0))
        exact_s_rs = float(np.nanmean(d["s0_ross_shelf"][-10:]) - np.nanmean(pic_rs_s0))
        exact_s_ab = float(np.nanmean(d["s0_abyss_so"][-10:]) - np.nanmean(pic_ab_s0))
        eos_decomp[exp] = {
            "exact_dds0": exact_ds, "exact_ds_rs": exact_s_rs, "exact_ds_ab": exact_s_ab,
            "dT_rs": dTrs, "dS_rs": dSrs, "dT_ab": dTab, "dS_ab": dSab,
            "lin_shelf_haline": float(beta_rs * dSrs), "lin_shelf_thermal": float(-alpha_rs * dTrs),
            "lin_abyss_haline": float(-beta_ab * dSab), "lin_abyss_thermal": float(+alpha_ab * dTab),
        }

    # 9. SOFIA multi-model prescribed-meltwater context (separate from UKESM1.2 friver)
    with open(os.path.join(args.data_dir, "sofia_ece3_antwater_r2.json")) as fp:
        sofia_ece3 = json.load(fp)
    with open(os.path.join(args.data_dir, "sofia_canesm51.json")) as fp:
        sofia_can = json.load(fp)
    sofia_summary = {
        "EC-Earth3_antwater_r2": {
            "forcing": "0.10 Sv uniform Antarctic surface meltwater, fixed piControl CO2 (100 yr)",
            "glo_50_30_start10": float(np.mean(sofia_ece3["glo_50_30_z2000"][:10])),
            "glo_50_30_end10": float(np.mean(sofia_ece3["glo_50_30_z2000"][-10:])),
            "glo_30S_start10": float(np.mean(sofia_ece3["glo_30S_z2000"][:10])),
            "glo_30S_end10": float(np.mean(sofia_ece3["glo_30S_z2000"][-10:])),
            "pct_change_30S": float(100.0 * (np.mean(sofia_ece3["glo_30S_z2000"][-10:]) / np.mean(sofia_ece3["glo_30S_z2000"][:10]) - 1.0)),
            "amoc_start10": float(np.mean(sofia_ece3["amoc_26p5N"][:10])),
            "amoc_end10": float(np.mean(sofia_ece3["amoc_26p5N"][-10:])),
        },
        "CanESM5-1": {},
    }
    for k, v in sofia_can.items():
        sofia_summary["CanESM5-1"][k] = {
            "yr_start": int(v["years"][0]), "yr_end": int(v["years"][-1]),
            "glo_60_30_start5": float(np.mean(v["glo_60_30_z2000"][:5])),
            "glo_60_30_end5": float(np.mean(v["glo_60_30_z2000"][-5:])),
            "glo_30S_start5": float(np.mean(v["glo_30S_z2000"][:5])),
            "glo_30S_end5": float(np.mean(v["glo_30S_z2000"][-5:])),
            "pct_change_30S": float(100.0 * (np.mean(v["glo_30S_z2000"][-5:]) / np.mean(v["glo_30S_z2000"][:5]) - 1.0)),
            "amoc_start5": float(np.mean(v["amoc_26p5N"][:5])),
            "amoc_end5": float(np.mean(v["amoc_26p5N"][-5:])),
        }

    # 10. Save JSON & text tables
    summary = {
        "provenance": provenance,
        "T0_piControl_C": T0,
        "naughten2026_fresh_bias_offset_C": OFFSET_EFF,
        "piControl": pic_stats,
        "eulerian_bolus_30S": eulerian_bolus_30S,
        "branches": branch_summary,
        "up2p0_decadal_1850_1960": up2p0_decadal,
        "dn2_2290_2304_check": dn2_2290_2304_check,
        "stabilization_fits": stab_fits,
        "integrated_cell_metrics": integrated_cell,
        "shelf_salinity_recovery": shelf_salinity_recovery,
        "propagation_lags": lags,
        "transient_matched_dT": transient_dT,
        "window_width_sensitivity": window_width_sens,
        "basin_matched_dT": basin_matched_dT,
        "quasi_stationary_comparison": quasi_stationary,
        "kostov2026_abyss_comparison": kostov_abyss,
        "lag_separation": lag_separation,
        "crossings": crossings,
        "cavity_vs_overturning_ordering": cavity_ordering,
        "density_collapse": collapse_metrics,
        "circularity_and_bin_sensitivity": circ_bin,
        "hist_oos_validation": hist_oos,
        "friver_spike_check": friv_spike_check,
        "eos80_decomposition": eos_decomp,
        "sofia_crosscheck": sofia_summary,
    }
    with open(os.path.join(args.out_dir, "results_summary.json"), "w") as fp:
        json.dump(summary, fp, indent=2)

    lines = []
    lines.append("PC-005196 SUMMARY TABLES (UKESM1.2 TerraFIRMA + SOFIA context)")
    if "total_files" in provenance:
        lines.append(f"Manifest provenance: Stage1={provenance['stage1']['n_files']} files ({provenance['stage1']['gb']:.2f} GB) + Stage2={provenance['stage2']['n_files']} files ({provenance['stage2']['gb']:.2f} GB) = {provenance['total_files']} files ({provenance['total_gb']:.2f} GB)")
    lines.append(f"piControl (2100-2899, 800 yr): T0={T0:.3f} C (sd={pic_stats['tas_glo']['sd']:.3f}, trend={pic_stats['tas_glo']['trend_per_cen']:+.3f} C/cen)")
    for k in ["glo_aabw_80_60_z1500", "glo_aabw_50_30_z2000", "glo_aabw_30S_z2000", "atl_aabw_30S_z2500", "ip_aabw_30S_z2500", "amoc_26p5N_z500", "glo_deacon_65_40_up"]:
        st = pic_stats[k]
        lines.append(f"  {k:24s}: mean={st['mean']:6.2f} sd={st['sd']:4.2f} trend={st['trend_per_cen']:+5.2f} Sv/cen  blk100=[{st['block100_min']:.2f}, {st['block100_max']:.2f}]")
    lines.append(f"  friver (<60S, surface runoff only): {pic_stats['friver_aa60']['mean']:.2f} mSv ({pic_stats['friver_aa60_Gt_yr']:.0f} Gt/yr); <77S: {pic_stats.get('friver_aa77', {}).get('mean', np.nan):.4f} mSv ({pic_stats.get('friver_aa77_Gt_yr', np.nan):.2f} Gt/yr)")

    lines.append("\nEXACT 30S TOTAL vs GM BOLUS vs RESOLVED EULERIAN (z >= 2 km, all/last100):")
    for e, rec in eulerian_bolus_30S.items():
        w = rec.get("all", rec.get("last100"))
        pct = f" ({w['eul_ann_min_pct_vs_pic']:+.1f}%)" if "eul_ann_min_pct_vs_pic" in w else ""
        lines.append(f"  {e:28s}: tot={w['mean_prof_min_tot']:6.2f}@{w['z_tot_m']:.0f}m (bol={w['bol_at_z_tot']:+5.2f}, eul={w['eul_at_z_tot']:+5.2f}) | min_bol={w['mean_prof_min_bol']:6.2f}@{w['z_bol_m']:.0f}m | min_eul={w['mean_prof_min_eul']:6.2f}@{w['z_eul_m']:.0f}m | ann_min eul={w['ann_min_eul']:6.2f}{pct}")

    lines.append("\nBRANCH SUMMARY (first 10 yr -> last 10 yr; frive = surface runoff friver <60S only):")
    lines.append(f"{'exp':34s} {'yrs':10s} {'dT0':>5s} {'dTe':>5s} {'30Si':>6s} {'30Se':>6s} {'%chg':>6s} {'80e':>6s} {'AMOCe':>6s} {'frive':>6s} {'abTe':>5s} {'abSe':>6s}")
    for e, r in branch_summary.items():
        fr = f"{r['friv_end10']:6.1f}" if "friv_end10" in r else "     -"
        at = f"{r['T_ab_end10']:5.2f}" if "T_ab_end10" in r else "    -"
        as_ = f"{r['S_ab_end10']:6.3f}" if "S_ab_end10" in r else "     -"
        lines.append(f"{e:34s} {r['yr_start']}-{r['yr_end']:<4d} {r['dT_start10']:+5.2f} {r['dT_end10']:+5.2f} {r['a30_start10']:6.2f} {r['a30_end10']:6.2f} {r['a30_end10_pct_of_pic']:+5.1f}% {r['a80_end10']:6.2f} {r['amoc_end10']:6.2f} {fr} {at} {as_}")

    lines.append("\nZERO-EMISSION STABILIZATION EXPONENTIAL FITS (30S AABW):")
    for e, r in stab_fits["a30"].items():
        if "A_inf" in r:
            lines.append(f"  {e:20s}: A_inf={r['A_inf']:6.2f}+/-{r['A_inf_se']:.2f} Sv ({r['loss_pct_vs_pic']:+.1f}%), tau={r['tau_yr']:5.1f}+/-{r['tau_se']:.1f} yr, R2={r['R2']:.3f}, last100={r['last100_mean']:.2f} [{r['last100_ci'][0]:.2f},{r['last100_ci'][1]:.2f}]")

    lines.append("\nTRANSIENT MATCHED-dT DIFFERENCES (30S & 80-60S [Sv], block-bootstrap L=10 yr 95% CI):")
    for tc, row in transient_dT.items():
        if tc.startswith("block_len"):
            continue
        s30 = f"  dT={tc}C | 30S:"
        for nm in ["up2p0", "2dn2", "4dn2"]:
            if nm in row:
                v = row[nm]["a30"]
                s30 += f" {nm}={v[0]:6.2f}[{v[1]:.2f},{v[2]:.2f}](n={row[nm]['n']})"
        if "diff_4dn2_minus_up2p0_a30" in row:
            g = row["diff_4dn2_minus_up2p0_a30"]
            s30 += f" | 4dn2-up={g[0]:+5.2f}[{g[1]:+.2f},{g[2]:+.2f}]"
        lines.append(s30)
        s80 = f"          | 80S:"
        for nm in ["up2p0", "2dn2", "4dn2"]:
            if nm in row:
                v = row[nm]["a80"]
                s80 += f" {nm}={v[0]:6.2f}[{v[1]:.2f},{v[2]:.2f}]"
        if "diff_4dn2_minus_up2p0_a80" in row:
            g = row["diff_4dn2_minus_up2p0_a80"]
            s80 += f" | 4dn2-up={g[0]:+5.2f}[{g[1]:+.2f},{g[2]:+.2f}]"
        lines.append(s80)

    lines.append(f"\nQUASI-STATIONARY COMPARISON (+1.5 to +2.0 C, approached from below vs above, last100, MBB L=20):")
    for lbl_q in ["gwl2p0_last100", "4dn2_gwl2p0_last100", "4dn1_last100"]:
        q = quasi_stationary[lbl_q]
        lines.append(f"  {lbl_q:22s}: dT={q['dT_mean']:+.2f}C | 30S={q['a30'][0]:6.2f}[{q['a30'][1]:.2f},{q['a30'][2]:.2f}] | 80S={q['a80'][0]:6.2f}[{q['a80'][1]:.2f},{q['a80'][2]:.2f}] Sv")
    dq1 = quasi_stationary["diff_4dn2_gwl2p0_minus_gwl2p0_a30"]
    dq2 = quasi_stationary["diff_4dn1_minus_gwl2p0_a30"]
    lines.append(f"  Diff 4dn2-gwl2p0 - gwl2p0 (30S): {dq1[0]:+.2f}[{dq1[1]:+.2f},{dq1[2]:+.2f}] Sv | 4dn1 - gwl2p0: {dq2[0]:+.2f}[{dq2[1]:+.2f},{dq2[2]:+.2f}] Sv")

    lines.append(f"\nDIRECT KOSTOV ET AL. (2026) FIG. 15 COMPARISON — SO ABYSS (60-30S) ANOMALIES AT dT=0.0 +/- 0.25 C:")
    for nm_k in ["2dn2", "4dn2"]:
        k0 = kostov_abyss[nm_k]["at_dT0p0"]
        ke = kostov_abyss[nm_k]["end10"]
        lines.append(f"  {nm_k}: at dT=0.0C (n={k0['n_yr']}): dT={k0['dT_abyss_C']:+.3f}C, dS={k0['dS_abyss_psu']:+.4f} psu, dsigma2={k0['dsigma2_abyss_kgm3']:+.4f} kg/m3 | end10 (dT_gmst={ke['dT_gmst_C']:+.2f}C): dT={ke['dT_abyss_C']:+.3f}C, dS={ke['dS_abyss_psu']:+.4f}, dsigma2={ke['dsigma2_abyss_kgm3']:+.4f}")

    lines.append(f"\nWINDOW-WIDTH SENSITIVITY (4dn2 - up2p0 at pm0.15 / pm0.25 / pm0.35 C) & BASIN BREAKDOWN (pm0.25 C):")
    for tc in ["+0.0", "+0.5", "+1.0", "+1.5", "+2.0"]:
        w = window_width_sens[tc]; b = basin_matched_dT[tc]
        lines.append(f"  dT={tc}C: 80S={w['pm0.15']['a80_diff']:+.2f}/{w['pm0.25']['a80_diff']:+.2f}/{w['pm0.35']['a80_diff']:+.2f} | 30S={w['pm0.15']['a30_diff']:+.2f}/{w['pm0.25']['a30_diff']:+.2f}/{w['pm0.35']['a30_diff']:+.2f} | Atl={b['atl_diff']:+.2f}, IP={b['ip_diff']:+.2f} Sv")

    lines.append(f"\nUNFORCED piControl (800 yr) 80-60S -> 30S PROPAGATION (zero CO2 forcing):")
    pl = lags["esm-piControl"]
    lines.append(f"  xcorr 5-yr smooth: lag0 r={pl['lag0_30S_r_s5']:+.3f}, peak lag={pl['lag_30S'][0]} yr (r={pl['lag_30S'][1]:+.3f}; 11-yr smooth lag={pl['lag_30S_s11'][0]} yr r={pl['lag_30S_s11'][1]:+.3f}; IP={pl['lag_ip_30S'][0]}y/{pl['lag_ip_30S'][1]:+.3f}, Atl={pl['lag_atl_30S'][0]}y/{pl['lag_atl_30S'][1]:+.3f})")
    w_pic = pl["latitudinal_wave_s5"]
    lines.append("  Latitudinal wave (piControl 5-yr smooth): " + ", ".join(f"{k}:{v[0]}y({v[1]:+.2f})" for k, v in w_pic.items()))
    lines.append(f"  piControl-only causal filter: delay={delay_p0} yr, tau={tau_p0:.1f} yr, R2={r2_p0:.3f} | zero-shot up2p0 30S at +1.0C: pred={pic0_up_dT1p0_pred:.2f} vs obs={float(a3u[mu_1p0].mean()):.2f} Sv")
    lines.append(f"  Non-negative smooth FIR (h>=0, 0..70y): R2={pic_nonparam['fir_R2']:.3f}, centroid={pic_nonparam['fir_centroid_yr']:.1f} yr, weight[0..15y]={100*pic_nonparam['fir_frac_0_15y']:.1f}%, weight[>=25y]={100*pic_nonparam['fir_frac_25_70y']:.1f}%, zero-shot +1.0C={pic_nonparam['fir_zero_shot_up2p0_dT1p0_pred']:.2f} Sv | coh^2(128y)={pic_nonparam['coherence']['100_180y']['coh2']:.3f} (phase lag={pic_nonparam['coherence']['100_180y']['phase_lag_yr']:.1f} yr)")

    lines.append("\nINTEGRATED MERIDIAN-SECTION CELL ROBUSTNESS (80-30S, z>=2 km; gwl2-6 last100 vs piControl):")
    for k_ic, r_ic in integrated_cell.items():
        s_ic = ", ".join(f"{e.split('-')[-1]}={r_ic[e]['last100']:.3f}({r_ic[e]['pct_vs_pic']:+.0f}%)" for e in ["esm-up2p0-gwl2p0", "esm-up2p0-gwl3p0", "esm-up2p0-gwl4p0", "esm-up2p0-gwl5p0", "esm-up2p0-gwl6p0"])
        lines.append(f"  {k_ic:36s}: pic={r_ic['piControl']:.3f} | {s_ic}")
    lines.append("ROSS SHELF SALINITY RESTORATION RATE DURING -8 GtC/yr COOLING (last 50 yr):")
    for e_sr, r_sr in shelf_salinity_recovery.items():
        lines.append(f"  {e_sr:28s}: min={r_sr['S_rs_min']:.3f} (yr {r_sr['yr_min']}) -> end10={r_sr['S_rs_end10']:.3f} | last50 rate={r_sr['last50_rate_psu_per_cen']:+.3f} psu/cen")

    lines.append(f"\nLAG SEPARATION — OOS CAUSAL a80->a30 FILTER (trained on up2p0+gwl2-6: delay={delay_a} yr, tau={tau_a:.1f} yr, train RMSE={np.sqrt(best_a[0]):.2f} Sv):")
    for tc, r in matched_lag_decomp.items():
        lines.append(f"  dT={tc}C: a80_diff={r['a80_diff']:+5.2f} | a30_obs_diff={r['a30_obs_diff']:+5.2f} | a30_OOS_lagpred_diff={r['a30_lagpred_diff']:+5.2f} | resid={r['residual_diff']:+5.2f} Sv")
    lines.append(f"SINGLE-STATE LAG-INERTIA BENCHMARKS (no bistability; 7 branches):")
    lines.append(f"  Linear lagged-dT -> a30 : tau={r_l30.x[0]:.1f} yr, RMSE={np.sqrt(r_l30.fun):.2f} Sv")
    lines.append(f"  Sigmoid lagged-dT -> a80: tau={r_s80.x[0]:.1f} yr, RMSE={np.sqrt(r_s80.fun):.2f} Sv, R2={r2_s80:.3f}")
    lines.append(f"  Sigmoid lagged-dT -> a30: tau={r_s30.x[0]:.1f} yr, RMSE={np.sqrt(r_s30.fun):.2f} Sv, R2={r2_s30:.3f} (2dn2 end10 obs={s30_branches['2dn2']['obs_end10']:.2f}/pred={s30_branches['2dn2']['pred_end10']:.2f}; 4dn2 obs={s30_branches['4dn2']['obs_end10']:.2f}/pred={s30_branches['4dn2']['pred_end10']:.2f})")
    lines.append(f"BISTABILITY VS INERTIA IDENTIFIABILITY (all 12 CO2-overshoot branches, n={int(M12.sum())} yr; LOCO-OOS on 2dn2 & 4dn2):")
    for lbl_id in ["a80", "a30"]:
        for mname, r_id in identifiability[lbl_id].items():
            lines.append(f"  {lbl_id} {mname:30s}: all12 RMSE={r_id['rmse_all12']:.3f} (R2={r_id['R2_all12']:.3f}) | LOCO-OOS 2dn2={r_id['loco_oos_2dn2_rmse']:.3f}, 4dn2={r_id['loco_oos_4dn2_rmse']:.3f} Sv")

    lines.append("\nDENSITY-COLLAPSE VS GMST PREDICTOR COMPARISON (80-60S sinking, n=%d yr across %d CO2-overshoot runs):" % (int(np.sum(ok)), len(forced_s2)))
    for k, r in collapse_metrics.items():
        lines.append(f"  {k:14s}: RMS_gap(noncool-cool)={r['rms_gap_Sv']:5.2f} Sv (w={r['n_matched_w']:3d}) | r={r['pearson_r']:+.3f} rho={r['spearman_rho']:+.3f} | sigmoid_R2={r['sigmoid_R2']:.3f}")
    lines.append("CIRCULARITY & QUANTILE-BIN SENSITIVITY:")
    for k, r in circ_bin.items():
        pr = f" | partial_r(all/cool/noncool)={r['partial_r_given_dT_yr_all']:+.3f}/{r['partial_r_given_dT_yr_cool']:+.3f}/{r['partial_r_given_dT_yr_noncool']:+.3f}" if "partial_r_given_dT_yr_all" in r else ""
        lines.append(f"  {k:14s}: sigmoid_R2={r['sigmoid_R2']:.3f} | q10_RMS={r['q10_rms_Sv']:.2f} q12_RMS={r['q12_rms_Sv']:.2f} Sv{pr}")
    if hist_oos:
        h1 = hist_oos["+1.0"]
        lines.append(f"OUT-OF-SAMPLE HISTORICAL CHECK (esm-hist realistic ozone+aerosols vs idealized up2p0 at dT=+1.0C):")
        lines.append(f"  esm-hist (+1.0C, n={h1['hist_n']}): a80={h1['hist_a80']:.2f} Sv, S_rs={h1['hist_S_rs']:.3f}, ds0={h1['hist_ds0_rs']:+.3f}, ds2={h1['hist_ds2_rs']:+.3f} (unweakened, above density threshold)")
        lines.append(f"  esm-up2p0(+1.0C):      a80={h1['up2p0_a80']:.2f} Sv, S_rs={h1['up2p0_S_rs']:.3f}, ds0={h1['up2p0_ds0_rs']:+.3f}, ds2={h1['up2p0_ds2_rs']:+.3f} (weakened, below threshold)")
        lines.append(f"  1850-2014 mean a80: obs={hist_oos['ds0_sigmoid_oos_mean_obs_a80']:.2f} vs OOS overshoot-ds0-sigmoid pred={hist_oos['ds0_sigmoid_oos_mean_pred_a80']:.2f} Sv")

    lines.append("\nKEY CROSSINGS (5-yr running mean):")
    for e, rec in crossings.items():
        for ck in ["a80_5_-2.5", "a80_5_-3.0", "ross_cav_m1p9", "fris_cav_m1p9"]:
            if ck in rec:
                v = rec[ck]
                lines.append(f"  {e:28s} {ck:14s}: yr={v['yr']} dT={v['dT']:+.2f} C" + (f" ds0_rs={v['ds0_rs']:+.3f} ds2_rs={v['ds2_rs']:+.3f} S_rs={v['S_rs']:.3f} friv={v['friv']:.1f}" if "ds0_rs" in v else f" S_cav={v.get('S_rc', v.get('S_fc', np.nan)):.3f}"))

    lines.append("\nCAVITY TIPPING VS 30S FLOOR ORDERING (run-by-run):")
    for e, r in cavity_ordering.items():
        rc_s = "already tipped" if r["ross_already_tipped_at_branch"] else (
            f"yr {r['ross_first_m1p9']['yr']} (30S={r['ross_first_m1p9']['a30_Sv']:.2f}, 5yr={r['ross_first_m1p9']['a30_5yr_Sv']:.2f}, 20yr={r['ross_first_m1p9']['a30_20yr_Sv']:.2f} Sv)" if "ross_first_m1p9" in r else "never")
        if "pre_ross_2150_2285_a30_mean_Sv" in r:
            rc_s += f" [2150-2285 mean={r['pre_ross_2150_2285_a30_mean_Sv']:.2f} Sv]"
        if "ross_sustained_m1p9" in r and "ross_first_m1p9" in r and r["ross_sustained_m1p9"]["yr"] != r["ross_first_m1p9"]["yr"]:
            rs = r["ross_sustained_m1p9"]
            rc_s += f" [sust yr {rs['yr']}, 30S={rs['a30_Sv']:.2f} Sv]"
        fc_s = "already tipped" if r["fris_already_tipped_at_branch"] else (
            f"yr {r['fris_first_m1p9']['yr']} (30S={r['fris_first_m1p9']['a30_Sv']:.2f}, 5yr={r['fris_first_m1p9']['a30_5yr_Sv']:.2f} Sv)" if "fris_first_m1p9" in r else "never")
        fl = r["a30_floor_yr"]
        fl_s = f"20yr(-3.2/-3.0)={fl['m3p2_20yr']}/{fl['m3p0_20yr']}"
        if "exp_within_0p25Sv_yr" in fl:
            fl_s += f", exp(A_inf-0.25)={fl['exp_within_0p25Sv_yr']:.0f}"
        if "exp_3tau_yr" in fl and abs(stab_fits["a30"][e]["dA"]) > 2.0:
            fl_s += f", 3tau={fl['exp_3tau_yr']:.0f}"
        lines.append(f"  {e:18s} ({r['yr_start']}-{r['yr_end']}): Ross={rc_s} | FRIS={fc_s} | 30S_floor: {fl_s}")
    g2p = cavity_ordering["esm-up2p0-gwl2p0"]["post_vs_pre_ross_tipping"]
    lines.append(f"  gwl2p0 pre(2192-2291) vs post-Ross-tipping(2300-2399): 30S {g2p['a30_pre_Sv']:.2f}->{g2p['a30_post_Sv']:.2f} (diff {g2p['a30_diff_post_minus_pre'][0]:+.2f} [{g2p['a30_diff_post_minus_pre'][1]:+.2f},{g2p['a30_diff_post_minus_pre'][2]:+.2f}] Sv); Eul {g2p['eul30_pre_Sv']:.2f}->{g2p['eul30_post_Sv']:.2f} (diff {g2p['eul30_diff_post_minus_pre'][0]:+.2f} [{g2p['eul30_diff_post_minus_pre'][1]:+.2f},{g2p['eul30_diff_post_minus_pre'][2]:+.2f}] Sv); 80S {g2p['a80_pre_Sv']:.2f}->{g2p['a80_post_Sv']:.2f} (diff {g2p['a80_diff_post_minus_pre'][0]:+.2f} [{g2p['a80_diff_post_minus_pre'][1]:+.2f},{g2p['a80_diff_post_minus_pre'][2]:+.2f}] Sv)")

    lines.append("\nSOFIA MULTI-MODEL PRESCRIBED-MELTWATER CONTEXT (no direct comparison with UKESM1.2 friver):")
    er = sofia_summary["EC-Earth3_antwater_r2"]
    lines.append(f"  EC-Earth3 antwater r2 (0.10 Sv pure surface, 100 yr): 30S {er['glo_30S_start10']:.2f} -> {er['glo_30S_end10']:.2f} Sv ({er['pct_change_30S']:+.1f}%), 50-30S {er['glo_50_30_start10']:.2f} -> {er['glo_50_30_end10']:.2f} Sv, AMOC {er['amoc_start10']:.2f} -> {er['amoc_end10']:.2f} Sv")
    for k, r in sofia_summary["CanESM5-1"].items():
        lines.append(f"  CanESM5-1 {k:26s} ({r['yr_start']}-{r['yr_end']}): 30S {r['glo_30S_start5']:.2f} -> {r['glo_30S_end5']:.2f} Sv ({r['pct_change_30S']:+.1f}%), AMOC {r['amoc_start5']:.2f} -> {r['amoc_end5']:.2f} Sv")

    txt = "\n".join(lines) + "\n"
    with open(os.path.join(args.out_dir, "summary_tables.txt"), "w") as fp:
        fp.write(txt)
    print(txt)

    # -----------------------------------------------------------------------
    # Figures (5 clean, crisp, publication-grade panels)
    # -----------------------------------------------------------------------
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: AABW (30S & 80-60S) + AMOC + dT timelines
    fig, axs = plt.subplots(4, 1, figsize=(10.5, 10.5), sharex=True)
    plot_exps = [
        ("esm-up2p0", "Up8 (+8 GtC/yr)", "#111111", "-"),
        ("esm-up2p0-gwl2p0", "ZE-2 (~+2 °C)", "#1f77b4", "-"),
        ("esm-up2p0-gwl3p0", "ZE-3 (~+3 °C)", "#17becf", "-"),
        ("esm-up2p0-gwl4p0", "ZE-4 (~+4 °C)", "#ff7f0e", "-"),
        ("esm-up2p0-gwl6p0", "ZE-6 (~+6 °C)", "#d62728", "-"),
        ("esm-up2p0-gwl2p0-50y-dn2p0", "ZE-2 50y −8 GtC/yr", "#2ca02c", "--"),
        ("esm-up2p0-gwl4p0-50y-dn1p0", "Dn4-4 (50y −4 GtC/yr)", "#9467bd", "--"),
        ("esm-up2p0-gwl4p0-50y-dn2p0", "ZE-4 50y −8 GtC/yr", "#8c564b", "--"),
        ("esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "4→2 °C hold", "#e377c2", ":"),
    ]
    for exp, lbl, col, ls in plot_exps:
        d = get_joined(exp)
        axs[0].plot(d["y"], rolling_mean(d["dT"], 5), color=col, ls=ls, lw=1.6, label=lbl)
        axs[1].plot(d["y"], rolling_mean(d["a80"], 5), color=col, ls=ls, lw=1.6)
        axs[2].plot(d["y"], rolling_mean(d["a30"], 5), color=col, ls=ls, lw=1.6)
        axs[3].plot(d["y"], rolling_mean(d["amoc"], 5), color=col, ls=ls, lw=1.6)
    for ax, key in [(axs[1], "glo_aabw_80_60_z1500"), (axs[2], "glo_aabw_30S_z2000"), (axs[3], "amoc_26p5N_z500")]:
        m, s = pic_stats[key]["mean"], pic_stats[key]["sd"]
        ax.axhline(m, color="k", lw=0.8, ls=":")
        ax.axhspan(m - s, m + s, color="gray", alpha=0.14)
    axs[0].axhline(0, color="k", lw=0.8, ls=":")
    axs[0].set_ylabel("ΔGMST (°C vs PI)")
    axs[1].set_ylabel("AABW 80–60°S\nz ≥ 1.5 km (Sv)")
    axs[2].set_ylabel("AABW 30°S\nz ≥ 2 km (Sv)")
    axs[3].set_ylabel("AMOC 26.5°N\nz ≥ 0.5 km (Sv)")
    axs[3].set_xlabel("Model year (5-yr running mean)")
    axs[0].legend(ncol=3, fontsize=7.6, loc="upper left", framealpha=0.92)
    axs[0].set_title("UKESM1.2 TerraFIRMA Overshoot Ensemble: Basin-Scale AABW Weakened Floor & AMOC Decoupling")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_aabw_timelines.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Transient path dependence in dGMST vs collapse onto Δσ_0(Ross shelf - abyss_SO)
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.8))
    h_exps = [
        ("esm-up2p0", "Up8 ramp-up", "#111111", "-"),
        ("esm-up2p0-gwl2p0", "ZE-2 hold", "#1f77b4", "-"),
        ("esm-up2p0-gwl4p0", "ZE-4 hold", "#ff7f0e", "-"),
        ("esm-up2p0-gwl2p0-50y-dn2p0", "ZE-2 → −8 GtC/yr", "#2ca02c", "--"),
        ("esm-up2p0-gwl4p0-50y-dn2p0", "ZE-4 → −8 GtC/yr", "#d62728", "--"),
        ("esm-up2p0-gwl4p0-50y-dn1p0", "ZE-4 → −4 GtC/yr", "#9467bd", "-."),
        ("esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "4→2 °C hold", "#e377c2", ":"),
    ]
    for exp, lbl, col, ls in h_exps:
        d = get_joined(exp)
        axs[0].plot(rolling_mean(d["dT"], 11), rolling_mean(d["a80"], 11), color=col, ls=ls, lw=1.7, label=lbl)
        axs[1].plot(rolling_mean(d["ds0_rs"], 11), rolling_mean(d["a80"], 11), color=col, ls=ls, lw=1.7, label=lbl)
    if "esm-hist" in s2:
        dh_p = get_joined("esm-hist")
        axs[0].plot(rolling_mean(dh_p["dT"], 11), rolling_mean(dh_p["a80"], 11), color="#17becf", ls="-", lw=1.6, zorder=8, label="esm-hist (OOS)")
        axs[1].plot(rolling_mean(dh_p["ds0_rs"], 11), rolling_mean(dh_p["a80"], 11), color="#17becf", ls="-", lw=1.6, zorder=8, label="esm-hist (OOS)")
    for grp, col_m, mk, gl in [("noncool", "#1f77b4", "o", "Binned non-cooling"), ("cool", "#d62728", "s", "Binned −8 GtC/yr cooling")]:
        xs, ys = [], []
        for b in collapse_metrics["ds0_rs"]["bins"]:
            v = b[f"mean_{grp}"]
            if np.isfinite(v):
                xs.append(0.5 * (b["lo"] + b["hi"]))
                ys.append(v)
        axs[1].plot(xs, ys, color=col_m, marker=mk, ms=6, ls="none", zorder=10, label=gl)
    axs[1].axvline(0.0, color="k", ls=":", lw=1.0)
    axs[0].axhline(pic_stats["glo_aabw_80_60_z1500"]["mean"], color="k", ls=":", lw=0.8)
    axs[1].axhline(pic_stats["glo_aabw_80_60_z1500"]["mean"], color="k", ls=":", lw=0.8)
    axs[0].set_xlabel("Simulated ΔGMST (°C vs PI; +1.55 °C bias offset → eff.)")
    axs[0].set_ylabel("High-latitude AABW 80–60°S, z ≥ 1.5 km (Sv)")
    axs[0].set_title(f"a) Transient path dependence vs ΔGMST\n(sigmoid R² = {collapse_metrics['dT']['sigmoid_R2']:.2f}, custom-bin RMS gap = {collapse_metrics['dT']['rms_gap_Sv']:.2f} Sv)")
    axs[1].set_xlabel("Δσ₀ = σ₀(Ross shelf bottom) − σ₀(SO abyss) (kg m⁻³)")
    axs[1].set_ylabel("High-latitude AABW 80–60°S, z ≥ 1.5 km (Sv)")
    axs[1].set_title(f"b) Collapse onto Δσ₀ ≈ 0 across {len(forced_s2)} overshoot branches\n(sigmoid R² = {collapse_metrics['ds0_rs']['sigmoid_R2']:.2f}, custom-bin RMS gap = {collapse_metrics['ds0_rs']['rms_gap_Sv']:.2f} Sv)")
    axs[0].legend(fontsize=7.6, loc="lower right")
    axs[1].legend(fontsize=7.3, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_hysteresis_gmst_vs_density.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Vertical total, exact Eulerian vs GM bolus profiles at 30S, and latitude profile at z=3047 m
    fig, axs = plt.subplots(1, 3, figsize=(14.5, 4.9))
    prof_cfg = [
        ("esm-piControl", "piControl (800 yr)", "#111111", "-", None),
        ("esm-up2p0-gwl2p0", "ZE-2 end (+2.0 °C)", "#1f77b4", "-", -20),
        ("esm-up2p0-gwl2p0-50y-dn2p0", "ZE-2 → −8 GtC/yr end (−0.7 °C)", "#2ca02c", "--", -20),
        ("esm-up2p0-gwl4p0", "ZE-4 end (+5.0 °C)", "#ff7f0e", "-", -20),
        ("esm-up2p0-gwl4p0-50y-dn2p0", "ZE-4 → −8 GtC/yr end (−0.7 °C)", "#d62728", "--", -20),
        ("esm-up2p0-gwl6p0", "ZE-6 end (+7.0 °C)", "#9467bd", ":", -20),
    ]
    for exp, lbl, col, ls, sl in prof_cfg:
        p30 = safe_nanmean(s1[exp]["msftyz_prof_30S"], axis=0) if sl is None else safe_nanmean(s1[exp]["msftyz_prof_30S"][sl:], axis=0)
        pz3 = safe_nanmean(s1[exp]["msftyz_glo_z3000"], axis=0) if sl is None else safe_nanmean(s1[exp]["msftyz_glo_z3000"][sl:], axis=0)
        axs[0].plot(p30, lev, color=col, ls=ls, lw=1.7, label=lbl)
        axs[2].plot(rlat, pz3, color=col, ls=ls, lw=1.7, label=lbl)
    axs[0].invert_yaxis(); axs[0].axvline(0, color="k", lw=0.7)
    axs[0].set_ylim(5500, 0); axs[0].set_xlim(-13.0, 10.2)
    axs[0].set_xlabel("Total msftyz at 30°S (Sv)"); axs[0].set_ylabel("Depth (m)")
    axs[0].set_title("a) Total overturning profile at 30°S")
    axs[0].legend(fontsize=6.6, loc="lower left", framealpha=0.92)

    # Panel b: Exact Eulerian vs Bolus at 30S (z >= 1500 m)
    for exp, lbl, col in [("esm-piControl", "piControl", "#111111"),
                          ("esm-up2p0-gwl2p0", "ZE-2 (last 100 yr)", "#1f77b4"),
                          ("esm-up2p0-gwl4p0", "ZE-4 (last 100 yr)", "#ff7f0e"),
                          ("esm-up2p0-gwl6p0", "ZE-6 (last 100 yr)", "#9467bd")]:
        if exp in bolus_runs:
            d1, d2 = s1[exp], s2[exp]
            yy = np.intersect1d(d1["msftyz_years"], d2["bolus_years"])
            i1 = np.searchsorted(d1["msftyz_years"], yy); i2 = np.searchsorted(d2["bolus_years"], yy)
            sl = slice(None) if exp == "esm-piControl" else slice(-100, None)
            pt = safe_nanmean(d1["msftyz_prof_30S"][i1][sl], axis=0)
            pb = safe_nanmean(d2["bolus_prof_30S"][i2][sl], axis=0)
            pe = pt - pb
            axs[1].plot(pe, lev, color=col, ls="-", lw=1.7, label=f"{lbl} Eulerian")
            axs[1].plot(pb, lev, color=col, ls="--", lw=1.4, label=f"{lbl} GM bolus")
    axs[1].invert_yaxis(); axs[1].axvline(0, color="k", lw=0.7)
    axs[1].set_ylim(5500, 1500); axs[1].set_xlabel("Overturning at 30°S (Sv)"); axs[1].set_ylabel("Depth (m)")
    axs[1].set_title("b) Resolved Eulerian (solid) vs GM bolus (dashed)")
    axs[1].legend(fontsize=6.6, loc="lower left")

    axs[2].axhline(0, color="k", lw=0.7); axs[2].set_xlim(-72, 50)
    axs[2].set_xlabel("Grid latitude (°)"); axs[2].set_ylabel("Global msftyz at z = 3,047 m (Sv)")
    axs[2].set_title("c) Basin-scale abyssal cell at z = 3,047 m")
    axs[2].legend(fontsize=7.0, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_streamfunction_profiles.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Physical drivers (surface runoff friver, brine, abyssal T) + SOFIA prescribed-meltwater context
    fig, axs = plt.subplots(2, 2, figsize=(11.2, 7.6))
    for exp, lbl, col, ls in [
        ("esm-up2p0", "Up8", "#111111", "-"),
        ("esm-up2p0-gwl2p0", "ZE-2", "#1f77b4", "-"),
        ("esm-up2p0-gwl2p0-50y-dn2p0", "ZE-2→dn8", "#2ca02c", "--"),
        ("esm-up2p0-gwl4p0", "ZE-4", "#ff7f0e", "-"),
        ("esm-up2p0-gwl4p0-50y-dn2p0", "ZE-4→dn8", "#d62728", "--"),
        ("esm-up2p0-gwl4p0-50y-dn1p0", "ZE-4→dn4", "#9467bd", "-."),
        ("esm-up2p0-gwl6p0", "ZE-6", "#8c564b", ":"),
    ]:
        d = get_joined(exp)
        zo = 6 if exp == "esm-up2p0-gwl4p0-50y-dn2p0" else 3
        axs[0, 0].plot(d["y"], rolling_mean(d["friv"], 5), color=col, ls=ls, lw=1.5, zorder=zo, label=lbl)
        axs[0, 1].plot(d["y"], rolling_mean(-d["brine"], 5), color=col, ls=ls, lw=1.5, zorder=zo, label=lbl)
        axs[1, 0].plot(d["y"], rolling_mean(d["T_abyss_so"], 5), color=col, ls=ls, lw=1.6 if zo > 3 else 1.5, zorder=zo, label=lbl)
    axs[0, 0].axhline(pic_stats["friver_aa60"]["mean"], color="k", ls=":", lw=0.8)
    axs[0, 1].axhline(-pic_stats["fsitherm_aa60_neg"]["mean"], color="k", ls=":", lw=0.8)
    axs[1, 0].axhline(pic_stats["tob_abyss_so"]["mean"], color="k", ls=":", lw=0.8)
    axs[0, 0].set_ylabel("Surface runoff friver (<60°S, mSv)")
    axs[0, 1].set_ylabel("Brine rejection |fsitherm⁻| (<60°S, mSv)")
    axs[1, 0].set_ylabel("SO abyss bottom T (60–30°S, °C)")
    axs[0, 0].set_title("a) Antarctic surface runoff (friver; excl. basal/iceberg melt)")
    axs[0, 1].set_title("b) Sea-ice brine rejection (monthly <0 flux)")
    axs[1, 0].set_title("c) Abyssal Southern Ocean warming")
    axs[0, 0].legend(fontsize=7.3, ncol=2)
    axs[1, 0].set_xlabel("Model year")

    # Panel d: SOFIA prescribed-meltwater multi-model context ONLY (no invalid friver comparison)
    t_e = np.array(sofia_ece3["years"]) - sofia_ece3["years"][0]
    a_e = np.array(sofia_ece3["glo_30S_z2000"])
    axs[1, 1].plot(t_e, rolling_mean(a_e / np.mean(a_e[:5]), 5), color="#1f77b4", lw=1.8, label="EC-Earth3 antwater (0.10 Sv, fixed CO₂)")
    for k, lbl, col in [("sofia-hist-antwater-70-05", "CanESM5-1 hist-antwater 70-05", "#2ca02c"),
                        ("sofia-hist-antwater-92-11", "CanESM5-1 hist-antwater 92-11", "#17becf"),
                        ("sofia-ssp126-ismip6-water", "CanESM5-1 SSP1-2.6 (0.015 Sv + GHG)", "#ff7f0e"),
                        ("sofia-ssp585-ismip6-water", "CanESM5-1 SSP5-8.5 (≤0.196 Sv + GHG)", "#d62728")]:
        d = sofia_can[k]
        tt = np.array(d["years"]) - d["years"][0]
        aa = np.array(d["glo_30S_z2000"])
        axs[1, 1].plot(tt, rolling_mean(aa / np.mean(aa[:5]), 5), color=col, lw=1.6, label=lbl)
    axs[1, 1].axhline(1.0, color="k", ls=":", lw=0.8)
    axs[1, 1].set_xlabel("Years from run start")
    axs[1, 1].set_ylabel("30°S AABW / initial (1 = baseline)")
    axs[1, 1].set_ylim(0.35, 1.32)
    axs[1, 1].set_title("d) SOFIA prescribed-meltwater runs (EC-Earth3, CanESM5-1)")
    axs[1, 1].legend(fontsize=6.8, loc="lower left", framealpha=0.90)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_mechanisms_and_sofia.png"), dpi=160)
    plt.close(fig)

    # Fig 5: Lag separation (Review Point 2) — matched-dT decomposition, single-state inertia & unforced piControl kernel
    fig, axs = plt.subplots(1, 3, figsize=(15.6, 4.7))
    tcs = [0.0, 0.5, 1.0, 1.5, 2.0]
    x_pos = np.arange(len(tcs))
    w_bar = 0.26
    g80 = [matched_lag_decomp[f"{tc:+.1f}"]["a80_diff"] for tc in tcs]
    g30 = [matched_lag_decomp[f"{tc:+.1f}"]["a30_obs_diff"] for tc in tcs]
    g30p = [matched_lag_decomp[f"{tc:+.1f}"]["a30_lagpred_diff"] for tc in tcs]
    axs[0].bar(x_pos - w_bar, g80, width=w_bar, color="#2ca02c", label="80–60°S obs diff (4dn2 − up2p0)")
    axs[0].bar(x_pos, g30, width=w_bar, color="#1f77b4", label="30°S obs diff (4dn2 − up2p0)")
    axs[0].bar(x_pos + w_bar, g30p, width=w_bar, color="#ff7f0e", hatch="//", edgecolor="k", lw=0.6,
               label=f"30°S OOS lag pred (d={delay_a}y, τ={tau_a:.0f}y)")
    axs[0].axhline(0, color="k", lw=0.8)
    axs[0].set_xticks(x_pos); axs[0].set_xticklabels(["0.0 °C" if tc == 0 else f"{tc:+.1f} °C" for tc in tcs])
    axs[0].set_ylim(-0.6, 11.4)
    axs[0].set_xlabel("Matched simulated ΔGMST window (±0.25 °C)")
    axs[0].set_ylabel("Transient-state difference: 4dn2 − up2p0 (Sv)")
    axs[0].set_title("a) Downstream lag explains +1.0 to +2.0 °C gaps")
    axs[0].legend(fontsize=6.9, loc="upper right", framealpha=0.92)

    for k, lbl, col in [("up2p0", "Up8", "#111111"), ("gwl2p0", "ZE-2", "#1f77b4"),
                        ("2dn2", "ZE-2→dn8", "#2ca02c"), ("4dn2", "ZE-4→dn8", "#d62728")]:
        yy, obs3, sig3, oos3 = s30_preds_plot[k]
        axs[1].plot(yy, rolling_mean(obs3, 5), color=col, lw=1.5, alpha=0.85, label=f"{lbl} obs")
        axs[1].plot(yy, rolling_mean(oos3, 5), color=col, ls="--", lw=1.2)
        axs[1].plot(yy, rolling_mean(sig3, 5), color=col, ls=":", lw=1.3)
    axs[1].plot([], [], color="gray", ls="-", lw=1.5, label="Simulated 30°S AABW")
    axs[1].plot([], [], color="gray", ls="--", lw=1.2, label=f"OOS a80→a30 filter (d={delay_a}y, τ={tau_a:.0f}y)")
    axs[1].plot([], [], color="gray", ls=":", lw=1.3, label=f"Single-state sigmoid (τ={r_s30.x[0]:.1f}y)")
    axs[1].set_xlabel("Model year (5-yr running mean)")
    axs[1].set_ylabel("30°S AABW, z ≥ 2 km (Sv)")
    axs[1].set_title(f"b) Causal lag & single-state inertia (R²={r2_s30:.2f})")
    axs[1].legend(fontsize=6.4, ncol=2, loc="lower right", framealpha=0.92)

    # Panel c: Unforced 800-yr piControl non-negative FIR transfer kernel (h>=0) & xcorr(lag)
    lags_k = np.arange(K_fir + 1)
    s8_p = rolling_mean(a80_pic, 5); s3_p = rolling_mean(a30_pic, 5)
    xc_p = np.array([np.corrcoef(s8_p[:len(s8_p)-l] if l > 0 else s8_p, s3_p[l:])[0, 1] for l in lags_k])
    axc2 = axs[2].twinx()
    axs[2].fill_between(lags_k, 0, h_fir, color="#ff7f0e", alpha=0.35)
    axs[2].plot(lags_k, h_fir, color="#d95f02", lw=1.8, label=f"Non-neg FIR h(τ) (mean {com_fir:.1f}y)")
    axc2.plot(lags_k, xc_p, color="#1f77b4", ls="--", lw=1.6, label=f"5-yr xcorr r(τ) (peak {pl['lag_30S'][0]}y)")
    axs[2].axvline(com_fir, color="#d95f02", ls=":", lw=1.0)
    axs[2].set_xlabel("Lag τ from 80–60°S to 30°S (yr)")
    axs[2].set_ylabel("Unforced FIR kernel h(τ) ≥ 0 (yr⁻¹)", color="#d95f02")
    axc2.set_ylabel("Unforced piControl xcorr r(τ)", color="#1f77b4")
    axs[2].set_xlim(0, K_fir)
    axs[2].set_ylim(0, float(np.max(h_fir) * 1.25))
    axs[2].set_title(f"c) Unforced 800-yr piControl lag (FIR R²={r2_fir:.2f})")
    h1, l1 = axs[2].get_legend_handles_labels()
    h2, l2 = axc2.get_legend_handles_labels()
    axs[2].legend(h1 + h2, l1 + l2, fontsize=6.7, loc="upper left", framealpha=0.92)
    axc2.grid(False)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig5_lag_separation.png"), dpi=160)
    plt.close(fig)

    print("Saved results_summary.json, summary_tables.txt, and 5 figures successfully.")


if __name__ == "__main__":
    main()
