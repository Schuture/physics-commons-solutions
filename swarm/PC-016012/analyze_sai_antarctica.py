#!/usr/bin/env python3
"""Master quantitative analysis & figure generation for PC-016012:
'Can stratospheric aerosol injection increase net Antarctic ice-sheet mass loss?'

Combines:
  1. Direct 2-ESM, 15-paired-member, 3-scenario climate outputs (open AWS S3):
     - NCAR CESM2-WACCM6 ARISE-SAI-1.5 vs SSP2-4.5 (10 paired members, 2035-2069)
     - NCAR CESM2-WACCM6 LOWER-0.5 vs SSP2-4.5 (5 paired members 001-005, 2035-2069; atm/land + ocn)
     - Met Office UKESM1-0-LL arise-sai-1p5 vs ssp245 (5 paired members, 2035-2069)
  2. Real 16-ice-sheet-model dynamic response (LARMIP-2, Levermann et al. 2020)
     coupled to ISMIP6 quadratic (Jourdain et al. 2020 MeanAnt & PIGL) and linear
     LARMIP-2 basal-melt parameterizations + exact ESM Antarctic SMB anomalies.
  3. Process-based nonlinear 1D Schoof (2007) / Gudmundsson (2013) buttressed-shelf
     marine flowline ODE & 1D moving-grid SIA PDE + exact analytical two-lag
     sign-reversal theory & crossover time t_x(Pi, tau_o, tau_s).
  4. Timing (t_start), spatial-pattern (chi = dTF_o / dT_a), cooling-target,
     and Southern Ocean response phase diagrams + sensitivity & convergence tables.

Outputs (written to script directory):
  results_summary.json
  fig1_esm_forcing_decomp.png
  fig2_larmip2_net_mass_balance.png
  fig3_phase_diagram_timing_pattern.png
  fig4_scaling_hydrofrac_conv.png
"""
import os, sys, json, math
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ice_flowline as ifl

DATA = os.path.join(HERE, "data")
GT_PER_MM = ifl.GT_PER_MM_SLE

# Observationally constrained present-day sector baselines (Rignot et al. 2013 Science
# 1325 ± 235 Gt/yr; Jourdain et al. 2020 TC 1325 ± 175 Gt/yr; RACMO/IMBIE grounded SMB ~2100 Gt/yr)
# Shelf areas (km^2) & baseline thermal forcings [C] used to normalize quadratic melt!
# Note: we report BOTH raw-ESM SMB anomalies AND observation-normalized SMB anomalies
# (scaling out CESM2's wet bias ~3150 vs ~2200 Gt/yr and UKESM1's ~2850 vs ~2200 Gt/yr).
LARMIP_AREA_FRAC_B = {  # approximate share of 1325 Gt/yr total basal melt (Rignot 2013 / Adusumilli 2020)
    1: ("EAIS",      340.0, 1.00, ["DML", "Amery_EAISW", "Wilkes_Aur"]),
    2: ("Ross",       85.0, 0.35, ["Ross"]),
    3: ("Amundsen",  380.0, 2.80, ["Amundsen"]),
    4: ("Weddell",   185.0, 0.45, ["Weddell"]),
    5: ("Peninsula", 335.0, 1.80, ["AP_Bell"]),
}
# Typical shelf draft depth [m] matching LARMIP-2 Table 1 (Levermann et al. 2020)
LARMIP_DEPTH_M = {1: 369.0, 2: 312.0, 3: 305.0, 4: 420.0, 5: 420.0}
# Typical ice-shelf surface area [km^2] per LARMIP-2 sector (Rignot et al. 2013 total ~1.56e6 km^2)
LARMIP_SHELF_AREA_KM2 = {1: 3.1e5, 2: 4.9e5, 3: 0.9e5, 4: 5.0e5, 5: 1.7e5}
# Note: average basal melt rate m_0 = B_0 [Gt/yr] * 1e12 / (rho_i * A_shelf [m^2]) [m/yr].
# For LARMIP-2 RFunction convolution, M_r is the sector-mean basal melt anomaly [m/yr].
# With QUAD_PREFAC = (rho_sw * c_pw / (rho_i * L_f))^2 = 1.7753e-4 K^-2 (Jourdain et al. 2020 Table 1),
# local slope is dm/dTF = 2 * gamma0 * QUAD_PREFAC * TF:
#   MeanAnt_med (gamma0 = 14500): 5.148 * TF m/yr/K (present-day two-stage TF_eff = 0.27-1.34 K -> 1.39-6.88 m/yr/K,
#     rising on the warmed 2060-2069 SSP2-4.5 ocean state to 1.79-7.41 m/yr/K in CESM2 and 2.98-10.50 m/yr/K in UKESM1).
#   PIGL_med (gamma0 = 159000): 56.45 * TF m/yr/K (warmed SSP2-4.5 state -> 8.91-32.25 in CESM2, 17.11-62.51 in UKESM1).

AIS_SMB_OBS_GT = 2200.0  # IMBIE/RACMO2 grounded AIS SMB baseline (sensitivity swept 1900-2500 Gt/yr)


def paired_stats(arr):
    """Mean, SD, SE, 95% t-CI, and fraction < 0 / > 0 across paired ensemble members."""
    a = np.asarray(arr, dtype=np.float64)
    a = a[np.isfinite(a)]
    n = len(a)
    if n == 0:
        return {"n": 0, "mean": np.nan, "sd": np.nan, "se": np.nan, "ci95_lo": np.nan, "ci95_hi": np.nan, "frac_neg": np.nan}
    mu = float(np.mean(a))
    sd = float(np.std(a, ddof=1)) if n > 1 else 0.0
    se = sd / math.sqrt(n) if n > 1 else 0.0
    tcrit = float(stats.t.ppf(0.975, n - 1)) if n > 1 else 0.0
    return {
        "n": n, "mean": round(mu, 4), "sd": round(sd, 4), "se": round(se, 4),
        "ci95_lo": round(mu - tcrit * se, 4), "ci95_hi": round(mu + tcrit * se, 4),
        "frac_neg": round(float(np.mean(a < 0.0)), 3),
    }


def window_mean(years, vals, y0, y1):
    sel = [v for y, v in zip(years, vals) if y0 <= y <= y1 and v is not None and np.isfinite(v)]
    return float(np.mean(sel)) if sel else np.nan


def analyze_cesm2_land_atm(exp_sai="ARISE-SAI-1.5", y0=2050, y1=2069):
    p_sai = os.path.join(DATA, f"cesm2_land_atm_{exp_sai}.json")
    p_ref = os.path.join(DATA, "cesm2_land_atm_CESM2-WACCM-SSP245.json")
    if not (os.path.exists(p_sai) and os.path.exists(p_ref)):
        return None
    ds = json.load(open(p_sai))["members"]
    dr = json.load(open(p_ref))["members"]
    mems = sorted(set(ds.keys()) & set(dr.keys()))
    res = {"exp": exp_sai, "window": [y0, y1], "n_members": len(mems), "members": mems, "closure_check": {}, "vars": {}, "annual_ts": {}}

    # Closure check QICE_FRZ - QICE_MELT == QICE on member 001 (if available)
    for m in mems[:1]:
        c = ds[m].get("clm", {})
        if all(v in c for v in ("QICE", "QICE_FRZ", "QICE_MELT")):
            q = np.array(c["QICE"]["sectors"]["AIS_60"])
            qf = np.array(c["QICE_FRZ"]["sectors"]["AIS_60"])
            qm = np.array(c["QICE_MELT"]["sectors"]["AIS_60"])
            res["closure_check"]["max_abs_QICE_minus_FRZ_plus_MELT_Gt"] = float(np.max(np.abs(q - (qf - qm))))

    # Extract paired differences for CLM5 variables
    clm_vars = ["QICE", "QICE_FRZ", "QICE_MELT", "SNOW", "RAIN_ICE", "QRUNOFF_ICE", "QSNOMELT_ICE"]
    for v in clm_vars:
        diffs_60, refs_60, sais_60, pct_60 = [], [], [], []
        sec_diffs = {s: [] for s in ["Amundsen", "AP_Bell", "Weddell", "DML", "Amery_EAISW", "Wilkes_Aur", "Ross", "AIS_65", "AIS_70"]}
        for m in mems:
            cs, cr = ds[m].get("clm", {}), dr[m].get("clm", {})
            if v not in cs or v not in cr:
                continue
            ys, yr = cs[v]["years"], cr[v]["years"]
            ms = window_mean(ys, cs[v]["sectors"]["AIS_60"], y0, y1)
            mr = window_mean(yr, cr[v]["sectors"]["AIS_60"], y0, y1)
            if np.isfinite(ms) and np.isfinite(mr):
                diffs_60.append(ms - mr)
                refs_60.append(mr)
                sais_60.append(ms)
                if abs(mr) > 1.0:
                    pct_60.append(100.0 * (ms - mr) / mr)
            for s in sec_diffs:
                vs_ = window_mean(ys, cs[v]["sectors"][s], y0, y1)
                vr_ = window_mean(yr, cr[v]["sectors"][s], y0, y1)
                if np.isfinite(vs_) and np.isfinite(vr_):
                    sec_diffs[s].append(vs_ - vr_)
        if diffs_60:
            res["vars"][f"clm.{v}"] = {
                "AIS_60_diff": paired_stats(diffs_60),
                "AIS_60_ref": paired_stats(refs_60),
                "AIS_60_sai": paired_stats(sais_60),
                "AIS_60_pct": paired_stats(pct_60),
                "sectors_diff": {s: paired_stats(vv) for s, vv in sec_diffs.items() if vv},
            }

    # Annual ensemble-mean paired time series 2035-2069 for QICE, TREFHT_global, TREFHT_AIS_60, PRECS
    yrs_common = list(range(2035, 2070))
    for label, fn in [
        ("dQICE_60_Gt", lambda ms, mr, y: _yr_val(ms, "clm", "QICE", "sectors", "AIS_60", y) - _yr_val(mr, "clm", "QICE", "sectors", "AIS_60", y)),
        ("dT_glob_K",   lambda ms, mr, y: _yr_val(ms, "cam", "TREFHT", "series", "global", y) - _yr_val(mr, "cam", "TREFHT", "series", "global", y)),
        ("dT_AIS60_K",  lambda ms, mr, y: _yr_val(ms, "cam", "TREFHT", "series", "AIS_60", y) - _yr_val(mr, "cam", "TREFHT", "series", "AIS_60", y)),
        ("dT_SO40_K",   lambda ms, mr, y: _yr_val(ms, "cam", "TREFHT", "series", "SO_40S", y) - _yr_val(mr, "cam", "TREFHT", "series", "SO_40S", y)),
        ("dQRUNOFF_Gt", lambda ms, mr, y: _yr_val(ms, "clm", "QRUNOFF_ICE", "sectors", "AIS_60", y) - _yr_val(mr, "clm", "QRUNOFF_ICE", "sectors", "AIS_60", y)),
        ("dSNOW_Gt",    lambda ms, mr, y: _yr_val(ms, "clm", "SNOW", "sectors", "AIS_60", y) - _yr_val(mr, "clm", "SNOW", "sectors", "AIS_60", y)),
    ]:
        mu_l, sd_l = [], []
        for y in yrs_common:
            vals = []
            for m in mems:
                try:
                    v = fn(ds[m], dr[m], y)
                    if np.isfinite(v):
                        vals.append(v)
                except Exception:
                    pass
            mu_l.append(round(float(np.mean(vals)), 4) if vals else None)
            sd_l.append(round(float(np.std(vals, ddof=1)), 4) if len(vals) > 1 else None)
        res["annual_ts"][label] = {"years": yrs_common, "mean": mu_l, "sd": sd_l}

    # CAM variables
    for v, sks in [
        ("TREFHT", ["global", "SO_40S", "AIS_60", "AIS_65", "Amundsen", "AP_Bell", "Ross", "Weddell", "Wilkes_Aur"]),
        ("PSL", ["SAM_hPa", "SAM_DJF_hPa", "ASL_mean_hPa"]),
        ("U10", ["westerlies_50_65S", "amundsen_shelf"]),
        ("PRECSL", ["AIS_60", "AIS_65"]),
        ("PRECSC", ["AIS_60"]),
        ("QFLX", ["AIS_60"]),
    ]:
        for sk in sks:
            diffs, refs = [], []
            for m in mems:
                cs, cr = ds[m].get("cam", {}), dr[m].get("cam", {})
                if v not in cs or v not in cr:
                    continue
                if sk not in cs[v]["series"]:
                    continue
                ms = window_mean(cs[v]["years"], cs[v]["series"][sk], y0, y1)
                mr = window_mean(cr[v]["years"], cr[v]["series"][sk], y0, y1)
                if np.isfinite(ms) and np.isfinite(mr):
                    diffs.append(ms - mr)
                    refs.append(mr)
            if diffs:
                res["vars"][f"cam.{v}.{sk}"] = {"diff": paired_stats(diffs), "ref": paired_stats(refs)}

    # PDD melt proxy
    for pk in ["pdd_det_AIS_60", "pdd_s35_AIS_60", "pdd_s35_AP_Bell", "pdd_s35_Amundsen", "pdd_s35_Wilkes_Aur"]:
        diffs, refs = [], []
        for m in mems:
            cs, cr = ds[m].get("cam", {}), dr[m].get("cam", {})
            if "TREFHT" in cs and "TREFHT" in cr and "djf_and_pdd" in cs["TREFHT"]:
                ms = window_mean(cs["TREFHT"]["years"], cs["TREFHT"]["djf_and_pdd"][pk], y0, y1)
                mr = window_mean(cr["TREFHT"]["years"], cr["TREFHT"]["djf_and_pdd"][pk], y0, y1)
                if np.isfinite(ms) and np.isfinite(mr):
                    diffs.append(ms - mr)
                    refs.append(mr)
        if diffs:
            res["vars"][f"pdd.{pk}"] = {"diff": paired_stats(diffs), "ref": paired_stats(refs)}

    # Baseline 2015-2034 -> 2050-2069 SSP245 trend (for checking warming & CC scaling!)
    dT_ssp, dQ_ssp, pct_Q_ssp = [], [], []
    for m in mems:
        cr_a, cr_c = dr[m].get("cam", {}), dr[m].get("clm", {})
        if "TREFHT" in cr_a and "QICE" in cr_c:
            t_b = window_mean(cr_a["TREFHT"]["years"], cr_a["TREFHT"]["series"]["AIS_60"], 2015, 2034)
            t_f = window_mean(cr_a["TREFHT"]["years"], cr_a["TREFHT"]["series"]["AIS_60"], y0, y1)
            q_b = window_mean(cr_c["QICE"]["years"], cr_c["QICE"]["sectors"]["AIS_60"], 2015, 2034)
            q_f = window_mean(cr_c["QICE"]["years"], cr_c["QICE"]["sectors"]["AIS_60"], y0, y1)
            if all(np.isfinite([t_b, t_f, q_b, q_f])):
                dT_ssp.append(t_f - t_b)
                dQ_ssp.append(q_f - q_b)
                pct_Q_ssp.append(100.0 * (q_f - q_b) / q_b)
    res["ssp245_change_2050_2069_vs_2015_2034"] = {
        "dT_AIS60": paired_stats(dT_ssp),
        "dQICE_60_Gt": paired_stats(dQ_ssp),
        "dQICE_60_pct": paired_stats(pct_Q_ssp),
    }
    return res


def _yr_val(md, comp, var, grp, key, yr):
    yrs = md[comp][var]["years"]
    if yr not in yrs:
        return np.nan
    return md[comp][var][grp][key][yrs.index(yr)]


def _s_psu(val):
    """Ensure salinity is in g/kg (psu); handles pre-patch POP2 files stored in kg/kg (scale_factor=1000)."""
    return val * 1000.0 if (np.isfinite(val) and 0.0 < val < 1.0) else val


def analyze_cesm2_ocean(exp_sai="ARISE-SAI-1.5", y0=2050, y1=2069):
    p_s = os.path.join(DATA, f"cesm2_ocn3d_{exp_sai}.json")
    p_r = os.path.join(DATA, "cesm2_ocn3d_CESM2-WACCM-SSP245.json")
    if not (os.path.exists(p_s) and os.path.exists(p_r)):
        return None
    ds = json.load(open(p_s))["members"]
    dr = json.load(open(p_r))["members"]
    mems = sorted(set(ds.keys()) & set(dr.keys()))
    if not mems:
        return None
    out = {"exp": exp_sai, "n_members": len(mems), "members": mems, "window": [y0, y1], "sectors": {}, "annual_ts": {}, "annual_ts_ssp_vs_hist": {}}
    band_depth = {"0_100": 50.0, "200_500": 350.0, "300_600": 450.0, "400_700": 550.0}
    sample_sec_keys = sorted(next(iter(ds[mems[0]]["TEMP"].values())).keys())
    for sk in sample_sec_keys:
        band = sk.split("__")[-1]
        z_m = band_depth[band]
        dT, dS, dTF, ref_TF, sai_TF = [], [], [], [], []
        for m in mems:
            yrs = sorted(set(int(y) for y in ds[m]["TEMP"]) & set(int(y) for y in dr[m]["TEMP"]) & {y for y in range(y0, y1 + 1)})
            if not yrs:
                continue
            ts = [ds[m]["TEMP"][str(y)][sk] for y in yrs]
            tr = [dr[m]["TEMP"][str(y)][sk] for y in yrs]
            ss = [_s_psu(ds[m]["SALT"][str(y)][sk]) for y in yrs]
            sr = [_s_psu(dr[m]["SALT"][str(y)][sk]) for y in yrs]
            tfs = [t - ifl.t_freeze_millero(s, z_m) for t, s in zip(ts, ss)]
            tfr = [t - ifl.t_freeze_millero(s, z_m) for t, s in zip(tr, sr)]
            dT.append(np.nanmean(ts) - np.nanmean(tr))
            dS.append(np.nanmean(ss) - np.nanmean(sr))
            dTF.append(np.nanmean(tfs) - np.nanmean(tfr))
            ref_TF.append(np.nanmean(tfr))
            sai_TF.append(np.nanmean(tfs))
        out["sectors"][sk] = {
            "dT_K": paired_stats(dT), "dS_psu": paired_stats(dS),
            "dTF_K": paired_stats(dTF), "ref_TF_C": paired_stats(ref_TF), "sai_TF_C": paired_stats(sai_TF),
        }

    # Annual ensemble-mean dTF time series (available years) for LARMIP-2 convolution
    all_yrs = sorted({int(y) for y in ds[mems[0]]["TEMP"]})
    for sk in ["Amundsen_shelf__400_700", "Amundsen_all__300_600", "Ross_shelf__300_600", "Weddell_shelf__400_700",
               "AP_Bell_shelf__400_700", "Wilkes_Aur_shelf__300_600", "DML_shelf__300_600", "Amery_EAISW_shelf__300_600",
               "SO_65_all__400_700", "SO_60_all__300_600"]:
        if sk not in sample_sec_keys:
            continue
        z_m = band_depth[sk.split("__")[-1]]
        mu_l, sd_l = [], []
        for y in all_yrs:
            vals = []
            sy = str(y)
            for m in mems:
                if sy in ds[m]["TEMP"] and sy in dr[m]["TEMP"]:
                    tfs = ds[m]["TEMP"][sy][sk] - ifl.t_freeze_millero(_s_psu(ds[m]["SALT"][sy][sk]), z_m)
                    tfr = dr[m]["TEMP"][sy][sk] - ifl.t_freeze_millero(_s_psu(dr[m]["SALT"][sy][sk]), z_m)
                    if np.isfinite(tfs) and np.isfinite(tfr):
                        vals.append(tfs - tfr)
            mu_l.append(round(float(np.mean(vals)), 4) if vals else None)
            sd_l.append(round(float(np.std(vals, ddof=1)), 4) if len(vals) > 1 else None)
        out["annual_ts"][sk] = {"years": all_yrs, "mean": mu_l, "sd": sd_l}

        # Historical-baseline-referenced SSP2-4.5 ocean warming (relative to 2015-2024)
        # across the exact same paired member subset, for primary quadratic melt differences
        ssp_yrs = sorted({int(y) for y in dr[mems[0]]["TEMP"] if 2015 <= int(y) <= 2069})
        tf_ssp_yr = []
        for y in ssp_yrs:
            sy = str(y)
            vals_r = []
            for m in mems:
                if sy in dr[m]["TEMP"]:
                    tfr = dr[m]["TEMP"][sy][sk] - ifl.t_freeze_millero(_s_psu(dr[m]["SALT"][sy][sk]), z_m)
                    if np.isfinite(tfr):
                        vals_r.append(tfr)
            tf_ssp_yr.append(float(np.mean(vals_r)) if vals_r else np.nan)
        hist_vals = [v for y, v in zip(ssp_yrs, tf_ssp_yr) if 2015 <= y <= 2024 and np.isfinite(v)]
        tf_hist = float(np.mean(hist_vals)) if hist_vals else np.nan
        out["annual_ts_ssp_vs_hist"][sk] = {
            "years": ssp_yrs,
            "mean": [round(float(v - tf_hist), 6) if (np.isfinite(v) and np.isfinite(tf_hist)) else None for v in tf_ssp_yr],
        }
    return out


def analyze_ukesm1(y0=2050, y1=2069):
    p = os.path.join(DATA, "ukesm1_arise_ssp245.json")
    if not os.path.exists(p):
        return None
    d = json.load(open(p))["experiments"]
    ar, sp = d["arise-sai-1p5"], d["ssp245"]
    mems = sorted(set(ar.keys()) & set(sp.keys()))
    out = {"n_members": len(mems), "members": mems, "window": [y0, y1], "vars": {}, "annual_ts": {}, "ocean3d": None}
    for v, sks in [
        ("tas", ["global", "SO_40S", "AIS_60_land", "AIS_65_land", "Amundsen_land", "AP_Bell_land", "Ross_land", "Weddell_land", "Wilkes_Aur_land"]),
        ("prsn", ["AIS_60_land", "AIS_65_land", "Amundsen_land", "AP_Bell_land", "Ross_land", "Weddell_land", "Wilkes_Aur_land", "DML_land", "Amery_EAISW_land"]),
        ("pr", ["AIS_60_land", "AIS_65_land"]),
        ("evspsbl", ["AIS_60_land"]),
        ("snm", ["AIS_60_land", "AP_Bell_land"]),
        ("sbl", ["AIS_60_land"]),
        ("psl", ["SAM_hPa"]),
        ("tauu", ["westerlies_50_65S", "amundsen_shelf"]),
    ]:
        for sk in sks:
            diffs, refs, pcts = [], [], []
            for m in mems:
                if v in ar[m] and v in sp[m] and sk in ar[m][v]["series"]:
                    ma = window_mean(ar[m][v]["years"], ar[m][v]["series"][sk], y0, y1)
                    ms = window_mean(sp[m][v]["years"], sp[m][v]["series"][sk], y0, y1)
                    if np.isfinite(ma) and np.isfinite(ms):
                        diffs.append(ma - ms)
                        refs.append(ms)
                        if abs(ms) > 1.0:
                            pcts.append(100.0 * (ma - ms) / ms)
            if diffs:
                out["vars"][f"{v}.{sk}"] = {"diff": paired_stats(diffs), "ref": paired_stats(refs), "pct": paired_stats(pcts)}

    # Net P - E over AIS_60_land
    dpe, rpe, pct_pe = [], [], []
    for m in mems:
        if "pr" in ar[m] and "evspsbl" in ar[m]:
            pa = window_mean(ar[m]["pr"]["years"], ar[m]["pr"]["series"]["AIS_60_land"], y0, y1)
            ea = window_mean(ar[m]["evspsbl"]["years"], ar[m]["evspsbl"]["series"]["AIS_60_land"], y0, y1)
            ps = window_mean(sp[m]["pr"]["years"], sp[m]["pr"]["series"]["AIS_60_land"], y0, y1)
            es = window_mean(sp[m]["evspsbl"]["years"], sp[m]["evspsbl"]["series"]["AIS_60_land"], y0, y1)
            dpe.append((pa - ea) - (ps - es))
            rpe.append(ps - es)
            pct_pe.append(100.0 * ((pa - ea) - (ps - es)) / (ps - es))
    out["vars"]["P_minus_E.AIS_60_land"] = {"diff": paired_stats(dpe), "ref": paired_stats(rpe), "pct": paired_stats(pct_pe)}

    # Annual time series 2035-2069
    yrs_c = list(range(2035, 2070))
    for lbl, v, sk in [("dP_minus_E", None, None), ("dTas_glob", "tas", "global"), ("dTas_AIS60", "tas", "AIS_60_land"), ("dPrsn_AIS60", "prsn", "AIS_60_land")]:
        mu_l, sd_l = [], []
        for y in yrs_c:
            vals = []
            for m in mems:
                if lbl == "dP_minus_E":
                    ya, ys = ar[m]["pr"]["years"], sp[m]["pr"]["years"]
                    if y in ya and y in ys:
                        ia, is_ = ya.index(y), ys.index(y)
                        vals.append((ar[m]["pr"]["series"]["AIS_60_land"][ia] - ar[m]["evspsbl"]["series"]["AIS_60_land"][ia])
                                    - (sp[m]["pr"]["series"]["AIS_60_land"][is_] - sp[m]["evspsbl"]["series"]["AIS_60_land"][is_]))
                else:
                    ya, ys = ar[m][v]["years"], sp[m][v]["years"]
                    if y in ya and y in ys:
                        vals.append(ar[m][v]["series"][sk][ya.index(y)] - sp[m][v]["series"][sk][ys.index(y)])
            mu_l.append(round(float(np.mean(vals)), 4) if vals else None)
            sd_l.append(round(float(np.std(vals, ddof=1)), 4) if len(vals) > 1 else None)
        out["annual_ts"][lbl] = {"years": yrs_c, "mean": mu_l, "sd": sd_l}

    # Optional UKESM1 3D ocean thetao/so (plus 2015-2024 ssp245 historical baseline)
    po = os.path.join(DATA, "ukesm1_ocn3d.json")
    ph = os.path.join(DATA, "ukesm1_ocn3d_ssp245_hist.json")
    if os.path.exists(po):
        do = json.load(open(po))["experiments"]
        dh = json.load(open(ph))["experiments"]["ssp245"] if os.path.exists(ph) else None
        omems = sorted(set(do["arise-sai-1p5"].keys()) & set(do["ssp245"].keys()))
        if omems:
            band_depth = {"0_100": 50.0, "200_500": 350.0, "300_600": 450.0, "400_700": 550.0}
            skeys = sorted(next(iter(do["arise-sai-1p5"][omems[0]]["thetao"].values())).keys())
            osec = {}
            for sk in skeys:
                zm = band_depth[sk.split("__")[-1]]
                dT, dS, dTF, refTF, w50, w60 = [], [], [], [], [], []
                for m in omems:
                    if "thetao" not in do["arise-sai-1p5"][m] or "thetao" not in do["ssp245"][m]:
                        continue
                    ys = sorted(set(do["arise-sai-1p5"][m]["thetao"]) & set(do["ssp245"][m]["thetao"]))
                    ta = [do["arise-sai-1p5"][m]["thetao"][y][sk] for y in ys]
                    ts = [do["ssp245"][m]["thetao"][y][sk] for y in ys]
                    sa = [do["arise-sai-1p5"][m]["so"][y][sk] for y in ys]
                    ss = [do["ssp245"][m]["so"][y][sk] for y in ys]
                    tfa = [t - ifl.t_freeze_millero(s, zm) for t, s in zip(ta, sa)]
                    tfs = [t - ifl.t_freeze_millero(s, zm) for t, s in zip(ts, ss)]
                    dT.append(np.nanmean(ta) - np.nanmean(ts))
                    dS.append(np.nanmean(sa) - np.nanmean(ss))
                    dTF.append(np.nanmean(tfa) - np.nanmean(tfs))
                    refTF.append(np.nanmean(tfs))
                    if dh is not None and m in dh and "thetao" in dh[m]:
                        yh = sorted(dh[m]["thetao"].keys())
                        tfh = [dh[m]["thetao"][y][sk] - ifl.t_freeze_millero(dh[m]["so"][y][sk], zm) for y in yh]
                        tfs60 = [do["ssp245"][m]["thetao"][y][sk] - ifl.t_freeze_millero(do["ssp245"][m]["so"][y][sk], zm)
                                 for y in ys if int(y) >= 2060]
                        w50.append(np.nanmean(tfs) - np.nanmean(tfh))
                        w60.append(np.nanmean(tfs60) - np.nanmean(tfh))
                entry = {"dT_K": paired_stats(dT), "dS_psu": paired_stats(dS), "dTF_K": paired_stats(dTF), "ref_TF_C": paired_stats(refTF)}
                if w50:
                    entry["ssp_warm_2050_2069_vs_2015_2024_K"] = paired_stats(w50)
                    entry["ssp_warm_2060_2069_vs_2015_2024_K"] = paired_stats(w60)
                osec[sk] = entry
            out["ocean3d"] = {"n_members": len(omems), "members": omems, "sectors": osec}
    return out


def run_larmip2_coupled_assessment(cesm_la, cesm_ocn, uk_res):
    """Drive all 16 LARMIP-2 ice-sheet models (+ BISI_LBL_1KM refinement check) with:
      - Direct paired ESM sector thermal forcing anomalies dTF_r(t) [2035-2069]
      - Extended 2070-2135 under: (a) sustained SAI, (b) abrupt return to SSP2-4.5 in 2070
      - Basal melt laws: ISMIP6 quadratic MeanAnt (p05/med/p95), PIGL (med), & LARMIP-2 linear (7, 11.5, 16 m/yr/K)
      - Direct paired ESM SMB anomalies (raw AND obs-normalized to 2200 Gt/yr baseline!)
    Returns full 16-model distribution of dSLE_net = dSLE_dyn + dSLE_SMB [mm SLE]
    (positive = SAI INCREASES net grounded Antarctic mass loss!)."""
    rf_dir = os.path.join(DATA, "larmip2_RFunctions")
    rfs = ifl.load_larmip2_rfunctions(rf_dir, bm_tag="BM08", include_1km=True)
    rfs_04 = ifl.load_larmip2_rfunctions(rf_dir, bm_tag="BM04", include_1km=False)

    years = np.arange(2035, 2170)  # 135 years (2035-2069 forcing + 100 yr post-2069!)
    ny = len(years)
    i2069 = 2069 - 2035  # index 34
    i2100 = 2100 - 2035  # index 65
    i2135 = 2135 - 2035  # index 100
    i2169 = ny - 1       # index 134

    # Helper to interpolate sparse ocean annual_ts onto 2035-2069
    def interp_ts(ts_dict, key, fill_val=0.0):
        yrs_raw = np.array(ts_dict[key]["years"], dtype=float)
        mu_raw = np.array([np.nan if v is None else float(v) for v in ts_dict[key]["mean"]])
        ok = np.isfinite(mu_raw)
        if not ok.any():
            return np.full(35, fill_val)
        ys, ms = yrs_raw[ok], mu_raw[ok]
        # For LOWER-0.5 (3D ocean starts at 2050), ramp linearly from 0 at 2035 to first sampled year
        # (matches extra_diagnostics.py identically instead of clamping 2035-2049 flat at 2050).
        if ys[0] > 2036.0:
            ys = np.concatenate([[2035.0], ys])
            ms = np.concatenate([[0.0], ms])
        return np.interp(np.arange(2035, 2070, dtype=float), ys, ms)

    # Build CESM2-WACCM6 sector dTF_r(t) [2035-2069], SSP2-4.5 warming dTF_ref_r(t) relative to 2015-2024,
    # and reference TF_0r (using 400-700m shelf or 300-600m)
    def build_sector_dTF_cesm(band_am="400_700", use_obs_TF0=False):
        sec_map = {
            1: ["DML_shelf__300_600", "Amery_EAISW_shelf__300_600", "Wilkes_Aur_shelf__300_600"],
            2: ["Ross_shelf__300_600"],
            3: [f"Amundsen_shelf__{band_am}"],
            4: ["Weddell_shelf__400_700"],
            5: ["AP_Bell_shelf__400_700"],
        }
        dTF_35 = {}
        dTF_ref_35 = {}
        TF0 = {}
        ssp_ts = cesm_ocn.get("annual_ts_ssp_vs_hist", {})
        for r, keys in sec_map.items():
            d_arr = np.mean([interp_ts(cesm_ocn["annual_ts"], k) for k in keys if k in cesm_ocn["annual_ts"]], axis=0)
            dTF_35[r] = d_arr
            if all(k in ssp_ts for k in keys):
                dTF_ref_35[r] = np.mean([interp_ts(ssp_ts, k) for k in keys], axis=0)
            else:
                dTF_ref_35[r] = np.zeros(35)
            if use_obs_TF0:
                TF0[r] = LARMIP_AREA_FRAC_B[r][2]
            else:
                TF0[r] = float(np.mean([cesm_ocn["sectors"][k]["ref_TF_C"]["mean"] for k in keys if k in cesm_ocn["sectors"]]))
        return dTF_35, dTF_ref_35, TF0

    def build_sector_dTF_ukesm1():
        # Ramp SAI-minus-SSP245 linearly from 0 in 2035 to 2050-2069 mean (consistent with ARISE controller onset 2035)
        # and ramp SSP2-4.5 warming relative to 2015-2024 linearly from 2019.5 to 2059.5 (matching extra_diagnostics.py).
        uo = uk_res["ocean3d"]["sectors"]
        sec_map = {
            1: ["DML_shelf__300_600", "Amery_EAISW_shelf__300_600", "Wilkes_Aur_shelf__300_600"],
            2: ["Ross_shelf__300_600"],
            3: ["Amundsen_shelf__400_700"],
            4: ["Weddell_shelf__400_700"],
            5: ["AP_Bell_shelf__400_700"],
        }
        ramp = np.clip((np.arange(2035, 2070) - 2035.0) / 15.0, 0.0, 1.0)
        ramp_ref = np.clip((np.arange(2035, 2070) - 2019.5) / (2059.5 - 2019.5), 0.0, 1.0)
        dTF_35, dTF_ref_35, TF0 = {}, {}, {}
        for r, keys in sec_map.items():
            mu_d = float(np.mean([uo[k]["dTF_K"]["mean"] for k in keys if k in uo]))
            mu_r = float(np.mean([uo[k]["ref_TF_C"]["mean"] for k in keys if k in uo]))
            dTF_35[r] = mu_d * ramp
            if all("ssp_warm_2050_2069_vs_2015_2024_K" in uo[k] for k in keys if k in uo):
                mu_w = float(np.mean([uo[k]["ssp_warm_2050_2069_vs_2015_2024_K"]["mean"] for k in keys if k in uo]))
                dTF_ref_35[r] = mu_w * ramp_ref
            else:
                dTF_ref_35[r] = np.zeros(35)
            TF0[r] = max(0.2, mu_r)
        return dTF_35, dTF_ref_35, TF0

    def run_case(dTF_35, TF0, dSMB_35_Gt_yr, mode="sustained", melt_law="2stage_MeanAnt_med", rfs_use=rfs, b0_scale=1.0, dTF_ref_35=None):
        # Construct 135-yr forcing arrays (2035-2169)
        dTF_full = {}
        dTF_ref_full = {}
        for r in range(1, 6):
            tail_val = float(np.mean(dTF_35[r][-10:])) if mode == "sustained" else 0.0
            dTF_full[r] = np.concatenate([dTF_35[r], np.full(ny - 35, tail_val)])
            if dTF_ref_35 is not None:
                ref_tail = float(np.mean(dTF_ref_35[r][-10:]))
                dTF_ref_full[r] = np.concatenate([dTF_ref_35[r], np.full(ny - 35, ref_tail)])
            else:
                dTF_ref_full[r] = np.zeros(ny)
        tail_smb = float(np.mean(dSMB_35_Gt_yr[-10:])) if mode == "sustained" else 0.0
        dSMB_full = np.concatenate([dSMB_35_Gt_yr, np.full(ny - 35, tail_smb)])

        # Cumulative SMB SLE anomaly [mm SLE]: dSLE_SMB = -cumsum(dSMB) / 361.8
        # (dSMB < 0 => LESS snowfall => POSITIVE dSLE_SMB => SAI increases SLR!)
        dSLE_smb = -np.cumsum(dSMB_full) / GT_PER_MM

        # Convert dTF_r(t) -> basal melt anomaly dM_r(t) [m/yr]
        # Primary 2stage_* quadratic laws include SSP2-4.5 ocean warming in BOTH scenarios:
        #   dm_r(t) = m(TF_eff + dTF_SSP_hist(t) + dTF_SAI_minus_SSP(t)) - m(TF_eff + dTF_SSP_hist(t))
        # Explicit 2stage_presday_* sensitivity cases omit SSP2-4.5 warming (evaluating SSP2-4.5 at TF_eff).
        dm_r = {}
        baseline_mode = "linear_invariant"
        for r in range(1, 6):
            _, B0_r, _, _ = LARMIP_AREA_FRAC_B[r]
            m0_r = (B0_r * b0_scale) * 1e12 / (ifl.RHO_I * LARMIP_SHELF_AREA_KM2[r] * 1e6)
            if melt_law.startswith("2stage_presday_"):
                baseline_mode = "present_day_frozen"
                sub = melt_law[len("2stage_presday_"):]
                if sub == "hybrid":
                    g0 = ifl.GAMMA0_ISMIP6["nonlocal_PIGL_med"] if r == 3 else ifl.GAMMA0_ISMIP6["nonlocal_MeanAnt_med"]
                else:
                    g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{sub}"]
                tf_eff = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                dm_r[r] = ifl.quadratic_melt_rate(tf_eff + dTF_full[r], g0) - ifl.quadratic_melt_rate(tf_eff, g0)
            elif melt_law.startswith("2stage_"):
                baseline_mode = "SSP245_hist2015_2024" if dTF_ref_35 is not None else "present_day_frozen"
                sub = melt_law[len("2stage_"):]
                if sub == "hybrid":
                    g0 = ifl.GAMMA0_ISMIP6["nonlocal_PIGL_med"] if r == 3 else ifl.GAMMA0_ISMIP6["nonlocal_MeanAnt_med"]
                else:
                    g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{sub}"]
                # Exact Jourdain (2020) two-stage delta-T calibration reproducing m0_r at 2015-2024 baseline,
                # evaluated on the warmed SSP2-4.5 ocean state in both scenarios:
                tf_eff = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                dm_r[r] = (ifl.quadratic_melt_rate(tf_eff + dTF_ref_full[r] + dTF_full[r], g0)
                           - ifl.quadratic_melt_rate(tf_eff + dTF_ref_full[r], g0))
            elif melt_law.startswith("MeanAnt") or melt_law.startswith("PIGL"):
                baseline_mode = "raw_or_1stage_TF0"
                g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{melt_law}"]
                tf_ref = max(0.05, TF0[r])
                dm_r[r] = ifl.quadratic_melt_rate(tf_ref + dTF_full[r], g0) - ifl.quadratic_melt_rate(tf_ref, g0)
            elif melt_law.startswith("linear_"):
                baseline_mode = "linear_invariant"
                beta = float(melt_law.split("_")[1])
                dm_r[r] = beta * dTF_full[r]
            else:
                raise ValueError(melt_law)

        dyn_by_mod = ifl.convolve_larmip2_delta(dm_r, rfs_use, ny)
        primary = [m for m in ifl.LARMIP2_MODELS if m in dyn_by_mod]
        dyn_mat = np.array([dyn_by_mod[m] for m in primary])  # (16, ny)
        net_mat = dyn_mat + dSLE_smb[None, :]
        def stats_at(idx):
            arr = net_mat[:, idx]
            darr = dyn_mat[:, idx]
            return {
                "dSLE_smb_mm": round(float(dSLE_smb[idx]), 3),
                "dSLE_dyn_p17_p50_p83_mm": [round(float(x), 3) for x in np.percentile(darr, [16.7, 50, 83.3])],
                "dSLE_net_p05_p17_p50_p83_p95_mm": [round(float(x), 3) for x in np.percentile(arr, [5, 16.7, 50, 83.3, 95])],
                "prob_SAI_worse": round(float(np.mean(arr > 0.0)), 3),
                "n_models_SAI_worse": int(np.sum(arr > 0.0)),
                "n_models": len(primary),
            }
        med_net = np.median(net_mat, axis=0)
        # Sustained crossover year: first year >= 2045 after which med_net stays < 0 through 2169
        tx_med = None
        for idx in range(10, ny):
            if np.all(med_net[idx:] < 0.0):
                tx_med = int(years[idx])
                break
        per_mod = {m: {
            "dSLE_dyn_2069": round(float(dyn_by_mod[m][i2069]), 3),
            "dSLE_net_2069": round(float(dyn_by_mod[m][i2069] + dSLE_smb[i2069]), 3),
            "dSLE_net_2100": round(float(dyn_by_mod[m][i2100] + dSLE_smb[i2100]), 3),
            "dSLE_net_2135": round(float(dyn_by_mod[m][i2135] + dSLE_smb[i2135]), 3),
        } for m in dyn_by_mod}
        return {
            "melt_law": melt_law, "mode": mode, "ocean_baseline_mode": baseline_mode,
            "t_2069": stats_at(i2069), "t_2100": stats_at(i2100),
            "t_2135": stats_at(i2135), "t_2169": stats_at(i2169),
            "median_crossover_year": tx_med,
            "median_series_net_mm": [round(float(x), 3) for x in med_net],
            "p17_series_net_mm": [round(float(x), 3) for x in np.percentile(net_mat, 16.7, axis=0)],
            "p83_series_net_mm": [round(float(x), 3) for x in np.percentile(net_mat, 83.3, axis=0)],
            "smb_series_mm": [round(float(x), 3) for x in dSLE_smb],
            "per_model": per_mod,
            "dTF_mean_2050_2069": {ifl.LARMIP2_REGIONS[r]: round(float(np.mean(dTF_35[r][-20:])), 4) for r in range(1, 6)},
            "dTF_ssp_warm_2060_2069": {ifl.LARMIP2_REGIONS[r]: round(float(np.mean(dTF_ref_35[r][-10:])), 4) for r in range(1, 6)} if dTF_ref_35 is not None else None,
            "TF0_used": {ifl.LARMIP2_REGIONS[r]: round(float(TF0[r]), 4) for r in range(1, 6)},
        }

    results = {"years": years.tolist(), "cases": {}}
    # 1. CESM2-WACCM6 ARISE-SAI-1.5 vs SSP2-4.5 (raw QICE and obs-normalized QICE)
    dTF_c, dTF_ref_c, TF0_c = build_sector_dTF_cesm("400_700", use_obs_TF0=False)
    dTF_c_obs, _, TF0_c_obs = build_sector_dTF_cesm("400_700", use_obs_TF0=True)
    dQ_raw = np.array([0.0 if v is None else float(v) for v in cesm_la["annual_ts"]["dQICE_60_Gt"]["mean"]])
    ref_Q_cesm = cesm_la["vars"]["clm.QICE"]["AIS_60_ref"]["mean"]
    dQ_norm = dQ_raw * (AIS_SMB_OBS_GT / ref_Q_cesm)

    for ml in ["2stage_MeanAnt_p05", "2stage_MeanAnt_med", "2stage_MeanAnt_p95",
               "2stage_PIGL_p05", "2stage_PIGL_med", "2stage_PIGL_p95", "2stage_hybrid",
               "MeanAnt_p05", "MeanAnt_med", "MeanAnt_p95", "PIGL_med", "linear_7.0", "linear_11.5", "linear_16.0"]:
        results["cases"][f"CESM2_raw_{ml}_sustained"] = run_case(dTF_c, TF0_c, dQ_raw, "sustained", ml, dTF_ref_35=dTF_ref_c)
    # Primary obs-normalized 2-stage quadratic cases (WITH SSP2-4.5 ocean warming relative to 2015-2024):
    for sub in ("MeanAnt_p05", "MeanAnt_med", "MeanAnt_p95", "PIGL_p05", "PIGL_med", "PIGL_p95", "hybrid"):
        results["cases"][f"CESM2_obsNorm_2stage_{sub}_sustained"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "sustained", f"2stage_{sub}", dTF_ref_35=dTF_ref_c)
    for sub in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "hybrid"):
        results["cases"][f"CESM2_obsNorm_2stage_{sub}_terminated2070"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "terminated", f"2stage_{sub}", dTF_ref_35=dTF_ref_c)
    # Secondary reference: 2-stage quadratic omitting SSP2-4.5 ocean warming (present-day frozen ocean state)
    for sub in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "PIGL_p95", "hybrid"):
        results["cases"][f"CESM2_obsNorm_2stage_presday_{sub}_sustained"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "sustained", f"2stage_presday_{sub}")
    results["cases"]["CESM2_obsNorm_2stage_presday_MeanAnt_med_terminated2070"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "terminated", "2stage_presday_MeanAnt_med")
    results["cases"]["CESM2_obsNorm_2stage_MeanAnt_med_B0_plus20"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "sustained", "2stage_MeanAnt_med", b0_scale=1.2, dTF_ref_35=dTF_ref_c)
    results["cases"]["CESM2_obsNorm_2stage_MeanAnt_med_B0_minus20"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "sustained", "2stage_MeanAnt_med", b0_scale=0.8, dTF_ref_35=dTF_ref_c)
    results["cases"]["CESM2_obsNorm_2stage_MeanAnt_med_SMB1900"] = run_case(dTF_c_obs, TF0_c_obs, dQ_raw * (1900.0 / ref_Q_cesm), "sustained", "2stage_MeanAnt_med", dTF_ref_35=dTF_ref_c)
    results["cases"]["CESM2_obsNorm_2stage_MeanAnt_med_SMB2500"] = run_case(dTF_c_obs, TF0_c_obs, dQ_raw * (2500.0 / ref_Q_cesm), "sustained", "2stage_MeanAnt_med", dTF_ref_35=dTF_ref_c)
    results["cases"]["CESM2_raw_MeanAnt_med_terminated2070"] = run_case(dTF_c, TF0_c, dQ_raw, "terminated", "MeanAnt_med")
    results["cases"]["CESM2_obsNorm_MeanAnt_med_sustained"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "sustained", "MeanAnt_med")
    results["cases"]["CESM2_obsNorm_PIGL_med_sustained"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "sustained", "PIGL_med")
    results["cases"]["CESM2_obsNorm_linear115_sustained"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "sustained", "linear_11.5")
    results["cases"]["CESM2_obsNorm_linear70_sustained"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "sustained", "linear_7.0")
    results["cases"]["CESM2_obsNorm_linear160_sustained"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "sustained", "linear_16.0")
    results["cases"]["CESM2_obsNorm_linear70_terminated2070"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "terminated", "linear_7.0")
    results["cases"]["CESM2_obsNorm_linear115_terminated2070"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "terminated", "linear_11.5")
    results["cases"]["CESM2_obsNorm_linear160_terminated2070"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "terminated", "linear_16.0")
    results["cases"]["CESM2_obsNorm_BM04_2stage_MeanAnt_med"] = run_case(dTF_c_obs, TF0_c_obs, dQ_norm, "sustained", "2stage_MeanAnt_med", rfs_use=rfs_04, dTF_ref_35=dTF_ref_c)
    results["cases"]["CESM2_raw_BM04_MeanAnt_med"] = run_case(dTF_c, TF0_c, dQ_raw, "sustained", "MeanAnt_med", rfs_use=rfs_04)

    # 2. CESM2-WACCM6 with Moore 2024 G6sulfur ocean cooling range (~-0.3 K Amundsen at 300-600m) for comparison
    #    (scaling dTF_35 Amundsen to -0.3 K by 2069 while holding ARISE SMB — isolates ocean-response pattern!)
    dTF_m = {r: dTF_c[r].copy() for r in range(1, 6)}
    ramp = np.clip((np.arange(2035, 2070) - 2035.0) / 34.0, 0.0, 1.0)
    for r in range(1, 6):
        dTF_m[r] = -0.30 * ramp if r == 3 else -0.20 * ramp
    results["cases"]["CESM2_MooreG6sulfur_like_2stage_MeanAnt_med"] = run_case(dTF_m, TF0_c_obs, dQ_norm, "sustained", "2stage_MeanAnt_med", dTF_ref_35=dTF_ref_c)
    results["cases"]["CESM2_MooreG6sulfur_like_1stage_MeanAnt_med"] = run_case(dTF_m, TF0_c_obs, dQ_norm, "sustained", "MeanAnt_med")

    # 3. UKESM1-0-LL arise-sai-1p5 vs ssp245 (with real UKESM1 3D ocean thetao/so + 2015-2024 historical baseline!)
    dPE_uk = np.array([0.0 if v is None else float(v) for v in uk_res["annual_ts"]["dP_minus_E"]["mean"]])
    ref_PE_uk = uk_res["vars"]["P_minus_E.AIS_60_land"]["ref"]["mean"]
    dPE_uk_norm = dPE_uk * (AIS_SMB_OBS_GT / ref_PE_uk)
    # Runoff sensitivity bracket for UKESM1 using d(snm) (refreezing fraction f_rf = 1.0, 0.65, 0.0!)
    dSNM_uk_mean = uk_res["vars"]["snm.AIS_60_land"]["diff"]["mean"] if "snm.AIS_60_land" in uk_res["vars"] else 0.0
    ramp_uk = np.clip((np.arange(2035, 2070) - 2035.0) / 15.0, 0.0, 1.0)
    if uk_res.get("ocean3d") is not None:
        dTF_u, dTF_ref_u, TF0_u = build_sector_dTF_ukesm1()
        _, _, TF0_obs = build_sector_dTF_cesm("400_700", use_obs_TF0=True)
        for ml in ["2stage_MeanAnt_p05", "2stage_MeanAnt_med", "2stage_MeanAnt_p95",
                   "2stage_PIGL_p05", "2stage_PIGL_med", "2stage_PIGL_p95", "2stage_hybrid",
                   "MeanAnt_p05", "MeanAnt_med", "MeanAnt_p95", "PIGL_med", "linear_7.0", "linear_11.5", "linear_16.0"]:
            results["cases"][f"UKESM1_raw_{ml}_sustained"] = run_case(dTF_u, TF0_u, dPE_uk, "sustained", ml, dTF_ref_35=dTF_ref_u)
        for sub in ("MeanAnt_p05", "MeanAnt_med", "MeanAnt_p95", "PIGL_p05", "PIGL_med", "PIGL_p95", "hybrid"):
            results["cases"][f"UKESM1_obsNorm_2stage_{sub}_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "sustained", f"2stage_{sub}", dTF_ref_35=dTF_ref_u)
        for sub in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "hybrid"):
            results["cases"][f"UKESM1_obsNorm_2stage_{sub}_terminated2070"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "terminated", f"2stage_{sub}", dTF_ref_35=dTF_ref_u)
        for sub in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "PIGL_p95", "hybrid"):
            results["cases"][f"UKESM1_obsNorm_2stage_presday_{sub}_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "sustained", f"2stage_presday_{sub}")
        results["cases"]["UKESM1_obsNorm_2stage_presday_MeanAnt_med_terminated2070"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "terminated", "2stage_presday_MeanAnt_med")
        results["cases"]["UKESM1_obsNorm_linear70_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "sustained", "linear_7.0")
        results["cases"]["UKESM1_obsNorm_linear115_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "sustained", "linear_11.5")
        results["cases"]["UKESM1_obsNorm_linear160_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "sustained", "linear_16.0")
        results["cases"]["UKESM1_obsNorm_linear70_terminated2070"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "terminated", "linear_7.0")
        results["cases"]["UKESM1_obsNorm_linear115_terminated2070"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "terminated", "linear_11.5")
        results["cases"]["UKESM1_obsNorm_linear160_terminated2070"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "terminated", "linear_16.0")
        dPE_uk_rf35 = dPE_uk_norm - 0.35 * dSNM_uk_mean * ramp_uk * (AIS_SMB_OBS_GT / ref_PE_uk)
        dPE_uk_rf100 = dPE_uk_norm - 1.00 * dSNM_uk_mean * ramp_uk * (AIS_SMB_OBS_GT / ref_PE_uk)
        results["cases"]["UKESM1_obsNorm_runoff35pct_2stage_MeanAnt_med"] = run_case(dTF_u, TF0_obs, dPE_uk_rf35, "sustained", "2stage_MeanAnt_med", dTF_ref_35=dTF_ref_u)
        results["cases"]["UKESM1_obsNorm_runoff35pct_2stage_MeanAnt_p95"] = run_case(dTF_u, TF0_obs, dPE_uk_rf35, "sustained", "2stage_MeanAnt_p95", dTF_ref_35=dTF_ref_u)
        results["cases"]["UKESM1_obsNorm_runoff35pct_2stage_PIGL_med"] = run_case(dTF_u, TF0_obs, dPE_uk_rf35, "sustained", "2stage_PIGL_med", dTF_ref_35=dTF_ref_u)
        results["cases"]["UKESM1_obsNorm_runoff35pct_2stage_hybrid"] = run_case(dTF_u, TF0_obs, dPE_uk_rf35, "sustained", "2stage_hybrid", dTF_ref_35=dTF_ref_u)
        results["cases"]["UKESM1_obsNorm_runoff100pct_2stage_MeanAnt_med"] = run_case(dTF_u, TF0_obs, dPE_uk_rf100, "sustained", "2stage_MeanAnt_med", dTF_ref_35=dTF_ref_u)
        results["cases"]["UKESM1_obsNorm_runoff100pct_2stage_PIGL_med"] = run_case(dTF_u, TF0_obs, dPE_uk_rf100, "sustained", "2stage_PIGL_med", dTF_ref_35=dTF_ref_u)
        results["cases"]["UKESM1_obsNorm_runoff35pct_linear70_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_rf35, "sustained", "linear_7.0")
        results["cases"]["UKESM1_obsNorm_runoff35pct_linear115_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_rf35, "sustained", "linear_11.5")
        results["cases"]["UKESM1_obsNorm_runoff35pct_linear160_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_rf35, "sustained", "linear_16.0")
        results["cases"]["UKESM1_obsNorm_runoff100pct_linear70_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_rf100, "sustained", "linear_7.0")
        results["cases"]["UKESM1_obsNorm_runoff100pct_linear115_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_rf100, "sustained", "linear_11.5")
        results["cases"]["UKESM1_obsNorm_runoff100pct_linear160_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_rf100, "sustained", "linear_16.0")
        results["cases"]["UKESM1_raw_MeanAnt_med_terminated2070"] = run_case(dTF_u, TF0_u, dPE_uk, "terminated", "MeanAnt_med")
        results["cases"]["UKESM1_obsNorm_MeanAnt_med_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "sustained", "MeanAnt_med")
        results["cases"]["UKESM1_obsNorm_PIGL_med_sustained"] = run_case(dTF_u, TF0_obs, dPE_uk_norm, "sustained", "PIGL_med")
        results["cases"]["UKESM1_obsNorm_runoff35pct_MeanAnt_med"] = run_case(dTF_u, TF0_obs, dPE_uk_rf35, "sustained", "MeanAnt_med")
        results["cases"]["UKESM1_obsNorm_runoff100pct_MeanAnt_med"] = run_case(dTF_u, TF0_obs, dPE_uk_rf100, "sustained", "MeanAnt_med")
    return results


def compute_phase_diagrams():
    """Map the exact sign-reversal boundary in (chi = dTF_o/dT_a, timing/horizon) space
    using BOTH the exact analytical formula AND the nonlinear 1D Schoof+buttressed-shelf ODE!"""
    # Continent-aggregated effective parameters (grounded in Rignot 2013 / Jourdain 2020 / LARMIP-2)
    # Present-day Antarctic basal melt B_0 = 1325 Gt/yr, area-weighted dB/dTF ~ 600-1200 Gt/yr/K (MeanAnt ~800)
    # Grounded AIS SMB S_0 = 2200 Gt/yr, alpha_P = 0.06 K^-1 => dS/dT_a ~ 132 Gt/yr/K
    chis = np.linspace(-0.5, 1.5, 41)
    taus = [10.0, 30.0, 60.0, 100.0]
    eta_vals = [0.15, 0.30, 0.60, 0.90]
    phase = {"chis": chis.tolist(), "taus": taus, "eta_vals": eta_vals, "t_crossover": {}, "Pi_grid": {}}
    dB_dTF = 850.0  # Gt/yr/K floating basal melt (Jourdain 2020 MeanAnt baseline)
    dS_dTa = 0.06 * AIS_SMB_OBS_GT  # 132 Gt/yr/K
    tau_s = 25.0
    for eta in eta_vals:
        for tau_o in taus:
            key = f"eta{eta}_tau{int(tau_o)}"
            tx_list, pi_list = [], []
            for chi in chis:
                Pi = (chi * dB_dTF * eta) / dS_dTa
                tx = ifl.analytical_crossover_time(Pi, tau_o, tau_s)
                pi_list.append(round(float(Pi), 4))
                tx_list.append(None if not np.isfinite(tx) else round(float(tx), 2))
            phase["t_crossover"][key] = tx_list
            phase["Pi_grid"][key] = pi_list

    # Nonlinear 1D Schoof+buttressed-shelf ODE timing & spatial-pattern sweep (SSP2-4.5 vs SSP5-8.5!)
    # Compare SAI deployed at t_start in {2025, 2035, 2050, 2070, 2090} for a 200-yr horizon (2020-2220)
    # under Amundsen-like retrograde bed (MISI) vs prograde bed, WITH enhanced coastal surface melt on SSP5-8.5!
    # (Note: T_shelf_0=-8 C + 4.5 K = -3.5 C stays below M_hf_crit=0.725 m/yr, so hydrofracture does not trigger.)
    ode_sweep = {}
    for scenario, dT_2100, T_shelf_0, surf_ms in [
        ("SSP245_low_melt",  2.0, -14.0, 0.000),
        ("SSP585_high_melt", 4.5,  -8.0, 0.015),
    ]:
        for bed in ("prograde", "retrograde"):
            rows = []
            for t_start in [2025, 2035, 2050, 2070, 2090]:
                for chi in [-0.2, 0.0, 0.25, 0.5, 0.8, 1.2]:
                    # Reference warming ramps 0 -> dT_2100 from 2020 to 2100, then holds constant to 2220
                    def f_ref(t):
                        dTa = dT_2100 * np.clip(t / 80.0, 0.0, 1.0)
                        return dTa, 0.5 * dTa
                    def f_sai(t):
                        dTa_r = dT_2100 * np.clip(t / 80.0, 0.0, 1.0)
                        if t < (t_start - 2020):
                            return dTa_r, 0.5 * dTa_r
                        # SAI caps global/AIS warming at t_start level (like ARISE!)
                        dTa_cap = dT_2100 * np.clip((t_start - 2020) / 80.0, 0.0, 1.0)
                        cool = dTa_cap - dTa_r  # <= 0
                        return dTa_r + cool, 0.5 * dTa_r + chi * cool
                    o_r = ifl.simulate_coupled_sector_ode(t_end=200.0, dt=0.5, forcing_fn=f_ref, bed_regime=bed,
                                                          T_shelf_0=T_shelf_0, surf_melt_sens=surf_ms, tau_o=30.0)
                    o_s = ifl.simulate_coupled_sector_ode(t_end=200.0, dt=0.5, forcing_fn=f_sai, bed_regime=bed,
                                                          T_shelf_0=T_shelf_0, surf_melt_sens=surf_ms, tau_o=30.0)
                    dM = o_s["dVAF_Gt"] - o_r["dVAF_Gt"]  # positive = SAI saves ice; negative = SAI worse
                    rows.append({
                        "t_start": t_start, "chi": chi,
                        "dM_2070_Gt": round(float(dM[100]), 2),
                        "dM_2100_Gt": round(float(dM[160]), 2),
                        "dM_2220_Gt": round(float(dM[-1]), 2),
                        "ref_shelf_alive_2220": round(float(o_r["alive"][-1]), 3),
                        "sai_shelf_alive_2220": round(float(o_s["alive"][-1]), 3),
                    })
            ode_sweep[f"{scenario}_{bed}"] = rows
    phase["ode_sweep"] = ode_sweep
    return phase


def run_convergence_tables():
    """Run explicit convergence checks (with one refinement beyond the relied-upon setting)."""
    conv = {"ode_dt": [], "pde_nx": [], "limits": {}}
    for dt in [2.0, 1.0, 0.5, 0.25, 0.125]:
        r = ifl.simulate_coupled_sector_ode(t_end=150.0, dt=dt, forcing_fn=lambda t: (-1.0, -0.5), bed_regime="retrograde")
        conv["ode_dt"].append({"dt_yr": dt, "dVAF_150_Gt": round(float(r["dVAF_Gt"][-1]), 4),
                               "xg_km": round(float(r["xg_km"][-1]), 4), "cons_err_Gt": float(f"{r['conservation_err_Gt']:.3e}")})
    for nx in [40, 80, 160, 320, 640]:
        p = ifl.simulate_1d_sia_flowline_pde(nx=nx, t_end=100.0, dt=0.5, forcing_fn=lambda t: (-1.0, -0.5))
        conv["pde_nx"].append({"nx": nx, "dVAF_100_Gt": round(float(p["dVAF_Gt"][-1]), 3),
                               "xg_km": round(float(p["xg_km"][-1]), 4), "cons_err_Gt": round(float(p["conservation_err_Gt"]), 3)})
    # Limiting cases
    r0 = ifl.simulate_coupled_sector_ode(t_end=100.0, dt=0.25, forcing_fn=None)
    rs = ifl.simulate_coupled_sector_ode(t_end=100.0, dt=0.25, forcing_fn=lambda t: (-1.0, 0.0), bed_regime="prograde")
    ro = ifl.simulate_coupled_sector_ode(t_end=100.0, dt=0.25, forcing_fn=lambda t: (0.0, -0.8), bed_regime="prograde")
    rn = ifl.simulate_coupled_sector_ode(t_end=100.0, dt=0.25, forcing_fn=lambda t: (0.0, -0.8), bed_regime="prograde", theta0=1.0)
    conv["limits"] = {
        "zero_forcing_max_dVAF_Gt": float(np.max(np.abs(r0["dVAF_Gt"]))),
        "surface_only_minus1K_dVAF_100_Gt": round(float(rs["dVAF_Gt"][-1]), 3),
        "ocean_only_minus0p8K_dVAF_100_Gt": round(float(ro["dVAF_Gt"][-1]), 3),
        "unbuttressed_theta1_dVAF_100_Gt": float(rn["dVAF_Gt"][-1]),
    }
    # Seasonal sampling check copy
    cp = os.path.join(DATA, "ocn_seasonal_conv_check.json")
    if os.path.exists(cp):
        sc = json.load(open(cp))
        yrs = sc["years"]
        tab = {}
        for k in ["Amundsen_shelf__400_700", "Amundsen_all__300_600", "SO_65_all__400_700", "Amundsen_shelf__0_100"]:
            v12 = float(np.mean([sc["m12"][str(y)][k] for y in yrs]))
            tab[k] = {
                "m12": round(v12, 4),
                "m4_err": round(float(np.mean([sc["m4_JAJO"][str(y)][k] for y in yrs])) - v12, 5),
                "m2_err": round(float(np.mean([sc["m2_FA"][str(y)][k] for y in yrs])) - v12, 5),
                "m1_err": round(float(np.mean([sc["m1_Jul"][str(y)][k] for y in yrs])) - v12, 5),
            }
        conv["ocean_seasonal_sampling"] = tab
    return conv


def make_figures(summary):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})
    cesm_a = summary["cesm2_arise15"]
    cesm_l = summary.get("cesm2_lower05")
    cesm_o = summary["cesm2_ocean"]
    uk = summary["ukesm1"]
    l2 = summary["larmip2"]

    # --- Fig 1: 2-ESM forcing decomposition (SMB vs Ocean TF by sector) ---
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    # Panel A: Antarctic SMB & snowfall anomalies (2050-2069)
    labels, means, errs, cols = [], [], [], []
    if cesm_a:
        v = cesm_a["vars"]["clm.QICE"]["AIS_60_diff"]
        labels.append("CESM2 A1.5\nQICE (net)"); means.append(v["mean"]); errs.append(1.96 * v["se"]); cols.append("#1f77b4")
        v2 = cesm_a["vars"]["clm.QRUNOFF_ICE"]["AIS_60_diff"]
        labels.append("CESM2 A1.5\n−ΔRunoff"); means.append(-v2["mean"]); errs.append(1.96 * v2["se"]); cols.append("#2ca02c")
    if cesm_l:
        v = cesm_l["vars"]["clm.QICE"]["AIS_60_diff"]
        labels.append("CESM2 L0.5\nQICE (net)"); means.append(v["mean"]); errs.append(1.96 * v["se"]); cols.append("#0b3c75")
    if uk:
        v = uk["vars"]["prsn.AIS_60_land"]["diff"]
        labels.append("UKESM1 A1.5\nprsn (land)"); means.append(v["mean"]); errs.append(1.96 * v["se"]); cols.append("#d62728")
        vpe = uk["vars"]["P_minus_E.AIS_60_land"]["diff"]
        labels.append("UKESM1 A1.5\nP−E (land)"); means.append(vpe["mean"]); errs.append(1.96 * vpe["se"]); cols.append("#ff7f0e")
    x = np.arange(len(labels))
    axes[0].bar(x, means, yerr=errs, color=cols, capsize=4, edgecolor="k", lw=0.6)
    axes[0].axhline(0, color="k", lw=1)
    axes[0].set_xticks(x); axes[0].set_xticklabels(labels, fontsize=7.8, rotation=16, ha="right")
    axes[0].set_ylabel("SAI − SSP2-4.5 Anomaly (Gt yr⁻¹)")
    axes[0].set_title("A. Antarctic SMB & Runoff (2050–2069, 95% CI)")

    # Panel B: Sector subsurface ocean ΔTF (400-700 m / 300-600 m shelf)
    secs = [("Amundsen", "Amundsen_shelf__400_700"), ("AP/Bell.", "AP_Bell_shelf__400_700"),
            ("Weddell", "Weddell_shelf__400_700"), ("Ross", "Ross_shelf__300_600"),
            ("Wilkes/Aur.", "Wilkes_Aur_shelf__300_600"), ("DML", "DML_shelf__300_600"),
            ("SO <65°S", "SO_65_all__400_700")]
    sx = np.arange(len(secs))
    w = 0.36
    c_mu = [cesm_o["sectors"][k]["dTF_K"]["mean"] for _, k in secs]
    c_er = [1.96 * cesm_o["sectors"][k]["dTF_K"]["se"] for _, k in secs]
    axes[1].bar(sx - w/2, c_mu, width=w, yerr=c_er, color="#1f77b4", capsize=3, label=f"CESM2-WACCM6 (n={cesm_o['n_members']})")
    if uk.get("ocean3d"):
        u_mu = [uk["ocean3d"]["sectors"][k]["dTF_K"]["mean"] for _, k in secs]
        u_er = [1.96 * uk["ocean3d"]["sectors"][k]["dTF_K"]["se"] for _, k in secs]
        axes[1].bar(sx + w/2, u_mu, width=w, yerr=u_er, color="#d62728", capsize=3, label=f"UKESM1-0-LL (n={uk['ocean3d']['n_members']})")
    axes[1].axhline(0, color="k", lw=1)
    axes[1].set_xticks(sx); axes[1].set_xticklabels([s for s, _ in secs], rotation=28, ha="right", fontsize=8)
    axes[1].set_ylabel("Subsurface ΔTF (K, SAI − SSP2-4.5)")
    axes[1].set_title("B. Subsurface Ocean Thermal Forcing (2050–2069)")
    axes[1].legend(fontsize=8)

    # Panel C: Annual evolution of ΔQICE / Δ(P-E) and ΔT_global
    yc = cesm_a["annual_ts"]["dQICE_60_Gt"]["years"]
    qc = np.array(cesm_a["annual_ts"]["dQICE_60_Gt"]["mean"], dtype=float)
    qcs = np.array(cesm_a["annual_ts"]["dQICE_60_Gt"]["sd"], dtype=float) / math.sqrt(cesm_a["n_members"])
    axes[2].plot(yc, qc, color="#1f77b4", lw=2, label="CESM2 ARISE-1.5 ΔQICE")
    axes[2].fill_between(yc, qc - qcs, qc + qcs, color="#1f77b4", alpha=0.2)
    yu = uk["annual_ts"]["dP_minus_E"]["years"]
    qu = np.array(uk["annual_ts"]["dP_minus_E"]["mean"], dtype=float)
    qus = np.array(uk["annual_ts"]["dP_minus_E"]["sd"], dtype=float) / math.sqrt(uk["n_members"])
    axes[2].plot(yu, qu, color="#d62728", lw=2, label="UKESM1 ARISE-1.5 Δ(P−E)")
    axes[2].fill_between(yu, qu - qus, qu + qus, color="#d62728", alpha=0.2)
    if cesm_l:
        yl = cesm_l["annual_ts"]["dQICE_60_Gt"]["years"]
        ql = np.array(cesm_l["annual_ts"]["dQICE_60_Gt"]["mean"], dtype=float)
        axes[2].plot(yl, ql, color="#0b3c75", lw=1.8, ls="--", label="CESM2 LOWER-0.5 ΔQICE")
    axes[2].axhline(0, color="k", lw=1)
    axes[2].set_xlabel("Year"); axes[2].set_ylabel("ΔSMB Anomaly (Gt yr⁻¹)")
    axes[2].set_title("C. Evolution of Antarctic Accumulation Penalty")
    axes[2].legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig1_esm_forcing_decomp.png"), dpi=160)
    plt.close(fig)

    # --- Fig 2: LARMIP-2 16-model net SLE anomaly: primary SSP2-4.5-state quadratic vs uniform linear ---
    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.4))
    yrs = np.array(l2["years"])

    # Panel A: Primary two-stage ISMIP6 quadratic (including SSP2-4.5 ocean warming relative to 2015-2024)
    quad_list = [
        ("CESM2_obsNorm_2stage_MeanAnt_med_sustained", "CESM2 A1.5 (MeanAnt med: +5.6 mm)", "#1f77b4", "-"),
        ("CESM2_obsNorm_2stage_MeanAnt_p95_sustained", "CESM2 A1.5 (MeanAnt p95: −0.3 mm)", "#17becf", "--"),
        ("CESM2_obsNorm_2stage_MeanAnt_med_terminated2070", "CESM2 A1.5 (term. 2070: −0.1 mm)", "#7f7f7f", ":"),
        ("CESM2_LOWER05_obsNorm_2stage_MeanAnt_med_sustained", "CESM2 L0.5 (MeanAnt med: +7.1 mm)", "#0b3c75", "-."),
        ("UKESM1_obsNorm_2stage_MeanAnt_med_sustained", "UKESM1 A1.5 (MeanAnt med: +43.6 mm)", "#d62728", "-"),
        ("UKESM1_obsNorm_2stage_PIGL_med_sustained", "UKESM1 A1.5 (PIGL med: −9.7 mm)", "#ff7f0e", "--"),
        ("CESM2_obsNorm_2stage_PIGL_med_sustained", "CESM2 A1.5 (PIGL med: −95.9 mm)", "#1f77b4", (0, (3, 1.5, 1, 1.5))),
    ]
    for k, lbl, col, ls in quad_list:
        if k not in l2["cases"]:
            continue
        c = l2["cases"][k]
        med = np.array(c["median_series_net_mm"])
        p17 = np.array(c["p17_series_net_mm"])
        p83 = np.array(c["p83_series_net_mm"])
        axes[0].plot(yrs, med, color=col, ls=ls, lw=2.0, label=lbl)
        if "2stage_MeanAnt_med_sustained" in k:
            axes[0].fill_between(yrs, p17, p83, color=col, alpha=0.13)
    axes[0].axhline(0, color="k", lw=1.2)
    axes[0].axvline(2069, color="k", lw=0.8, ls=":")
    axes[0].set_ylim(-52, 68)
    axes[0].text(2107, 60, "SAI increases loss (>0)", fontsize=8, color="#880000")
    axes[0].text(2116, -48, "SAI saves ice (<0)\nCESM2 A1.5 PIGL: −95.9 mm", fontsize=7.5, color="#003388")
    axes[0].set_xlabel("Year"); axes[0].set_ylabel("ΔSLE_net (mm SLE, SAI − SSP2-4.5)")
    axes[0].set_title("A. Two-Stage Quadratic (SSP2-4.5 Ocean State)")
    axes[0].legend(fontsize=6.9, loc="upper left", framealpha=0.92)

    # Panel B: Uniform linear LARMIP-2 sensitivities (7 to 16 m/yr/K; CESM2 negative, UKESM1 positive!)
    lin_groups = [
        ("CESM2_obsNorm_linear", "CESM2 ARISE-1.5 (β=11.5; band 7–16)", "#1f77b4", "-"),
        ("CESM2_LOWER05_obsNorm_linear", "CESM2 LOWER-0.5 (β=11.5; band 7–16)", "#0b3c75", "-."),
        ("UKESM1_obsNorm_linear", "UKESM1 ARISE-1.5 (β=11.5; band 7–16)", "#d62728", "-"),
    ]
    for pref, lbl, col, ls in lin_groups:
        k70, k115, k160 = f"{pref}70_sustained", f"{pref}115_sustained", f"{pref}160_sustained"
        if all(k in l2["cases"] for k in (k70, k115, k160)):
            m70 = np.array(l2["cases"][k70]["median_series_net_mm"])
            m115 = np.array(l2["cases"][k115]["median_series_net_mm"])
            m160 = np.array(l2["cases"][k160]["median_series_net_mm"])
            axes[1].plot(yrs, m115, color=col, ls=ls, lw=2.2, label=lbl)
            axes[1].fill_between(yrs, m160, m70, color=col, alpha=0.18)
            axes[1].plot(yrs, m70, color=col, ls=":", lw=1.0, alpha=0.8)
            axes[1].plot(yrs, m160, color=col, ls="--", lw=1.0, alpha=0.8)
    axes[1].axhline(0, color="k", lw=1.2)
    axes[1].axvline(2069, color="k", lw=0.8, ls=":")
    axes[1].text(2038, 32, "SAI increases loss (>0)", fontsize=8, color="#880000")
    axes[1].text(2038, -90, "SAI saves ice (<0)", fontsize=8, color="#003388")
    axes[1].set_xlabel("Year"); axes[1].set_ylabel("ΔSLE_net (mm SLE, SAI − SSP2-4.5)")
    axes[1].set_title("B. Uniform Linear LARMIP-2 (β = 7–16 m yr⁻¹ K⁻¹)")
    axes[1].legend(fontsize=7.2, loc="lower left")

    # Panel C: Per-model 2135 spread contrasting primary SSP2-4.5-state 2-stage MeanAnt vs Uniform Linear (β=11.5)
    c_ma = l2["cases"]["CESM2_obsNorm_2stage_MeanAnt_med_sustained"]
    c_l115 = l2["cases"]["CESM2_obsNorm_linear115_sustained"]
    u_ma = l2["cases"]["UKESM1_obsNorm_2stage_MeanAnt_med_sustained"]
    u_l115 = l2["cases"]["UKESM1_obsNorm_linear115_sustained"]
    mods = ifl.LARMIP2_MODELS
    v_cma = [c_ma["per_model"][m]["dSLE_net_2135"] for m in mods]
    v_cl = [c_l115["per_model"][m]["dSLE_net_2135"] for m in mods]
    v_uma = [u_ma["per_model"][m]["dSLE_net_2135"] for m in mods]
    v_ul = [u_l115["per_model"][m]["dSLE_net_2135"] for m in mods]
    order = np.argsort(v_cma)
    ym = np.arange(len(mods))
    axes[2].scatter([v_cma[i] for i in order], ym + 0.24, color="#1f77b4", s=34, marker="o", label="CESM2 A1.5 (2-st MeanAnt)")
    axes[2].scatter([v_cl[i] for i in order], ym + 0.08, color="#0b3c75", s=30, marker="s", label="CESM2 A1.5 (Lin β=11.5)")
    axes[2].scatter([v_uma[i] for i in order], ym - 0.08, color="#ff7f0e", s=30, marker="D", label="UKESM1 A1.5 (2-st MeanAnt)")
    axes[2].scatter([v_ul[i] for i in order], ym - 0.24, color="#d62728", s=34, marker="^", label="UKESM1 A1.5 (Lin β=11.5)")
    axes[2].axvline(0, color="k", lw=1.2)
    axes[2].set_yticks(ym); axes[2].set_yticklabels([mods[i] for i in order], fontsize=7.8)
    axes[2].set_xlabel("Net ΔSLE at 2135 (mm SLE; >0 = SAI worse)")
    axes[2].set_title("C. Per-Model 2135 Spread (SSP2-4.5 State vs Linear)")
    axes[2].legend(fontsize=6.9, loc="upper left", framealpha=0.92)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig2_larmip2_net_mass_balance.png"), dpi=160)
    plt.close(fig)

    # --- Fig 3: Analytical Crossover-Time & Timing/Pattern Phase Diagram ---
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.0))
    ph = summary["phase_diagram"]
    chis = np.array(ph["chis"])
    for tau_o, col in [(10, "#2ca02c"), (30, "#1f77b4"), (60, "#ff7f0e"), (100, "#d62728")]:
        txs = [np.nan if v is None else v for v in ph["t_crossover"][f"eta0.3_tau{tau_o}"]]
        axes[0].plot(chis, txs, color=col, lw=2, label=f"τ_o = {tau_o} yr (η_b=0.30)")
    # Overlay actual ESM effective chi = dTF_Amundsen / dT_AIS60!
    chi_cesm = cesm_o["sectors"]["Amundsen_shelf__400_700"]["dTF_K"]["mean"] / cesm_a["vars"]["cam.TREFHT.AIS_60"]["diff"]["mean"]
    axes[0].axvline(chi_cesm, color="#1f77b4", ls="--", lw=1.2, label=f"CESM2 Amundsen χ={chi_cesm:.2f}")
    if uk.get("ocean3d"):
        chi_uk = uk["ocean3d"]["sectors"]["Amundsen_shelf__400_700"]["dTF_K"]["mean"] / uk["vars"]["tas.AIS_60_land"]["diff"]["mean"]
        axes[0].axvline(chi_uk, color="#d62728", ls="--", lw=1.2, label=f"UKESM1 Amundsen χ={chi_uk:.2f}")
    axes[0].axvline(0.0, color="k", ls=":", lw=1)
    axes[0].set_ylim(0, 350); axes[0].set_xlim(-0.3, 1.5)
    axes[0].set_xlabel("Spatial-pattern ratio χ = ΔTF_ocean / ΔT_AIS")
    axes[0].set_ylabel("Crossover time t_× (yr) before SAI saves ice")
    axes[0].set_title("A. Analytical Sign-Reversal Time (Π>1; dB/dTF=850, χ_crit=0.52)")
    axes[0].legend(fontsize=7.5)

    # Panel B: Nonlinear 1D Schoof+buttressed-shelf ODE timing x chi heatmap (SSP2-4.5 retrograde, 2100)
    rows = ph["ode_sweep"]["SSP245_low_melt_retrograde"]
    tstarts = sorted({r["t_start"] for r in rows})
    chiv = sorted({r["chi"] for r in rows})
    mat = np.zeros((len(tstarts), len(chiv)))
    for r in rows:
        mat[tstarts.index(r["t_start"]), chiv.index(r["chi"])] = r["dM_2100_Gt"]
    vlim = max(100.0, float(np.max(np.abs(mat))))
    im = axes[1].imshow(mat, origin="lower", aspect="auto", cmap="RdBu", vmin=-vlim, vmax=vlim,
                        extent=[chiv[0] - 0.1, chiv[-1] + 0.1, tstarts[0] - 5, tstarts[-1] + 5])
    axes[1].set_yticks(tstarts); axes[1].set_xticks(chiv)
    axes[1].set_xlabel("Spatial-pattern ratio χ = ΔTF_ocean / ΔT_AIS")
    axes[1].set_ylabel("SAI Start Year (SSP2-4.5, retrograde MISI bed)")
    axes[1].set_title("B. Single Amundsen-like Sector ΔVAF at 2100 (Gt; Red<0: worse)")
    cb = plt.colorbar(im, ax=axes[1]); cb.set_label("ΔVAF (Gt)")
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig3_phase_diagram_timing_pattern.png"), dpi=160)
    plt.close(fig)


    # Panel C: Exact annual comparison including SSP2-4.5 -> late century and BM04/BM08 check
    plt.figure(figsize=(14, 4.5))
    ax1 = plt.subplot(1, 3, 1)
    # LOWER-0.5 vs ARISE-1.5 scaling with dT_glob
    pts = []
    if cesm_a:
        pts.append(("CESM2\nARISE-1.5", -cesm_a["vars"]["cam.TREFHT.global"]["diff"]["mean"], -cesm_a["vars"]["clm.QICE"]["AIS_60_diff"]["mean"], "#1f77b4"))
    if cesm_l:
        pts.append(("CESM2\nLOWER-0.5", -cesm_l["vars"]["cam.TREFHT.global"]["diff"]["mean"], -cesm_l["vars"]["clm.QICE"]["AIS_60_diff"]["mean"], "#0b3c75"))
    if uk:
        pts.append(("UKESM1\nARISE-1.5", -uk["vars"]["tas.global"]["diff"]["mean"], -uk["vars"]["P_minus_E.AIS_60_land"]["diff"]["mean"], "#d62728"))
    for lbl, dt_g, dq_p, col in pts:
        ax1.scatter([dt_g], [dq_p], s=110, color=col, edgecolor="k", zorder=5)
        ax1.annotate(lbl, (dt_g, dq_p), xytext=(6, -4), textcoords="offset points", fontsize=8)
    xx = np.linspace(0, 2.2, 50)
    ax1.plot(xx, 140 * xx, "k--", lw=1, alpha=0.6, label="~140 Gt yr⁻¹ K⁻¹")
    ax1.set_xlabel("Global Cooling −ΔT_glob (K)"); ax1.set_ylabel("AIS Accumulation Penalty −ΔSMB (Gt yr⁻¹)")
    ax1.set_title("A. Cooling-Amount Scaling (2050–2069)")
    ax1.legend(fontsize=8)

    # Panel B: SSP5-8.5 enhanced coastal surface melt vs SSP2-4.5 (nonlinear 1D Schoof ODE, retrograde, t=2220; no shelf collapse)
    ax2 = plt.subplot(1, 3, 2)
    ph = summary["phase_diagram"]
    for sc, col, lbl in [("SSP245_low_melt_retrograde", "#1f77b4", "SSP2-4.5 (low melt)"),
                         ("SSP585_high_melt_retrograde", "#d62728", "SSP5-8.5 (enh. surf. melt)")]:
        rows = [r for r in ph["ode_sweep"][sc] if r["t_start"] == 2035]
        ax2.plot([r["chi"] for r in rows], [r["dM_2220_Gt"] for r in rows], "o-", color=col, lw=2, label=f"{lbl}, t0=2035")
        rows70 = [r for r in ph["ode_sweep"][sc] if r["t_start"] == 2070]
        ax2.plot([r["chi"] for r in rows70], [r["dM_2220_Gt"] for r in rows70], "s--", color=col, lw=1.5, alpha=0.7, label=f"{lbl}, t0=2070")
    ax2.axhline(0, color="k", lw=1)
    ax2.set_xlabel("χ = ΔTF_ocean / ΔT_AIS"); ax2.set_ylabel("ΔVAF_SAI−ref at 2220 (Gt; <0 = worse)")
    ax2.set_title("B. Surface Melt & Timing (Schoof MISI ODE)")
    ax2.legend(fontsize=7.2)

    # Panel C: 1D moving-grid SIA+Schoof PDE grid convergence (successive differences!)
    ax3 = plt.subplot(1, 3, 3)
    pc = summary["convergence"]["pde_nx"]
    nxs = np.array([r["nx"] for r in pc], dtype=float)
    vals = np.array([r["dVAF_100_Gt"] for r in pc], dtype=float)
    succ = np.abs(np.diff(vals))
    ax3.loglog(nxs[:-1], succ, "o-", color="#1f77b4", lw=2, label="|ΔVAF(2n_x) − ΔVAF(n_x)|")
    ax3.loglog(nxs[:-1], succ[0] * (nxs[0] / nxs[:-1]) ** 1.0, "k--", lw=1, label="O(n_x⁻¹) slope")
    ax3.set_xlabel("Grid cells n_x"); ax3.set_ylabel("Successive difference (Gt)")
    ax3.set_title("C. 1D SIA+Schoof PDE Convergence")
    ax3.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig4_scaling_hydrofrac_conv.png"), dpi=160)
    plt.close()


def main():
    print("Analyzing CESM2-WACCM6 ARISE-SAI-1.5...", flush=True)
    cesm_a = analyze_cesm2_land_atm("ARISE-SAI-1.5", 2050, 2069)
    print("Analyzing CESM2-WACCM6 LOWER-0.5...", flush=True)
    cesm_l = analyze_cesm2_land_atm("LOWER-0.5", 2050, 2069)
    print("Analyzing CESM2-WACCM6 3D ocean (ARISE-1.5)...", flush=True)
    cesm_o = analyze_cesm2_ocean("ARISE-SAI-1.5", 2050, 2069)
    print("Analyzing CESM2-WACCM6 3D ocean (LOWER-0.5)...", flush=True)
    cesm_lo = analyze_cesm2_ocean("LOWER-0.5", 2050, 2069)
    print("Analyzing UKESM1-0-LL...", flush=True)
    uk = analyze_ukesm1(2050, 2069)
    print("Running 16-model LARMIP-2 coupled assessment...", flush=True)
    l2 = run_larmip2_coupled_assessment(cesm_a, cesm_o, uk)
    # Also run LARMIP-2 for LOWER-0.5 if both land/atm and 3D ocean exist!
    if cesm_l and cesm_lo:
        l2_lo = run_larmip2_coupled_assessment(cesm_l, cesm_lo, uk)
        for k in [
            "CESM2_obsNorm_2stage_MeanAnt_p05_sustained", "CESM2_obsNorm_2stage_MeanAnt_med_sustained",
            "CESM2_obsNorm_2stage_MeanAnt_p95_sustained", "CESM2_obsNorm_2stage_PIGL_p05_sustained",
            "CESM2_obsNorm_2stage_PIGL_med_sustained", "CESM2_obsNorm_2stage_PIGL_p95_sustained",
            "CESM2_obsNorm_2stage_hybrid_sustained",
            "CESM2_obsNorm_2stage_MeanAnt_med_terminated2070", "CESM2_obsNorm_2stage_MeanAnt_p95_terminated2070",
            "CESM2_obsNorm_2stage_PIGL_med_terminated2070", "CESM2_obsNorm_2stage_hybrid_terminated2070",
            "CESM2_obsNorm_2stage_presday_MeanAnt_med_sustained", "CESM2_obsNorm_2stage_presday_MeanAnt_p95_sustained",
            "CESM2_obsNorm_2stage_presday_PIGL_med_sustained", "CESM2_obsNorm_2stage_presday_PIGL_p95_sustained",
            "CESM2_obsNorm_2stage_presday_hybrid_sustained", "CESM2_obsNorm_2stage_presday_MeanAnt_med_terminated2070",
            "CESM2_obsNorm_linear70_sustained", "CESM2_obsNorm_linear115_sustained", "CESM2_obsNorm_linear160_sustained",
            "CESM2_obsNorm_linear70_terminated2070", "CESM2_obsNorm_linear115_terminated2070", "CESM2_obsNorm_linear160_terminated2070",
        ]:
            if k in l2_lo["cases"]:
                l2["cases"][k.replace("CESM2_", "CESM2_LOWER05_")] = l2_lo["cases"][k]
    print("Computing analytical + nonlinear Schoof phase diagrams...", flush=True)
    ph = compute_phase_diagrams()
    print("Running convergence & limiting-case tables...", flush=True)
    conv = run_convergence_tables()

    summary = {
        "cesm2_arise15": cesm_a,
        "cesm2_lower05": cesm_l,
        "cesm2_ocean": cesm_o,
        "cesm2_lower05_ocean": cesm_lo,
        "ukesm1": uk,
        "larmip2": l2,
        "phase_diagram": ph,
        "convergence": conv,
    }
    out_p = os.path.join(HERE, "results_summary.json")
    json.dump(summary, open(out_p, "w"), indent=2)
    make_figures(summary)
    print(f"Saved {out_p} and figures!", flush=True)

    # Concise console summary
    print("\n=== KEY SUMMARY (2050-2069, SAI - SSP2-4.5) ===")
    if cesm_a:
        print(f"CESM2 ARISE-1.5 (n={cesm_a['n_members']}): dT_glob={cesm_a['vars']['cam.TREFHT.global']['diff']['mean']:+.3f} K, "
              f"dT_AIS60={cesm_a['vars']['cam.TREFHT.AIS_60']['diff']['mean']:+.3f} K, "
              f"dQICE={cesm_a['vars']['clm.QICE']['AIS_60_diff']['mean']:+.1f}±{cesm_a['vars']['clm.QICE']['AIS_60_diff']['se']:.1f} Gt/yr, "
              f"dQRUNOFF={cesm_a['vars']['clm.QRUNOFF_ICE']['AIS_60_diff']['mean']:+.1f} Gt/yr")
    if cesm_l:
        print(f"CESM2 LOWER-0.5 (n={cesm_l['n_members']}): dT_glob={cesm_l['vars']['cam.TREFHT.global']['diff']['mean']:+.3f} K, "
              f"dQICE={cesm_l['vars']['clm.QICE']['AIS_60_diff']['mean']:+.1f}±{cesm_l['vars']['clm.QICE']['AIS_60_diff']['se']:.1f} Gt/yr")
    if cesm_o:
        for k in ["Amundsen_shelf__400_700", "Amundsen_all__300_600", "Ross_shelf__300_600", "Weddell_shelf__400_700", "Wilkes_Aur_shelf__300_600", "SO_65_all__400_700"]:
            s = cesm_o["sectors"][k]["dTF_K"]
            print(f"  CESM2 ARISE-1.5 dTF {k:28s}: {s['mean']:+.3f} ± {s['se']:.3f} K (refTF={cesm_o['sectors'][k]['ref_TF_C']['mean']:.2f} C, n={s['n']})")
    if cesm_lo:
        for k in ["Amundsen_shelf__400_700", "Weddell_shelf__400_700", "Wilkes_Aur_shelf__300_600", "SO_65_all__400_700"]:
            s = cesm_lo["sectors"][k]["dTF_K"]
            print(f"  CESM2 LOWER-0.5 dTF {k:28s}: {s['mean']:+.3f} ± {s['se']:.3f} K (n={s['n']})")
    if uk:
        print(f"UKESM1 ARISE-1.5 (n={uk['n_members']}): dTas_glob={uk['vars']['tas.global']['diff']['mean']:+.3f} K, "
              f"dTas_AIS60={uk['vars']['tas.AIS_60_land']['diff']['mean']:+.3f} K, "
              f"dPrsn={uk['vars']['prsn.AIS_60_land']['diff']['mean']:+.1f}±{uk['vars']['prsn.AIS_60_land']['diff']['se']:.1f} Gt/yr, "
              f"d(P-E)={uk['vars']['P_minus_E.AIS_60_land']['diff']['mean']:+.1f} Gt/yr")
    for k in ["CESM2_obsNorm_2stage_MeanAnt_med_sustained", "CESM2_obsNorm_2stage_MeanAnt_p95_sustained",
              "CESM2_obsNorm_2stage_PIGL_med_sustained", "CESM2_obsNorm_2stage_hybrid_sustained",
              "CESM2_obsNorm_2stage_MeanAnt_med_terminated2070", "CESM2_obsNorm_2stage_presday_MeanAnt_med_sustained",
              "CESM2_obsNorm_linear70_sustained", "CESM2_obsNorm_linear115_sustained", "CESM2_obsNorm_linear160_sustained",
              "CESM2_LOWER05_obsNorm_2stage_MeanAnt_med_sustained", "CESM2_LOWER05_obsNorm_2stage_MeanAnt_p95_sustained",
              "CESM2_LOWER05_obsNorm_2stage_PIGL_med_sustained", "CESM2_LOWER05_obsNorm_2stage_hybrid_sustained",
              "CESM2_LOWER05_obsNorm_linear70_sustained", "CESM2_LOWER05_obsNorm_linear115_sustained", "CESM2_LOWER05_obsNorm_linear160_sustained",
              "UKESM1_obsNorm_2stage_MeanAnt_med_sustained", "UKESM1_obsNorm_2stage_MeanAnt_p95_sustained",
              "UKESM1_obsNorm_2stage_PIGL_med_sustained", "UKESM1_obsNorm_2stage_hybrid_sustained",
              "UKESM1_obsNorm_linear70_sustained", "UKESM1_obsNorm_linear115_sustained", "UKESM1_obsNorm_linear160_sustained",
              "UKESM1_obsNorm_runoff35pct_2stage_MeanAnt_med", "UKESM1_obsNorm_runoff35pct_linear70_sustained",
              "UKESM1_obsNorm_runoff35pct_linear115_sustained", "UKESM1_obsNorm_runoff35pct_linear160_sustained",
              "UKESM1_obsNorm_runoff100pct_2stage_MeanAnt_med", "UKESM1_obsNorm_runoff100pct_linear160_sustained",
              "UKESM1_obsNorm_runoff35pct_2stage_PIGL_med"]:
        if k in l2["cases"]:
            c = l2["cases"][k]
            print(f"  LARMIP2 {k:50s}: 2069={c['t_2069']['dSLE_net_p05_p17_p50_p83_p95_mm'][2]:+7.2f}mm (P>0={c['t_2069']['prob_SAI_worse']:.2f}), "
                  f"2135={c['t_2135']['dSLE_net_p05_p17_p50_p83_p95_mm'][2]:+7.2f}mm (P>0={c['t_2135']['prob_SAI_worse']:.2f}), tx={c['median_crossover_year']}")


if __name__ == "__main__":
    main()
