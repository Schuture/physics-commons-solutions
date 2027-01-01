#!/usr/bin/env python3
"""
Master Statistical & Physical Attribution Engine for PC-014658:
"Causes of the satellite-era model-observation gap in Earth's energy imbalance"

100% offline, deterministic reproduction directly from the compact verified bundles in data/.
"""
import os, json, time
import numpy as np
import pandas as pd
from scipy import stats

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES  = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)

MODEL_FAMILY = {
    "ACCESS-CM2":       "Hadley-UM",
    "ACCESS-ESM1-5":    "Hadley-UM",
    "HadGEM3-GC31-LL":  "Hadley-UM",
    "HadGEM3-GC31-MM":  "Hadley-UM",
    "UKESM1-0-LL":      "Hadley-UM",
    "KACE-1-0-G":       "Hadley-UM",
    "CESM2":            "NCAR-CAM",
    "CESM2-WACCM":      "NCAR-CAM",
    "NorESM2-LM":       "NCAR-CAM",
    "NorCPM1":          "NCAR-CAM",
    "TaiESM1":          "NCAR-CAM",
    "SAM0-UNICON":      "NCAR-CAM",
    "CanESM5":          "CCCma",
    "CanESM5-CanOE":    "CCCma",
    "GFDL-CM4":         "GFDL",
    "GFDL-AM4":         "GFDL",
    "GFDL-ESM4":        "GFDL",
    "GISS-E2-1-G":      "NASA-GISS",
    "GISS-E2-2-G":      "NASA-GISS",
    "IPSL-CM6A-LR":     "IPSL",
    "CNRM-CM6-1":       "CNRM",
    "CNRM-CM6-1-HR":    "CNRM",
    "CNRM-ESM2-1":      "CNRM",
    "MIROC6":           "MIROC",
    "MIROC-ES2L":       "MIROC",
    "MPI-ESM1-2-LR":    "MPI-ECHAM",
    "MPI-ESM1-2-HR":    "MPI-ECHAM",
    "MPI-ESM-1-2-HAM":  "MPI-ECHAM",
    "AWI-CM-1-1-MR":    "MPI-ECHAM",
    "NESM3":            "MPI-ECHAM",
    "MRI-ESM2-0":       "MRI",
    "BCC-CSM2-MR":      "BCC",
    "BCC-ESM1":         "BCC",
    "CAMS-CSM1-0":      "CAMS",
    "FGOALS-g3":        "CAS",
    "FGOALS-f3-L":      "CAS",
    "INM-CM4-8":        "INM",
    "INM-CM5-0":        "INM",
    "E3SM-1-0":         "E3SM",
}

VARS7 = ["N_all", "S_all", "L_all", "S_clr", "L_clr", "S_cre", "L_cre"]
ALL_REGS = ["GLB","NH","SH","TROP","NH_TROP","SH_TROP","NH_MID","SH_MID","ARCTIC","ANTARC","EPAC_SC","WPAC","NPAC","NATL","EASIA","SO"]

def deseasonalize(months, vals):
    out = vals.astype(np.float64).copy()
    for m in range(1, 13):
        idx = (months == m)
        if np.any(idx):
            out[idx] -= np.nanmean(out[idx])
    return out

def fast_slope_ym(y0, m0, vals, w_y0, w_m0, w_y1, w_m1):
    """O(N) slice + deseasonalized OLS trend (per decade) on consecutive monthly series."""
    n = len(vals)
    idx0 = (w_y0 - y0) * 12 + (w_m0 - m0)
    idx1 = (w_y1 - y0) * 12 + (w_m1 - m0) + 1
    if idx0 < 0 or idx1 > n or (idx1 - idx0) < 100:
        return None, 0
    v = vals[idx0:idx1].astype(np.float64)
    nt = len(v)
    m_seq = ((w_m0 - 1 + np.arange(nt)) % 12) + 1
    y_seq = w_y0 + ((w_m0 - 1 + np.arange(nt)) // 12)
    # Deseasonalize
    for m in range(1, 13):
        mm = (m_seq == m)
        if np.any(mm):
            v[mm] -= np.nanmean(v[mm])
    valid = np.isfinite(v)
    if valid.sum() < 100:
        return None, 0
    t_dec = (y_seq[valid] + (m_seq[valid] - 0.5) / 12.0) / 10.0
    vv = v[valid]
    tc = t_dec - t_dec.mean()
    return float(np.dot(tc, vv - vv.mean()) / np.dot(tc, tc)), int(valid.sum())

def ols_trend_stats(t_dec, y, nw_lag=None, compute_ts=True):
    m = np.isfinite(t_dec) & np.isfinite(y)
    t = t_dec[m]; y = y[m]
    n = len(t)
    if n < 12:
        return {k: np.nan for k in ["slope", "se_ols", "se_nw", "se_ar1", "r1", "n_eff", "slope_gls", "slope_ts", "n"]}
    tc = t - t.mean(); yc = y - y.mean()
    Sxx = np.dot(tc, tc)
    slope = np.dot(tc, yc) / Sxx
    resid = yc - slope * tc
    se_ols = np.sqrt((np.dot(resid, resid) / (n - 2)) / Sxx)

    r1 = float(np.corrcoef(resid[:-1], resid[1:])[0, 1]) if n > 3 else 0.0
    r1_pos = max(0.0, min(0.95, r1))
    n_eff = max(3.0, n * (1.0 - r1_pos) / (1.0 + r1_pos))
    se_ar1 = np.sqrt((np.dot(resid, resid) / (n_eff - 2.0)) / Sxx)

    L = nw_lag if nw_lag is not None else max(4, int(np.floor(4.0 * (n / 100.0) ** (2.0 / 9.0))))
    u = tc * resid
    gamma0 = np.dot(u, u)
    hac = gamma0
    for l in range(1, min(L + 1, n - 1)):
        w = 1.0 - l / (L + 1.0)
        hac += 2.0 * w * np.dot(u[l:], u[:-l])
    se_nw = np.sqrt(max(hac * (n / (n - 2.0)), gamma0) / (Sxx ** 2))

    # Prais-Winsten GLS for AR(1)
    rho = np.clip(r1, -0.95, 0.95)
    sf = np.sqrt(1.0 - rho ** 2)
    t_pw = np.concatenate([[sf * t[0]], t[1:] - rho * t[:-1]])
    y_pw = np.concatenate([[sf * y[0]], y[1:] - rho * y[:-1]])
    X_pw = np.column_stack([np.concatenate([[sf], np.full(n - 1, 1.0 - rho)]), t_pw])
    slope_gls = float(np.linalg.lstsq(X_pw, y_pw, rcond=None)[0][1])

    slope_ts = float(stats.theilslopes(y, t)[0]) if compute_ts else np.nan
    return {
        "slope": float(slope), "se_ols": float(se_ols), "se_nw": float(se_nw),
        "se_ar1": float(se_ar1), "r1": r1, "n_eff": float(n_eff),
        "slope_gls": slope_gls, "slope_ts": slope_ts, "n": int(n)
    }

def block_bootstrap_trend(t_dec, y, block_len=12, n_boot=10000, seed=42):
    rng = np.random.default_rng(seed)
    n = len(t_dec)
    tc = t_dec - t_dec.mean(); Sxx = np.dot(tc, tc)
    slope_hat = np.dot(tc, y - y.mean()) / Sxx
    resid = (y - y.mean()) - slope_hat * tc
    nb = int(np.ceil(n / block_len))
    r_wrap = np.concatenate([resid, resid[:block_len]])
    starts = rng.integers(0, n, size=(n_boot, nb))
    idx = (starts[:, :, None] + np.arange(block_len)[None, None, :]).reshape(n_boot, nb * block_len)[:, :n]
    slopes = slope_hat + (r_wrap[idx] @ tc) / Sxx
    return {
        "mean": float(np.mean(slopes)), "se": float(np.std(slopes, ddof=1)),
        "ci025": float(np.percentile(slopes, 2.5)), "ci975": float(np.percentile(slopes, 97.5)),
    }

def compute_series_trend(df_sub, y0, y1, m0=1, m1=12, nw_lag=None):
    ym = df_sub["year"].values * 100 + df_sub["month"].values
    sel = (ym >= y0 * 100 + m0) & (ym <= y1 * 100 + m1)
    s = df_sub.iloc[np.where(sel)[0]].sort_values(["year", "month"])
    if len(s) < 24: return None
    yrs, mos, vals = s["year"].values, s["month"].values, s["val"].values.astype(np.float64)
    anom = deseasonalize(mos, vals)
    t_dec = (yrs + (mos - 0.5) / 12.0) / 10.0
    return ols_trend_stats(t_dec, anom, nw_lag=nw_lag)

def family_weighted_stats(df_models, val_col, model_col="model"):
    d = df_models[[model_col, val_col]].dropna().copy()
    d["family"] = d[model_col].map(lambda m: MODEL_FAMILY.get(m, m))
    n_mod = len(d)
    eq_mean = float(d[val_col].mean())
    eq_sd = float(d[val_col].std(ddof=1)) if n_mod > 1 else 0.0
    fam_means = d.groupby("family")[val_col].mean()
    n_fam = len(fam_means)
    fam_mean = float(fam_means.mean())
    fam_sd = float(fam_means.std(ddof=1)) if n_fam > 1 else 0.0
    fam_se = fam_sd / np.sqrt(n_fam) if n_fam > 1 else 0.0
    lofo = [float(fam_means.drop(f).mean()) for f in fam_means.index] if n_fam > 2 else [fam_mean]
    return {
        "n_models": int(n_mod), "n_families": int(n_fam),
        "eq_mean": eq_mean, "eq_sd": eq_sd,
        "fam_mean": fam_mean, "fam_sd": fam_sd, "fam_se": float(fam_se),
        "median": float(d[val_col].median()),
        "p10": float(d[val_col].quantile(0.10)), "p25": float(d[val_col].quantile(0.25)),
        "p75": float(d[val_col].quantile(0.75)), "p90": float(d[val_col].quantile(0.90)),
        "min": float(d[val_col].min()), "max": float(d[val_col].max()),
        "lofo_min": float(min(lofo)), "lofo_max": float(max(lofo)),
    }

def main():
    t0 = time.time()
    print("=== LOADING COMPACT BUNDLES ===")
    c421 = pd.read_csv(f"{DATA}/ceres_ebaf_4_2_1_regional_monthly.csv.gz")
    c420 = pd.read_csv(f"{DATA}/ceres_ebaf_4_2_regional_monthly.csv.gz")
    ersst = pd.read_csv(f"{DATA}/ersstv5_regional_monthly.csv.gz")
    erf_agg = pd.read_csv(f"{DATA}/igcc_ERF_best_aggregates.csv", index_col=0)
    erf_p05 = pd.read_csv(f"{DATA}/igcc_ERF_p05_aggregates.csv", index_col=0)
    erf_p95 = pd.read_csv(f"{DATA}/igcc_ERF_p95_aggregates.csv", index_col=0)
    zel = json.load(open(f"{DATA}/zelinka_cmip56_ecs_fbks.json")).get("CMIP6", {})
    gtemp = pd.read_csv(f"{DATA}/gistemp_monthly.csv", skiprows=1)
    gtemp_m = []
    for _, gr in gtemp.iterrows():
        yr_g = int(gr["Year"])
        for mi, mcol in enumerate(["Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"], 1):
            try: gtemp_m.append((yr_g, mi, float(gr[mcol])))
            except: pass
    df_gt = pd.DataFrame(gtemp_m, columns=["year", "month", "val"])

    b_cmip = np.load(f"{DATA}/cmip6_monthly_bundle.npz", allow_pickle=False)
    b_pic  = np.load(f"{DATA}/cmip6_picontrol_bundle.npz", allow_pickle=False)
    b_crk  = np.load(f"{DATA}/cmip6_clisccp_crk_bundle.npz", allow_pickle=False)
    b_maps = np.load(f"{DATA}/maps_5deg_trends_bundle.npz", allow_pickle=False)
    print(f"  Loaded all compact bundles in {time.time()-t0:.2f}s!")

    # =========================================================================
    # 1. OBSERVATIONAL CERES AUDIT (Ed4.2.1 vs Ed4.2, Method I vs II, 8 windows)
    # =========================================================================
    obs_windows = [
        ("2001_2014", 2001, 1, 2014, 12),
        ("2001_2019", 2001, 1, 2019, 12),
        ("2001_2022", 2001, 1, 2022, 12),
        ("2001_2024", 2001, 1, 2024, 12),
        ("2001_2025", 2001, 1, 2025, 9),
        ("2000_2025", 2000, 3, 2025, 9),
        ("2015_2024", 2015, 1, 2024, 12),
        ("2015_2025", 2015, 1, 2025, 9),
    ]
    obs_table = []
    for ed_name, cdf in [("Ed4.2.1", c421), ("Ed4.2", c420)]:
        for wname, y0, m0, y1, m1 in obs_windows:
            if ed_name == "Ed4.2" and y1 > 2022: continue
            for reg in (ALL_REGS if ed_name == "Ed4.2.1" else ["GLB", "NH", "SH", "TROP"]):
                for v in VARS7 + ["N_clr", "N_cre", "S_cre_M1", "L_cre_M1", "S_alb_k", "rsdt"]:
                    sub = cdf[(cdf.region == reg) & (cdf["var"] == v)]
                    if len(sub) == 0: continue
                    st = compute_series_trend(sub, y0, y1, m0, m1)
                    if st:
                        obs_table.append({"edition": ed_name, "window": wname, "region": reg, "var": v, **st})
    df_obs = pd.DataFrame(obs_table)
    df_obs.to_csv(f"{RES}/obs_ceres_trends.csv", index=False)

    # Exact closure check on CERES
    for wname in ["2001_2014", "2001_2024", "2001_2025"]:
        g = df_obs[(df_obs.edition == "Ed4.2.1") & (df_obs.window == wname) & (df_obs.region == "GLB")].set_index("var")["slope"]
        assert abs(g["N_all"] - (g["S_clr"] + g["S_cre"] + g["L_clr"] + g["L_cre"])) < 1e-10

    # Ed4.2.1 vs Ed4.2 & Method I vs II summary table (2001-2022 overlap)
    ed_cmp = []
    for v in VARS7 + ["S_cre_M1", "L_cre_M1"]:
        r1 = df_obs[(df_obs.edition=="Ed4.2.1") & (df_obs.window=="2001_2022") & (df_obs.region=="GLB") & (df_obs["var"]==v)].iloc[0]
        r2 = df_obs[(df_obs.edition=="Ed4.2") & (df_obs.window=="2001_2022") & (df_obs.region=="GLB") & (df_obs["var"]==v)].iloc[0]
        ed_cmp.append({"var": v, "ed421_ols": r1.slope, "ed421_nw_se": r1.se_nw, "ed421_gls": r1.slope_gls,
                       "ed421_ts": r1.slope_ts, "ed420_ols": r2.slope, "diff_421_minus_420": r1.slope - r2.slope})
    pd.DataFrame(ed_cmp).to_csv(f"{RES}/obs_ed421_vs_ed420_2001_2022.csv", index=False)

    # =========================================================================
    # 2. piControl DRIFT, INTERNAL VARIABILITY & EMPIRICAL EXCEEDANCE
    # =========================================================================
    p_vals = b_pic["vals"]; p_off = b_pic["offset"]; p_len = b_pic["length"]
    p_mod = b_pic["col_model"]; p_var = b_pic["col_var"]; p_reg = b_pic["col_region"]; p_m0 = b_pic["m0"]
    W_ALL = [10, 14, 19, 22, 24, 25]
    drift_rows, iv_rows = [], []
    pooled_slide = {(W, v): [] for W in W_ALL for v in VARS7}
    pooled_nonov = {(W, v): [] for W in W_ALL for v in VARS7}

    for i in range(len(p_mod)):
        mod, var, reg = str(p_mod[i]), str(p_var[i]), str(p_reg[i])
        n_mo = int(p_len[i])
        if n_mo < 1200: continue
        vals = p_vals[p_off[i]:p_off[i]+n_mo].astype(np.float64)
        mos = ((int(p_m0[i]) - 1 + np.arange(n_mo)) % 12) + 1
        anom = deseasonalize(mos, vals)
        t_dec = (np.arange(n_mo) + 0.5) / 120.0
        tc = t_dec - t_dec.mean()
        drift_sl = float(np.dot(tc, anom - anom.mean()) / np.dot(tc, tc))
        drift_rows.append({"model": mod, "var": var, "region": reg, "n_years": n_mo // 12, "drift_slope": drift_sl})
        detr = anom - drift_sl * tc
        for W_yr in W_ALL:
            Wm = W_yr * 12
            tw = (np.arange(Wm) + 0.5) / 120.0
            twc = tw - tw.mean(); Sxx_w = np.dot(twc, twc)
            # Vectorized sliding window every 12 months!
            starts = np.arange(0, n_mo - Wm + 1, 12)
            idx_mat = starts[:, None] + np.arange(Wm)[None, :]
            segs = detr[idx_mat]
            s_slide = ((segs - segs.mean(axis=1, keepdims=True)) @ twc) / Sxx_w
            s_nonov = s_slide[::W_yr]
            if reg == "GLB" and var in VARS7:
                pooled_slide[(W_yr, var)].extend(s_slide.tolist())
                pooled_nonov[(W_yr, var)].extend(s_nonov.tolist())
            conv = {}
            for Lyr in [100, 150, 200, 250]:
                if n_mo >= Lyr * 12:
                    k_max = (Lyr * 12 - Wm) // 12 + 1
                    conv[f"sd_{Lyr}y"] = float(np.std(s_slide[:k_max], ddof=1))
            iv_rows.append({
                "model": mod, "var": var, "region": reg, "W_yr": W_yr, "n_years": n_mo // 12,
                "n_slide": len(s_slide), "n_nonov": len(s_nonov),
                "sd_slide": float(np.std(s_slide, ddof=1)),
                "sd_nonov": float(np.std(s_nonov, ddof=1)) if len(s_nonov) > 1 else np.nan,
                "p05": float(np.percentile(s_slide, 5)), "p95": float(np.percentile(s_slide, 95)),
                **conv
            })
    df_drift = pd.DataFrame(drift_rows)
    df_iv = pd.DataFrame(iv_rows)
    df_drift.to_csv(f"{RES}/picontrol_drift.csv", index=False)
    df_iv.to_csv(f"{RES}/picontrol_internal_variability.csv", index=False)
    drift_map = {(r.model, r["var"], r.region): r.drift_slope for _, r in df_drift.iterrows()}

    # =========================================================================
    # 3. FAST CMIP6 TRENDS ACROSS ALL MODELS/EXPS/MEMBERS/REGIONS
    # =========================================================================
    c_vals = b_cmip["vals"]; c_off = b_cmip["offset"]; c_len = b_cmip["length"]
    c_y0 = b_cmip["y0"]; c_m0 = b_cmip["m0"]
    c_mod = b_cmip["col_model"]; c_exp = b_cmip["col_exp"]; c_mem = b_cmip["col_member"]
    c_var = b_cmip["col_var"]; c_reg = b_cmip["col_region"]

    cmip_trends = []
    for i in range(len(c_mod)):
        mod, exp, mem, var, reg = str(c_mod[i]), str(c_exp[i]), str(c_mem[i]), str(c_var[i]), str(c_reg[i])
        y0, m0, n_mo = int(c_y0[i]), int(c_m0[i]), int(c_len[i])
        vals = c_vals[c_off[i]:c_off[i]+n_mo]
        y_end = y0 + (m0 - 1 + n_mo - 1) // 12
        wins = [("2001_2014", 2001, 1, 2014, 12)]
        if y_end >= 2024:
            wins.extend([("2001_2019", 2001, 1, 2019, 12), ("2001_2022", 2001, 1, 2022, 12),
                         ("2001_2024", 2001, 1, 2024, 12), ("2015_2024", 2015, 1, 2024, 12)])
        if y_end >= 2025:
            wins.append(("2001_2025", 2001, 1, 2025, 9))
        dr = drift_map.get((mod, var, reg), 0.0) if exp in ("hist_ssp245", "hist_ssp370") else 0.0
        for wname, wy0, wm0, wy1, wm1 in wins:
            sl, n_sel = fast_slope_ym(y0, m0, vals, wy0, wm0, wy1, wm1)
            if sl is not None:
                cmip_trends.append({
                    "model": mod, "family": MODEL_FAMILY.get(mod, mod), "exp": exp, "member": mem,
                    "window": wname, "var": var, "region": reg, "n": n_sel,
                    "slope_raw": sl, "drift": dr, "slope": sl - dr
                })
    df_tr = pd.DataFrame(cmip_trends)
    df_mod = df_tr.groupby(["model", "family", "exp", "window", "var", "region"], as_index=False).agg(
        slope=("slope", "mean"), slope_raw=("slope_raw", "mean"), drift=("drift", "mean"),
        member_sd=("slope", "std"), n_members=("member", "count")
    )
    df_tr.to_csv(f"{RES}/cmip6_member_trends.csv.gz", index=False, compression="gzip")
    df_mod.to_csv(f"{RES}/cmip6_model_mean_trends.csv.gz", index=False, compression="gzip")
    print(f"  Computed {len(df_tr):,} member-trends -> {len(df_mod):,} model-mean trends in {time.time()-t0:.2f}s!")

    # =========================================================================
    # 4. BROAD COUPLED GAP BUDGET + EXACT EMPIRICAL piControl EXCEEDANCE + SSP370
    # =========================================================================
    gap_rows = []
    for wname in ["2001_2014", "2001_2019", "2001_2022", "2001_2024", "2001_2025", "2015_2024"]:
        for reg in ALL_REGS:
            for v in VARS7:
                obs_r = df_obs[(df_obs.edition == "Ed4.2.1") & (df_obs.window == wname) & (df_obs.region == reg) & (df_obs["var"] == v)]
                mod_s = df_mod[(df_mod.exp == "hist_ssp245") & (df_mod.window == wname) & (df_mod.region == reg) & (df_mod["var"] == v)]
                if len(obs_r) == 0 or len(mod_s) == 0: continue
                obs_val, obs_se = float(obs_r.iloc[0].slope), float(obs_r.iloc[0].se_nw)
                fs = family_weighted_stats(mod_s, "slope")
                fs_raw = family_weighted_stats(mod_s, "slope_raw")
                frac_below = float((mod_s["slope"] < obs_val).mean())
                W_MAP = {"2001_2014": 14, "2001_2019": 19, "2001_2022": 22,
                         "2001_2024": 24, "2001_2025": 25, "2015_2024": 10}
                W_ref = W_MAP[wname]
                iv_s = df_iv[(df_iv.W_yr == W_ref) & (df_iv.region == reg) & (df_iv["var"] == v)]
                sd_iv = float(iv_s.sd_slide.mean()) if len(iv_s) else np.nan
                gap_fam = obs_val - fs["fam_mean"]
                # Exact empirical exceedance probability in pooled piControl (for GLB)
                p_emp_slide = p_emp_nonov = np.nan
                if reg == "GLB" and (W_ref, v) in pooled_slide and len(pooled_slide[(W_ref, v)]):
                    arr_sl = np.array(pooled_slide[(W_ref, v)])
                    arr_no = np.array(pooled_nonov[(W_ref, v)])
                    p_emp_slide = float(np.mean(np.abs(arr_sl) >= abs(gap_fam)))
                    p_emp_nonov = float(np.mean(np.abs(arr_no) >= abs(gap_fam)))
                gap_rows.append({
                    "window": wname, "region": reg, "var": v,
                    "obs": obs_val, "obs_se_nw": obs_se,
                    "mod_fam": fs["fam_mean"], "mod_fam_se": fs["fam_se"], "mod_fam_sd": fs["fam_sd"],
                    "mod_eq": fs["eq_mean"], "mod_eq_sd": fs["eq_sd"], "mod_raw_fam": fs_raw["fam_mean"],
                    "gap_fam": gap_fam, "gap_eq": obs_val - fs["eq_mean"],
                    "lofo_gap_min": obs_val - fs["lofo_max"], "lofo_gap_max": obs_val - fs["lofo_min"],
                    "n_models": fs["n_models"], "n_families": fs["n_families"],
                    "frac_models_below_obs": frac_below, "sd_iv_pic": sd_iv,
                    "z_gap_vs_iv": gap_fam / sd_iv if (np.isfinite(sd_iv) and sd_iv > 0) else np.nan,
                    "p_emp_pic_slide_2s": p_emp_slide, "p_emp_pic_nonov_2s": p_emp_nonov,
                    "mod_p10": fs["p10"], "mod_p90": fs["p90"], "mod_min": fs["min"], "mod_max": fs["max"]
                })
    df_gap = pd.DataFrame(gap_rows)
    df_gap.to_csv(f"{RES}/coupled_gap_budget.csv", index=False)

    # Multi-member within-model SD vs piControl SD table
    sub_mm = df_tr[(df_tr.exp=="hist_ssp245") & (df_tr.window=="2001_2024") & (df_tr.region=="GLB")]
    mm_counts = sub_mm.groupby(["model", "var"]).size().unstack("var")
    multi_mods = mm_counts[mm_counts["N_all"] >= 3].index.tolist()
    iv_cmp = []
    for v in VARS7:
        ss = 0.0; dof = 0
        for m in multi_mods:
            vv = sub_mm[(sub_mm.model==m) & (sub_mm["var"]==v)]["slope"].values
            if len(vv) >= 2: ss += np.sum((vv - vv.mean())**2); dof += len(vv) - 1
        sv = df_iv[(df_iv.W_yr==24) & (df_iv.region=="GLB") & (df_iv["var"]==v)]
        dr_s = df_drift[(df_drift.region=="GLB") & (df_drift["var"]==v)]["drift_slope"]
        iv_cmp.append({
            "var": v, "n_multi_models": len(multi_mods), "dof_multi": dof,
            "sd_multi_mem": float(np.sqrt(ss / dof)),
            "sd_pic_slide": float(sv.sd_slide.mean()), "sd_pic_nonov": float(sv.sd_nonov.mean()),
            "sd_pic_100y": float(sv.sd_100y.mean()), "sd_pic_150y": float(sv.sd_150y.mean()),
            "sd_pic_200y": float(sv.sd_200y.mean()), "sd_pic_250y": float(sv.sd_250y.mean()),
            "n_pooled_slide": len(pooled_slide[(24, v)]), "n_pooled_nonov": len(pooled_nonov[(24, v)]),
            "drift_mean": float(dr_s.mean()), "drift_max_abs": float(dr_s.abs().max())
        })
    pd.DataFrame(iv_cmp).to_csv(f"{RES}/iv_validation_and_drift.csv", index=False)

    # SSP2-4.5 vs SSP3-7.0
    ssp_rows = []
    for wname in ["2001_2024", "2015_2024"]:
        m245 = set(df_mod[(df_mod.exp == "hist_ssp245") & (df_mod.window == wname)]["model"])
        m370 = set(df_mod[(df_mod.exp == "hist_ssp370") & (df_mod.window == wname)]["model"])
        common_ssp = sorted(m245 & m370)
        for v in VARS7:
            s2 = df_mod[(df_mod.exp == "hist_ssp245") & (df_mod.window == wname) & (df_mod.region == "GLB") & (df_mod["var"] == v) & (df_mod.model.isin(common_ssp))].set_index("model")["slope"]
            s3 = df_mod[(df_mod.exp == "hist_ssp370") & (df_mod.window == wname) & (df_mod.region == "GLB") & (df_mod["var"] == v) & (df_mod.model.isin(common_ssp))].set_index("model")["slope"]
            diff = (s2 - s3).dropna()
            ssp_rows.append({"window": wname, "var": v, "n_models": len(diff), "ssp245": float(s2.mean()), "ssp370": float(s3.mean()), "diff_245_minus_370": float(diff.mean()), "sd_diff": float(diff.std(ddof=1))})
    pd.DataFrame(ssp_rows).to_csv(f"{RES}/ssp245_vs_ssp370.csv", index=False)

    # =========================================================================
    # 5. EXACT 4-WAY CLOSURE (2001-2014)
    # =========================================================================
    m_hist14 = set(df_mod[(df_mod.exp == "hist_ssp245") & (df_mod.window == "2001_2014")]["model"])
    m_amip14 = set(df_mod[(df_mod.exp == "amip") & (df_mod.window == "2001_2014")]["model"])
    m_apif14 = set(df_mod[(df_mod.exp == "amip-piForcing") & (df_mod.window == "2001_2014")]["model"])
    m_rf14   = set(df_mod[(df_mod.exp == "piClim-histall") & (df_mod.window == "2001_2014")]["model"])
    ov_ca = sorted(m_hist14 & m_amip14)
    ov_ap = sorted(m_amip14 & m_apif14)
    ov_4way = sorted(m_hist14 & m_amip14 & m_apif14 & m_rf14)

    closure14_rows = []
    for reg in ["GLB", "NH", "SH", "TROP", "NH_MID", "SH_MID", "ARCTIC", "ANTARC", "EPAC_SC", "NPAC", "NATL", "EASIA", "SO"]:
        for v in VARS7:
            obs_v = float(df_obs[(df_obs.edition == "Ed4.2.1") & (df_obs.window == "2001_2014") & (df_obs.region == reg) & (df_obs["var"] == v)].iloc[0].slope)
            def get_m(exp_name, mods):
                return df_mod[(df_mod.exp == exp_name) & (df_mod.window == "2001_2014") & (df_mod.region == reg) & (df_mod["var"] == v) & (df_mod.model.isin(mods))].set_index("model")["slope"]
            paired_ca = pd.DataFrame({"hist": get_m("hist_ssp245", ov_ca), "amip": get_m("amip", ov_ca)}).dropna()
            paired_ca["sst_bias"] = paired_ca["amip"] - paired_ca["hist"]
            paired_ap = pd.DataFrame({"amip": get_m("amip", ov_ap), "apif": get_m("amip-piForcing", ov_ap)}).dropna()
            paired_ap["erf_amip_diff"] = paired_ap["amip"] - paired_ap["apif"]
            d4 = pd.DataFrame({
                "hist": get_m("hist_ssp245", ov_4way), "amip": get_m("amip", ov_4way),
                "apif": get_m("amip-piForcing", ov_4way), "rf_all": get_m("piClim-histall", ov_4way),
                "rf_aer": get_m("piClim-histaer", ov_4way), "rf_ghg": get_m("piClim-histghg", ov_4way),
                "rf_nat": get_m("piClim-histnat", ov_4way),
            })
            d4_core = d4[["hist", "amip", "apif", "rf_all"]].dropna()
            row = {
                "region": reg, "var": v, "obs_2001_2014": obs_v,
                "n_ca": len(paired_ca), "hist_ca": float(paired_ca["hist"].mean()), "amip_ca": float(paired_ca["amip"].mean()),
                "sst_bias_ca": float(paired_ca["sst_bias"].mean()), "sst_bias_ca_sd": float(paired_ca["sst_bias"].std(ddof=1)),
                "gap_coupled_ca": obs_v - float(paired_ca["hist"].mean()), "gap_amip_ca": obs_v - float(paired_ca["amip"].mean()),
                "n_ap": len(paired_ap),
                "amip_ap": float(paired_ap["amip"].mean()), "apif_ap": float(paired_ap["apif"].mean()),
                "erf_amip_diff_ap": float(paired_ap["erf_amip_diff"].mean()), "n_4way": len(d4_core),
            }
            if len(d4_core):
                for col in ["hist", "amip", "apif", "rf_all", "rf_aer", "rf_ghg", "rf_nat"]:
                    vc = d4[col].dropna()
                    row[f"c4_{col}"] = float(vc.mean()) if len(vc) else np.nan
                d4_sum = d4[["rf_all", "rf_aer", "rf_ghg", "rf_nat"]].dropna()
                row["c4_rf_sum_res"] = float((d4_sum["rf_all"] - (d4_sum["rf_aer"] + d4_sum["rf_ghg"] + d4_sum["rf_nat"])).mean()) if len(d4_sum) else np.nan
                row["c4_nonlin_res"] = float(((d4_core["amip"] - d4_core["apif"]) - d4_core["rf_all"]).mean())
            closure14_rows.append(row)
    pd.DataFrame(closure14_rows).to_csv(f"{RES}/closure_4way_2001_2014.csv", index=False)

    # =========================================================================
    # 6. EXACT 6-MODEL PAIRED RFMIP CLOSURE (2001-2024 & 2001-2025) + IGCC ERF
    # =========================================================================
    paired6 = ["CanESM5", "GFDL-CM4", "GISS-E2-1-G", "HadGEM3-GC31-LL", "IPSL-CM6A-LR", "MIROC6"]
    rf7 = paired6 + ["NorESM2-LM"]
    rf_rows, rf_pm_rows = [], []
    for wname in ["2001_2014", "2001_2019", "2001_2024", "2001_2025", "2015_2024"]:
        for reg in ALL_REGS:
            for v in VARS7:
                obs_r = df_obs[(df_obs.edition == "Ed4.2.1") & (df_obs.window == wname) & (df_obs.region == reg) & (df_obs["var"] == v)]
                obs_v = float(obs_r.iloc[0].slope) if len(obs_r) else np.nan
                def gm(exp_name, mlist):
                    return df_mod[(df_mod.exp == exp_name) & (df_mod.window == wname) & (df_mod.region == reg) & (df_mod["var"] == v) & (df_mod.model.isin(mlist))].set_index("model")["slope"]
                df_p6 = pd.DataFrame({
                    "coupled": gm("hist_ssp245", paired6),
                    "rf_all": gm("piClim-histall", paired6),
                    "rf_aer": gm("piClim-histaer", paired6),
                    "rf_ghg": gm("piClim-histghg", paired6),
                    "rf_nat": gm("piClim-histnat", paired6),
                })
                df_p6["fbk_coupled"] = df_p6["coupled"] - df_p6["rf_all"]
                df_p6["rf_sum_res"] = df_p6["rf_all"] - (df_p6["rf_aer"] + df_p6["rf_ghg"] + df_p6["rf_nat"])
                # Verify exact 6-model closure!
                valid6 = df_p6[["coupled", "rf_all", "fbk_coupled"]].dropna()
                if len(valid6) == 0: continue
                assert abs(valid6["coupled"].mean() - (valid6["rf_all"].mean() + valid6["fbk_coupled"].mean())) < 1e-10
                if wname in ("2001_2014", "2001_2024") and reg in ("GLB", "NH", "SH"):
                    for m_idx, mr in df_p6.iterrows():
                        rf_pm_rows.append({"window": wname, "region": reg, "var": v, "model": m_idx, **{c: float(mr[c]) if pd.notna(mr[c]) else np.nan for c in df_p6.columns}})
                # Also 7-model rf_all (incl. NorESM2-LM) for IGCC comparison
                rf_all7 = gm("piClim-histall", rf7).dropna()
                row = {"window": wname, "region": reg, "var": v, "n_paired": len(valid6), "obs": obs_v,
                       "rf_all7_mean": float(rf_all7.mean()), "rf_all7_n": len(rf_all7)}
                for col in ["coupled", "rf_all", "rf_aer", "rf_ghg", "rf_nat", "rf_sum_res", "fbk_coupled"]:
                    vc = df_p6[col].dropna()
                    row[f"{col}_mean"] = float(vc.mean()) if len(vc) else np.nan
                    row[f"{col}_sd"] = float(vc.std(ddof=1)) if len(vc) > 1 else 0.0
                    row[f"{col}_n"] = int(len(vc))
                rf_rows.append(row)
    df_rf = pd.DataFrame(rf_rows)
    df_rf.to_csv(f"{RES}/rfmip_forcing_feedback_2001_2025.csv", index=False)
    pd.DataFrame(rf_pm_rows).to_csv(f"{RES}/rfmip_per_model_2001_2024.csv", index=False)

    # IGCC vs RFMIP forcing comparison (with p05-p95 uncertainty bands!)
    for d in (erf_agg, erf_p05, erf_p95):
        d["year"] = np.floor(d.index.values).astype(int)
    erf_cmp_rows = []
    for wname, y0, y1 in [("2001_2014", 2001, 2014), ("2001_2019", 2001, 2019), ("2001_2024", 2001, 2024), ("2001_2025", 2001, 2025), ("2015_2024", 2015, 2024)]:
        s = erf_agg[(erf_agg.year >= y0) & (erf_agg.year <= y1)]
        s05 = erf_p05[(erf_p05.year >= y0) & (erf_p05.year <= y1)]
        s95 = erf_p95[(erf_p95.year >= y0) & (erf_p95.year <= y1)]
        t_d = s.year.values / 10.0
        slp = lambda df_, col: float(stats.linregress(t_d, df_[col]).slope)
        rf_n = df_rf[(df_rf.window == wname) & (df_rf.region == "GLB") & (df_rf["var"] == "N_all")].iloc[0]
        erf_cmp_rows.append({
            "window": wname,
            "igcc_total": slp(s, "total"), "igcc_tot_p05": slp(s05, "total"), "igcc_tot_p95": slp(s95, "total"),
            "rfmip6_all": float(rf_n.rf_all_mean), "rfmip7_all": float(rf_n.rf_all7_mean),
            "err_total_vs6": slp(s, "total") - float(rf_n.rf_all_mean),
            "err_total_vs7": slp(s, "total") - float(rf_n.rf_all7_mean),
            "igcc_aer": slp(s, "aerosol"), "igcc_aer_p05": slp(s05, "aerosol"), "igcc_aer_p95": slp(s95, "aerosol"),
            "igcc_ari": slp(s, "aerosol-radiation_interactions"), "igcc_aci": slp(s, "aerosol-cloud_interactions"),
            "rfmip6_aer": float(rf_n.rf_aer_mean), "err_aer": slp(s, "aerosol") - float(rf_n.rf_aer_mean),
            "igcc_wmghg": slp(s, "wmghg"), "rfmip6_ghg": float(rf_n.rf_ghg_mean),
            "igcc_nat": slp(s, "natural"), "igcc_sol": slp(s, "solar"), "igcc_vol": slp(s, "volcanic"),
            "rfmip5_nat": float(rf_n.rf_nat_mean), "err_nat": slp(s, "natural") - float(rf_n.rf_nat_mean),
        })
    pd.DataFrame(erf_cmp_rows).to_csv(f"{RES}/erf_igcc_vs_rfmip.csv", index=False)

    # =========================================================================
    # 7. CLOUD-MASKING APPLES-TO-APPLES BUDGET (+ SENSITIVITY SWEEP) & CLISCCP CRK
    # =========================================================================
    # Extract family-weighted CMIP6 ts warming rate
    cm_rows = []
    for wname, y0, y1 in [("2001_2014", 2001, 2014), ("2001_2024", 2001, 2024)]:
        dTs_obs = compute_series_trend(df_gt, y0, y1)["slope"]
        ts_mod_s = df_mod[(df_mod.exp == "hist_ssp245") & (df_mod.window == wname) & (df_mod.region == "GLB") & (df_mod["var"] == "ts")]
        dTs_mod = family_weighted_stats(ts_mod_s, "slope")["fam_mean"]
        g_w = df_gap[(df_gap.window == wname) & (df_gap.region == "GLB")].set_index("var")
        s_alb_obs = float(df_obs[(df_obs.edition=="Ed4.2.1") & (df_obs.window==wname) & (df_obs.region=="GLB") & (df_obs["var"]=="S_alb_k")].iloc[0].slope)
        rf_g = df_rf[(df_rf.window == wname) & (df_rf.region == "GLB")].set_index("var")
        lw_mask_ghg = -float(rf_g.loc["L_cre", "rf_ghg_mean"])

        # Central & sensitivity sweep over (alb_ratio, atm_mask_frac, lw_Tq_coeff, mod_sw_ratio_override, s_alb_override)
        # Note: Raghuraman et al. (2023, J. Climate, Table 2 & Section 4d) show warming-induced T+q LW cloud masking
        # makes raw LW CRE more negative (water-vapor masking exceeds Planck+lapse-rate masking), so recovering true
        # LW cloud radiative change requires ADDING + c_tq * dTs alongside + lw_mask_ghg.
        for tag, r_alb, f_atm, c_tq, mod_sw_r_ovr, s_alb_ovr in [
            ("central", 0.67, 0.45, 0.55, None, None),
            ("central_cTq045", 0.67, 0.45, 0.45, None, None),
            ("central_cTq035", 0.67, 0.45, 0.35, None, None),
            ("central_cTq020_5kern", 0.67, 0.45, 0.20, None, None),
            ("low_mask", 0.50, 0.35, 0.45, None, None),
            ("low_mask_cTq035", 0.50, 0.35, 0.35, None, None),
            ("high_mask", 0.85, 0.55, 0.65, None, None),
            ("alb_low_010", 0.67, 0.45, 0.55, None, 0.10),
            ("fixed_obs_mod050_cTq065", 0.67, 0.45, 0.65, 0.50, None),
            ("fixed_obs_mod030_cTq030", 0.67, 0.45, 0.30, 0.30, None),
            ("both_varied_low_mod050_cTq065", 0.50, 0.35, 0.65, 0.50, None),
            ("both_varied_high_mod030_cTq030", 0.85, 0.55, 0.30, 0.30, None),
        ]:
            s_alb_use = s_alb_obs if s_alb_ovr is None else s_alb_ovr
            sw_m_alb_o = r_alb * s_alb_use
            s_atm_clr_o = g_w.loc["S_clr", "obs"] - (s_alb_use + sw_m_alb_o)
            sw_m_atm_o = f_atm * s_atm_clr_o
            sw_m_obs = sw_m_alb_o + sw_m_atm_o
            eff_sw_ratio = sw_m_obs / g_w.loc["S_clr", "obs"] if g_w.loc["S_clr", "obs"] != 0 else 0.42
            eff_sw_ratio_mod = eff_sw_ratio if mod_sw_r_ovr is None else mod_sw_r_ovr
            sw_m_mod = eff_sw_ratio_mod * g_w.loc["S_clr", "mod_fam"]
            lw_m_obs = lw_mask_ghg + c_tq * dTs_obs
            lw_m_mod = lw_mask_ghg + c_tq * dTs_mod

            sw_cld_o = g_w.loc["S_cre", "obs"] + sw_m_obs
            sw_cld_m = g_w.loc["S_cre", "mod_fam"] + sw_m_mod
            lw_cld_o = g_w.loc["L_cre", "obs"] + lw_m_obs
            lw_cld_m = g_w.loc["L_cre", "mod_fam"] + lw_m_mod
            net_cld_o = sw_cld_o + lw_cld_o; net_cld_m = sw_cld_m + lw_cld_m
            noncld_o = g_w.loc["N_all", "obs"] - net_cld_o; noncld_m = g_w.loc["N_all", "mod_fam"] - net_cld_m
            gap_n = g_w.loc["N_all", "gap_fam"]
            cm_rows.append({
                "window": wname, "scheme": tag, "r_alb": r_alb, "f_atm": f_atm, "c_Tq": c_tq,
                "eff_sw_ratio_obs": eff_sw_ratio, "eff_sw_ratio_mod": eff_sw_ratio_mod,
                "dTs_obs": dTs_obs, "dTs_mod": dTs_mod,
                "S_alb_all_k": s_alb_obs, "SW_mask_obs": sw_m_obs, "SW_mask_mod": sw_m_mod,
                "LW_mask_ghg": lw_mask_ghg, "LW_mask_obs": lw_m_obs, "LW_mask_mod": lw_m_mod,
                "SW_cld_obs": sw_cld_o, "SW_cld_mod": sw_cld_m, "SW_cld_gap": sw_cld_o - sw_cld_m,
                "LW_cld_obs": lw_cld_o, "LW_cld_mod": lw_cld_m, "LW_cld_gap": lw_cld_o - lw_cld_m,
                "NET_cld_obs": net_cld_o, "NET_cld_mod": net_cld_m, "NET_cld_gap": net_cld_o - net_cld_m,
                "NONCLD_obs": noncld_o, "NONCLD_mod": noncld_m, "NONCLD_gap": noncld_o - noncld_m,
                "frac_net_gap_cld": (net_cld_o - net_cld_m) / gap_n,
                "frac_net_gap_noncld": (noncld_o - noncld_m) / gap_n,
                # Keep aliases for Fig 4 compatibility
                "SW_cld_adj": sw_cld_o, "LW_cld_adj": lw_cld_o,
            })
    df_cm = pd.DataFrame(cm_rows)
    df_cm.to_csv(f"{RES}/ceres_cloud_masking_budget.csv", index=False)

    # LOFO (14-family) and 22-model piControl-drift-corrected robustness of corrected cloud-masking budget (2001-2024)
    cm_rob_rows = []
    m24_glb = df_mod[(df_mod.exp == "hist_ssp245") & (df_mod.window == "2001_2024") & (df_mod.region == "GLB")]
    obs24_g = df_obs[(df_obs.edition == "Ed4.2.1") & (df_obs.window == "2001_2024") & (df_obs.region == "GLB")].set_index("var")["slope"]
    rf24_g = df_rf[(df_rf.window == "2001_2024") & (df_rf.region == "GLB")].set_index("var")
    lw_m_ghg24 = -float(rf24_g.loc["L_cre", "rf_ghg_mean"])
    dTs_obs24 = compute_series_trend(df_gt, 2001, 2024)["slope"]
    s_alb_obs24 = float(obs24_g["S_alb_k"])
    pi_glb = df_drift[df_drift.region == "GLB"]
    pi_mods22 = sorted(pi_glb["model"].unique())
    drift22 = {v: dict(zip(pi_glb[pi_glb["var"] == v]["model"], pi_glb[pi_glb["var"] == v]["drift_slope"]))
               for v in ["N_all", "S_clr", "S_cre", "L_cre", "ts"]}

    def eval_cm_subset(label, sub_df, c_tq=0.55, r_alb=0.67, f_atm=0.45, dmap=None):
        fm = {}
        for v in ["N_all", "S_clr", "S_cre", "L_cre", "ts"]:
            sv = sub_df[sub_df["var"] == v].copy()
            if dmap is not None and v in dmap:
                sv["slope"] = sv.apply(lambda r: r["slope"] - dmap[v].get(r["model"], 0.0), axis=1)
            fm[v] = float(sv.groupby("family")["slope"].mean().mean())
        sw_m_o = r_alb * s_alb_obs24 + f_atm * (obs24_g["S_clr"] - (s_alb_obs24 + r_alb * s_alb_obs24))
        sw_m_m = (sw_m_o / obs24_g["S_clr"]) * fm["S_clr"]
        sw_g = (obs24_g["S_cre"] + sw_m_o) - (fm["S_cre"] + sw_m_m)
        lw_g = (obs24_g["L_cre"] + lw_m_ghg24 + c_tq * dTs_obs24) - (fm["L_cre"] + lw_m_ghg24 + c_tq * fm["ts"])
        net_g = sw_g + lw_g
        gap_n = float(obs24_g["N_all"] - fm["N_all"])
        return {
            "subset": label, "c_Tq": c_tq,
            "n_models": int(sub_df["model"].nunique()), "n_families": int(sub_df["family"].nunique()),
            "gap_N_all": gap_n, "SW_cld_gap": float(sw_g), "LW_cld_gap": float(lw_g),
            "NET_cld_gap": float(net_g), "NONCLD_gap": float(gap_n - net_g),
            "frac_net_gap_cld": float(net_g / gap_n), "frac_net_gap_noncld": float((gap_n - net_g) / gap_n),
        }

    cm_rob_rows.append(eval_cm_subset("full_26m_14f", m24_glb, c_tq=0.55))
    for fam in sorted(m24_glb["family"].unique()):
        cm_rob_rows.append(eval_cm_subset(f"lofo_drop_{fam}", m24_glb[m24_glb.family != fam], c_tq=0.55))
    m24_pi22 = m24_glb[m24_glb.model.isin(pi_mods22)]
    cm_rob_rows.append(eval_cm_subset("picontrol22_raw", m24_pi22, c_tq=0.55, dmap=None))
    cm_rob_rows.append(eval_cm_subset("picontrol22_drift_corr", m24_pi22, c_tq=0.55, dmap=drift22))
    cm_rob_rows.append(eval_cm_subset("picontrol22_drift_corr_cTq035", m24_pi22, c_tq=0.35, dmap=drift22))
    pd.DataFrame(cm_rob_rows).to_csv(f"{RES}/cloud_masking_robustness.csv", index=False)

    # clisccp CRK trends
    k_vals = b_crk["vals"]; k_off = b_crk["offset"]; k_len = b_crk["length"]
    k_y0 = b_crk["y0"]; k_m0 = b_crk["m0"]
    k_mod = b_crk["col_model"]; k_exp = b_crk["col_exp"]; k_mem = b_crk["col_member"]
    k_var = b_crk["col_var"]; k_reg = b_crk["col_region"]
    crk_rows = []
    for i in range(len(k_mod)):
        sl, _ = fast_slope_ym(int(k_y0[i]), int(k_m0[i]), k_vals[k_off[i]:k_off[i]+k_len[i]], 2001, 1, 2014, 12)
        if sl is not None:
            crk_rows.append({"model": str(k_mod[i]), "exp": str(k_exp[i]), "member": str(k_mem[i]),
                             "window": "2001_2014", "var": str(k_var[i]), "region": str(k_reg[i]), "slope": sl})
    pd.DataFrame(crk_rows).to_csv(f"{RES}/clisccp_crk_trends.csv", index=False)

    # =========================================================================
    # 8. ECS / FEEDBACK SCALING & 5-DEG SPATIAL COUPLING
    # =========================================================================
    lat5, lon5 = b_maps["lat"].astype(np.float64), b_maps["lon"].astype(np.float64)
    w5 = np.cos(np.deg2rad(lat5))[:, None] * np.ones((1, len(lon5)))
    mask_oc60 = b_maps["ocean_mask"] & (np.abs(lat5)[:, None] <= 60.0)
    mask_oc50 = b_maps["ocean_mask"] & (np.abs(lat5)[:, None] <= 50.0)
    def wcorr_and_slope(X, Y, W):
        valid = np.isfinite(X) & np.isfinite(Y)
        x = X[valid]; y = Y[valid]; w = W[valid]; w = w / w.sum()
        mx, my = np.sum(w * x), np.sum(w * y)
        cov = np.sum(w * (x - mx) * (y - my))
        vx, vy = np.sum(w * (x - mx)**2), np.sum(w * (y - my)**2)
        return float(cov / np.sqrt(vx * vy)) if (vx > 0 and vy > 0) else np.nan, float(cov / vx) if vx > 0 else np.nan

    ecs_rows = []
    for mod in sorted(df_mod[(df_mod.exp == "hist_ssp245") & (df_mod.window == "2001_2024")]["model"].unique()):
        z_m = zel.get(mod, {})
        if not z_m: continue
        zm = z_m[sorted(z_m.keys())[0]]
        row = {"model": mod, "family": MODEL_FAMILY.get(mod, mod),
               "ECS": zm.get("ECS", np.nan), "ERF2x": zm.get("ERF2x", np.nan),
               "NET_fbk": zm.get("NET", np.nan), "CLD_fbk": zm.get("CLD", np.nan),
               "SWCLD_fbk": zm.get("SWCLD", np.nan), "LWCLD_fbk": zm.get("LWCLD", np.nan), "ALB_fbk": zm.get("ALB", np.nan)}
        sub_m = df_mod[(df_mod.model == mod) & (df_mod.exp == "hist_ssp245") & (df_mod.window == "2001_2024") & (df_mod.region == "GLB")].set_index("var")["slope"]
        for v in VARS7 + ["ts"]:
            row[f"tr24_{v}"] = float(sub_m[v]) if v in sub_m.index else np.nan
        sub_ts = df_mod[(df_mod.model == mod) & (df_mod.exp == "hist_ssp245") & (df_mod.window == "2001_2024") & (df_mod["var"] == "ts")].set_index("region")["slope"]
        if "WPAC" in sub_ts.index and "EPAC_SC" in sub_ts.index:
            row["tr24_WP_minus_EP"] = float(sub_ts["WPAC"] - sub_ts["EPAC_SC"])
            row["tr24_NPAC_ts"] = float(sub_ts["NPAC"]); row["tr24_NATL_ts"] = float(sub_ts["NATL"])
            row["tr24_SO_ts"] = float(sub_ts["SO"]); row["tr24_NH_minus_SH_ts"] = float(sub_ts["NH"] - sub_ts["SH"])
        ks50, kt50 = f"{mod}__hist_ssp245__2001_2024__S_cre", f"{mod}__hist_ssp245__2001_2024__ts"
        row["local_dScre_dTs_50"] = wcorr_and_slope(b_maps[kt50].astype(np.float64)[mask_oc50], b_maps[ks50].astype(np.float64)[mask_oc50], w5[mask_oc50])[1] if (ks50 in b_maps.files and kt50 in b_maps.files) else np.nan
        ecs_rows.append(row)
    df_ecs = pd.DataFrame(ecs_rows)
    df_ecs.to_csv(f"{RES}/model_ecs_pattern_table.csv", index=False)

    # Spatial 5-deg pattern correlation & local dX/dTs coupling (60S-60N & ice-free 50S-50N ocean)

    spatial_rows = []
    for wname in ["2001_2014", "2001_2024"]:
        obs_sst = b_maps[f"ERSSTv5__{wname}__sst"].astype(np.float64)
        for v in VARS7:
            obs_v = b_maps[f"CERES__{wname}__{v}"].astype(np.float64)
            r_obs, b_obs = wcorr_and_slope(obs_sst[mask_oc60], obs_v[mask_oc60], w5[mask_oc60])
            r_obs50, b_obs50 = wcorr_and_slope(obs_sst[mask_oc50], obs_v[mask_oc50], w5[mask_oc50])
            for exp_k in (["hist_ssp245", "amip", "amip-piForcing", "piClim-histall", "piClim-histaer"] if wname == "2001_2014" else ["hist_ssp245", "piClim-histall", "piClim-histaer"]):
                keys = [k for k in b_maps.files if f"__{exp_k}__{wname}__{v}" in k]
                if not keys: continue
                mmm = np.nanmean(np.stack([b_maps[k].astype(np.float64) for k in keys], axis=0), axis=0)
                r_pat, _ = wcorr_and_slope(obs_v, mmm, w5)
                b_mods, b_mods50 = [], []
                if exp_k in ("hist_ssp245", "amip", "amip-piForcing"):
                    for k in keys:
                        kts = f"{k.split('__')[0]}__{exp_k}__{wname}__ts"
                        if kts in b_maps.files:
                            _, bm = wcorr_and_slope(b_maps[kts].astype(np.float64)[mask_oc60], b_maps[k].astype(np.float64)[mask_oc60], w5[mask_oc60])
                            if np.isfinite(bm): b_mods.append(bm)
                            _, bm50 = wcorr_and_slope(b_maps[kts].astype(np.float64)[mask_oc50], b_maps[k].astype(np.float64)[mask_oc50], w5[mask_oc50])
                            if np.isfinite(bm50): b_mods50.append(bm50)
                spatial_rows.append({
                    "window": wname, "exp": exp_k, "var": v, "n_maps": len(keys),
                    "pattern_r_vs_ceres": r_pat, "obs_local_dXdTs_60": b_obs, "obs_local_r_60": r_obs,
                    "mod_local_dXdTs_60_mean": float(np.mean(b_mods)) if b_mods else np.nan,
                    "mod_local_dXdTs_60_sd": float(np.std(b_mods, ddof=1)) if len(b_mods) > 1 else np.nan,
                    "obs_local_dXdTs_50": b_obs50,
                    "mod_local_dXdTs_50_mean": float(np.mean(b_mods50)) if b_mods50 else np.nan,
                    "mod_local_dXdTs_50_sd": float(np.std(b_mods50, ddof=1)) if len(b_mods50) > 1 else np.nan,
                })
    pd.DataFrame(spatial_rows).to_csv(f"{RES}/spatial_pattern_and_local_coupling.csv", index=False)

    # Spatial 5-deg SW-LW CRE gap co-variation diagnostic (2001-2024: CERES - CMIP6 coupled)
    LAT2 = lat5[:, None] * np.ones((1, len(lon5)))
    obs_s24 = b_maps["CERES__2001_2024__S_cre"].astype(np.float64)
    obs_l24 = b_maps["CERES__2001_2024__L_cre"].astype(np.float64)
    ks_s24 = [k for k in b_maps.files if "__hist_ssp245__2001_2024__S_cre" in k]
    ks_l24 = [k for k in b_maps.files if "__hist_ssp245__2001_2024__L_cre" in k]
    mod_s24 = np.nanmean(np.stack([b_maps[k].astype(np.float64) for k in ks_s24], axis=0), axis=0)
    mod_l24 = np.nanmean(np.stack([b_maps[k].astype(np.float64) for k in ks_l24], axis=0), axis=0)
    gap_s24, gap_l24 = obs_s24 - mod_s24, obs_l24 - mod_l24
    cov_rows = []
    for dname, dmask in [
        ("Global", np.ones_like(w5, dtype=bool)),
        ("60S_60N", np.abs(LAT2) <= 60.0),
        ("60S_60N_ocean", b_maps["ocean_mask"] & (np.abs(LAT2) <= 60.0)),
        ("50S_50N_ocean", b_maps["ocean_mask"] & (np.abs(LAT2) <= 50.0)),
        ("30S_30N", np.abs(LAT2) <= 30.0),
        ("30N_60N", (LAT2 >= 30.0) & (LAT2 <= 60.0)),
        ("60S_30S", (LAT2 >= -60.0) & (LAT2 <= -30.0)),
    ]:
        r_g, sl_g = wcorr_and_slope(gap_s24[dmask], gap_l24[dmask], w5[dmask])
        r_o, sl_o = wcorr_and_slope(obs_s24[dmask], obs_l24[dmask], w5[dmask])
        r_m, sl_m = wcorr_and_slope(mod_s24[dmask], mod_l24[dmask], w5[dmask])
        wm = w5[dmask]; wm = wm / wm.sum()
        cov_rows.append({
            "domain": dname,
            "gap_S_cre_mean": float(np.sum(wm * gap_s24[dmask])),
            "gap_L_cre_mean": float(np.sum(wm * gap_l24[dmask])),
            "gap_r_S_vs_L": r_g, "gap_slope_dL_dS": sl_g,
            "obs_r_S_vs_L": r_o, "obs_slope_dL_dS": sl_o,
            "mod_r_S_vs_L": r_m, "mod_slope_dL_dS": sl_m,
        })
    pd.DataFrame(cov_rows).to_csv(f"{RES}/spatial_cre_covariation.csv", index=False)

    # Regime-stratified 5-deg ocean local coupling (dS_cre/dTs, dL_cre/dTs, dN_cre/dTs, dN_all/dTs)
    reg_bands = [
        ("50S_50N_ocean", b_maps["ocean_mask"] & (np.abs(LAT2) <= 50.0)),
        ("30S_30N_ocean", b_maps["ocean_mask"] & (np.abs(LAT2) <= 30.0)),
        ("30_50_midlat_ocean", b_maps["ocean_mask"] & (np.abs(LAT2) > 30.0) & (np.abs(LAT2) <= 50.0)),
        ("30N_60N_ocean", b_maps["ocean_mask"] & (LAT2 > 30.0) & (LAT2 <= 60.0)),
        ("60S_30S_ocean", b_maps["ocean_mask"] & (LAT2 >= -60.0) & (LAT2 < -30.0)),
    ]
    reg_cpl_rows = []
    for wname, exps in [("2001_2024", ["hist_ssp245"]), ("2001_2014", ["hist_ssp245", "amip"])]:
        obs_sst = b_maps[f"ERSSTv5__{wname}__sst"].astype(np.float64)
        obs_fields = {
            "S_cre": b_maps[f"CERES__{wname}__S_cre"].astype(np.float64),
            "L_cre": b_maps[f"CERES__{wname}__L_cre"].astype(np.float64),
            "N_cre": b_maps[f"CERES__{wname}__S_cre"].astype(np.float64) + b_maps[f"CERES__{wname}__L_cre"].astype(np.float64),
            "N_all": b_maps[f"CERES__{wname}__N_all"].astype(np.float64),
        }
        for bname, bm in reg_bands:
            for exp_k in exps:
                keys_s = sorted([k for k in b_maps.files if f"__{exp_k}__{wname}__S_cre" in k])
                for vname in ["S_cre", "L_cre", "N_cre", "N_all"]:
                    r_o, b_o = wcorr_and_slope(obs_sst[bm], obs_fields[vname][bm], w5[bm])
                    b_mods = []
                    for k in keys_s:
                        mod = k.split("__")[0]
                        kt = f"{mod}__{exp_k}__{wname}__ts"
                        if kt not in b_maps.files: continue
                        if vname == "N_cre":
                            kl = f"{mod}__{exp_k}__{wname}__L_cre"
                            if kl not in b_maps.files: continue
                            fv = b_maps[k].astype(np.float64) + b_maps[kl].astype(np.float64)
                        else:
                            kv = f"{mod}__{exp_k}__{wname}__{vname}"
                            if kv not in b_maps.files: continue
                            fv = b_maps[kv].astype(np.float64)
                        _, bm_val = wcorr_and_slope(b_maps[kt].astype(np.float64)[bm], fv[bm], w5[bm])
                        if np.isfinite(bm_val): b_mods.append(bm_val)
                    reg_cpl_rows.append({
                        "window": wname, "exp": exp_k, "band": bname, "var": vname, "n_models": len(b_mods),
                        "obs_dXdTs": b_o, "obs_r": r_o,
                        "mod_dXdTs_mean": float(np.mean(b_mods)) if b_mods else np.nan,
                        "mod_dXdTs_sd": float(np.std(b_mods, ddof=1)) if len(b_mods) > 1 else np.nan,
                    })
    pd.DataFrame(reg_cpl_rows).to_csv(f"{RES}/spatial_regime_coupling.csv", index=False)

    # =========================================================================
    # 9. CONVERGENCE SUITE & SYNTHETIC AR(1) VALIDATION
    # =========================================================================
    conv_rows = []
    sub24 = c421[(c421.region == "GLB") & (c421.year >= 2001) & (c421.year <= 2024)]
    for v in ["N_all", "S_all", "L_all", "S_clr", "S_cre", "L_cre"]:
        sv = sub24[sub24["var"] == v].sort_values(["year", "month"])
        anom = deseasonalize(sv.month.values, sv.val.values)
        t_dec = (sv.year.values + (sv.month.values - 0.5) / 12.0) / 10.0
        for B in [2000, 5000, 10000, 20000]:
            bb = block_bootstrap_trend(t_dec, anom, block_len=12, n_boot=B, seed=42)
            conv_rows.append({"test": "boot_B", "var": v, "param": B, "se": bb["se"], "ci025": bb["ci025"], "ci975": bb["ci975"]})
        for bl in [6, 12, 18, 24]:
            bb = block_bootstrap_trend(t_dec, anom, block_len=bl, n_boot=10000, seed=42)
            conv_rows.append({"test": "boot_block_mo", "var": v, "param": bl, "se": bb["se"], "ci025": bb["ci025"], "ci975": bb["ci975"]})
        for L in [6, 12, 18, 24]:
            st = ols_trend_stats(t_dec, anom, nw_lag=L)
            conv_rows.append({"test": "nw_lag_mo", "var": v, "param": L, "se": st["se_nw"], "ci025": st["slope"] - 1.96*st["se_nw"], "ci975": st["slope"] + 1.96*st["se_nw"]})
    pd.DataFrame(conv_rows).to_csv(f"{RES}/convergence_suite.csv", index=False)

    # Synthetic AR(1) MC check (N_MC=2000)
    rng = np.random.default_rng(123)
    n_syn = 288; t_syn = (np.arange(n_syn) + 0.5) / 120.0
    true_slope, rho_true, sig_e, N_MC = 0.45, 0.60, 0.50, 2000
    sl_mc, se_ols_mc, se_nw_mc, se_ar1_mc, cov_nw, cov_ar1 = [], [], [], [], 0, 0
    for _ in range(N_MC):
        eps = rng.normal(0, sig_e, n_syn); ar = np.zeros(n_syn)
        for j in range(1, n_syn): ar[j] = rho_true * ar[j-1] + eps[j]
        st = ols_trend_stats(t_syn, true_slope * t_syn + ar, nw_lag=12, compute_ts=False)
        sl_mc.append(st["slope"]); se_ols_mc.append(st["se_ols"]); se_nw_mc.append(st["se_nw"]); se_ar1_mc.append(st["se_ar1"])
        if abs(st["slope"] - true_slope) <= 1.96 * st["se_nw"]: cov_nw += 1
        if abs(st["slope"] - true_slope) <= 1.96 * st["se_ar1"]: cov_ar1 += 1
    syn_res = {
        "true_slope": true_slope, "rho_true": rho_true, "n_months": n_syn, "n_mc": N_MC,
        "mc_mean_slope": float(np.mean(sl_mc)), "mc_empirical_sd": float(np.std(sl_mc, ddof=1)),
        "mean_se_ols": float(np.mean(se_ols_mc)), "mean_se_nw12": float(np.mean(se_nw_mc)),
        "mean_se_ar1": float(np.mean(se_ar1_mc)),
        "coverage_95_nw12": cov_nw / N_MC, "coverage_95_ar1": cov_ar1 / N_MC
    }
    json.dump(syn_res, open(f"{RES}/synthetic_ar1_validation.json", "w"), indent=2)
    print(f"ALL ANALYSES COMPLETE in {time.time()-t0:.2f}s!")

if __name__ == "__main__":
    main()
