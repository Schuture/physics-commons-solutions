#!/usr/bin/env python3
"""
PC-013838: Offline reproducible analysis of the North Atlantic century-scale
SST warming pattern T* in CMIP6 abrupt-4xCO2 (Ma et al. 2026 metric).

Reproduces every statistic, emergent constraint, cross-validation, selection-aware
nested cross-validation, spatial map, sensitivity, and convergence table in solution.md.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -u analyze_pc013838.py data results
"""
import os, sys, json, time, warnings
from collections import Counter
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import Ridge

# Ma et al. (2026) ResearchSquare preprint rs-7523727 Fig. 3 (published npj Clim Atmos Sci doi:10.1038/s41612-026-01339-2)
MA_CMIP6_ALL = {
    "CanESM5", "CESM2-FV2", "CNRM-CM6-1", "CNRM-ESM2-1", "E3SM-1-0",
    "E3SM-2-0", "E3SM-2-0-NARRM", "GFDL-CM4", "HadGEM3-GC31-LL",
    "MIROC6", "MIROC-ES2L", "MRI-ESM2-0", "UKESM1-0-LL", "UKESM1-1-LL",
}
MA_CMIP6_CONSTR = {
    "CNRM-CM6-1", "CNRM-ESM2-1", "GFDL-CM4",
    "HadGEM3-GC31-LL", "UKESM1-0-LL", "UKESM1-1-LL",
}

# Institution-level model families (for LOFO CV & 1-per-family checks)
FAMILY = {
    "ACCESS-CM2": "CSIRO", "ACCESS-ESM1-5": "CSIRO",
    "BCC-CSM2-MR": "BCC", "BCC-ESM1": "BCC",
    "CAMS-CSM1-0": "CAMS", "CAS-ESM2-0": "CAS",
    "CESM2": "NCAR-CESM", "CESM2-FV2": "NCAR-CESM", "CESM2-WACCM": "NCAR-CESM", "CESM2-WACCM-FV2": "NCAR-CESM",
    "CIESM": "THU-CESM",
    "CMCC-CM2-SR5": "CMCC", "CMCC-ESM2": "CMCC",
    "CNRM-CM6-1": "CNRM", "CNRM-ESM2-1": "CNRM",
    "CanESM5": "CCCma",
    "E3SM-1-0": "DOE-E3SM",
    "EC-Earth3": "EC-Earth", "EC-Earth3-AerChem": "EC-Earth", "EC-Earth3-Veg": "EC-Earth",
    "FGOALS-f3-L": "LASG-FGOALS",
    "FIO-ESM-2-0": "FIO",
    "GFDL-CM4": "GFDL", "GFDL-ESM4": "GFDL",
    "GISS-E2-1-G": "GISS", "GISS-E2-1-H": "GISS", "GISS-E2-2-G": "GISS",
    "HadGEM3-GC31-LL": "MetOffice", "UKESM1-0-LL": "MetOffice",
    "INM-CM4-8": "INM", "INM-CM5-0": "INM",
    "IPSL-CM5A2-INCA": "IPSL", "IPSL-CM6A-LR": "IPSL", "IPSL-CM6A-LR-INCA": "IPSL",
    "KACE-1-0-G": "KMA-MetOffice",
    "KIOST-ESM": "KIOST",
    "MCM-UA-1-0": "MCM-UA",
    "MIROC-ES2L": "MIROC", "MIROC6": "MIROC",
    "MPI-ESM-1-2-HAM": "MPI", "MPI-ESM1-2-LR": "MPI",
    "MRI-ESM2-0": "MRI",
    "NESM3": "NUIST-MPI",
    "NorESM2-LM": "NCC-CESM", "NorESM2-MM": "NCC-CESM",
    "SAM0-UNICON": "SNU-CESM",
}
# Broader shared-atmosphere/core lineage grouping (strictest independence check!)
LINEAGE = dict(FAMILY)
for m in ["CESM2", "CESM2-FV2", "CESM2-WACCM", "CESM2-WACCM-FV2", "NorESM2-LM", "NorESM2-MM",
          "SAM0-UNICON", "CIESM", "CMCC-CM2-SR5", "CMCC-ESM2", "FIO-ESM-2-0", "E3SM-1-0"]:
    LINEAGE[m] = "CESM/CAM"
for m in ["HadGEM3-GC31-LL", "UKESM1-0-LL", "KACE-1-0-G", "ACCESS-CM2"]:
    LINEAGE[m] = "UM/HadGEM"
for m in ["MPI-ESM-1-2-HAM", "MPI-ESM1-2-LR", "NESM3", "CAMS-CSM1-0"]:
    LINEAGE[m] = "ECHAM/MPI"


def bh_fdr(pvals):
    pvals = np.asarray(pvals, float)
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = pvals[order]
    q = np.empty(n)
    q[order] = np.minimum.accumulate((ranked * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.clip(q, 0.0, 1.0)


def perm_pvalue(x, y, n_perm=10000, seed=42):
    rng = np.random.default_rng(seed)
    xc = x - x.mean(); yc = y - y.mean()
    denom = np.sqrt(np.sum(xc**2) * np.sum(yc**2))
    r_obs = float(np.dot(xc, yc) / denom)
    cnt = 0
    for _ in range(n_perm):
        yp = rng.permutation(yc)
        if abs(np.dot(xc, yp) / denom) >= abs(r_obs) - 1e-12:
            cnt += 1
    return (cnt + 1.0) / (n_perm + 1.0)


def ols_and_cv(x, y, groups=None):
    x = np.asarray(x, float); y = np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x = x[ok]; y = y[ok]
    g = np.asarray(groups)[ok] if groups is not None else None
    n = len(x)
    if n < 6 or np.std(x) == 0 or np.std(y) == 0:
        return None
    res = stats.linregress(x, y)
    rho, p_sp = stats.spearmanr(x, y)
    ss_tot = float(np.sum((y - y.mean())**2))
    # LOOCV
    yh_loo = np.empty(n)
    for i in range(n):
        m = np.arange(n) != i
        sl = stats.linregress(x[m], y[m])
        yh_loo[i] = sl.intercept + sl.slope * x[i]
    r2_loo = 1.0 - float(np.sum((y - yh_loo)**2)) / ss_tot
    rmse_loo = float(np.sqrt(np.mean((y - yh_loo)**2)))
    # LOFO CV
    r2_lofo = np.nan; rmse_lofo = np.nan; n_fam = 0
    if g is not None:
        ug = np.unique(g); n_fam = len(ug)
        if n_fam >= 4:
            yh_lofo = np.empty(n)
            for fam in ug:
                m = g != fam
                if np.sum(m) < 3 or np.std(x[m]) == 0:
                    yh_lofo[~m] = np.mean(y[m])
                else:
                    sl = stats.linregress(x[m], y[m])
                    yh_lofo[~m] = sl.intercept + sl.slope * x[~m]
            r2_lofo = 1.0 - float(np.sum((y - yh_lofo)**2)) / ss_tot
            rmse_lofo = float(np.sqrt(np.mean((y - yh_lofo)**2)))
    return {
        "n": int(n), "n_fam": int(n_fam),
        "r": float(res.rvalue), "R2": float(res.rvalue**2), "p": float(res.pvalue),
        "spearman_r": float(rho), "spearman_p": float(p_sp),
        "slope": float(res.slope), "intercept": float(res.intercept), "se_slope": float(res.stderr),
        "R2_loo": float(r2_loo), "rmse_loo": rmse_loo,
        "R2_lofo": float(r2_lofo) if np.isfinite(r2_lofo) else np.nan,
        "rmse_lofo": rmse_lofo if np.isfinite(rmse_lofo) else np.nan,
        "mean_x": float(np.mean(x)), "std_x": float(np.std(x, ddof=1)),
        "mean_y": float(np.mean(y)), "std_y": float(np.std(y, ddof=1)),
    }


def bowman_and_bvn_ec(x, y, x_obs, sigma_x, n_mc=50000, seed=7):
    """
    Two standard emergent-constraint formulations (analytically exact + MC cross-check):
    1) OLS predictive conditional (Bowman et al. 2018 / Hall et al. 2019):
       mu = a + b * x_obs,
       var = s_f^2 * (1 + 1/N + ((x_obs - xb)^2 + sigma_x^2) / S_xx) + b^2 * sigma_x^2
    2) Joint bivariate-normal Bayesian shrinkage (Cox et al. 2018 / Brunner et al. 2020):
       k = var_x / (var_x + sigma_x^2),
       mu = yb + (cov_xy / (var_x + sigma_x^2)) * (x_obs - xb),
       var = var_y * (1 - r^2 * k)
    Note: OLS predictive penalizes extrapolation via (x_obs - xb)^2 / S_xx; BVN shrinks toward prior!
    """
    x = np.asarray(x, float); y = np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x = x[ok]; y = y[ok]
    N = len(x)
    xb = float(x.mean()); yb = float(y.mean())
    Sxx = float(np.sum((x - xb)**2))
    b = float(np.sum((x - xb) * (y - yb)) / Sxx)
    a = yb - b * xb
    resid = y - (a + b * x)
    sf2 = float(np.sum(resid**2) / (N - 2))
    var_x = float(np.var(x, ddof=1)); var_y = float(np.var(y, ddof=1))
    cov_xy = float(np.cov(x, y, ddof=1)[0, 1])
    r2 = (cov_xy**2) / (var_x * var_y)

    # 1) OLS predictive (analytical exact)
    mu_ols = a + b * x_obs
    var_ols = sf2 * (1.0 + 1.0/N + ((x_obs - xb)**2 + sigma_x**2) / Sxx) + (b**2) * (sigma_x**2)
    # MC cross-check (integrating x ~ N(x_obs, sigma_x^2) and t_{N-2} predictive error)
    rng = np.random.default_rng(seed)
    xs = rng.normal(x_obs, sigma_x, size=n_mc)
    s_pred = np.sqrt(sf2 * (1.0 + 1.0/N + (xs - xb)**2 / Sxx))
    ys = a + b * xs + s_pred * rng.normal(0.0, 1.0, size=n_mc)  # normal approx check
    # exact Student-t prediction draw
    ys_t = a + b * xs + s_pred * rng.standard_t(df=N - 2, size=n_mc)
    # Note: Var(t_df) = df/(df-2) > 1; report exact Student-t 66% and 90% CIs + var!

    # 2) Joint bivariate-normal (exact)
    k_att = var_x / (var_x + sigma_x**2)
    mu_bvn = yb + (cov_xy / (var_x + sigma_x**2)) * (x_obs - xb)
    var_bvn = var_y * (1.0 - r2 * k_att)

    return {
        "N": int(N), "x_obs": float(x_obs), "sigma_x": float(sigma_x),
        "z_obs": float((x_obs - xb) / np.sqrt(var_x)),
        "prior_mean": yb, "prior_sd": float(np.sqrt(var_y)),
        "prior_p05": float(np.quantile(y, 0.05)), "prior_p95": float(np.quantile(y, 0.95)),
        "slope": b, "intercept": a, "sf": float(np.sqrt(sf2)), "r2": float(r2),
        "ols_mean": float(mu_ols), "ols_sd": float(np.sqrt(var_ols)),
        "ols_var_red_pct": float(100.0 * (1.0 - var_ols / var_y)),
        "ols_sd_red_pct": float(100.0 * (1.0 - np.sqrt(var_ols / var_y))),
        "ols_mc_mean": float(np.mean(ys)), "ols_mc_sd": float(np.std(ys, ddof=1)),
        "ols_t_p05": float(np.quantile(ys_t, 0.05)), "ols_t_p17": float(np.quantile(ys_t, 0.17)),
        "ols_t_p83": float(np.quantile(ys_t, 0.83)), "ols_t_p95": float(np.quantile(ys_t, 0.95)),
        "ols_t_sd": float(np.std(ys_t, ddof=1)),
        "bvn_mean": float(mu_bvn), "bvn_sd": float(np.sqrt(var_bvn)),
        "bvn_var_red_pct": float(100.0 * (1.0 - var_bvn / var_y)),
        "bvn_sd_red_pct": float(100.0 * (1.0 - np.sqrt(var_bvn / var_y))),
    }


def part_corr(a, b, z):
    a = np.asarray(a, float); b = np.asarray(b, float); z = np.asarray(z, float)
    ok = np.isfinite(a) & np.isfinite(b) & np.isfinite(z)
    if ok.sum() < 8:
        return np.nan, np.nan, int(ok.sum())
    ra = a[ok] - np.polyval(np.polyfit(z[ok], a[ok], 1), z[ok])
    rb = b[ok] - np.polyval(np.polyfit(z[ok], b[ok], 1), z[ok])
    r, p = stats.pearsonr(ra, rb)
    return float(r), float(p), int(ok.sum())


def _fast_ols(x, y):
    """Exact OLS slope & intercept on finite pairs (matches scipy.stats.linregress to 1e-15)."""
    ok = np.isfinite(x) & np.isfinite(y)
    n = int(ok.sum())
    if n < 4:
        return None
    xv = x[ok]; yv = y[ok]
    xm = xv.mean(); ym = yv.mean()
    dx = xv - xm
    sxx = float(np.dot(dx, dx))
    if sxx <= 1e-24:
        return None
    slope = float(np.dot(dx, yv - ym) / sxx)
    intercept = float(ym - slope * xm)
    return slope, intercept, n


def _lofo_col_score(x, y, g, full_impute=True):
    """Leave-one-group-out R2 and SSE for a single predictor column."""
    if not full_impute:
        ok = np.isfinite(x) & np.isfinite(y)
        x, y, g = x[ok], y[ok], g[ok]
        if len(x) < 6 or np.std(x) <= 1e-12 or np.std(y) <= 1e-12:
            return -np.inf, np.inf
        ug = np.unique(g)
        if len(ug) < 4:
            return -np.inf, np.inf
        yh = np.empty(len(x))
        for fam in ug:
            m = (g != fam)
            fit = _fast_ols(x[m], y[m])
            yh[~m] = (fit[1] + fit[0] * x[~m]) if fit is not None else float(np.mean(y[m]))
        sse = float(np.sum((y - yh)**2))
        ss_tot = float(np.sum((y - y.mean())**2))
        return float(1.0 - sse / ss_tot), sse

    ug = np.unique(g)
    if len(ug) < 4:
        return -np.inf, np.inf
    yh = np.empty(len(y))
    for fam in ug:
        m = (g != fam)
        fit = _fast_ols(x[m], y[m])
        ybar = float(np.mean(y[m]))
        if fit is None:
            yh[~m] = ybar
        else:
            xte = x[~m]
            yh[~m] = np.where(np.isfinite(xte), fit[1] + fit[0] * xte, ybar)
    sse = float(np.sum((y - yh)**2))
    ss_tot = float(np.sum((y - y.mean())**2))
    return float(1.0 - sse / ss_tot), sse


def _insample_r2_sse(x, y):
    fit = _fast_ols(x, y)
    if fit is None or fit[2] < 6:
        return -np.inf, np.inf
    yh = np.where(np.isfinite(x), fit[1] + fit[0] * x, float(np.mean(y)))
    sse = float(np.sum((y - yh)**2))
    ss_tot = float(np.sum((y - y.mean())**2))
    return float(1.0 - sse / ss_tot), sse


def build_obs_map(obs):
    """Map every directly observed candidate in obs_preds to (x_obs, sigma_x)."""
    woa = obs["woa23"]
    omap = {}
    for box in ("SPG_std", "SPG_broad", "SPG_west", "Lab_Sea", "Irm_Sea"):
        for dep in ("0_500", "50_1000"):
            d = woa[box][f"strat_{dep}"]
            omap[f"sub_{box}_{dep}_R_hal"] = (float(d["R_hal"]), 0.08)
            omap[f"sub_{box}_{dep}_S_minus_T_idx"] = (float(d["S_minus_T_idx"]), 0.16)
            omap[f"sub_{box}_{dep}_drho"] = (float(d["drho"]), 0.06)
            if d["drho"] > 0:
                omap[f"log_sub_{box}_{dep}_drho"] = (float(np.log(d["drho"])), float(0.06 / d["drho"]))
            omap[f"sub_{box}_{dep}_dS"] = (float(d["dS"]), 0.08)
            omap[f"sub_{box}_{dep}_drho_T"] = (float(d["drho_T"]), 0.06)
            omap[f"sub_{box}_{dep}_drho_S"] = (float(d["drho_S"]), 0.06)
    omap["hist_rho_SPG_std"] = (float(woa["SPG_std"]["rho0"]), 0.08)
    omap["hist_rho_djfm_SPG_std"] = (float(obs["woa23_jfm"]["SPG_std"]["rho0"]), 0.08)
    omap["hist_rho_SPG_broad"] = (float(woa["SPG_broad"]["rho0"]), 0.08)
    omap["hist_rho_SPG_west"] = (float(woa["SPG_west"]["rho0"]), 0.08)
    omap["hist_rho_Lab_Sea"] = (float(woa["Lab_Sea"]["rho0"]), 0.08)
    omap["hist_rho_Irm_Sea"] = (float(woa["Irm_Sea"]["rho0"]), 0.08)
    omap["hist_sss_SPG_std"] = (float(woa["SPG_std"]["sss"]), 0.08)
    omap["hist_sss_SPG_west"] = (float(woa["SPG_west"]["sss"]), 0.08)
    omap["hist_sss_Lab_Sea"] = (float(woa["Lab_Sea"]["sss"]), 0.08)
    omap["hist_sst_SPG_std"] = (float(obs["ersstv5"]["SPG_std"]["sst"]), float(obs["ersstv5"]["SPG_std"]["sst_interann_sd"] / np.sqrt(30)))
    omap["hist_sst_djfm_SPG_std"] = (float(obs["ersstv5"]["SPG_std"]["sst_djfm"]), 0.15)
    omap["hist_sst_NA_dipole"] = (float(obs["ersstv5"]["NA_dipole"]), 0.15)
    omap["itcz_glob_ann"] = (float(obs["gpcp"]["itcz_glob_ann"]), float(obs["gpcp"]["itcz_glob_ann_sd"] / np.sqrt(30)))
    omap["itcz_atl_ann"] = (float(obs["gpcp"]["itcz_atl_ann"]), float(obs["gpcp"]["itcz_atl_ann_sd"] / np.sqrt(30)))
    omap["itcz_atl_jja"] = (float(obs["gpcp"]["itcz_atl_jja"]), 0.20)
    omap["itcz_atl_djf"] = (float(obs["gpcp"]["itcz_atl_djf"]), 0.20)
    omap["itcz_pac_ann"] = (float(obs["gpcp"]["itcz_pac_ann"]), 0.20)
    omap["pai_glob_ann"] = (float(obs["gpcp"]["pai_glob_ann"]), float(obs["gpcp"]["pai_glob_ann_sd"] / np.sqrt(30)))
    omap["pai_atl_ann"] = (float(obs["gpcp"]["pai_atl_ann"]), float(obs["gpcp"]["pai_atl_ann_sd"] / np.sqrt(30)))
    omap["pai_atl_jja"] = (float(obs["gpcp"]["pai_atl_jja"]), 0.05)
    omap["pai_pac_ann"] = (float(obs["gpcp"]["pai_pac_ann"]), 0.05)
    omap["hist_pr_SPG"] = (float(obs["gpcp"]["pr_SPG"]), 0.15)
    omap["hist_sic_SPG_mar"] = (float(obs["hadisst_ice"]["SPG_broad"]["sic_mar"]), float(obs["hadisst_ice"]["SPG_broad"]["sic_mar_sd"] / np.sqrt(30)))
    omap["hist_sic_SPG_ann"] = (float(obs["hadisst_ice"]["SPG_broad"]["sic_ann"]), float(obs["hadisst_ice"]["SPG_broad"]["sic_ann_sd"] / np.sqrt(30)))
    omap["hist_sic_GIN_mar"] = (float(obs["hadisst_ice"]["GIN"]["sic_mar"]), float(obs["hadisst_ice"]["GIN"]["sic_mar_sd"] / np.sqrt(30)))
    return omap


def run_selection_aware_analysis(df, obs, obs_preds):
    """
    Post-selection skill and uncertainty analysis accounting for selecting from all
    61 observable candidates (and the 48 directly observed subset with WOA23/ERSSTv5/
    HadISST/GPCP benchmarks).
    """
    obs_map = build_obs_map(obs)
    obs_preds_48 = [p for p in obs_preds if p in obs_map]
    alphas = [1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0]

    def eval_nested_suite(dsub, target, cands, group_col="family"):
        y = dsub[target].values.astype(float)
        g = dsub[group_col].values
        ug = np.unique(g)
        X = dsub[cands].values.astype(float)
        n = len(y); p = len(cands)
        ss_tot = float(np.sum((y - y.mean())**2))

        yh_argmax_lofo = np.empty(n)
        yh_argmax_lofo_sub = np.empty(n)
        yh_argmax_r2 = np.empty(n)
        yh_bic_bma = np.empty(n)
        yh_lofo_pos = np.empty(n)
        yh_ridge = np.empty(n)

        picks_lofo = []
        picks_lofo_sub = []
        picks_r2 = []
        fold_diag = []

        for fam in ug:
            tr = (g != fam); te = ~tr
            ytr = y[tr]; gtr = g[tr]; Xtr = X[tr]; Xte = X[te]
            n_tr = int(tr.sum())
            ybar_tr = float(np.mean(ytr))

            sc_lofo = np.full(p, -np.inf)
            sc_lofo_sub = np.full(p, -np.inf)
            sc_r2 = np.full(p, -np.inf)
            bic_vals = np.full(p, np.inf)
            fits = [None] * p

            for j in range(p):
                xj = Xtr[:, j]
                fits[j] = _fast_ols(xj, ytr)
                r2_f, _ = _lofo_col_score(xj, ytr, gtr, full_impute=True)
                sc_lofo[j] = r2_f
                if np.all(np.isfinite(Xte[:, j])):
                    r2_s, _ = _lofo_col_score(xj, ytr, gtr, full_impute=False)
                    sc_lofo_sub[j] = r2_s
                r2_in, sse_in = _insample_r2_sse(xj, ytr)
                sc_r2[j] = r2_in
                if np.isfinite(sse_in) and sse_in > 0:
                    bic_vals[j] = n_tr * np.log(sse_in / n_tr)

            def pred_col(j):
                fit = fits[j]
                if fit is None:
                    return np.full(int(te.sum()), ybar_tr)
                xte = Xte[:, j]
                return np.where(np.isfinite(xte), fit[1] + fit[0] * xte, ybar_tr)

            j_lofo = int(np.argmax(sc_lofo))
            j_lofo_sub = int(np.argmax(sc_lofo_sub))
            j_r2 = int(np.argmax(sc_r2))
            picks_lofo.append(cands[j_lofo])
            picks_lofo_sub.append(cands[j_lofo_sub])
            picks_r2.append(cands[j_r2])

            yh_argmax_lofo[te] = pred_col(j_lofo)
            yh_argmax_lofo_sub[te] = pred_col(j_lofo_sub)
            yh_argmax_r2[te] = pred_col(j_r2)

            # Exact parameter-free Raftery (1995) BIC BMA weights
            w_bic = np.exp(-0.5 * (bic_vals - np.min(bic_vals)))
            w_bic = np.where(np.isfinite(w_bic), w_bic, 0.0)
            w_bic = w_bic / w_bic.sum() if w_bic.sum() > 0 else np.ones(p) / p
            preds_mat = np.array([pred_col(j) for j in range(p)])
            yh_bic_bma[te] = np.sum(w_bic[:, None] * preds_mat, axis=0)

            # Parameter-free positive-LOFO linear weights w_j ~ max(0, R2_LOFO_j)
            w_pos = np.maximum(0.0, np.where(np.isfinite(sc_lofo), sc_lofo, 0.0))
            w_pos = w_pos / w_pos.sum() if w_pos.sum() > 0 else np.ones(p) / p
            yh_lofo_pos[te] = np.sum(w_pos[:, None] * preds_mat, axis=0)

            # Strictly nested Ridge across cands (inner LOFO chooses alpha)
            valid_c = np.sum(np.isfinite(Xtr), axis=0) >= 10
            Xtr_v = Xtr[:, valid_c]; Xte_v = Xte[:, valid_c]
            mu_v = np.nanmean(Xtr_v, axis=0); sd_v = np.nanstd(Xtr_v, axis=0)
            sd_v[sd_v <= 1e-12] = 1.0
            Xtr_s = np.where(np.isfinite(Xtr_v), (Xtr_v - mu_v) / sd_v, 0.0)
            Xte_s = np.where(np.isfinite(Xte_v), (Xte_v - mu_v) / sd_v, 0.0)
            best_a = 100.0; best_ar2 = -np.inf
            ug_in = np.unique(gtr)
            ss_tr = float(np.sum((ytr - ybar_tr)**2))
            for al in alphas:
                yi = np.empty(n_tr)
                for f2 in ug_in:
                    m2 = (gtr != f2)
                    yi[~m2] = Ridge(alpha=al).fit(Xtr_s[m2], ytr[m2]).predict(Xtr_s[~m2])
                r2i = 1.0 - float(np.sum((ytr - yi)**2)) / ss_tr
                if r2i > best_ar2:
                    best_ar2 = r2i; best_a = al
            yh_ridge[te] = Ridge(alpha=best_a).fit(Xtr_s, ytr).predict(Xte_s)

            # Fold-level switching diagnostic relative to fixed log_sub_SPG_broad_0_500_drho
            j_fix = cands.index("log_sub_SPG_broad_0_500_drho") if "log_sub_SPG_broad_0_500_drho" in cands else 0
            p_fix = pred_col(j_fix)
            fold_diag.append({
                "family": str(fam), "n_te": int(te.sum()),
                "picked_lofo": cands[j_lofo], "inner_lofo": float(sc_lofo[j_lofo]),
                "fixed_inner_lofo": float(sc_lofo[j_fix]),
                "sse_picked": float(np.sum((y[te] - yh_argmax_lofo[te])**2)),
                "sse_fixed": float(np.sum((y[te] - p_fix)**2)),
            })

        def pack(yh, picks=None):
            sse = float(np.sum((y - yh)**2))
            out = {"R2": float(1.0 - sse / ss_tot), "RMSE": float(np.sqrt(sse / n)), "MSE": float(sse / n)}
            if picks is not None:
                cnt = Counter(picks)
                out["top_picks"] = [[k, int(v)] for k, v in cnt.most_common(6)]
                out["n_unique_picks"] = int(len(cnt))
            return out

        fixed = {}
        for fc in ("log_sub_SPG_broad_0_500_drho", "log_sub_SPG_broad_50_1000_drho", "sub_SPG_std_0_500_R_hal", "sub_SPG_std_0_500_drho", "hist_rho_SPG_std"):
            r2f, ssef = _lofo_col_score(dsub[fc].values.astype(float), y, g, full_impute=True)
            fixed[fc] = {"R2": float(r2f), "RMSE": float(np.sqrt(ssef / n))}

        return {
            "N": int(n), "n_groups": int(len(ug)), "prior_sd": float(np.std(y, ddof=1)),
            "fixed_lofo": fixed,
            "nested_argmax_lofo": pack(yh_argmax_lofo, picks_lofo),
            "nested_argmax_lofo_subset": pack(yh_argmax_lofo_sub, picks_lofo_sub),
            "nested_argmax_r2": pack(yh_argmax_r2, picks_r2),
            "nested_bic_bma": pack(yh_bic_bma),
            "nested_lofo_pos_avg": pack(yh_lofo_pos),
            "nested_ridge": pack(yh_ridge),
            "fold_diagnostics": fold_diag,
        }

    d42 = df[df["log_sub_SPG_broad_0_500_drho"].notna()].reset_index(drop=True)
    dng41 = d42[~d42["model"].isin(["GISS-E2-1-G", "GISS-E2-2-G"])].reset_index(drop=True)
    d46 = df.reset_index(drop=True)
    dng44 = df[~df["model"].isin(["GISS-E2-1-G", "GISS-E2-2-G"])].reset_index(drop=True)

    nested_cv_61 = {}
    for tgt in ("Tstar_SPG_std", "Tstar_SPG_std_pi", "dSST_SPG_std"):
        nested_cv_61[tgt] = {}
        for tag, dbase, gcol in [
            ("sub42_family", d42, "family"),
            ("nogiss41_family", dng41, "family"),
            ("sub42_lineage", d42, "lineage"),
            ("nogiss41_lineage", dng41, "lineage"),
            ("all46_family", d46, "family"),
            ("nogiss44_family", dng44, "family"),
        ]:
            dd = dbase[dbase[tgt].notna()].reset_index(drop=True)
            nested_cv_61[tgt][tag] = eval_nested_suite(dd, tgt, obs_preds, group_col=gcol)

    # --- Selection-aware observational constraints across the exact 48 directly observed candidates ---
    def eval_obs48_constraints(dsub, target, nested_61_entry, B_boot=2000, seed=42):
        y = dsub[target].values.astype(float)
        g = dsub["family"].values
        ug = np.unique(g)
        X = dsub[obs_preds_48].values.astype(float)
        n = len(y); p = len(obs_preds_48)
        prior_mean = float(np.mean(y))
        prior_var = float(np.var(y, ddof=1))
        prior_sd = float(np.sqrt(prior_var))
        x_obs_vec = np.array([obs_map[c][0] for c in obs_preds_48])
        sig_vec = np.array([obs_map[c][1] for c in obs_preds_48])

        # First run outer nested CV strictly on obs_preds_48 for BIC-BMA, LOFO-pos-avg, and Ridge
        nest48 = eval_nested_suite(dsub, target, obs_preds_48, group_col="family")

        # (1) Calibrated single-predictor constraints (using nested 61-candidate MSE / R2!)
        headline_col = "sub_SPG_broad_50_1000_drho" if target == "dSST_SPG_std" else "log_sub_SPG_broad_0_500_drho"
        xh = dsub[headline_col].values.astype(float)
        xobs_h, sigx_h = obs_map[headline_col]
        xb = float(xh.mean()); vx = float(np.var(xh, ddof=1)); Sxx = float(np.sum((xh - xb)**2))
        cov_xy = float(np.cov(xh, y, ddof=1)[0, 1])
        b_h = float(cov_xy / vx); a_h = prior_mean - b_h * xb
        k_att = vx / (vx + sigx_h**2)
        mu_ols_h = a_h + b_h * xobs_h
        mu_bvn_h = prior_mean + (cov_xy / (vx + sigx_h**2)) * (xobs_h - xb)

        def cal_from_nested(r2_nest, mse_nest):
            # Nested-MSE calibrated OLS predictive variance (includes extrapolation & obs error)
            var_ols_cal = mse_nest * (1.0 + 1.0 / n + ((xobs_h - xb)**2 + sigx_h**2) / Sxx) + (b_h**2) * (sigx_h**2)
            # Nested-R2 calibrated BVN variance (clamping R2 >= 0)
            r2_pos = max(0.0, r2_nest)
            var_bvn_cal = prior_var * (1.0 - r2_pos * k_att)
            return {
                "predictor": headline_col, "nested_R2": float(r2_nest), "nested_RMSE": float(np.sqrt(mse_nest)),
                "ols_mean": float(mu_ols_h), "ols_sd": float(np.sqrt(var_ols_cal)),
                "ols_vr_pct": float(100.0 * (1.0 - var_ols_cal / prior_var)),
                "ols_ci90": [float(mu_ols_h - 1.645 * np.sqrt(var_ols_cal)), float(mu_ols_h + 1.645 * np.sqrt(var_ols_cal))],
                "bvn_mean": float(mu_bvn_h), "bvn_sd": float(np.sqrt(var_bvn_cal)),
                "bvn_vr_pct": float(100.0 * (1.0 - var_bvn_cal / prior_var)),
                "bvn_ci90": [float(mu_bvn_h - 1.645 * np.sqrt(var_bvn_cal)), float(mu_bvn_h + 1.645 * np.sqrt(var_bvn_cal))],
            }

        cal_argmax_lofo = cal_from_nested(nested_61_entry["nested_argmax_lofo"]["R2"], nested_61_entry["nested_argmax_lofo"]["MSE"])
        cal_argmax_r2   = cal_from_nested(nested_61_entry["nested_argmax_r2"]["R2"],   nested_61_entry["nested_argmax_r2"]["MSE"])

        # (2) Parameter-free model averages over obs_preds_48 (BIC-BMA & positive-LOFO linear avg)
        # Compute full-sample weights + individual obs predictions + full law-of-total-variance budget
        bic_full = np.full(p, np.inf); r2_lofo_full = np.full(p, -np.inf)
        mus_full = np.zeros(p); bsigs_full = np.zeros(p)
        for j in range(p):
            xj = X[:, j]
            fit = _fast_ols(xj, y)
            if fit is not None:
                mus_full[j] = fit[1] + fit[0] * x_obs_vec[j]
                bsigs_full[j] = abs(fit[0] * sig_vec[j])
            _, sse_in = _insample_r2_sse(xj, y)
            if np.isfinite(sse_in) and sse_in > 0:
                bic_full[j] = n * np.log(sse_in / n)
            r2_lofo_full[j], _ = _lofo_col_score(xj, y, g, full_impute=True)

        w_bic = np.exp(-0.5 * (bic_full - np.min(bic_full)))
        w_bic /= w_bic.sum()
        w_pos = np.maximum(0.0, r2_lofo_full)
        w_pos = w_pos / w_pos.sum() if w_pos.sum() > 0 else np.ones(p) / p

        def pack_bma(w, mse_nest, r2_nest):
            mu_bar = float(np.sum(w * mus_full))
            var_between = float(np.sum(w * (mus_full - mu_bar)**2))
            var_obs_corr = float((np.sum(w * bsigs_full))**2)
            var_tot = mse_nest + var_between + var_obs_corr
            sd_tot = float(np.sqrt(var_tot))
            return {
                "nested_R2_obs48": float(r2_nest), "nested_RMSE_obs48": float(np.sqrt(mse_nest)),
                "mu_obs": mu_bar,
                "sd_between_models": float(np.sqrt(var_between)),
                "sd_obs_corr": float(np.sqrt(var_obs_corr)),
                "tot_sd": sd_tot,
                "vr_pct": float(100.0 * (1.0 - var_tot / prior_var)),
                "ci90": [float(mu_bar - 1.645 * sd_tot), float(mu_bar + 1.645 * sd_tot)],
                "eff_models": float(1.0 / np.sum(w**2)),
            }

        bic_bma_ec = pack_bma(w_bic, nest48["nested_bic_bma"]["MSE"], nest48["nested_bic_bma"]["R2"])
        lofo_pos_ec = pack_bma(w_pos, nest48["nested_lofo_pos_avg"]["MSE"], nest48["nested_lofo_pos_avg"]["R2"])

        # (3) Strictly nested Ridge over obs_preds_48
        mu_x = np.nanmean(X, axis=0); sd_x = np.nanstd(X, axis=0); sd_x[sd_x <= 1e-12] = 1.0
        Xs = np.where(np.isfinite(X), (X - mu_x) / sd_x, 0.0)
        best_a = 100.0; best_ar2 = -np.inf
        ss_tot_y = float(np.sum((y - prior_mean)**2))
        for al in alphas:
            yi = np.empty(n)
            for fam in ug:
                m2 = (g != fam)
                yi[~m2] = Ridge(alpha=al).fit(Xs[m2], y[m2]).predict(Xs[~m2])
            r2i = 1.0 - float(np.sum((y - yi)**2)) / ss_tot_y
            if r2i > best_ar2:
                best_ar2 = r2i; best_a = al
        reg_r = Ridge(alpha=best_a).fit(Xs, y)
        mu_ridge = float(reg_r.predict(((x_obs_vec - mu_x) / sd_x)[None, :])[0])
        w_lin = reg_r.coef_ / sd_x
        var_obs_ind = float(np.sum((w_lin * sig_vec)**2))
        grp_var = 0.0
        for grp_fn in [lambda c: c.startswith(("sub_", "log_sub_", "hist_rho_", "hist_sss_")),
                       lambda c: c.startswith("hist_sst_"),
                       lambda c: c.startswith("hist_sic_"),
                       lambda c: c.startswith(("itcz_", "pai_", "hist_pr_"))]:
            idx_g = [i for i, c in enumerate(obs_preds_48) if grp_fn(c)]
            if idx_g:
                grp_var += float(np.sum(np.abs(w_lin[idx_g] * sig_vec[idx_g])))**2
        mse_r = nest48["nested_ridge"]["MSE"]
        sd_r_ind = float(np.sqrt(mse_r + var_obs_ind))
        sd_r_cor = float(np.sqrt(mse_r + grp_var))
        ridge_ec = {
            "nested_R2_obs48": float(nest48["nested_ridge"]["R2"]),
            "nested_RMSE_obs48": float(nest48["nested_ridge"]["RMSE"]),
            "best_alpha": float(best_a), "mu_obs": mu_ridge,
            "sd_indep_obs": sd_r_ind, "vr_indep_pct": float(100.0 * (1.0 - (mse_r + var_obs_ind) / prior_var)),
            "sd_corr_obs": sd_r_cor, "vr_corr_pct": float(100.0 * (1.0 - (mse_r + grp_var) / prior_var)),
            "ci90_corr": [float(mu_ridge - 1.645 * sd_r_cor), float(mu_ridge + 1.645 * sd_r_cor)],
        }

        # (4) Family-cluster bootstrap with full argmax(R2) re-selection across obs_preds_48
        rng = np.random.default_rng(seed)
        fam_rows = [np.where(g == f)[0] for f in ug]
        n_fams = len(ug)
        mu_b = np.empty(B_boot); pred_b = np.empty(B_boot)
        r2_in_b = np.empty(B_boot); r2_oob_b = np.empty(B_boot)
        picks_b = []
        for b in range(B_boot):
            draw = rng.integers(0, n_fams, size=n_fams)
            in_set = set(draw.tolist())
            idx_in = np.concatenate([fam_rows[k] for k in draw])
            oob_list = [fam_rows[k] for k in range(n_fams) if k not in in_set]
            yi = y[idx_in]; yibar = float(np.mean(yi))
            ss_i = float(np.sum((yi - yibar)**2))
            best_r2 = -np.inf; best_j = 0; best_fit = (0.0, yibar)
            if ss_i > 1e-12:
                for j in range(p):
                    xi = X[idx_in, j]
                    fit = _fast_ols(xi, yi)
                    if fit is None or fit[2] < 8:
                        continue
                    yh_i = np.where(np.isfinite(xi), fit[1] + fit[0] * xi, yibar)
                    r2j = 1.0 - float(np.sum((yi - yh_i)**2)) / ss_i
                    if r2j > best_r2:
                        best_r2 = r2j; best_j = j; best_fit = (fit[0], fit[1])
            picks_b.append(obs_preds_48[best_j])
            r2_in_b[b] = best_r2
            if oob_list:
                idx_oob = np.concatenate(oob_list)
                yo = y[idx_oob]; xo = X[idx_oob, best_j]
                yh_o = np.where(np.isfinite(xo), best_fit[1] + best_fit[0] * xo, yibar)
                ss_o = float(np.sum((yo - yo.mean())**2))
                r2_oob_b[b] = 1.0 - float(np.sum((yo - yh_o)**2)) / ss_o if ss_o > 1e-12 else np.nan
                oob_rmse = float(np.sqrt(np.mean((yo - yh_o)**2)))
            else:
                r2_oob_b[b] = np.nan; oob_rmse = prior_sd
            x_draw = rng.normal(x_obs_vec[best_j], sig_vec[best_j])
            mu_b[b] = best_fit[1] + best_fit[0] * x_draw
            pred_b[b] = mu_b[b] + rng.normal(0.0, oob_rmse)

        boot_ec = {
            "B": int(B_boot),
            "boot_in_R2_med": float(np.nanmedian(r2_in_b)),
            "boot_oob_R2_med": float(np.nanmedian(r2_oob_b)),
            "mu_boot_mean": float(np.mean(mu_b)), "mu_boot_sd": float(np.std(mu_b, ddof=1)),
            "pred_mean": float(np.mean(pred_b)), "pred_sd": float(np.std(pred_b, ddof=1)),
            "pred_ci90": [float(np.quantile(pred_b, 0.05)), float(np.quantile(pred_b, 0.95))],
            "pred_vr_pct": float(100.0 * (1.0 - np.var(pred_b, ddof=1) / prior_var)),
            "top_picks": [[k, int(v)] for k, v in Counter(picks_b).most_common(6)],
        }

        # (5) Pre-specified / canonical target-box single predictors (LOFO-MSE calibrated, no 61-candidate search)
        prespec = {}
        for pc in ("sub_SPG_std_0_500_drho", "log_sub_SPG_broad_50_1000_drho", "hist_rho_SPG_std", "hist_sic_SPG_mar", "itcz_atl_ann"):
            xp = dsub[pc].values.astype(float)
            okp = np.isfinite(xp)
            if okp.sum() < 10:
                continue
            r2_p, sse_p = _lofo_col_score(xp[okp], y[okp], g[okp], full_impute=False)
            mse_p = sse_p / float(okp.sum())
            xobs_p, sigx_p = obs_map[pc]
            xpm = float(xp[okp].mean()); vxp = float(np.var(xp[okp], ddof=1)); sxxp = float(np.sum((xp[okp] - xpm)**2))
            ypm = float(y[okp].mean()); vyp = float(np.var(y[okp], ddof=1))
            bp = float(np.cov(xp[okp], y[okp], ddof=1)[0, 1] / vxp); ap = ypm - bp * xpm
            mu_p = ap + bp * xobs_p
            var_p_ols = mse_p * (1.0 + 1.0 / okp.sum() + ((xobs_p - xpm)**2 + sigx_p**2) / sxxp) + (bp**2) * (sigx_p**2)
            prespec[pc] = {
                "N": int(okp.sum()), "lofo_R2": float(r2_p), "lofo_RMSE": float(np.sqrt(mse_p)),
                "ols_mean": float(mu_p), "ols_sd_lofo_cal": float(np.sqrt(var_p_ols)),
                "ols_vr_lofo_cal_pct": float(100.0 * (1.0 - var_p_ols / vyp)),
            }

        return {
            "N": int(n), "n_families": int(n_fams), "n_obs_cands": int(p),
            "prior_mean": prior_mean, "prior_sd": prior_sd,
            "argmax_lofo_calibrated": cal_argmax_lofo,
            "argmax_r2_calibrated": cal_argmax_r2,
            "bic_bma_obs48": bic_bma_ec,
            "lofo_pos_avg_obs48": lofo_pos_ec,
            "nested_ridge_obs48": ridge_ec,
            "family_bootstrap_reselect_obs48": boot_ec,
            "prespecified_lofo_calibrated": prespec,
        }

    sel_ec_obs48 = {}
    for tgt in ("Tstar_SPG_std", "Tstar_SPG_std_pi", "dSST_SPG_std"):
        sel_ec_obs48[tgt] = {}
        for tag, dbase, n61_key in [("sub42", d42, "sub42_family"), ("nogiss41", dng41, "nogiss41_family")]:
            dd = dbase[dbase[tgt].notna()].reset_index(drop=True)
            sel_ec_obs48[tgt][tag] = eval_obs48_constraints(dd, tgt, nested_cv_61[tgt][n61_key], B_boot=2000, seed=42)

    # --- (6) Fast vectorized helpers for Westfall-Young 61-candidate permutation test,
    #         strictly out-of-sample 90% PI calibration & CRPS/NLL audit, and cross-box nested CV ---
    def _prep_group_struct(X_raw, g_labels):
        N_, P_ = X_raw.shape
        cm = np.nanmean(X_raw, axis=0)
        cm = np.where(np.isfinite(cm), cm, 0.0)
        X_ = np.where(np.isfinite(X_raw), X_raw, cm[None, :])
        uniq, g_idx = np.unique(g_labels, return_inverse=True)
        G_ = len(uniq)
        M = np.zeros((G_, N_), dtype=float)
        M[g_idx, np.arange(N_)] = 1.0
        n_tr = (N_ - M.sum(axis=1))[:, None]
        sum_x = X_.sum(axis=0)[None, :]
        sum_x2 = (X_ * X_).sum(axis=0)[None, :]
        sx_tr = sum_x - (M @ X_)
        sx2_tr = sum_x2 - (M @ (X_ * X_))
        mx_tr = sx_tr / n_tr
        sxx_tr = sx2_tr - n_tr * mx_tr * mx_tr
        ok_g = sxx_tr > 1e-12
        inv_sxx_tr = np.where(ok_g, 1.0 / np.where(ok_g, sxx_tr, 1.0), 0.0)
        xm = X_.mean(axis=0)
        Xc = X_ - xm[None, :]
        sxx = np.sum(Xc * Xc, axis=0)
        ok = sxx > 1e-12
        inv_sxx = np.where(ok, 1.0 / np.where(ok, sxx, 1.0), 0.0)
        return {
            "N": N_, "P": P_, "G": G_, "X": X_, "cm": cm, "g_idx": g_idx, "M": M,
            "n_tr": n_tr, "mx_tr": mx_tr, "inv_sxx_tr": inv_sxx_tr,
            "xm": xm, "Xc": Xc, "sxx": sxx, "inv_sxx": inv_sxx, "ok": ok,
        }

    def _lofo_from_struct(st, y_):
        N_ = st["N"]; X_ = st["X"]
        ym = float(y_.mean()); yc = y_ - ym
        syy = float(np.dot(yc, yc))
        b = (st["Xc"].T @ yc) * st["inv_sxx"]
        a = ym - b * st["xm"]
        Yhat_in = a[None, :] + X_ * b[None, :]
        rss_in = np.sum((y_[:, None] - Yhat_in) ** 2, axis=0)
        r2_in = np.where(st["ok"] & (syy > 1e-12), 1.0 - rss_in / syy, -1e9)
        bic = N_ * np.log(np.maximum(rss_in / N_, 1e-12)) + 2.0 * np.log(N_)
        w_bic = np.exp(-0.5 * (bic - np.min(bic))); w_bic /= w_bic.sum()

        sy_tr = (float(y_.sum()) - (st["M"] @ y_))[:, None]
        sxy_tr = (X_ * y_[:, None]).sum(axis=0)[None, :] - (st["M"] @ (X_ * y_[:, None]))
        my_tr = sy_tr / st["n_tr"]
        sxy_c = sxy_tr - st["n_tr"] * st["mx_tr"] * my_tr
        bg = sxy_c * st["inv_sxx_tr"]
        ag = my_tr - bg * st["mx_tr"]
        Yhat_lofo = ag[st["g_idx"]] + X_ * bg[st["g_idx"]]
        sse_lofo = np.sum((y_[:, None] - Yhat_lofo) ** 2, axis=0)
        r2_lofo = np.where(st["ok"] & (syy > 1e-12), 1.0 - sse_lofo / syy, -1e9)
        return a, b, rss_in, r2_in, w_bic, r2_lofo

    def _prep_outer_folds(X_raw, g_labels):
        uniq, g_idx = np.unique(g_labels, return_inverse=True)
        folds = []
        for k in range(len(uniq)):
            te = (g_idx == k); tr = ~te
            st = _prep_group_struct(X_raw[tr], g_labels[tr])
            X_te = np.where(np.isfinite(X_raw[te]), X_raw[te], st["cm"][None, :])
            folds.append((tr, te, st, X_te))
        return folds

    def _nested_from_folds(folds, y_):
        N_ = len(y_)
        yh_lofo = np.empty(N_); yh_r2 = np.empty(N_); yh_bic = np.empty(N_); yh_lpos = np.empty(N_)
        for tr, te, st, X_te in folds:
            a, b, _, r2_in, w_bic, r2_lofo = _lofo_from_struct(st, y_[tr])
            Yhat_te = a[None, :] + X_te * b[None, :]
            yh_lofo[te] = Yhat_te[:, int(np.argmax(r2_lofo))]
            yh_r2[te] = Yhat_te[:, int(np.argmax(r2_in))]
            yh_bic[te] = Yhat_te @ w_bic
            w_lp = np.maximum(0.0, r2_lofo)
            s_ = w_lp.sum()
            yh_lpos[te] = (Yhat_te @ (w_lp / s_)) if s_ > 0 else float(y_[tr].mean())
        sst = float(np.sum((y_ - y_.mean()) ** 2))
        return (
            1.0 - float(np.sum((y_ - yh_lofo) ** 2)) / sst,
            1.0 - float(np.sum((y_ - yh_r2) ** 2)) / sst,
            1.0 - float(np.sum((y_ - yh_bic) ** 2)) / sst,
            1.0 - float(np.sum((y_ - yh_lpos) ** 2)) / sst,
        )

    def _gauss_crps(y_val, mu_val, sd_val):
        z = (y_val - mu_val) / sd_val
        return sd_val * (z * (2.0 * stats.norm.cdf(z) - 1.0) + 2.0 * stats.norm.pdf(z) - 1.0 / np.sqrt(np.pi))

    def _gauss_nll(y_val, mu_val, sd_val):
        return 0.5 * np.log(2.0 * np.pi * sd_val * sd_val) + 0.5 * ((y_val - mu_val) / sd_val) ** 2

    # Cross-box nested 61-candidate CV on Tstar_WHSST_fan and Tstar_NA_PC1
    cross_box_nested = {}
    for tgt in ("Tstar_WHSST_fan", "Tstar_NA_PC1"):
        cross_box_nested[tgt] = {}
        for tag, dbase in [("sub42", d42), ("nogiss41", dng41)]:
            dd = dbase[dbase[tgt].notna()].reset_index(drop=True)
            Xm = dd[obs_preds].to_numpy(dtype=float)
            ym = dd[tgt].to_numpy(dtype=float)
            gm = dd["family"].to_numpy()
            stm = _prep_group_struct(Xm, gm)
            fldm = _prep_outer_folds(Xm, gm)
            _, _, _, r2m, _, lofom = _lofo_from_struct(stm, ym)
            al, ar, bb, lp = _nested_from_folds(fldm, ym)
            j0 = obs_preds.index("log_sub_SPG_broad_0_500_drho")
            cross_box_nested[tgt][tag] = {
                "N": int(len(dd)),
                "fixed_0_500_lofo_R2": float(lofom[j0]),
                "max_fixed_lofo_R2": float(lofom.max()),
                "max_in_R2": float(r2m.max()),
                "nested_argmax_lofo_R2": float(al),
                "nested_argmax_r2_R2": float(ar),
                "nested_bic_bma_R2": float(bb),
                "nested_lofo_pos_avg_R2": float(lp),
            }

    # Westfall-Young 61-candidate permutation test (B=1000) + Out-of-sample calibration audit
    rng_wy = np.random.default_rng(20261227)
    B_wy = 1000
    wy_perm = {}
    oos_calib = {}
    for tgt in ("Tstar_SPG_std", "Tstar_SPG_std_pi", "dSST_SPG_std"):
        wy_perm[tgt] = {}
        oos_calib[tgt] = {}
        for tag, dbase in [("sub42", d42), ("nogiss41", dng41)]:
            dd = dbase[dbase[tgt].notna()].reset_index(drop=True)
            # (a) Exact 24-family-mean Westfall-Young permutation
            fdf = dd.groupby("family", as_index=False)[obs_preds + [tgt]].mean()
            Xf = fdf[obs_preds].to_numpy(dtype=float)
            yf = fdf[tgt].to_numpy(dtype=float)
            gf = np.arange(len(fdf))
            stf = _prep_group_struct(Xf, gf)
            fldf = _prep_outer_folds(Xf, gf)
            _, _, _, r2f, _, loof = _lofo_from_struct(stf, yf)
            obs_nf = _nested_from_folds(fldf, yf)
            c_mr2 = c_mloo = c_arg = c_bic = c_lp = 0
            null_mr2 = np.empty(B_wy)
            for b_i in range(B_wy):
                yp = rng_wy.permutation(yf)
                _, _, _, pr2, _, ploo = _lofo_from_struct(stf, yp)
                pnf = _nested_from_folds(fldf, yp)
                null_mr2[b_i] = float(pr2.max())
                c_mr2 += int(pr2.max() >= r2f.max())
                c_mloo += int(ploo.max() >= loof.max())
                c_arg += int(pnf[0] >= obs_nf[0])
                c_bic += int(pnf[2] >= obs_nf[2])
                c_lp += int(pnf[3] >= obs_nf[3])

            # (b) Full-N model permutation on exact nested LOFO
            Xm = dd[obs_preds].to_numpy(dtype=float)
            ym = dd[tgt].to_numpy(dtype=float)
            gm = dd["family"].to_numpy()
            stm = _prep_group_struct(Xm, gm)
            fldm = _prep_outer_folds(Xm, gm)
            _, _, _, r2m, _, lofom = _lofo_from_struct(stm, ym)
            obs_nm = _nested_from_folds(fldm, ym)
            cm_mr2 = cm_mloo = cm_arg = cm_bic = cm_lp = 0
            for _ in range(B_wy):
                yp = rng_wy.permutation(ym)
                _, _, _, pr2, _, ploo = _lofo_from_struct(stm, yp)
                pnm = _nested_from_folds(fldm, yp)
                cm_mr2 += int(pr2.max() >= r2m.max())
                cm_mloo += int(ploo.max() >= lofom.max())
                cm_arg += int(pnm[0] >= obs_nm[0])
                cm_bic += int(pnm[2] >= obs_nm[2])
                cm_lp += int(pnm[3] >= obs_nm[3])

            wy_perm[tgt][tag] = {
                "B": int(B_wy),
                "exact_24fam": {
                    "n_families": int(len(fdf)),
                    "max_r2": float(r2f.max()), "null95_max_r2": float(np.percentile(null_mr2, 95)),
                    "p_max_r2": float((c_mr2 + 1) / (B_wy + 1)),
                    "max_loo_r2": float(loof.max()), "p_max_loo": float((c_mloo + 1) / (B_wy + 1)),
                    "nested_argmax_loo_r2": float(obs_nf[0]), "p_argmax_loo": float((c_arg + 1) / (B_wy + 1)),
                    "nested_bic_bma_r2": float(obs_nf[2]), "p_bic_bma": float((c_bic + 1) / (B_wy + 1)),
                    "nested_loo_pos_r2": float(obs_nf[3]), "p_loo_pos": float((c_lp + 1) / (B_wy + 1)),
                },
                "full_N_lofo": {
                    "N": int(len(dd)),
                    "max_r2": float(r2m.max()), "p_max_r2": float((cm_mr2 + 1) / (B_wy + 1)),
                    "max_lofo_r2": float(lofom.max()), "p_max_lofo": float((cm_mloo + 1) / (B_wy + 1)),
                    "nested_argmax_lofo_r2": float(obs_nm[0]), "p_argmax_lofo": float((cm_arg + 1) / (B_wy + 1)),
                    "nested_bic_bma_r2": float(obs_nm[2]), "p_bic_bma": float((cm_bic + 1) / (B_wy + 1)),
                    "nested_lofo_pos_r2": float(obs_nm[3]), "p_lofo_pos": float((cm_lp + 1) / (B_wy + 1)),
                },
            }

            # (c) Strictly out-of-sample 90% PI empirical coverage & proper scoring (CRPS / NLL)
            N_ = len(ym)
            c_methods = ("prior", "naive_ols_sel", "naive_bvn_sel", "sel_argmax_lofo", "sel_bic_bma", "sel_lofo_pos")
            mu_a = {m_: np.zeros(N_) for m_ in c_methods}
            sd_a = {m_: np.zeros(N_) for m_ in c_methods}
            for tr, te, st, X_te in fldm:
                y_tr = ym[tr]; n_tr = len(y_tr)
                a, b, rss_in, r2_in, w_bic, r2_lofo = _lofo_from_struct(st, y_tr)
                Yhat_te = a[None, :] + X_te * b[None, :]
                mu_p = float(y_tr.mean())
                sd_p = float(np.std(y_tr, ddof=1) * np.sqrt(1.0 + 1.0 / n_tr))
                mu_a["prior"][te] = mu_p; sd_a["prior"][te] = sd_p

                j_star = int(np.argmax(r2_lofo))
                mu_j = Yhat_te[:, j_star]
                sf_j = float(np.sqrt(rss_in[j_star] / (n_tr - 2)))
                lev_j = 1.0 + 1.0 / n_tr + (X_te[:, j_star] - st["xm"][j_star]) ** 2 * st["inv_sxx"][j_star]
                mu_a["naive_ols_sel"][te] = mu_j; sd_a["naive_ols_sel"][te] = sf_j * np.sqrt(lev_j)

                r2_j = max(0.0, float(r2_in[j_star]))
                mu_a["naive_bvn_sel"][te] = mu_j
                sd_a["naive_bvn_sel"][te] = float(np.std(y_tr, ddof=1)) * np.sqrt(max(1e-6, 1.0 - r2_j))

                # Inner nested CV strictly inside training fold (zero test-fold leakage)
                inner_flds = _prep_outer_folds(Xm[tr], gm[tr])
                in_al, _, in_bb, in_lp = _nested_from_folds(inner_flds, y_tr)
                sst_tr = float(np.sum((y_tr - y_tr.mean()) ** 2))
                mse_in_arg = max(1e-8, (1.0 - in_al) * sst_tr / n_tr)
                lev_ex = (1.0 / n_tr + (X_te[:, j_star] - st["xm"][j_star]) ** 2 * st["inv_sxx"][j_star]) * (sf_j ** 2)
                mu_a["sel_argmax_lofo"][te] = mu_j; sd_a["sel_argmax_lofo"][te] = np.sqrt(mse_in_arg + lev_ex)

                mu_bic = Yhat_te @ w_bic
                var_betw_bic = ((Yhat_te - mu_bic[:, None]) ** 2) @ w_bic
                mse_in_bic = max(1e-8, (1.0 - in_bb) * sst_tr / n_tr)
                mu_a["sel_bic_bma"][te] = mu_bic; sd_a["sel_bic_bma"][te] = np.sqrt(mse_in_bic + var_betw_bic)

                w_lp = np.maximum(0.0, r2_lofo)
                if w_lp.sum() > 0:
                    w_lp /= w_lp.sum()
                    mu_lp = Yhat_te @ w_lp
                    var_betw_lp = ((Yhat_te - mu_lp[:, None]) ** 2) @ w_lp
                else:
                    mu_lp = np.full(int(np.sum(te)), mu_p); var_betw_lp = np.zeros(int(np.sum(te)))
                mse_in_lp = max(1e-8, (1.0 - in_lp) * sst_tr / n_tr)
                mu_a["sel_lofo_pos"][te] = mu_lp; sd_a["sel_lofo_pos"][te] = np.sqrt(mse_in_lp + var_betw_lp)

            crps_p = float(np.mean(_gauss_crps(ym, mu_a["prior"], sd_a["prior"])))
            cal_rec = {"N": int(N_), "nominal_cov90": 0.90, "methods": {}}
            for m_ in c_methods:
                in90 = np.abs(ym - mu_a[m_]) <= 1.6448536269514722 * sd_a[m_]
                crps_m = float(np.mean(_gauss_crps(ym, mu_a[m_], sd_a[m_])))
                nll_m = float(np.mean(_gauss_nll(ym, mu_a[m_], sd_a[m_])))
                cal_rec["methods"][m_] = {
                    "cov90": float(np.mean(in90)),
                    "n_in90": int(np.sum(in90)),
                    "mean_sd": float(np.mean(sd_a[m_])),
                    "crps": crps_m,
                    "crpss": float(1.0 - crps_m / crps_p),
                    "nll": nll_m,
                }
            oos_calib[tgt][tag] = cal_rec

    return {
        "n_observable_candidates": int(len(obs_preds)),
        "n_directly_observed_candidates": int(len(obs_preds_48)),
        "directly_observed_candidates": obs_preds_48,
        "nested_cv_61_candidates": nested_cv_61,
        "cross_box_nested_cv_61": cross_box_nested,
        "selection_aware_ec_obs48": sel_ec_obs48,
        "westfall_young_61_perm": wy_perm,
        "out_of_sample_calibration_audit": oos_calib,
    }


def load_merged(in_dir):
    d2 = pd.read_csv(os.path.join(in_dir, "cmip6_2d_summary.csv"))
    d2 = d2.drop(columns=[c for c in d2.columns if "amoc" in c])
    am = pd.read_csv(os.path.join(in_dir, "cmip6_amoc_verified.csv"))
    sb = pd.read_csv(os.path.join(in_dir, "cmip6_subsurf_summary.csv"))
    obs = json.load(open(os.path.join(in_dir, "obs_constraints.json")))
    df = d2.merge(am, on="model", how="left").merge(sb, on="model", how="left")

    # Audit fixes documented explicitly in solution.md:
    # 1) E3SM-1-0 historical r1i1p1f1 msftmz is identically ~0.0 Sv in Pangeo GCS -> mask to NaN
    for c in ["amoc26_hist", "amoc40_hist", "amoc45_hist", "amocmax_hist"]:
        df.loc[df["model"] == "E3SM-1-0", c] = np.nan
    # 2) KACE-1-0-G gr sos is corrupted (6.6-21.4 psu in SPG_std) and hist sst is 14.26 C -> mask
    for c in df.columns:
        if any(k in c for k in ["hist_sss", "hist_rho", "a4_y1_rho", "dSSS", "drho_SPG", "hist_sst"]):
            df.loc[df["model"] == "KACE-1-0-G", c] = np.nan

    # Family / lineage / Ma2026 flags
    df["family"] = df["model"].map(FAMILY).fillna(df["model"])
    df["lineage"] = df["model"].map(LINEAGE).fillna(df["model"])
    df["in_ma_all"] = df["model"].isin(MA_CMIP6_ALL)
    df["in_ma_constr"] = df["model"].isin(MA_CMIP6_CONSTR)

    # Log transforms of positive total stratification (nonlinear check!)
    for col in ["sub_SPG_std_0_500_drho", "sub_SPG_broad_0_500_drho",
                "sub_SPG_broad_50_1000_drho", "sub_SPG_std_50_1000_drho",
                "sub_SPG_west_0_500_drho"]:
        if col in df.columns:
            df["log_" + col] = np.where(df[col] > 0, np.log(df[col]), np.nan)

    # Derived SST biases (model minus ERSSTv5 / WOA23)
    for box in ["SPG_std", "SPG_broad", "SPG_west", "SPG_east", "NA_subtrop"]:
        if f"hist_sst_{box}" in df.columns:
            df[f"sst_bias_ersst_{box}"] = df[f"hist_sst_{box}"] - obs["ersstv5"][box]["sst"]
            df[f"sst_bias_woa_{box}"] = df[f"hist_sst_{box}"] - obs["woa23"][box]["sst"]
    df["sst_dipole_bias_ersst"] = df["hist_sst_NA_dipole"] - obs["ersstv5"]["NA_dipole"]

    # Load 2x2 deg T* fields
    npz = np.load(os.path.join(in_dir, "cmip6_Tstar_2deg.npz"), allow_pickle=True)
    models_npz = list(npz["models"])
    lat = npz["lat"]; lon = npz["lon"]
    LON2, LAT2 = np.meshgrid(lon, lat)
    w2 = np.maximum(np.cos(np.deg2rad(LAT2)), 0.0)
    Tstar_131 = npz["Tstar_131"]
    Tstar_pi = npz["Tstar_pi"]
    Tstar_121 = npz["Tstar_121_150"]
    idx_map = {m: i for i, m in enumerate(models_npz)}

    # Fan et al. (2026) exact WHSST box (45-60N, 50-20W) from 2x2 deg T*
    def bm2(stack, lat0, lat1, lon0, lon1):
        m = (LAT2 >= lat0) & (LAT2 <= lat1) & (LON2 >= lon0) & (LON2 <= lon1)
        out = []
        for i in range(stack.shape[0]):
            f = stack[i]; ok = m & np.isfinite(f)
            out.append(float(np.sum(f[ok]*w2[ok])/np.sum(w2[ok])) if np.any(ok) else np.nan)
        return out
    df["Tstar_WHSST_fan"] = df["model"].map(dict(zip(models_npz, bm2(Tstar_131, 45, 60, -50, -20))))
    df["Tstar_WHSST_fan_121_150"] = df["model"].map(dict(zip(models_npz, bm2(Tstar_121, 45, 60, -50, -20))))
    df["Tstar_WHSST_fan_pi"] = df["model"].map(dict(zip(models_npz, bm2(Tstar_pi, 45, 60, -50, -20))))

    # NA EOF1/EOF2 across all 46 models (20-65N, 70W-0E, ocean points >=90% valid)
    na_m = ((LAT2 >= 20) & (LAT2 <= 65) & (LON2 >= -70) & (LON2 <= 0)
            & ~((LAT2 > 52) & (LON2 < -62)) & ~((LAT2 < 46) & (LON2 > -5)))
    eof_m = na_m & (np.mean(np.isfinite(Tstar_131), axis=0) >= 0.90)
    X = np.array([Tstar_131[idx_map[m]][eof_m] for m in df["model"]], dtype=np.float64)
    cmeans = np.nanmean(X, axis=0)
    inds = np.where(~np.isfinite(X)); X[inds] = cmeans[inds[1]]
    sw = np.sqrt(w2[eof_m] / np.sum(w2[eof_m]))
    U, S, Vt = np.linalg.svd((X - X.mean(axis=0)) * sw, full_matrices=False)
    evr = (S**2) / np.sum(S**2)
    pc1 = U[:, 0] * S[0]
    if np.corrcoef(pc1, df["Tstar_SPG_std"])[0, 1] < 0:
        pc1 = -pc1
    df["Tstar_NA_PC1"] = pc1
    df["Tstar_NA_PC2"] = U[:, 1] * S[1]

    # Ferster-style AMOC-SST sensitivity (n=17 A4 AMOC models)
    df["sens_dSST_per_Sv"] = np.where(df["damoc26"].abs() > 0.1, df["dSST_SPG_std"] / df["damoc26"], np.nan)
    df["sens_Tstar_per_SvK"] = np.where(df["damoc26_perK"].abs() > 0.1, df["Tstar_SPG_std"] / df["damoc26_perK"], np.nan)

    return df, obs, (models_npz, idx_map, lat, lon, LAT2, LON2, w2, na_m, Tstar_131, Tstar_pi, Tstar_121, evr)


def main():
    t0 = time.time()
    in_dir = sys.argv[1] if len(sys.argv) > 1 else "data"
    out_dir = sys.argv[2] if len(sys.argv) > 2 else "results"
    os.makedirs(out_dir, exist_ok=True)

    df, obs, grid = load_merged(in_dir)
    models_npz, idx_map, lat, lon, LAT2, LON2, w2, na_m, Tstar_131, Tstar_pi, Tstar_121, evr = grid
    df.to_csv(os.path.join(out_dir, "cmip6_merged_46.csv"), index=False)

    sub_all = df
    sub_nokace = df[df["model"] != "KACE-1-0-G"]
    sub_nogiss = df[~df["model"].isin(["GISS-E2-1-G", "GISS-E2-2-G"])]
    sub_ma11 = df[df["in_ma_all"]]
    sub_ma5 = df[df["in_ma_constr"]]
    fam_df = df.groupby("family").mean(numeric_only=True).reset_index()
    lin_df = df.groupby("lineage").mean(numeric_only=True).reset_index()

    # --- 1) Full vs Ma5 comparison & spatial spread maps ---
    i_full = [idx_map[m] for m in sub_all["model"]]
    i_nogiss = [idx_map[m] for m in sub_nogiss["model"]]
    i_ma11 = [idx_map[m] for m in sub_ma11["model"]]
    i_ma5 = [idx_map[m] for m in sub_ma5["model"]]

    # Clean pure-ocean mask from Ma5 (zero land-fill contamination; E3SM-1-0 & KACE-1-0-G gr
    # fill land with 0.0 in raw tos, which native areacello masks but 2deg KDTree regrid does not!)
    oc_mask = np.all(np.isfinite(Tstar_131[i_ma5]), axis=0)
    mn_full = np.where(oc_mask, np.nanmean(Tstar_131[i_full], axis=0), np.nan)
    sd_full = np.where(oc_mask, np.nanstd(Tstar_131[i_full], axis=0, ddof=1), np.nan)
    sd_nogiss = np.where(oc_mask, np.nanstd(Tstar_131[i_nogiss], axis=0, ddof=1), np.nan)
    sd_ma11 = np.where(oc_mask, np.nanstd(Tstar_131[i_ma11], axis=0, ddof=1), np.nan)
    mn_ma5 = np.where(oc_mask, np.nanmean(Tstar_131[i_ma5], axis=0), np.nan)
    sd_ma5 = np.where(oc_mask, np.nanstd(Tstar_131[i_ma5], axis=0, ddof=1), np.nan)

    trop_m2 = (LAT2 >= -40) & (LAT2 <= 40) & oc_mask
    spg_m2 = (LAT2 >= 45) & (LAT2 <= 65) & (LON2 >= -60) & (LON2 <= -5) & oc_mask
    glob60_m2 = (LAT2 >= -60) & (LAT2 <= 70) & oc_mask

    def rms_sd(arr2d, m):
        ok = m & np.isfinite(arr2d)
        return float(np.sqrt(np.sum((arr2d[ok]**2) * w2[ok]) / np.sum(w2[ok])))

    # Gridpoint emergent-constraint maps using sub_SPG_std_0_500_R_hal, drho, and damoc26_perK
    def grid_ec_maps(x_col, x_obs=None, sigma_x=None):
        sub = df.dropna(subset=[x_col])
        idxs = [idx_map[m] for m in sub["model"]]
        xv = sub[x_col].values
        Y = Tstar_131[idxs]  # (n, 90, 180)
        n = len(xv)
        r_map = np.full((len(lat), len(lon)), np.nan)
        post_mn = np.full((len(lat), len(lon)), np.nan)
        post_sd = np.full((len(lat), len(lon)), np.nan)
        vred_map = np.full((len(lat), len(lon)), np.nan)
        xb = xv.mean(); Sxx = np.sum((xv - xb)**2); vx = np.var(xv, ddof=1)
        for j in range(len(lat)):
            for i in range(len(lon)):
                if not oc_mask[j, i]:
                    continue
                yv = Y[:, j, i]
                ok = np.isfinite(yv)
                if ok.sum() < max(10, int(0.8 * n)):
                    continue
                xx = xv[ok]; yy = yv[ok]
                if np.std(yy) == 0: continue
                r = np.corrcoef(xx, yy)[0, 1]
                r_map[j, i] = r
                if x_obs is not None and sigma_x is not None:
                    ec = bowman_and_bvn_ec(xx, yy, x_obs, sigma_x, n_mc=100, seed=1)
                    post_mn[j, i] = ec["bvn_mean"]
                    post_sd[j, i] = ec["bvn_sd"]
                    vred_map[j, i] = ec["bvn_var_red_pct"]
        return r_map, post_mn, post_sd, vred_map

    r_rhal_map, mn_rhal_map, sd_rhal_map, vred_rhal_map = grid_ec_maps(
        "sub_SPG_std_0_500_R_hal", obs["woa23"]["SPG_std"]["strat_0_500"]["R_hal"], 0.08)
    r_drho_map, mn_drho_map, sd_drho_map, vred_drho_map = grid_ec_maps(
        "sub_SPG_broad_50_1000_drho", obs["woa23"]["SPG_broad"]["strat_50_1000"]["drho"], 0.06)
    r_ldrho_map, mn_ldrho_map, sd_ldrho_map, vred_ldrho_map = grid_ec_maps(
        "log_sub_SPG_broad_50_1000_drho", np.log(obs["woa23"]["SPG_broad"]["strat_50_1000"]["drho"]), 0.06 / obs["woa23"]["SPG_broad"]["strat_50_1000"]["drho"])
    r_damoc_map, _, _, _ = grid_ec_maps("damoc26_perK")
    r_rhoirm_map, _, _, _ = grid_ec_maps("hist_rho_Irm_Sea")
    r_itcz_map, _, _, _ = grid_ec_maps("itcz_atl_ann")

    np.savez_compressed(
        os.path.join(out_dir, "spatial_stats.npz"),
        lat=lat, lon=lon,
        mn_full=mn_full.astype(np.float32), sd_full=sd_full.astype(np.float32),
        sd_nogiss=sd_nogiss.astype(np.float32),
        mn_ma5=mn_ma5.astype(np.float32), sd_ma5=sd_ma5.astype(np.float32),
        r_rhal_map=r_rhal_map.astype(np.float32),
        r_drho_map=r_drho_map.astype(np.float32),
        r_ldrho_map=r_ldrho_map.astype(np.float32),
        mn_ldrho_map=mn_ldrho_map.astype(np.float32),
        sd_ldrho_map=sd_ldrho_map.astype(np.float32),
        vred_ldrho_map=vred_ldrho_map.astype(np.float32),
        mn_rhal_map=mn_rhal_map.astype(np.float32),
        sd_rhal_map=sd_rhal_map.astype(np.float32),
        vred_rhal_map=vred_rhal_map.astype(np.float32),
        r_damoc_map=r_damoc_map.astype(np.float32),
        r_rhoirm_map=r_rhoirm_map.astype(np.float32),
        r_itcz_map=r_itcz_map.astype(np.float32),
    )

    # Null test: Ma5 SD vs 20,000 random 5-model draws from Full (and from Ma11)
    rng = np.random.default_rng(12345)
    spg_full = sub_all["Tstar_SPG_std"].values
    spg_ma11 = sub_ma11["Tstar_SPG_std"].values
    spg_ma5_sd = float(sub_ma5["Tstar_SPG_std"].std(ddof=1))
    rand5_full = np.array([np.std(rng.choice(spg_full, 5, replace=False), ddof=1) for _ in range(20000)])
    rand5_ma11 = np.array([np.std(rng.choice(spg_ma11, 5, replace=False), ddof=1) for _ in range(20000)])
    # Also excluding GISS (n=44)!
    spg_ng = sub_nogiss["Tstar_SPG_std"].values
    rand5_ng = np.array([np.std(rng.choice(spg_ng, 5, replace=False), ddof=1) for _ in range(20000)])

    # Box stats
    target_boxes = {}
    for col in ["Tstar_SPG_std", "Tstar_WHSST_fan", "Tstar_NAWH_box", "Tstar_SPG_broad",
                "Tstar_SPG_west", "Tstar_SPG_east", "Tstar_NA_subtrop", "Tstar_NA_dipole",
                "Tstar_NA_full", "Tstar_NA_min3x3", "NA_frac_Tstar_lt0", "NA_frac_dSST_lt0",
                "SPG_frac_dSST_lt0", "Tstar_SPG_std_pi", "dSST_SPG_std"]:
        target_boxes[col] = {
            "full_mean": float(sub_all[col].mean()), "full_sd": float(sub_all[col].std(ddof=1)),
            "full_med": float(sub_all[col].median()),
            "full_q10": float(sub_all[col].quantile(0.10)), "full_q90": float(sub_all[col].quantile(0.90)),
            "nogiss_mean": float(sub_nogiss[col].mean()), "nogiss_sd": float(sub_nogiss[col].std(ddof=1)),
            "ma11_mean": float(sub_ma11[col].mean()), "ma11_sd": float(sub_ma11[col].std(ddof=1)),
            "ma5_mean": float(sub_ma5[col].mean()), "ma5_sd": float(sub_ma5[col].std(ddof=1)),
            "ma5_vals": {r["model"]: float(r[col]) for _, r in sub_ma5.iterrows() if np.isfinite(r[col])},
        }

    # --- 2) Complete regression table across process & observable predictors ---
    proc_preds = [
        "dclt_SPG", "dpr_SPG_perK", "damoc26_perK", "damocmax_perK", "damoc40_perK", "damoc45_perK",
        "dSSS_SPG_perK", "drho_SPG_perK", "damoc26", "damocmax", "damoc40", "damoc45",
        "frac_damoc26", "frac_damocmax", "dSSS_SPG", "drho_SPG", "dtas_131", "lambda_net", "dclt_trop",
    ]
    obs_preds = [
        # Subsurface stratification (Ferster 2026-inspired WOA23 metrics)
        "sub_SPG_std_0_500_R_hal", "sub_SPG_std_0_500_S_minus_T_idx", "sub_SPG_std_0_500_drho", "log_sub_SPG_std_0_500_drho",
        "sub_SPG_std_0_500_dS", "sub_SPG_std_0_500_drho_T", "sub_SPG_std_0_500_drho_S",
        "sub_SPG_std_50_1000_R_hal", "sub_SPG_std_50_1000_drho", "log_sub_SPG_std_50_1000_drho",
        "sub_SPG_broad_0_500_R_hal", "sub_SPG_broad_0_500_drho", "log_sub_SPG_broad_0_500_drho", "sub_SPG_broad_0_500_dS",
        "sub_SPG_broad_50_1000_R_hal", "sub_SPG_broad_50_1000_drho", "log_sub_SPG_broad_50_1000_drho",
        "sub_SPG_west_0_500_R_hal", "sub_SPG_west_0_500_drho", "log_sub_SPG_west_0_500_drho",
        "sub_SPG_west_50_1000_R_hal", "sub_Lab_Sea_0_500_R_hal", "sub_Irm_Sea_0_500_R_hal",
        # Surface density / SST / SSS (Park & Yeh 2024-inspired)
        "hist_rho_SPG_std", "hist_rho_djfm_SPG_std", "hist_rho_SPG_broad", "hist_rho_SPG_west",
        "hist_rho_Lab_Sea", "hist_rho_Irm_Sea", "a4_y1_rho_SPG",
        "hist_sss_SPG_std", "hist_sss_SPG_west", "hist_sss_Lab_Sea",
        "hist_sst_SPG_std", "hist_sst_djfm_SPG_std", "hist_sst_NA_dipole",
        # ITCZ / precip (Douville 2026-inspired)
        "itcz_glob_ann", "itcz_atl_ann", "itcz_atl_jja", "itcz_atl_djf", "itcz_pac_ann",
        "pai_glob_ann", "pai_atl_ann", "pai_atl_jja", "pai_pac_ann", "hist_pr_SPG",
        # MLD, AMOC baseline, sea ice, winds
        "hist_mld_jfm_Lab_Sea", "hist_mld_jfm_Irm_Sea", "hist_mld_jfm_SPG_std", "hist_mld_jfm_SPG_broad", "hist_mld_jfm_max_SPG",
        "amoc26_hist", "amoc40_hist", "amoc45_hist", "amocmax_hist", "amoc26_y1", "amocmax_y1",
        "hist_sic_SPG_mar", "hist_sic_SPG_ann", "hist_sic_GIN_mar", "hist_tauu_NA_west",
    ]

    reg_rows = []
    targets = ["Tstar_SPG_std", "Tstar_WHSST_fan", "Tstar_SPG_broad", "Tstar_NA_PC1",
               "Tstar_NA_dipole", "Tstar_SPG_std_pi", "dSST_SPG_std"]
    for tgt in targets:
        t_rows = []
        for cat, plist in [("process", proc_preds), ("observable", obs_preds)]:
            for pcol in plist:
                if pcol not in df.columns: continue
                r = ols_and_cv(df[pcol].values, df[tgt].values, groups=df["family"].values)
                if r is None: continue
                r_lin = ols_and_cv(df[pcol].values, df[tgt].values, groups=df["lineage"].values)
                r_ng = ols_and_cv(sub_nogiss[pcol].values, sub_nogiss[tgt].values, groups=sub_nogiss["family"].values)
                r_fam = ols_and_cv(fam_df[pcol].values, fam_df[tgt].values)
                r_lavg = ols_and_cv(lin_df[pcol].values, lin_df[tgt].values)
                # Ma5 subset correlation
                ma5_r = np.nan
                ok5 = sub_ma5[[pcol, tgt]].dropna()
                if len(ok5) >= 4 and ok5[pcol].std() > 0:
                    ma5_r = float(ok5[pcol].corr(ok5[tgt]))
                r.update({
                    "target": tgt, "category": cat, "predictor": pcol,
                    "R2_lolo_lineage": r_lin["R2_lofo"] if r_lin else np.nan,
                    "n_lineage": r_lin["n_fam"] if r_lin else 0,
                    "r_nogiss": r_ng["r"] if r_ng else np.nan,
                    "R2_nogiss": r_ng["R2"] if r_ng else np.nan,
                    "p_nogiss": r_ng["p"] if r_ng else np.nan,
                    "R2_lofo_nogiss": r_ng["R2_lofo"] if r_ng else np.nan,
                    "r_fam_avg": r_fam["r"] if r_fam else np.nan,
                    "R2_fam_avg": r_fam["R2"] if r_fam else np.nan,
                    "n_fam_avg": r_fam["n"] if r_fam else 0,
                    "r_lin_avg": r_lavg["r"] if r_lavg else np.nan,
                    "R2_lin_avg": r_lavg["R2"] if r_lavg else np.nan,
                    "r_ma5": ma5_r,
                })
                t_rows.append(r)
        for cat in ("process", "observable"):
            idxs = [i for i, rr in enumerate(t_rows) if rr["category"] == cat]
            if idxs:
                qs = bh_fdr([t_rows[i]["p"] for i in idxs])
                for i, q in zip(idxs, qs):
                    t_rows[i]["fdr_q"] = float(q)
        reg_rows.extend(t_rows)
    reg_df = pd.DataFrame(reg_rows)
    reg_df.to_csv(os.path.join(out_dir, "regression_table.csv"), index=False)

    # Permutation p-values (10k) for key predictors on T*_SPG_std
    key_perm_cols = [
        "dclt_SPG", "dpr_SPG_perK", "damoc26_perK", "dSSS_SPG_perK", "dtas_131",
        "sub_SPG_std_0_500_R_hal", "log_sub_SPG_std_0_500_drho", "sub_SPG_std_0_500_drho",
        "sub_SPG_std_0_500_dS", "log_sub_SPG_broad_50_1000_drho", "sub_SPG_broad_50_1000_drho",
        "sub_SPG_west_0_500_R_hal", "hist_mld_jfm_Lab_Sea", "hist_rho_Irm_Sea",
        "hist_rho_SPG_std", "hist_sic_SPG_mar", "itcz_atl_ann", "pai_atl_ann", "amoc26_hist",
    ]
    perm_pvals = {}
    for c in key_perm_cols:
        ok = df[[c, "Tstar_SPG_std"]].dropna()
        if len(ok) >= 8:
            perm_pvals[c] = perm_pvalue(ok[c].values, ok["Tstar_SPG_std"].values, n_perm=10000)

    # --- 3) Emergent Constraints with Observed Uncertainties (Bowman OLS + BVN!) ---
    # sigma_x combines WOA23 SE/sampling AND temporal-window spread from subsurf_convergence.json
    # (max |36mo - 360mo| across tested models: R_hal ~ 0.08-0.12, drho ~ 0.05-0.07, dS ~ 0.05-0.10)
    ec_specs = [
        ("sub_SPG_std_0_500_R_hal",        obs["woa23"]["SPG_std"]["strat_0_500"]["R_hal"],        0.08, "WOA23 (sigma_x=0.08, temporal+obs)"),
        ("sub_SPG_std_0_500_drho",         obs["woa23"]["SPG_std"]["strat_0_500"]["drho"],         0.06, "WOA23 (sigma_x=0.06 kg/m3)"),
        ("log_sub_SPG_std_0_500_drho",     np.log(obs["woa23"]["SPG_std"]["strat_0_500"]["drho"]), 0.06 / obs["woa23"]["SPG_std"]["strat_0_500"]["drho"], "WOA23 (prop. sigma_drho=0.06)"),
        ("log_sub_SPG_broad_0_500_drho",   np.log(obs["woa23"]["SPG_broad"]["strat_0_500"]["drho"]), 0.06 / obs["woa23"]["SPG_broad"]["strat_0_500"]["drho"], "WOA23 (prop. sigma_drho=0.06)"),
        ("sub_SPG_std_0_500_dS",           obs["woa23"]["SPG_std"]["strat_0_500"]["dS"],           0.08, "WOA23 (sigma_x=0.08 psu)"),
        ("sub_SPG_broad_0_500_R_hal",      obs["woa23"]["SPG_broad"]["strat_0_500"]["R_hal"],      0.08, "WOA23 (sigma_x=0.08)"),
        ("sub_SPG_broad_0_500_dS",         obs["woa23"]["SPG_broad"]["strat_0_500"]["dS"],         0.08, "WOA23 (sigma_x=0.08 psu)"),
        ("sub_SPG_broad_50_1000_drho",     obs["woa23"]["SPG_broad"]["strat_50_1000"]["drho"],     0.06, "WOA23 (sigma_x=0.06 kg/m3)"),
        ("log_sub_SPG_broad_50_1000_drho", np.log(obs["woa23"]["SPG_broad"]["strat_50_1000"]["drho"]), 0.06 / obs["woa23"]["SPG_broad"]["strat_50_1000"]["drho"], "WOA23 (prop. sigma_drho=0.06)"),
        ("sub_SPG_west_0_500_R_hal",       obs["woa23"]["SPG_west"]["strat_0_500"]["R_hal"],       0.08, "WOA23 (sigma_x=0.08)"),
        ("hist_rho_Irm_Sea",               obs["woa23"]["Irm_Sea"]["rho0"],                        0.08, "WOA23 (sigma_x=0.08 kg/m3)"),
        ("hist_rho_SPG_std",               obs["woa23"]["SPG_std"]["rho0"],                        0.08, "WOA23 (sigma_x=0.08 kg/m3)"),
        ("hist_rho_SPG_broad",             obs["woa23"]["SPG_broad"]["rho0"],                      0.08, "WOA23 (sigma_x=0.08 kg/m3)"),
        ("hist_sss_SPG_std",               obs["woa23"]["SPG_std"]["sss"],                         0.08, "WOA23 (sigma_x=0.08 psu)"),
        ("hist_sst_SPG_std",               obs["ersstv5"]["SPG_std"]["sst"],                       obs["ersstv5"]["SPG_std"]["sst_interann_sd"]/np.sqrt(30), "ERSSTv5 1985-2014"),
        ("hist_sst_djfm_SPG_std",          obs["ersstv5"]["SPG_std"]["sst_djfm"],                  0.15, "ERSSTv5 1985-2014 DJFM"),
        ("hist_sic_SPG_mar",               obs["hadisst_ice"]["SPG_broad"]["sic_mar"],             obs["hadisst_ice"]["SPG_broad"]["sic_mar_sd"]/np.sqrt(30), "HadISST 1985-2014 (SPG_broad Mar)"),
        ("itcz_atl_ann",                   obs["gpcp"]["itcz_atl_ann"],                            obs["gpcp"]["itcz_atl_ann_sd"]/np.sqrt(30), "GPCP 1985-2014"),
        ("pai_atl_ann",                    obs["gpcp"]["pai_atl_ann"],                             obs["gpcp"]["pai_atl_ann_sd"]/np.sqrt(30), "GPCP 1985-2014"),
        ("amoc26_hist",                    16.9,                                                   1.2,  "RAPID-style ref (~16.9+-1.2 Sv, sensitivity only)"),
    ]
    ec_all_targets = {}
    for tgt in ["Tstar_SPG_std", "Tstar_SPG_std_pi", "dSST_SPG_std"]:
        ec_map = {}
        for pcol, xobs, sigx, src in ec_specs:
            e1 = bowman_and_bvn_ec(df[pcol].values, df[tgt].values, xobs, sigx)
            e2 = bowman_and_bvn_ec(df[pcol].values, df[tgt].values, xobs, 2.0 * sigx)
            e05 = bowman_and_bvn_ec(df[pcol].values, df[tgt].values, xobs, 0.5 * sigx)
            eng = bowman_and_bvn_ec(sub_nogiss[pcol].values, sub_nogiss[tgt].values, xobs, sigx)
            efam = bowman_and_bvn_ec(fam_df[pcol].values, fam_df[tgt].values, xobs, sigx)
            e1["sig_sens"] = {
                "0.5x": {"ols_sd": e05["ols_sd"], "ols_vr": e05["ols_var_red_pct"], "bvn_sd": e05["bvn_sd"], "bvn_vr": e05["bvn_var_red_pct"]},
                "2.0x": {"ols_sd": e2["ols_sd"],  "ols_vr": e2["ols_var_red_pct"],  "bvn_sd": e2["bvn_sd"],  "bvn_vr": e2["bvn_var_red_pct"]},
            }
            e1["nogiss"] = {"N": eng["N"], "ols_mean": eng["ols_mean"], "ols_sd": eng["ols_sd"], "ols_vr": eng["ols_var_red_pct"],
                            "bvn_mean": eng["bvn_mean"], "bvn_sd": eng["bvn_sd"], "bvn_vr": eng["bvn_var_red_pct"], "r2": eng["r2"]}
            e1["fam_avg"] = {"N": efam["N"], "ols_mean": efam["ols_mean"], "ols_sd": efam["ols_sd"], "ols_vr": efam["ols_var_red_pct"],
                             "bvn_mean": efam["bvn_mean"], "bvn_sd": efam["bvn_sd"], "bvn_vr": efam["bvn_var_red_pct"], "r2": efam["r2"]}
            e1["source"] = src
            # Fraction of CMIP6 models exceeding obs
            vv = df[pcol].dropna()
            e1["frac_models_gt_obs"] = float(np.mean(vv > xobs))
            ec_map[pcol] = e1
        ec_all_targets[tgt] = ec_map

    # --- 4) Residual variance & partial correlations + Ferster AMOC-SST sensitivity test ---
    am_ok = df[df["damoc26"].notna() & df["sub_SPG_std_0_500_R_hal"].notna()].copy()
    ferster_tests = {}
    for x in ["sub_SPG_std_0_500_R_hal", "sub_SPG_std_0_500_drho", "log_sub_SPG_std_0_500_drho",
              "sub_SPG_west_0_500_R_hal", "sub_SPG_west_0_500_drho", "sub_SPG_std_0_500_dS", "amoc26_y1"]:
        ferster_tests[x] = {}
        for y in ["sens_dSST_per_Sv", "sens_Tstar_per_SvK", "damoc26", "damoc26_perK", "frac_damoc26", "Tstar_SPG_std"]:
            r, p = stats.pearsonr(am_ok[x], am_ok[y])
            rho, pr = stats.spearmanr(am_ok[x], am_ok[y])
            # No-GISS check
            ng = am_ok[am_ok["model"] != "GISS-E2-1-G"]
            r_ng, p_ng = stats.pearsonr(ng[x], ng[y])
            ferster_tests[x][y] = {"n": int(len(am_ok)), "r": float(r), "p": float(p), "rho": float(rho), "p_rho": float(pr), "r_nogiss": float(r_ng), "p_nogiss": float(p_ng)}

    # Partial correlations controlling for key factors (sub_SPG_std_0_500_R_hal, log_drho, dtas_131, damoc26_perK)
    partials = {"given_R_hal": {}, "given_dtas_131": {}, "given_damoc26_perK": {}}
    check_cols = ["sub_SPG_std_0_500_R_hal", "log_sub_SPG_broad_50_1000_drho", "sub_SPG_std_0_500_dS",
                  "hist_rho_Irm_Sea", "hist_mld_jfm_Lab_Sea", "hist_sic_SPG_mar", "itcz_atl_ann",
                  "damoc26_perK", "damoc26", "dSSS_SPG_perK", "dclt_SPG", "dpr_SPG_perK", "dtas_131", "lambda_net"]
    for c in check_cols:
        r1, p1, n1 = part_corr(df[c], df["Tstar_SPG_std"], df["sub_SPG_std_0_500_R_hal"])
        partials["given_R_hal"][c] = {"n": n1, "r": r1, "p": p1}
        r2, p2, n2 = part_corr(df[c], df["Tstar_SPG_std"], df["dtas_131"])
        partials["given_dtas_131"][c] = {"n": n2, "r": r2, "p": p2}
        r3, p3, n3 = part_corr(df[c], df["Tstar_SPG_std"], df["damoc26_perK"])
        partials["given_damoc26_perK"][c] = {"n": n3, "r": r3, "p": p3}

    # --- 5) Multivariate observable Ridge CV & VIF ---
    mv_sets = {
        "core_6": ["sub_SPG_std_0_500_R_hal", "log_sub_SPG_broad_50_1000_drho", "hist_rho_Irm_Sea",
                   "hist_sic_SPG_mar", "itcz_atl_ann", "hist_tauu_NA_west"],
        "strat_only_3": ["sub_SPG_std_0_500_R_hal", "log_sub_SPG_broad_50_1000_drho", "sub_SPG_std_0_500_dS"],
        "non_strat_4": ["hist_rho_Irm_Sea", "hist_sst_djfm_SPG_std", "hist_sic_SPG_mar", "itcz_atl_ann"],
    }
    mv_results = {}
    for sname, cols in mv_sets.items():
        for tag, dsub in [("all", df), ("nogiss", sub_nogiss)]:
            mdf = dsub[["model", "family", "lineage", "Tstar_SPG_std"] + cols].dropna()
            X = mdf[cols].values; y = mdf["Tstar_SPG_std"].values
            Xs = (X - X.mean(0)) / X.std(0)
            C = np.corrcoef(Xs, rowvar=False)
            vifs = {c: float(np.linalg.inv(C)[i, i]) for i, c in enumerate(cols)}
            ss_tot = float(np.sum((y - y.mean())**2))
            b_ols, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(y)), Xs]), y, rcond=None)
            r2_in = 1.0 - float(np.sum((y - np.column_stack([np.ones(len(y)), Xs]) @ b_ols)**2)) / ss_tot
            rc = {}
            for al in [0.1, 1.0, 3.0, 10.0, 30.0, 100.0]:
                yh_loo = np.zeros(len(y)); yh_lofo = np.zeros(len(y)); yh_lin = np.zeros(len(y))
                for i in range(len(y)):
                    m = np.arange(len(y)) != i
                    xm, xs_ = X[m].mean(0), X[m].std(0)
                    reg = Ridge(alpha=al).fit((X[m] - xm)/xs_, y[m])
                    yh_loo[i] = reg.predict((X[i:i+1] - xm)/xs_)[0]
                for fam in mdf["family"].unique():
                    m = (mdf["family"] != fam).values
                    xm, xs_ = X[m].mean(0), X[m].std(0)
                    reg = Ridge(alpha=al).fit((X[m] - xm)/xs_, y[m])
                    yh_lofo[~m] = reg.predict((X[~m] - xm)/xs_)
                for lin in mdf["lineage"].unique():
                    m = (mdf["lineage"] != lin).values
                    xm, xs_ = X[m].mean(0), X[m].std(0)
                    reg = Ridge(alpha=al).fit((X[m] - xm)/xs_, y[m])
                    yh_lin[~m] = reg.predict((X[~m] - xm)/xs_)
                rc[str(al)] = {
                    "R2_loo": float(1.0 - np.sum((y - yh_loo)**2)/ss_tot),
                    "R2_lofo": float(1.0 - np.sum((y - yh_lofo)**2)/ss_tot),
                    "R2_lineage": float(1.0 - np.sum((y - yh_lin)**2)/ss_tot),
                }
            mv_results[f"{sname}_{tag}"] = {"N": int(len(mdf)), "cols": cols, "VIF": vifs, "R2_ols_in": float(r2_in), "ridge_cv": rc}

    # --- 6) Window, tropical-band, normalization & KACE exclusion convergence ---
    win_cols = ["Tstar_SPG_std_101", "Tstar_SPG_std", "Tstar_SPG_std_141", "Tstar_SPG_std_121_150",
                "Tstar_SPG_std_pi", "Tstar_SPG_std_t30", "Tstar_SPG_std_gsst"]
    win_conv = {}
    for wc in win_cols:
        if wc == "Tstar_SPG_std":
            ok = df[[wc]].dropna()
            corr_b = 1.0; mad_b = 0.0
        else:
            ok = df[[wc, "Tstar_SPG_std"]].dropna()
            corr_b = float(ok[wc].corr(ok["Tstar_SPG_std"]))
            mad_b = float(np.mean(np.abs(ok[wc] - ok["Tstar_SPG_std"])))
        entry = {
            "n": int(len(ok)),
            "mean": float(ok[wc].mean()), "sd": float(ok[wc].std(ddof=1)),
            "corr_with_base": corr_b, "mad_from_base": mad_b,
        }
        for pc in ["sub_SPG_std_0_500_R_hal", "log_sub_SPG_broad_50_1000_drho", "damoc26_perK", "hist_rho_Irm_Sea", "itcz_atl_ann"]:
            rr = ols_and_cv(df[pc].values, df[wc].values, groups=df["family"].values)
            if rr:
                entry[f"r_{pc}"] = rr["r"]; entry[f"R2_{pc}"] = rr["R2"]; entry[f"LOFO_{pc}"] = rr["R2_lofo"]
        win_conv[wc] = entry

    # KACE-1-0-G & E3SM-1-0 full exclusion check (both have 0-filled land in raw gr tos)
    sub_nocorrupt = df[~df["model"].isin(["KACE-1-0-G", "E3SM-1-0"])]
    kace_check = {}
    for pc in ["sub_SPG_std_0_500_R_hal", "log_sub_SPG_broad_0_500_drho", "log_sub_SPG_broad_50_1000_drho", "damoc26_perK", "hist_sic_SPG_mar", "itcz_atl_ann"]:
        r1 = ols_and_cv(df[pc].values, df["Tstar_SPG_std"].values)
        r2 = ols_and_cv(sub_nokace[pc].values, sub_nokace["Tstar_SPG_std"].values)
        r3 = ols_and_cv(sub_nocorrupt[pc].values, sub_nocorrupt["Tstar_SPG_std"].values)
        kace_check[pc] = {"with_all_n": r1["n"], "with_all_r": r1["r"], "no_kace_n": r2["n"], "no_kace_r": r2["r"], "no_kace_e3sm_n": r3["n"], "no_kace_e3sm_r": r3["r"]}

    # Load subsurface temporal convergence table
    subsurf_conv = json.load(open(os.path.join(in_dir, "subsurf_convergence.json")))

    # --- 6b) Selection-aware nested CV & uncertainty across all 61 observable candidates ---
    sel_aware = run_selection_aware_analysis(df, obs, obs_preds)

    # --- 7) Assemble master summary JSON ---
    max_ma5_glob = np.where(glob60_m2, sd_ma5, np.nan)
    flat_idx = int(np.nanargmax(max_ma5_glob))
    summary = {
        "runtime_s": round(time.time() - t0, 2),
        "sample": {
            "N_full": int(len(sub_all)),
            "N_families": int(sub_all["family"].nunique()),
            "N_lineages": int(sub_all["lineage"].nunique()),
            "N_subsurf": int(sub_all["sub_SPG_std_0_500_R_hal"].notna().sum()),
            "N_amoc_a4": int(sub_all["damoc26"].notna().sum()),
            "N_amoc_hist": int(sub_all["amoc26_hist"].notna().sum()),
            "N_mld": int(sub_all["hist_mld_jfm_Lab_Sea"].notna().sum()),
            "N_ma11": int(len(sub_ma11)),
            "N_ma5": int(len(sub_ma5)),
            "ma5_models": sorted(sub_ma5["model"].tolist()),
            "ma5_families": sorted(sub_ma5["family"].unique().tolist()),
            "NA_EOF_evr_top4": [float(x) for x in evr[:4]],
        },
        "ma5_vs_full_gridpoint_sd": {
            "trop40_rms_sd_full": rms_sd(sd_full, trop_m2),
            "trop40_rms_sd_ma11": rms_sd(sd_ma11, trop_m2),
            "trop40_rms_sd_ma5":  rms_sd(sd_ma5, trop_m2),
            "spg_rms_sd_full":    rms_sd(sd_full, spg_m2),
            "spg_rms_sd_nogiss":  rms_sd(sd_nogiss, spg_m2),
            "spg_rms_sd_ma11":    rms_sd(sd_ma11, spg_m2),
            "spg_rms_sd_ma5":     rms_sd(sd_ma5, spg_m2),
            "na_full_rms_sd_full": rms_sd(sd_full, na_m),
            "na_full_rms_sd_ma5":  rms_sd(sd_ma5, na_m),
            "max_sd_ma5_val": float(np.nanmax(max_ma5_glob)),
            "max_sd_ma5_lat": float(LAT2.ravel()[flat_idx]),
            "max_sd_ma5_lon": float(LON2.ravel()[flat_idx]),
            "null_ma5_SPG_std_sd": spg_ma5_sd,
            "null_rand5_full_median": float(np.median(rand5_full)),
            "null_rand5_full_p": float(np.mean(rand5_full <= spg_ma5_sd)),
            "null_rand5_nogiss_median": float(np.median(rand5_ng)),
            "null_rand5_nogiss_p": float(np.mean(rand5_ng <= spg_ma5_sd)),
            "null_rand5_ma11_median": float(np.median(rand5_ma11)),
            "null_rand5_ma11_p": float(np.mean(rand5_ma11 <= spg_ma5_sd)),
        },
        "target_boxes": target_boxes,
        "emergent_constraints": ec_all_targets,
        "selection_aware_analysis": sel_aware,
        "ferster_amoc_sensitivity_tests": ferster_tests,
        "partial_correlations": partials,
        "multivariate_ridge_cv": mv_results,
        "window_and_def_convergence": win_conv,
        "kace_exclusion_check": kace_check,
        "subsurf_time_convergence": subsurf_conv,
        "permutation_pvals_10k": perm_pvals,
    }
    json.dump(summary, open(os.path.join(out_dir, "pc013838_results.json"), "w"), indent=2)

    # Concise stdout summary
    print(f"=== PC-013838 COMPLETE ({summary['runtime_s']:.2f} s) ===")
    print("Sample:", summary["sample"])
    gp = summary["ma5_vs_full_gridpoint_sd"]
    print(f"Gridpoint RMS SD: trop40 {gp['trop40_rms_sd_full']:.4f}->{gp['trop40_rms_sd_ma5']:.4f} | SPG {gp['spg_rms_sd_full']:.4f}->{gp['spg_rms_sd_ma5']:.4f} (max Ma5 {gp['max_sd_ma5_val']:.3f} at {gp['max_sd_ma5_lat']:.1f}N,{gp['max_sd_ma5_lon']:.1f}E)")
    print(f"Null rand-5 p-val: full={gp['null_rand5_full_p']:.3f}, noGISS={gp['null_rand5_nogiss_p']:.3f}, Ma11={gp['null_rand5_ma11_p']:.3f}")

    print("\n--- TOP OBSERVABLE PREDICTORS FOR T*_SPG_std ---")
    o = reg_df[(reg_df["target"]=="Tstar_SPG_std") & (reg_df["category"]=="observable")].sort_values("R2", ascending=False)
    for _, r in o.head(14).iterrows():
        print(f"  {r['predictor']:32s} n={r['n']:2d} r={r['r']:+.3f} R2={r['R2']:.3f} rho={r['spearman_r']:+.3f} LOO={r['R2_loo']:+.3f} LOFO={r['R2_lofo']:+.3f} Lin={r['R2_lolo_lineage']:+.3f} noG={r['r_nogiss']:+.3f} fam={r['r_fam_avg']:+.3f} q={r['fdr_q']:.2e}")

    print("\n--- TOP PROCESS PREDICTORS FOR T*_SPG_std ---")
    p = reg_df[(reg_df["target"]=="Tstar_SPG_std") & (reg_df["category"]=="process")].sort_values("R2", ascending=False)
    for _, r in p.head(10).iterrows():
        print(f"  {r['predictor']:22s} n={r['n']:2d} r={r['r']:+.3f} R2={r['R2']:.3f} rho={r['spearman_r']:+.3f} LOO={r['R2_loo']:+.3f} LOFO={r['R2_lofo']:+.3f} noG={r['r_nogiss']:+.3f} q={r['fdr_q']:.2e}")

    print("\n--- EMERGENT CONSTRAINTS ON T*_SPG_std (ALL vs NO-GISS vs FAM-AVG) ---")
    for k in ["sub_SPG_std_0_500_R_hal", "sub_SPG_std_0_500_drho", "log_sub_SPG_std_0_500_drho",
              "sub_SPG_std_0_500_dS", "sub_SPG_broad_50_1000_drho", "log_sub_SPG_broad_50_1000_drho",
              "hist_rho_Irm_Sea", "hist_rho_SPG_std", "hist_sic_SPG_mar", "itcz_atl_ann", "amoc26_hist"]:
        e = ec_all_targets["Tstar_SPG_std"][k]
        ng = e["nogiss"]
        print(f"  {k:30s} z={e['z_obs']:+.2f} (>obs:{e['frac_models_gt_obs']:.0%}) | ALL BVN={e['bvn_mean']:+.3f}±{e['bvn_sd']:.3f} (VR={e['bvn_var_red_pct']:+4.1f}%) OLS={e['ols_mean']:+.3f}±{e['ols_sd']:.3f} (VR={e['ols_var_red_pct']:+4.1f}%) | noG BVN={ng['bvn_mean']:+.3f}±{ng['bvn_sd']:.3f} (VR={ng['bvn_vr']:+4.1f}%)")

    print("\n--- EMERGENT CONSTRAINTS ON T*_SPG_std_pi (piControl baseline!) ---")
    for k in ["sub_SPG_std_0_500_R_hal", "log_sub_SPG_broad_50_1000_drho", "sub_SPG_std_0_500_dS", "hist_rho_Irm_Sea", "hist_sic_SPG_mar", "itcz_atl_ann"]:
        e = ec_all_targets["Tstar_SPG_std_pi"][k]
        print(f"  {k:30s} z={e['z_obs']:+.2f} prior={e['prior_mean']:+.3f}±{e['prior_sd']:.3f} | BVN={e['bvn_mean']:+.3f}±{e['bvn_sd']:.3f} (VR={e['bvn_var_red_pct']:+4.1f}%) | OLS={e['ols_mean']:+.3f}±{e['ols_sd']:.3f} (VR={e['ols_var_red_pct']:+4.1f}%)")

    print("\n--- EMERGENT CONSTRAINTS ON dSST_SPG_std [K] ---")
    for k in ["sub_SPG_broad_50_1000_drho", "log_sub_SPG_broad_50_1000_drho", "sub_SPG_std_0_500_dS", "sub_SPG_std_0_500_R_hal", "hist_rho_Irm_Sea", "itcz_atl_ann"]:
        e = ec_all_targets["dSST_SPG_std"][k]
        print(f"  {k:30s} z={e['z_obs']:+.2f} prior={e['prior_mean']:+.3f}±{e['prior_sd']:.3f} | BVN={e['bvn_mean']:+.3f}±{e['bvn_sd']:.3f} (VR={e['bvn_var_red_pct']:+4.1f}%) | OLS={e['ols_mean']:+.3f}±{e['ols_sd']:.3f} (VR={e['ols_var_red_pct']:+4.1f}%)")

    print("\n--- SELECTION-AWARE NESTED CV (61 OBSERVABLE CANDIDATES) & OBS48 CONSTRAINTS ---")
    for tgt in ("Tstar_SPG_std", "Tstar_SPG_std_pi", "dSST_SPG_std"):
        print(f"  [{tgt}]")
        for tag in ("sub42_family", "nogiss41_family", "sub42_lineage", "nogiss41_lineage", "all46_family"):
            e = sel_aware["nested_cv_61_candidates"][tgt][tag]
            f0 = e["fixed_lofo"]["log_sub_SPG_broad_0_500_drho"]["R2"]
            al = e["nested_argmax_lofo"]["R2"]; ar = e["nested_argmax_r2"]["R2"]
            bb = e["nested_bic_bma"]["R2"]; lp = e["nested_lofo_pos_avg"]["R2"]; rg = e["nested_ridge"]["R2"]
            print(f"    {tag:16s} (N={e['N']:2d}): fixed={f0:+.3f} | argmax(LOFO)={al:+.3f} argmax(R2)={ar:+.3f} BIC-BMA={bb:+.3f} LOFO-pos={lp:+.3f} Ridge61={rg:+.3f}")
        for tag in ("sub42", "nogiss41"):
            ec = sel_aware["selection_aware_ec_obs48"][tgt][tag]
            c_al = ec["argmax_lofo_calibrated"]; c_ar = ec["argmax_r2_calibrated"]
            c_bb = ec["bic_bma_obs48"]; c_lp = ec["lofo_pos_avg_obs48"]; c_rg = ec["nested_ridge_obs48"]; c_bt = ec["family_bootstrap_reselect_obs48"]
            print(f"    OBS48 {tag:8s} (prior {ec['prior_mean']:+.3f}±{ec['prior_sd']:.3f}):")
            print(f"      argmax(LOFO)-cal: OLS={c_al['ols_mean']:+.3f}±{c_al['ols_sd']:.3f} (VR={c_al['ols_vr_pct']:+5.1f}%), BVN={c_al['bvn_mean']:+.3f}±{c_al['bvn_sd']:.3f} (VR={c_al['bvn_vr_pct']:+5.1f}%)")
            print(f"      argmax(R2)-cal  : OLS={c_ar['ols_mean']:+.3f}±{c_ar['ols_sd']:.3f} (VR={c_ar['ols_vr_pct']:+5.1f}%), BVN={c_ar['bvn_mean']:+.3f}±{c_ar['bvn_sd']:.3f} (VR={c_ar['bvn_vr_pct']:+5.1f}%)")
            print(f"      BIC-BMA (48)    : R2={c_bb['nested_R2_obs48']:+.3f} -> {c_bb['mu_obs']:+.3f}±{c_bb['tot_sd']:.3f} (VR={c_bb['vr_pct']:+5.1f}%, effM={c_bb['eff_models']:.1f})")
            print(f"      LOFO-pos (48)   : R2={c_lp['nested_R2_obs48']:+.3f} -> {c_lp['mu_obs']:+.3f}±{c_lp['tot_sd']:.3f} (VR={c_lp['vr_pct']:+5.1f}%, effM={c_lp['eff_models']:.1f})")
            print(f"      Ridge (48)      : R2={c_rg['nested_R2_obs48']:+.3f} (a={c_rg['best_alpha']:.0f}) -> {c_rg['mu_obs']:+.3f}±{c_rg['sd_indep_obs']:.3f}/{c_rg['sd_corr_obs']:.3f} (VR={c_rg['vr_indep_pct']:+5.1f}%/{c_rg['vr_corr_pct']:+5.1f}%)")
            print(f"      Fam-Boot (48)   : oobR2_med={c_bt['boot_oob_R2_med']:+.3f} mu={c_bt['mu_boot_mean']:+.3f}±{c_bt['mu_boot_sd']:.3f} pred={c_bt['pred_mean']:+.3f}±{c_bt['pred_sd']:.3f} (VR={c_bt['pred_vr_pct']:+5.1f}%)")


if __name__ == "__main__":
    main()
