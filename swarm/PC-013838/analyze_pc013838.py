#!/usr/bin/env python3
"""
PC-013838: Offline reproducible analysis of the North Atlantic century-scale
SST warming pattern T* in CMIP6 abrupt-4xCO2 (Ma et al. 2026 metric).

Reproduces every statistic, emergent constraint, cross-validation, spatial map,
sensitivity, and convergence table in submission/PC-013838/solution.md.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -u submission/PC-013838/analyze_pc013838.py \
    submission/PC-013838/data submission/PC-013838/results
"""
import os, sys, json, time, warnings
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


def load_merged(in_dir):
    d2 = pd.read_csv(os.path.join(in_dir, "cmip6_2d_summary.csv"))
    d2 = d2.drop(columns=[c for c in d2.columns if "amoc" in c])
    am = pd.read_csv(os.path.join(in_dir, "cmip6_amoc_verified.csv"))
    sb = pd.read_csv(os.path.join(in_dir, "cmip6_subsurf_summary.csv"))
    obs = json.load(open(os.path.join(in_dir, "obs_constraints.json")))
    df = d2.merge(am, on="model", how="left").merge(sb, on="model", how="left")

    # Audit fixes documented explicitly in solution.md:
    # 1) E3SM-1-0 historical r4i1p1f1 msftmz is identically 0.0 in Pangeo GCS -> mask to NaN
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
    in_dir = sys.argv[1] if len(sys.argv) > 1 else "submission/PC-013838/data"
    out_dir = sys.argv[2] if len(sys.argv) > 2 else "submission/PC-013838/results"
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


if __name__ == "__main__":
    main()
