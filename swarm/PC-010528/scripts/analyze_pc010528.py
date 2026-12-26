#!/usr/bin/env python3
"""Comprehensive observational analysis for PC-010528:
Conditional radiative sensitivity of marine low clouds to EIS (W m^-2 K^-1)
over low-latitude oceans and the Southeast Pacific.

Combines:
  1. Four published observational meteorological kernels (Scott et al. 2020 /
     Myers et al. 2021): CERES-FBCT, MODIS, ISCCP-H, PATMOS-x (with ERA5).
  2. Independent raw re-derivation from NOAA CDR ISCCP-Basic HGM monthly
     cloud-type histograms (1983-07 to 2017-06) convolved with Zelinka
     observational cloud radiative kernels (obs_cloud_kernels4.nc),
     separating SW, LW, and Net, unobscured vs raw low clouds, amount vs tau,
     and testing 3 kernel-binning schemes.
  3. Two independent atmospheric reanalyses (NCEP-1, NCEP-DOE R2) and three
     SST records (ERSSTv5, OISSTv2, COBE2) + NOAA CDR AVHRR AOT (1983-2017)
     + (optional if present) Gryspeerdt et al. (2022) MODIS Nd (2003-2017).
  4. Full robustness audit: OLS vs Ridge vs Lasso vs panel FE vs 3x3 nonlocal,
     detrending, epoch stationarity (1983-2002 vs 2002-2017), EIS definition,
     control ablation, VIF, Newey-West HAC (lags 3-24), moving-block bootstrap
     preserving spatial correlation (block 3-24, B=250..2000), leave-5-yr-out
     and split-half CV, lead-lag check, and multi-reanalysis 2SLS/IV EIV test.
"""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_SUB = _os.path.dirname(_HERE)
_DATA = _os.path.join(_SUB, "data")
_OUT = _os.path.join(_SUB, "outputs")
_FIG = _os.path.join(_SUB, "figures")
_os.makedirs(_OUT, exist_ok=True)
_os.makedirs(_FIG, exist_ok=True)
import os, json, warnings
import numpy as np
import h5py
from sklearn.linear_model import Ridge, Lasso

warnings.filterwarnings("ignore", category=RuntimeWarning)

DATA_DIR = _DATA
MYERS_DIR = _DATA
CRK_PATH = _os.path.join(_DATA, "obs_cloud_kernels4.nc")
OUT_DIR = _OUT
os.makedirs(OUT_DIR, exist_ok=True)

# ----------------- 1. Load common datasets -----------------
re = np.load(f"{DATA_DIR}/reanalysis_sst_5deg.npz")
isc = np.load(f"{DATA_DIR}/isccp_hgm_5deg.npz")
has_aot = os.path.exists(f"{DATA_DIR}/avhrr_aot_5deg.npz")
aot_d = np.load(f"{DATA_DIR}/avhrr_aot_5deg.npz") if has_aot else None
has_nd = os.path.exists(f"{DATA_DIR}/modis_nd_5deg.npz")
nd_d = np.load(f"{DATA_DIR}/modis_nd_5deg.npz") if has_nd else None

lat = re["lat"].astype(np.float64)   # 36 (-87.5..87.5)
lon = re["lon"].astype(np.float64)   # 72 (-177.5..177.5)
LAT2, LON2 = np.meshgrid(lat, lon, indexing="ij")
W2 = np.cos(np.deg2rad(LAT2))
ocean_frac = re["ocean_frac"].astype(np.float64)

# Align all series onto ISCCP timeline (1983-07 to 2017-06, 408 months)
def ym_map(years, months):
    return {(int(y), int(m)): i for i, (y, m) in enumerate(zip(years, months))}

ym_re = ym_map(re["years"], re["months"])
ym_isc = ym_map(isc["years"], isc["months"])
ym_aot = ym_map(aot_d["years"], aot_d["months"]) if has_aot else {}
ym_nd = ym_map(nd_d["years"], nd_d["months"]) if has_nd else {}

years = isc["years"].astype(np.int32)
months = isc["months"].astype(np.int32)
T = len(years)
re_idx = np.array([ym_re[(int(y), int(m))] for y, m in zip(years, months)])
aot_idx = np.array([ym_aot.get((int(y), int(m)), -1) for y, m in zip(years, months)]) if has_aot else np.full(T, -1)

def align_re(key):
    return re[key][re_idx].astype(np.float64)

def align_aot(key):
    out = np.full((T, 36, 72), np.nan, dtype=np.float64)
    ok = aot_idx >= 0
    out[ok] = aot_d[key][aot_idx[ok]].astype(np.float64)
    return out

# ----------------- 2. Build ISCCP-HGM x Zelinka CRK radiative anomalies -----------------
with h5py.File(CRK_PATH, "r") as f:
    k_lat = np.array(f["lat"][:], dtype=np.float64)   # 72 (-88.75..88.75)
    k_alb = np.array(f["albcs"][:], dtype=np.float64) # [0, 0.5, 1]
    k_tau = np.array(f["tau"][:], dtype=np.float64)   # 7
    k_plev = np.array(f["plev"][:], dtype=np.float64) # 7
    SWk_raw = np.array(f["SWkernel"][:], dtype=np.float64) # (12, 7, 7, 72, 3) (mo, tau, plev, lat, alb)
    LWk_raw = np.array(f["LWkernel"][:], dtype=np.float64) # (12, 7, 7, 72)

# Interpolate SWkernel to ocean clear-sky albedo albcs = 0.06 (also test 0.0 and 0.10!)
def interp_alb(SWk, a0=0.06):
    # linear between alb=0 (idx 0) and alb=0.5 (idx 1)
    frac = a0 / 0.5
    return (1.0 - frac) * SWk[..., 0] + frac * SWk[..., 1]

# Average adjacent 2.5 deg lat bands to 5 deg Scott/Myers grid (lat 72 -> 36, cosine-weighted)
wk_lat = np.cos(np.deg2rad(k_lat))
def bin_klat_to_36(arr):
    # arr shape (..., 72)
    lead = arr.shape[:-1]
    x = arr.reshape(*lead, 36, 2)
    w = wk_lat.reshape(36, 2)
    return (x * w).sum(axis=-1) / w.sum(axis=-1)

# Map 7x7 kernel -> 3x3 (level, tau_bin) matching ISCCP-HGM:
#   level 0 (low  >680): plev idx [0,1] (900, 740 hPa)
#   level 1 (mid 440-680): plev idx [2,3] (620, 500 hPa)
#   level 2 (high <=440): plev idx [4,5,6] (375, 245, 105 hPa)
#   tau 0 (thin  0-3.55): tau idx [0,1,2]
#   tau 1 (med 3.55-22.63): tau idx [3,4]
#   tau 2 (thick 22.63-450): tau idx [5,6]
P_GROUPS = [[0, 1], [2, 3], [4, 5, 6]]
T_GROUPS = [[0, 1, 2], [3, 4], [5, 6]]

def aggregate_kernel_3x3(K7, mode="mean"):
    # K7: (12, 7_tau, 7_plev, 36_lat)
    out = np.zeros((12, 3, 3, 36), dtype=np.float64) # (mo, level, tau_bin, lat)
    # Weights for tau sub-bins
    log_tau_widths = np.diff(np.log(np.array([0.01, 0.3, 1.3, 3.6, 9.4, 23.0, 60.0, 380.0])))
    dp_widths = np.abs(np.diff(np.array([1000., 800., 680., 560., 440., 310., 180., 50.])))
    for li, pg in enumerate(P_GROUPS):
        wp = dp_widths[pg] if mode == "dp" else np.ones(len(pg))
        wp = wp / wp.sum()
        for ti, tg in enumerate(T_GROUPS):
            wt = log_tau_widths[tg] if mode == "dp" else np.ones(len(tg))
            # For thin bin, note tau=0.055 is barely detected by ISCCP; also test excluding idx 0!
            if mode == "isccp_detect":
                wt = np.array([0.2, 0.4, 0.4]) if ti == 0 else np.ones(len(tg)) / len(tg)
            else:
                wt = wt / wt.sum()
            sub = K7[:, tg, :, :][:, :, pg, :]  # (12, nt, np, 36)
            out[:, li, ti, :] = np.einsum("mtpl,t,p->ml", sub, wt, wp)
    return out

SWk_alb06 = bin_klat_to_36(interp_alb(SWk_raw, 0.06)) # (12, 7, 7, 36)
SWk_alb00 = bin_klat_to_36(interp_alb(SWk_raw, 0.00))
SWk_alb10 = bin_klat_to_36(interp_alb(SWk_raw, 0.10))
LWk_36    = bin_klat_to_36(LWk_raw)

# Kernel variants: mean, dp/dlogtau-weighted, detect-weighted, AND actual cell tau interpolation in log(tau)!
K_sw_mean = aggregate_kernel_3x3(SWk_alb06, "mean")
K_lw_mean = aggregate_kernel_3x3(LWk_36, "mean")
K_sw_dp   = aggregate_kernel_3x3(SWk_alb06, "dp")
K_lw_dp   = aggregate_kernel_3x3(LWk_36, "dp")
K_sw_det  = aggregate_kernel_3x3(SWk_alb06, "isccp_detect")
K_lw_det  = aggregate_kernel_3x3(LWk_36, "isccp_detect")
K_sw_a00  = aggregate_kernel_3x3(SWk_alb00, "mean")
K_sw_a10  = aggregate_kernel_3x3(SWk_alb10, "mean")

# Level-averaged kernel vs log(tau) for continuous tau_3x3 interpolation
log_ktau = np.log(k_tau)
K_sw_pavg = np.stack([SWk_alb06[:, :, pg, :].mean(axis=2) for pg in P_GROUPS], axis=1) # (12, 3_lev, 7_tau, 36_lat)
K_lw_pavg = np.stack([LWk_36[:, :, pg, :].mean(axis=2) for pg in P_GROUPS], axis=1)

cf_3x3 = isc["cf_3x3"].astype(np.float64)   # (T, 3, 3, 36, 72) in %
tau_3x3 = isc["tau_3x3"].astype(np.float64) # (T, 3, 3, 36, 72)

def deseason_and_climo(arr, ref_mask=None):
    """Subtract monthly climatology; return (anom, climo[12,...])."""
    climo = np.full((12,) + arr.shape[1:], np.nan, dtype=np.float64)
    anom = np.full_like(arr, np.nan, dtype=np.float64)
    for m in range(1, 13):
        sel = (months == m) if ref_mask is None else ((months == m) & ref_mask)
        if np.any(sel):
            climo[m - 1] = np.nanmean(arr[sel], axis=0)
        sel_all = (months == m)
        anom[sel_all] = arr[sel_all] - climo[m - 1]
    return anom, climo

def linear_detrend(arr):
    """Linearly detrend along axis 0 ignoring NaNs (vectorized)."""
    t = np.arange(arr.shape[0], dtype=np.float64)
    shape = arr.shape
    flat = arr.reshape(shape[0], -1)
    out = np.full_like(flat, np.nan)
    for j in range(flat.shape[1]):
        y = flat[:, j]
        ok = np.isfinite(y)
        if ok.sum() < 12:
            continue
        x = t[ok] - t[ok].mean()
        yc = y[ok] - y[ok].mean()
        denom = (x * x).sum()
        slope = (x * yc).sum() / denom if denom > 0 else 0.0
        out[ok, j] = yc - slope * x
    return out.reshape(shape)

def compute_low_R(cf, K_sw, K_lw, obsc_mode="scott2020", F_min=0.10, ref_mask=None, tau_arr=None):
    """Compute low-cloud radiative anomalies (SW, LW, Net) and amount/tau split!
    cf: (T, 3_lev, 3_tau, 36, 72) in percent.
    obsc_mode: 'scott2020' (dunobsc = dL_R * F_bar), 'frac' (dL_R), 'raw' (dL).
    If tau_arr is passed, use continuous log-tau interpolation for K_sw/K_lw.
    """
    mo_idx = months - 1
    U = np.nansum(cf[:, 1:, :, :, :], axis=(1, 2)) / 100.0 # mid + high fraction
    bad_u = np.all(~np.isfinite(cf[:, 1:, :, :, :]), axis=(1, 2))
    U[bad_u] = np.nan
    F = 1.0 - U
    L = cf[:, 0, :, :, :] # (T, 3_tau, 36, 72) in %
    L_sum = np.nansum(L, axis=1) / 100.0
    if obsc_mode in ("scott2020", "frac"):
        ok_F = (F >= F_min) & np.isfinite(F)
        L_R = np.where(ok_F[:, None, :, :], L / np.where(ok_F[:, None, :, :], F[:, None, :, :], 1.0), np.nan)
        # Mask unphysical >100% unobscured low cloud
        LR_sum = np.nansum(L_R, axis=1)
        L_R = np.where((LR_sum <= 105.0)[:, None, :, :], L_R, np.nan)
        dLR, LR_bar = deseason_and_climo(L_R, ref_mask)
        _, F_bar = deseason_and_climo(np.where(ok_F, F, np.nan), ref_mask)
        F_bar = np.clip(F_bar, 0.0, 1.0)
        if obsc_mode == "scott2020":
            dC = dLR * F_bar[mo_idx, None, :, :]
            C_bar = LR_bar * F_bar[:, None, :, :]
        else:
            dC = dLR
            C_bar = LR_bar
    else:
        dC, C_bar = deseason_and_climo(L, ref_mask)

    if tau_arr is not None:
        # Interpolate kernel to climatological cell tau for each (month, tau_bin, lat, lon)
        # Use climo of log(tau_arr[:,0]) so anomalies reflect cloud changes, not noise in tau retrieval?
        # Better: evaluate K(tau_climo) * dC_tot + K'(tau_climo) * C_bar * d(log tau)
        # Here test direct instantaneous K(tau(t)) * C(t) minus climo (exact!)
        # Actually use linear interpolation on log(k_tau)
        tau_l = np.clip(tau_arr[:, 0, :, :, :], k_tau[0], k_tau[-1])
        lt_cl = np.nanmedian(np.log(tau_l), axis=0) # (3, 36, 72)
        lt_cl = np.where(np.isfinite(lt_cl), lt_cl, np.log([1.5, 9.0, 40.0])[:, None, None])
        Ksw_m = np.zeros((12, 3, 36, 72))
        Klw_m = np.zeros((12, 3, 36, 72))
        for m in range(12):
            for l in range(36):
                for tb in range(3):
                    Ksw_m[m, tb, l, :] = np.interp(lt_cl[tb, l, :], log_ktau, K_sw_pavg[m, 0, :, l])
                    Klw_m[m, tb, l, :] = np.interp(lt_cl[tb, l, :], log_ktau, K_lw_pavg[m, 0, :, l])
        Ksw_t = Ksw_m[mo_idx]
        Klw_t = Klw_m[mo_idx]
    else:
        Ksw_t = K_sw[mo_idx, 0, :, :, None] # (T, 3, 36, 1)
        Klw_t = K_lw[mo_idx, 0, :, :, None]

    # Total low-cloud radiative anomaly (SW, LW, Net)
    R_sw = np.sum(Ksw_t * dC, axis=1)
    R_lw = np.sum(Klw_t * dC, axis=1)
    # Propagate NaNs cleanly
    bad = np.any(~np.isfinite(dC), axis=1)
    R_sw[bad] = np.nan
    R_lw[bad] = np.nan

    # Zelinka et al. (2013) amount vs optical-depth decomposition (for low clouds: no alt bin within low)
    sum_Cbar = np.maximum(np.sum(C_bar, axis=1), 1e-6) # (12, 36, 72)
    sum_dC = np.sum(dC, axis=1)
    if tau_arr is not None:
        Ksw0 = np.sum(Ksw_m * C_bar, axis=1) / sum_Cbar
        Ksw_t_full = Ksw_m[mo_idx]
    else:
        Ksw0 = np.sum(K_sw[:, 0, :, :, None] * C_bar, axis=1) / sum_Cbar
        Ksw_t_full = K_sw[mo_idx, 0, :, :, None]
    R_sw_amt = Ksw0[mo_idx] * sum_dC
    # Optical depth component: sum_tau (K - K0) * (dC - Cbar/sumCbar * sum_dC)
    R_sw_tau = R_sw - R_sw_amt
    R_sw_amt[bad] = np.nan
    R_sw_tau[bad] = np.nan

    # Also mask SW=0? Note SW kernel already 0 in polar night; we focus on 60S-60N.
    return R_sw, R_lw, R_sw + R_lw, R_sw_amt, R_sw_tau

# Compute baseline & kernel variants
print("Computing ISCCP-HGM x Zelinka CRK radiative anomaly series...", flush=True)
R_sw, R_lw, R_net, R_sw_amt, R_sw_tau = compute_low_R(cf_3x3, K_sw_mean, K_lw_mean, "scott2020", 0.10)
R_sw_f20, R_lw_f20, R_net_f20, _, _ = compute_low_R(cf_3x3, K_sw_mean, K_lw_mean, "scott2020", 0.20)
R_sw_dp, R_lw_dp, R_net_dp, _, _ = compute_low_R(cf_3x3, K_sw_dp, K_lw_dp, "scott2020", 0.10)
R_sw_det, R_lw_det, R_net_det, _, _ = compute_low_R(cf_3x3, K_sw_det, K_lw_det, "scott2020", 0.10)
R_sw_ctau, R_lw_ctau, R_net_ctau, _, _ = compute_low_R(cf_3x3, K_sw_mean, K_lw_mean, "scott2020", 0.10, tau_arr=tau_3x3)
R_sw_a00, _, R_net_a00, _, _ = compute_low_R(cf_3x3, K_sw_a00, K_lw_mean, "scott2020", 0.10)
R_sw_a10, _, R_net_a10, _, _ = compute_low_R(cf_3x3, K_sw_a10, K_lw_mean, "scott2020", 0.10)
R_sw_raw, R_lw_raw, R_net_raw, _, _ = compute_low_R(cf_3x3, K_sw_mean, K_lw_mean, "raw", 0.10)
R_sw_frac, R_lw_frac, R_net_frac, _, _ = compute_low_R(cf_3x3, K_sw_mean, K_lw_mean, "frac", 0.10)

# Save small summary of R_low for PC-013839 cross-check? (separate script builds full low/mid/high)

# ----------------- 3. Prepare CCF predictor sets -----------------
def build_ccfs(reanal="ncep1", sst_tag="ersst", eis_key="eis", omega_key="omega700", tadv_key="tadv", add_aot=False, add_nd=False):
    names = ["SST", "EIS", "Tadv", "RH700", omega_key, "WS"]
    arrs = [
        align_re(f"sst_{sst_tag}"),
        align_re(f"{reanal}_{eis_key}"),
        align_re(f"{reanal}_{tadv_key}"),
        align_re(f"{reanal}_rh700"),
        align_re(f"{reanal}_{omega_key}"),
        align_re(f"{reanal}_ws"),
    ]
    if add_aot:
        names.append("lnAOT")
        arrs.append(align_aot("lnaot_mean"))
    if add_nd:
        names.append("lnNd")
        nd_al = np.full((T, 36, 72), np.nan)
        for ti, (y, m) in enumerate(zip(years, months)):
            k = (int(y), int(m))
            if k in ym_nd:
                nd_al[ti] = nd_d["lnNd_G18_37_A"][ym_nd[k]]
        arrs.append(nd_al)
    return names, np.stack(arrs, axis=1) # (T, K, 36, 72)

# Deseasonalize (and optionally detrend) a predictor cube (T, K, 36, 72)
def prep_X_y(X_raw, y_raw, tmask, detrend=True):
    Xs = X_raw[tmask]
    ys = y_raw[tmask]
    mos = months[tmask]
    # Deseasonalize within the selected time window
    Xa = np.full_like(Xs, np.nan)
    ya = np.full_like(ys, np.nan)
    for m in range(1, 13):
        sm = mos == m
        if np.any(sm):
            Xa[sm] = Xs[sm] - np.nanmean(Xs[sm], axis=0, keepdims=True)
            ya[sm] = ys[sm] - np.nanmean(ys[sm], axis=0, keepdims=True)
    if detrend:
        Xa = linear_detrend(Xa)
        ya = linear_detrend(ya)
    return Xa, ya

# Local grid-cell OLS regression returning beta (K,36,72), se_ols, se_neff, r2, vif (K,36,72)
def fit_grid_ols(Xa, ya, region_mask, ridge_alpha=0.0, lasso_alpha=0.0, standardize_for_pen=True, compute_vif=False):
    Tm, K, _, _ = Xa.shape
    beta = np.full((K, 36, 72), np.nan)
    se_ols = np.full((K, 36, 72), np.nan)
    se_neff = np.full((K, 36, 72), np.nan)
    r2 = np.full((36, 72), np.nan)
    vif = np.full((K, 36, 72), np.nan) if compute_vif else None
    ii, jj = np.where(region_mask & (ocean_frac >= 0.8))
    for i, j in zip(ii, jj):
        y = ya[:, i, j]
        X = Xa[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        n = int(ok.sum())
        if n < max(36, 4 * K + 12):
            continue
        yo = y[ok] - y[ok].mean()
        Xo = X[ok] - X[ok].mean(axis=0, keepdims=True)
        sd = Xo.std(axis=0, ddof=1)
        if np.any(sd < 1e-12):
            continue
        if ridge_alpha > 0.0:
            Xs = Xo / sd if standardize_for_pen else Xo
            reg = Ridge(alpha=ridge_alpha, fit_intercept=False).fit(Xs, yo)
            b = reg.coef_ / sd if standardize_for_pen else reg.coef_
            resid = yo - Xo @ b
        elif lasso_alpha > 0.0:
            Xs = Xo / sd
            reg = Lasso(alpha=lasso_alpha, fit_intercept=False, max_iter=5000).fit(Xs, yo)
            b = reg.coef_ / sd
            resid = yo - Xo @ b
        else:
            XtX = Xo.T @ Xo
            if np.linalg.cond(XtX) > 1e10:
                continue
            b = np.linalg.solve(XtX, Xo.T @ yo)
            resid = yo - Xo @ b
            s2 = (resid @ resid) / (n - K - 1)
            cov = s2 * np.linalg.inv(XtX)
            se = np.sqrt(np.maximum(np.diag(cov), 0.0))
            se_ols[:, i, j] = se
            # lag-1 autocorrelation of residuals (or y, check residuals for true Neff!)
            if n > 5:
                r1 = np.corrcoef(resid[:-1], resid[1:])[0, 1]
                r1 = np.clip(r1 if np.isfinite(r1) else 0.0, 0.0, 0.95)
            else:
                r1 = 0.0
            infl = np.sqrt((1.0 + r1) / (1.0 - r1))
            se_neff[:, i, j] = se * infl
        beta[:, i, j] = b
        sst_y = yo @ yo
        r2[i, j] = 1.0 - (resid @ resid) / sst_y if sst_y > 0 else np.nan
        if compute_vif:
            Xs = Xo / sd
            C = (Xs.T @ Xs) / (n - 1)
            try:
                Cinv = np.linalg.inv(C)
                vif[:, i, j] = np.diag(Cinv)
            except np.linalg.LinAlgError:
                pass
    return beta, se_ols, se_neff, r2, vif

def area_mean(field, mask):
    m = mask & np.isfinite(field) & (ocean_frac >= 0.8)
    if m.sum() == 0:
        return np.nan, 0
    w = W2[m]
    return float((w * field[m]).sum() / w.sum()), int(m.sum())

def area_mean_se(field, se_field, mask):
    m = mask & np.isfinite(field) & np.isfinite(se_field) & (ocean_frac >= 0.8)
    if m.sum() == 0:
        return np.nan, np.nan, np.nan, 0
    w = W2[m]
    ws = w.sum()
    return (float((w * field[m]).sum() / ws),
            float(np.sqrt(((w * se_field[m])**2).sum()) / ws),
            float((w * se_field[m]).sum() / ws),
            int(m.sum()))

REGIONS = {
    "SEP_core_10_30S_70_100W":  (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -100) & (LON2 <= -70),
    "SEP_wide_10_30S_70_110W":  (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -110) & (LON2 <= -70),
    "SEP_Klein93_10_20S_80_90W":(LAT2 >= -20) & (LAT2 <= -10) & (LON2 >= -90)  & (LON2 <= -80),
    "SEP_Sc_15_25S_70_90W":     (LAT2 >= -25) & (LAT2 <= -15) & (LON2 >= -90)  & (LON2 <= -70),
    "NEP_15_35N_120_145W":      (LAT2 >= 15)  & (LAT2 <= 35)  & (LON2 >= -145) & (LON2 <= -120),
    "SEA_10_30S_10W_15E":       (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -10)  & (LON2 <= 15),
    "Tropics_20S_20N":          (np.abs(LAT2) <= 20),
    "Tropics_30S_30N":          (np.abs(LAT2) <= 30),
    "ExtTropics_40S_40N":       (np.abs(LAT2) <= 40),
    "NearGlobal_60S_60N":       (np.abs(LAT2) <= 60),
    "Subtropics_15_35":         (np.abs(LAT2) >= 15) & (np.abs(LAT2) <= 35),
}

# Time masks
t_full   = np.ones(T, dtype=bool)
t_83_02  = (years < 2002) | ((years == 2002) & (months <= 6))  # exact Scott/Myers ISCCP-H period!
t_02_17  = (years > 2002) | ((years == 2002) & (months >= 7))  # overlaps Scott/Myers MODIS/CERES period!
t_03_17  = (years >= 2003) & (years <= 2017)
t_nopina = ~(((years == 1991) & (months >= 6)) | (years == 1992) | (years == 1993))

# Load Myers ISCCP-H_ERA5 kernel for direct reproduction check
with h5py.File(f"{MYERS_DIR}/Scott_Myers_meteorological_kernels_ISCCP-H_ERA5.nc", "r") as f:
    myers_isccp_eis = np.array(f["dRdxi"][1], dtype=np.float64)
    myers_isccp_eis = np.where(np.abs(myers_isccp_eis) > 1e6, np.nan, myers_isccp_eis)

with h5py.File(f"{MYERS_DIR}/Scott_Myers_meteorological_kernels_CERES-FBCT_ERA5.nc", "r") as f:
    myers_ceres_eis = np.array(f["dRdxi"][1], dtype=np.float64)
    myers_ceres_eis = np.where(np.abs(myers_ceres_eis) > 1e6, np.nan, myers_ceres_eis)

results = {}

# -------- A. Baseline ISCCP-HGM x NCEP-1 x ERSSTv5 (SW, LW, Net, amt, tau) --------
names6, X6_n1 = build_ccfs("ncep1", "ersst")
names6_n2, X6_n2 = build_ccfs("ncep2", "ersst")

print("\n=== A. REPRODUCTION CHECK vs Scott/Myers ISCCP-H_ERA5 (1983-07 to 2002-06) ===", flush=True)
Xa_83, y_net_83 = prep_X_y(X6_n1, R_net, t_83_02, detrend=True)
b_83, se_83, sen_83, r2_83, vif_83 = fit_grid_ols(Xa_83, y_net_83, REGIONS["NearGlobal_60S_60N"], compute_vif=True)
# Pattern correlation with Myers ISCCP-H_ERA5
m_cmp = REGIONS["NearGlobal_60S_60N"] & np.isfinite(b_83[1]) & np.isfinite(myers_isccp_eis)
w_c = W2[m_cmp]
x_c, y_c = b_83[1][m_cmp], myers_isccp_eis[m_cmp]
r_pat = float(((w_c * (x_c - (w_c*x_c).sum()/w_c.sum()) * (y_c - (w_c*y_c).sum()/w_c.sum())).sum()) /
              np.sqrt((w_c*(x_c-(w_c*x_c).sum()/w_c.sum())**2).sum() * (w_c*(y_c-(w_c*y_c).sum()/w_c.sum())**2).sum()))
rmse_pat = float(np.sqrt((w_c * (x_c - y_c)**2).sum() / w_c.sum()))
print(f"Pattern corr (60S-60N, N={m_cmp.sum()}): r={r_pat:.3f}, RMSE={rmse_pat:.3f} W m^-2 K^-1")
print(f"Mean 60S-60N: ours={area_mean(b_83[1], m_cmp)[0]:+.3f} vs Myers_ERA5={area_mean(myers_isccp_eis, m_cmp)[0]:+.3f}")
print(f"Mean SEP_wide: ours={area_mean(b_83[1], REGIONS['SEP_wide_10_30S_70_110W'] & m_cmp)[0]:+.3f} vs Myers_ERA5={area_mean(myers_isccp_eis, REGIONS['SEP_wide_10_30S_70_110W'] & m_cmp)[0]:+.3f}")
print(f"Mean SEP_core: ours={area_mean(b_83[1], REGIONS['SEP_core_10_30S_70_100W'] & m_cmp)[0]:+.3f} vs Myers_ERA5={area_mean(myers_isccp_eis, REGIONS['SEP_core_10_30S_70_100W'] & m_cmp)[0]:+.3f}")
results["repro_vs_myers_isccp_1983_2002"] = {
    "r_pattern_60S_60N": r_pat, "rmse_60S_60N": rmse_pat, "n_cells": int(m_cmp.sum()),
    "mean_60S_60N_ours": area_mean(b_83[1], m_cmp)[0],
    "mean_60S_60N_myers": area_mean(myers_isccp_eis, m_cmp)[0],
    "mean_SEP_wide_ours": area_mean(b_83[1], REGIONS["SEP_wide_10_30S_70_110W"] & m_cmp)[0],
    "mean_SEP_wide_myers": area_mean(myers_isccp_eis, REGIONS["SEP_wide_10_30S_70_110W"] & m_cmp)[0],
}

# Full period (1983-07 to 2017-06) SW / LW / Net / amt / tau
print("\n=== B. FULL ISCCP-HGM (1983-2017) SW, LW, NET, AMT, TAU (NCEP-1 + ERSSTv5) ===", flush=True)
Xa_f, y_net_f = prep_X_y(X6_n1, R_net, t_full, detrend=True)
_, y_sw_f     = prep_X_y(X6_n1, R_sw, t_full, detrend=True)
_, y_lw_f     = prep_X_y(X6_n1, R_lw, t_full, detrend=True)
_, y_amt_f    = prep_X_y(X6_n1, R_sw_amt, t_full, detrend=True)
_, y_tau_f    = prep_X_y(X6_n1, R_sw_tau, t_full, detrend=True)

b_net, se_net, sen_net, r2_net, vif_f = fit_grid_ols(Xa_f, y_net_f, REGIONS["NearGlobal_60S_60N"], compute_vif=True)
b_sw, _, _, _, _   = fit_grid_ols(Xa_f, y_sw_f, REGIONS["NearGlobal_60S_60N"])
b_lw, _, _, _, _   = fit_grid_ols(Xa_f, y_lw_f, REGIONS["NearGlobal_60S_60N"])
b_amt, _, _, _, _  = fit_grid_ols(Xa_f, y_amt_f, REGIONS["NearGlobal_60S_60N"])
b_tau, _, _, _, _  = fit_grid_ols(Xa_f, y_tau_f, REGIONS["NearGlobal_60S_60N"])

results["isccp_full_sw_lw_net"] = {}
print(f"{'Region':28s} {'N':>4s} | {'Net':>7s} {'SW':>7s} {'LW':>7s} | {'SW_amt':>7s} {'SW_tau':>7s} | {'R2':>5s} {'VIF_EIS':>7s}")
for rn, rm in REGIONS.items():
    mn, n = area_mean(b_net[1], rm)
    msw, _ = area_mean(b_sw[1], rm)
    mlw, _ = area_mean(b_lw[1], rm)
    mamt, _ = area_mean(b_amt[1], rm)
    mtau, _ = area_mean(b_tau[1], rm)
    mr2, _ = area_mean(r2_net, rm)
    mvif, _ = area_mean(vif_f[1], rm)
    mvif_sst, _ = area_mean(vif_f[0], rm)
    results["isccp_full_sw_lw_net"][rn] = dict(
        n_cells=n, net=mn, sw=msw, lw=mlw, sw_amt=mamt, sw_tau=mtau, r2=mr2,
        vif_eis=mvif, vif_sst=mvif_sst,
        se_ind_ols=area_mean_se(b_net[1], se_net[1], rm)[1],
        se_ind_neff=area_mean_se(b_net[1], sen_net[1], rm)[1],
        se_corr_neff=area_mean_se(b_net[1], sen_net[1], rm)[2],
        all_ccf_net={names6[k]: area_mean(b_net[k], rm)[0] for k in range(6)},
        all_ccf_vif={names6[k]: area_mean(vif_f[k], rm)[0] for k in range(6)},
    )
    print(f"{rn:28s} {n:4d} | {mn:+7.3f} {msw:+7.3f} {mlw:+7.3f} | {mamt:+7.3f} {mtau:+7.3f} | {mr2:5.3f} {mvif:7.2f}")

# -------- C. Sensitivity matrix: Epoch, Reanalysis, SST, EIS def, Kernel, Obscuration, Detrending --------
print("\n=== C. STRUCTURAL SENSITIVITY MATRIX (dR_low/dEIS, W m^-2 K^-1) ===", flush=True)
focus_regs = ["SEP_core_10_30S_70_100W", "SEP_wide_10_30S_70_110W", "Tropics_30S_30N", "ExtTropics_40S_40N", "NearGlobal_60S_60N"]
sens_configs = [
    ("Base_N1_ERSST_1983_2017",        X6_n1, R_net,      t_full,  True),
    ("Epoch_1983_2002_N1",             X6_n1, R_net,      t_83_02, True),
    ("Epoch_2002_2017_N1",             X6_n1, R_net,      t_02_17, True),
    ("NoPinatubo_1983_2017_N1",        X6_n1, R_net,      t_nopina,True),
    ("NonDetrended_N1_1983_2017",      X6_n1, R_net,      t_full,  False),
    ("Reanal_NCEP2_ERSST_1983_2017",   X6_n2, R_net,      t_full,  True),
    ("Reanal_NCEP2_ERSST_1983_2002",   X6_n2, R_net,      t_83_02, True),
    ("Reanal_NCEP2_ERSST_2002_2017",   X6_n2, R_net,      t_02_17, True),
    ("SST_OISST_N1_1983_2017",         build_ccfs("ncep1","oisst")[1], R_net, t_full, True),
    ("SST_COBE2_N1_1983_2017",         build_ccfs("ncep1","cobe2")[1], R_net, t_full, True),
    ("EIS_T1000_N1_1983_2017",         build_ccfs("ncep1","ersst",eis_key="eis_t1000")[1], R_net, t_full, True),
    ("LTS_instead_of_EIS_N1",          build_ccfs("ncep1","ersst",eis_key="lts")[1], R_net, t_full, True),
    ("omega500_instead_of_700_N1",     build_ccfs("ncep1","ersst",omega_key="omega500")[1], R_net, t_full, True),
    ("Tadv_tas_N1",                    build_ccfs("ncep1","ersst",tadv_key="tadv_tas")[1], R_net, t_full, True),
    ("Kernel_dp_dlogtau",              X6_n1, R_net_dp,   t_full,  True),
    ("Kernel_ISCCP_detect_wt",         X6_n1, R_net_det,  t_full,  True),
    ("Kernel_continuous_tau",          X6_n1, R_net_ctau, t_full,  True),
    ("Albedo_0.00",                    X6_n1, R_net_a00,  t_full,  True),
    ("Albedo_0.10",                    X6_n1, R_net_a10,  t_full,  True),
    ("Obsc_Fmin_0.20",                 X6_n1, R_net_f20,  t_full,  True),
    ("Obsc_NONE_raw_low",              X6_n1, R_net_raw,  t_full,  True),
    ("Obsc_per_unobsc_area_dLR",       X6_n1, R_net_frac, t_full,  True),
]
results["sensitivity_matrix"] = {}
for label, Xraw, yraw, tm, det in sens_configs:
    Xa, ya = prep_X_y(Xraw, yraw, tm, detrend=det)
    b, _, _, _, _ = fit_grid_ols(Xa, ya, REGIONS["NearGlobal_60S_60N"])
    vals = {rn: area_mean(b[1], REGIONS[rn])[0] for rn in focus_regs}
    results["sensitivity_matrix"][label] = vals
    print(f"  {label:30s}: SEP_c={vals['SEP_core_10_30S_70_100W']:+6.3f}  SEP_w={vals['SEP_wide_10_30S_70_110W']:+6.3f}  "
          f"30S30N={vals['Tropics_30S_30N']:+6.3f}  40S40N={vals['ExtTropics_40S_40N']:+6.3f}  60S60N={vals['NearGlobal_60S_60N']:+6.3f}")

# -------- D. Control-variable ablation + Aerosol (AVHRR-AOT & MODIS Nd) --------
print("\n=== D. CONTROL ABLATION & AEROSOL CONFOUNDING ===", flush=True)
if has_aot:
    _, X7_aot = build_ccfs("ncep1", "ersst", add_aot=True)
    Xa7_aot, y_aot = prep_X_y(X7_aot, R_net, t_full, detrend=True)
    subsets = [
        ("EIS_only",         [1]),
        ("EIS+SST",          [0, 1]),
        ("EIS+SST+Tadv",     [0, 1, 2]),
        ("EIS+SST+Tadv+RH",  [0, 1, 2, 3]),
        ("EIS+5meteo_all",   [0, 1, 2, 3, 4, 5]),
        ("EIS+5meteo+lnAOT", [0, 1, 2, 3, 4, 5, 6]),
    ]
    results["ablation_aot_1983_2017"] = {}
    for label, idx in subsets:
        Xsub = Xa7_aot[:, idx, :, :]
        miss7 = np.any(~np.isfinite(Xa7_aot), axis=1)
        ysub = np.where(miss7, np.nan, y_aot)
        b, _, _, r2, _ = fit_grid_ols(Xsub, ysub, REGIONS["NearGlobal_60S_60N"])
        eis_pos = idx.index(1)
        vals = {rn: area_mean(b[eis_pos], REGIONS[rn])[0] for rn in focus_regs}
        r2s  = {rn: area_mean(r2, REGIONS[rn])[0] for rn in focus_regs}
        results["ablation_aot_1983_2017"][label] = {"beta_eis": vals, "r2": r2s}
        print(f"  {label:18s}: SEP_c={vals['SEP_core_10_30S_70_100W']:+6.3f}  SEP_w={vals['SEP_wide_10_30S_70_110W']:+6.3f}  "
              f"30S30N={vals['Tropics_30S_30N']:+6.3f}  60S60N={vals['NearGlobal_60S_60N']:+6.3f} (R2_60={r2s['NearGlobal_60S_60N']:.3f})")
    b7, _, sen7, _, vif7 = fit_grid_ols(Xa7_aot, y_aot, REGIONS["NearGlobal_60S_60N"], compute_vif=True)
    print("  beta_lnAOT (W m^-2 per unit lnAOT):",
          {rn: round(area_mean(b7[6], REGIONS[rn])[0], 3) for rn in focus_regs})
    results["beta_lnAOT_1983_2017"] = {rn: area_mean(b7[6], REGIONS[rn])[0] for rn in focus_regs}
else:
    print("  (AVHRR-AOT not ready yet; running meteo-only ablation)")
    Xa6_ab, y_ab = prep_X_y(X6_n1, R_net, t_full, detrend=True)
    miss6 = np.any(~np.isfinite(Xa6_ab), axis=1)
    results["ablation_meteo_1983_2017"] = {}
    for label, idx in [("EIS_only",[1]),("EIS+SST",[0,1]),("EIS+SST+Tadv",[0,1,2]),("EIS+SST+Tadv+RH",[0,1,2,3]),("EIS+5meteo_all",[0,1,2,3,4,5])]:
        b, _, _, r2, _ = fit_grid_ols(Xa6_ab[:, idx], np.where(miss6, np.nan, y_ab), REGIONS["NearGlobal_60S_60N"])
        ep = idx.index(1)
        vals = {rn: area_mean(b[ep], REGIONS[rn])[0] for rn in focus_regs}
        results["ablation_meteo_1983_2017"][label] = vals
        print(f"  {label:18s}: SEP_c={vals['SEP_core_10_30S_70_100W']:+6.3f}  SEP_w={vals['SEP_wide_10_30S_70_110W']:+6.3f}  30S30N={vals['Tropics_30S_30N']:+6.3f}  60S60N={vals['NearGlobal_60S_60N']:+6.3f}")

if has_nd:
    print("\n=== D2. MODIS Nd CONFOUNDING CHECK (2003-2017 overlap) ===", flush=True)
    _, X7_nd = build_ccfs("ncep1", "ersst", add_nd=True)
    Xa7_nd, y_nd = prep_X_y(X7_nd, R_net, t_03_17, detrend=True)
    miss7_nd = np.any(~np.isfinite(Xa7_nd), axis=1)
    y_nd_c = np.where(miss7_nd, np.nan, y_nd)
    b6_nd, _, _, r2_6nd, _ = fit_grid_ols(Xa7_nd[:, :6], y_nd_c, REGIONS["NearGlobal_60S_60N"])
    b7_nd, _, sen7_nd, r2_7nd, vif7_nd = fit_grid_ols(Xa7_nd, y_nd_c, REGIONS["NearGlobal_60S_60N"], compute_vif=True)
    results["nd_confounding_2003_2017"] = {}
    for rn in focus_regs:
        results["nd_confounding_2003_2017"][rn] = {
            "beta_eis_no_nd": area_mean(b6_nd[1], REGIONS[rn])[0],
            "beta_eis_with_nd": area_mean(b7_nd[1], REGIONS[rn])[0],
            "beta_lnNd": area_mean(b7_nd[6], REGIONS[rn])[0],
            "r2_no_nd": area_mean(r2_6nd, REGIONS[rn])[0],
            "r2_with_nd": area_mean(r2_7nd, REGIONS[rn])[0],
            "vif_lnNd": area_mean(vif7_nd[6], REGIONS[rn])[0],
        }
        e = results["nd_confounding_2003_2017"][rn]
        print(f"  {rn:26s}: EIS noNd={e['beta_eis_no_nd']:+6.3f}  +lnNd={e['beta_eis_with_nd']:+6.3f}  "
              f"beta_lnNd={e['beta_lnNd']:+6.3f}  R2: {e['r2_no_nd']:.3f}->{e['r2_with_nd']:.3f}")

# -------- E. Estimators: Ridge, Lasso, Pooled Panel FE (with month + cell FE), Nonlocal 3x3 --------
print("\n=== E. ESTIMATOR COMPARISON (OLS, RIDGE, LASSO, PANEL FE, 3x3 NONLOCAL) ===", flush=True)
results["estimators"] = {}
# Ridge & Lasso grid-cell (with fixed standardized alpha sweep!)
for alpha in [0.1, 1.0, 10.0, 50.0, 200.0]:
    br, _, _, _, _ = fit_grid_ols(Xa_f, y_net_f, REGIONS["NearGlobal_60S_60N"], ridge_alpha=alpha)
    vals = {rn: area_mean(br[1], REGIONS[rn])[0] for rn in focus_regs}
    results["estimators"][f"Ridge_alpha_{alpha}"] = vals
    print(f"  Ridge(a={alpha:5.1f}): SEP_c={vals['SEP_core_10_30S_70_100W']:+6.3f}  SEP_w={vals['SEP_wide_10_30S_70_110W']:+6.3f}  "
          f"30S30N={vals['Tropics_30S_30N']:+6.3f}  60S60N={vals['NearGlobal_60S_60N']:+6.3f}")

for alpha in [0.05, 0.2, 0.5]:
    bl, _, _, _, _ = fit_grid_ols(Xa_f, y_net_f, REGIONS["NearGlobal_60S_60N"], lasso_alpha=alpha)
    vals = {rn: area_mean(bl[1], REGIONS[rn])[0] for rn in focus_regs}
    results["estimators"][f"Lasso_alpha_{alpha}"] = vals
    print(f"  Lasso(a={alpha:4.2f}): SEP_c={vals['SEP_core_10_30S_70_100W']:+6.3f}  SEP_w={vals['SEP_wide_10_30S_70_110W']:+6.3f}  "
          f"30S30N={vals['Tropics_30S_30N']:+6.3f}  60S60N={vals['NearGlobal_60S_60N']:+6.3f}")

# Spatially pooled panel regression with cell-month FE (already demeaned per cell-month in Xa_f, y_net_f!)
# + optional calendar-time (year-month) FE + Newey-West HAC + moving-block bootstrap preserving cross-cell correlation!
def panel_regression(Xa, ya, region_mask, time_fe=False, nw_lags=(0, 3, 6, 12, 24)):
    ii, jj = np.where(region_mask & (ocean_frac >= 0.8))
    rows_X, rows_y, rows_t, rows_w = [], [], [], []
    Tm, K = Xa.shape[0], Xa.shape[1]
    for i, j in zip(ii, jj):
        y = ya[:, i, j]
        X = Xa[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        if ok.sum() < 24:
            continue
        ts = np.where(ok)[0]
        rows_X.append(X[ok])
        rows_y.append(y[ok])
        rows_t.append(ts)
        rows_w.append(np.full(ok.sum(), W2[i, j]))
    X_all = np.vstack(rows_X)
    y_all = np.concatenate(rows_y)
    t_all = np.concatenate(rows_t)
    w_all = np.concatenate(rows_w)
    if time_fe:
        # Within-transform by time index (weighted mean across cells at each month t)
        for t in np.unique(t_all):
            sel = t_all == t
            ws = w_all[sel].sum()
            if ws > 0:
                y_all[sel] -= (w_all[sel] * y_all[sel]).sum() / ws
                X_all[sel] -= (w_all[sel, None] * X_all[sel]).sum(axis=0, keepdims=True) / ws
    sw = np.sqrt(w_all)
    Xw = X_all * sw[:, None]
    yw = y_all * sw
    XtX = Xw.T @ Xw
    XtX_inv = np.linalg.inv(XtX)
    beta = XtX_inv @ (Xw.T @ yw)
    resid = y_all - X_all @ beta
    r2 = 1.0 - (w_all * resid**2).sum() / (w_all * y_all**2).sum()

    # Driscoll-Kraay / panel Newey-West HAC SEs (aggregating score vectors by month t!)
    S_t = np.zeros((Tm, K))
    scores = (w_all[:, None] * X_all) * resid[:, None]
    np.add.at(S_t, t_all, scores)
    hac_se = {}
    for L in nw_lags:
        omega = S_t.T @ S_t
        for lag in range(1, L + 1):
            wt = 1.0 - lag / (L + 1.0)
            G = S_t[lag:].T @ S_t[:-lag]
            omega += wt * (G + G.T)
        V = XtX_inv @ omega @ XtX_inv
        hac_se[L] = float(np.sqrt(max(V[1, 1], 0.0)))
    return beta, hac_se, float(r2), len(ii), len(y_all)

print("\n=== F. POOLED PANEL FE & DRISCOLL-KRAAY/HAC SEs (lags 0,3,6,12,24 mo) ===", flush=True)
results["panel_fe"] = {}
for rn in focus_regs:
    for tfe in [False, True]:
        b, hac, r2, nc, nobs = panel_regression(Xa_f, y_net_f, REGIONS[rn], time_fe=tfe)
        key = f"{rn}__timeFE={tfe}"
        results["panel_fe"][key] = dict(beta=b.tolist(), beta_eis=float(b[1]), hac_se_eis=hac, r2=r2, n_cells=nc, n_obs=nobs)
        print(f"  {rn:24s} tFE={str(tfe):5s}: bEIS={b[1]:+6.3f}  SE(L=0,6,12,24)=({hac[0]:.3f},{hac[6]:.3f},{hac[12]:.3f},{hac[24]:.3f})  R2={r2:.3f}")

# -------- G. Moving-block bootstrap (whole months simultaneously!) + convergence in B & block length --------
print("\n=== G. MOVING-BLOCK BOOTSTRAP (WHOLE-REGION MONTHS) CONVERGENCE ===", flush=True)
def block_bootstrap_panel(Xa, ya, region_mask, block_len=12, B=1000, seed=42):
    """Pre-aggregate sufficient statistics per month t so B=2000 takes <0.5s!"""
    ii, jj = np.where(region_mask & (ocean_frac >= 0.8))
    Tm, K = Xa.shape[0], Xa.shape[1]
    XtX_t = np.zeros((Tm, K, K))
    Xty_t = np.zeros((Tm, K))
    for i, j in zip(ii, jj):
        y = ya[:, i, j]
        X = Xa[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        if ok.sum() < 24:
            continue
        w = W2[i, j]
        ts = np.where(ok)[0]
        Xo = X[ok]
        yo = y[ok]
        XtX_t[ts] += w * (Xo[:, :, None] * Xo[:, None, :])
        Xty_t[ts] += w * (Xo * yo[:, None])
    rng = np.random.default_rng(seed)
    n_blocks = int(np.ceil(Tm / block_len))
    max_start = Tm - block_len + 1
    out = np.empty(B)
    for b_i in range(B):
        starts = rng.integers(0, max_start, size=n_blocks)
        idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:Tm]
        XtX = XtX_t[idx].sum(axis=0)
        Xty = Xty_t[idx].sum(axis=0)
        out[b_i] = np.linalg.solve(XtX, Xty)[1]
    return out

results["block_bootstrap"] = {}
for rn in ["SEP_wide_10_30S_70_110W", "ExtTropics_40S_40N", "NearGlobal_60S_60N"]:
    results["block_bootstrap"][rn] = {}
    for bl in [1, 3, 6, 12, 24]:
        draws = block_bootstrap_panel(Xa_f, y_net_f, REGIONS[rn], block_len=bl, B=2000, seed=42 + bl)
        sd = float(draws.std(ddof=1))
        lo, hi = [float(x) for x in np.percentile(draws, [5, 95])]
        # B convergence check
        b_conv = {Bsub: float(draws[:Bsub].std(ddof=1)) for Bsub in [250, 500, 1000, 2000]}
        results["block_bootstrap"][rn][f"bl={bl}"] = dict(mean=float(draws.mean()), se=sd, p05=lo, p95=hi, B_conv=b_conv)
        print(f"  {rn:24s} block={bl:2d}mo: mean={draws.mean():+6.3f} SE={sd:.3f} 90%CI=[{lo:+.3f},{hi:+.3f}]  B-conv(250/500/1k/2k)={tuple(round(v,4) for v in b_conv.values())}")

# -------- H. 3x3 Nonlocal neighborhood CCF (Ceppi et al. 2026 Eq. A2 style) --------
print("\n=== H. 3x3 NONLOCAL NEIGHBORHOOD RIDGE CCF ===", flush=True)
results["nonlocal_3x3"] = {}
for rn in ["SEP_core_10_30S_70_100W", "SEP_wide_10_30S_70_110W", "Tropics_30S_30N"]:
    ii, jj = np.where(REGIONS[rn] & (ocean_frac >= 0.8))
    b_sum_list, b_cen_list, w_list = [], [], []
    for i, j in zip(ii, jj):
        y = y_net_f[:, i, j]
        # Stack 9 neighbor cells for each of 6 CCFs -> 54 predictors
        cols = []
        eis_cols = []
        c = 0
        for k in range(6):
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    ni = np.clip(i + di, 0, 35)
                    nj = (j + dj) % 72
                    cols.append(Xa_f[:, k, ni, nj])
                    if k == 1:
                        eis_cols.append(c)
                    c += 1
        Xn = np.column_stack(cols)
        ok = np.isfinite(y) & np.all(np.isfinite(Xn), axis=1)
        if ok.sum() < 120:
            continue
        Xo = Xn[ok] - Xn[ok].mean(axis=0, keepdims=True)
        yo = y[ok] - y[ok].mean()
        sd = Xo.std(axis=0, ddof=1)
        if np.any(sd < 1e-12):
            continue
        reg = Ridge(alpha=50.0, fit_intercept=False).fit(Xo / sd, yo)
        b = reg.coef_ / sd
        b_sum_list.append(float(b[eis_cols].sum()))
        b_cen_list.append(float(b[eis_cols[4]])) # center cell
        w_list.append(W2[i, j])
    if w_list:
        ww = np.array(w_list)
        msum = float((ww * np.array(b_sum_list)).sum() / ww.sum())
        mcen = float((ww * np.array(b_cen_list)).sum() / ww.sum())
        results["nonlocal_3x3"][rn] = dict(n_cells=len(w_list), eis_sum_3x3=msum, eis_center=mcen)
        print(f"  {rn:24s} (N={len(w_list)}): sum(3x3 EIS)={msum:+.3f}, center={mcen:+.3f} W m^-2 K^-1")

# -------- I. Multi-reanalysis Errors-in-Variables / 2SLS IV De-attenuation --------
print("\n=== I. MULTI-REANALYSIS EIV / 2SLS IV (NCEP-1 <-> NCEP-2) ===", flush=True)
Xa_n1, y_iv = prep_X_y(X6_n1, R_net, t_full, detrend=True)
Xa_n2, _    = prep_X_y(X6_n2, R_net, t_full, detrend=True)

def panel_iv(X_endog, X_instr, ya, region_mask):
    ii, jj = np.where(region_mask & (ocean_frac >= 0.8))
    X1s, X2s, ys, ws = [], [], [], []
    for i, j in zip(ii, jj):
        y = ya[:, i, j]
        x1 = X_endog[:, :, i, j]
        x2 = X_instr[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(x1), axis=1) & np.all(np.isfinite(x2), axis=1)
        if ok.sum() < 24:
            continue
        X1s.append(x1[ok]); X2s.append(x2[ok]); ys.append(y[ok]); ws.append(np.full(ok.sum(), W2[i, j]))
    X1 = np.vstack(X1s); X2 = np.vstack(X2s); y = np.concatenate(ys); w = np.concatenate(ws)
    sw = np.sqrt(w)
    X1w, X2w, yw = X1 * sw[:, None], X2 * sw[:, None], y * sw
    # First-stage reliability / cross-reanalysis correlations
    corrs = [float(np.corrcoef(X1[:, k], X2[:, k])[0, 1]) for k in range(6)]
    rel_12 = [float(np.cov(X1[:, k], X2[:, k])[0, 1] / np.var(X1[:, k])) for k in range(6)]
    # Exact 2SLS: beta_IV = (Z' X)^-1 (Z' y)
    b_ols = np.linalg.solve(X1w.T @ X1w, X1w.T @ yw)
    b_iv  = np.linalg.solve(X2w.T @ X1w, X2w.T @ yw)
    return b_ols, b_iv, corrs, rel_12

results["eiv_2sls"] = {}
for rn in focus_regs:
    b_ols1, b_iv12, corrs, rel12 = panel_iv(Xa_n1, Xa_n2, y_iv, REGIONS[rn])
    b_ols2, b_iv21, _, rel21     = panel_iv(Xa_n2, Xa_n1, y_iv, REGIONS[rn])
    results["eiv_2sls"][rn] = dict(
        n1_ols_eis=float(b_ols1[1]), n1_iv_by_n2_eis=float(b_iv12[1]),
        n2_ols_eis=float(b_ols2[1]), n2_iv_by_n1_eis=float(b_iv21[1]),
        corr_n1_n2=dict(zip(names6, corrs)),
        rel_n1_from_n2=dict(zip(names6, rel12)),
        atten_ratio_12=float(b_iv12[1] / b_ols1[1]),
        atten_ratio_21=float(b_iv21[1] / b_ols2[1]),
    )
    print(f"  {rn:24s}: r(N1,N2)_EIS={corrs[1]:.3f}  N1 OLS={b_ols1[1]:+6.3f}->IV={b_iv12[1]:+6.3f} (x{b_iv12[1]/b_ols1[1]:.2f}) | "
          f"N2 OLS={b_ols2[1]:+6.3f}->IV={b_iv21[1]:+6.3f} (x{b_iv21[1]/b_ols2[1]:.2f}) | "
          f"r_min={names6[int(np.argmin(corrs))]}({min(corrs):.3f})")

# -------- J. Temporal Holdout CV (leave-5-years-out + split-half) & Spatial Holdout --------
print("\n=== J. OUT-OF-SAMPLE CROSS-VALIDATION (LEAVE-5-YR-OUT & SPLIT-HALF) ===", flush=True)
results["cv"] = {}
for rn in ["SEP_wide_10_30S_70_110W", "ExtTropics_40S_40N", "NearGlobal_60S_60N"]:
    # Pooled panel leave-5-year-out CV
    ii, jj = np.where(REGIONS[rn] & (ocean_frac >= 0.8))
    Xs, ys, yrs, ws = [], [], [], []
    for i, j in zip(ii, jj):
        y = y_net_f[:, i, j]; X = Xa_f[:, :, i, j]
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        if ok.sum() < 24: continue
        Xs.append(X[ok]); ys.append(y[ok]); yrs.append(years[ok]); ws.append(np.full(ok.sum(), W2[i, j]))
    Xa_p, ya_p, yr_p, wa_p = np.vstack(Xs), np.concatenate(ys), np.concatenate(yrs), np.concatenate(ws)
    sw = np.sqrt(wa_p)
    uniq_yrs = np.unique(yr_p)
    # Leave-5-yr blocks
    yhat = np.full_like(ya_p, np.nan)
    b_folds = []
    for y0 in range(int(uniq_yrs.min()), int(uniq_yrs.max()) + 1, 5):
        te = (yr_p >= y0) & (yr_p < y0 + 5)
        tr = ~te
        Xw, yw = Xa_p[tr] * sw[tr, None], ya_p[tr] * sw[tr]
        b = np.linalg.solve(Xw.T @ Xw, Xw.T @ yw)
        yhat[te] = Xa_p[te] @ b
        b_folds.append(float(b[1]))
    r2_l5o = float(1.0 - (wa_p * (ya_p - yhat)**2).sum() / (wa_p * ya_p**2).sum())
    # Split-half (<=2000 vs >2000)
    h1, h2 = yr_p <= 2000, yr_p > 2000
    b_h1 = np.linalg.solve((Xa_p[h1]*sw[h1,None]).T @ (Xa_p[h1]*sw[h1,None]), (Xa_p[h1]*sw[h1,None]).T @ (ya_p[h1]*sw[h1]))
    b_h2 = np.linalg.solve((Xa_p[h2]*sw[h2,None]).T @ (Xa_p[h2]*sw[h2,None]), (Xa_p[h2]*sw[h2,None]).T @ (ya_p[h2]*sw[h2]))
    r2_1to2 = float(1.0 - (wa_p[h2] * (ya_p[h2] - Xa_p[h2]@b_h1)**2).sum() / (wa_p[h2] * ya_p[h2]**2).sum())
    r2_2to1 = float(1.0 - (wa_p[h1] * (ya_p[h1] - Xa_p[h1]@b_h2)**2).sum() / (wa_p[h1] * ya_p[h1]**2).sum())
    results["cv"][rn] = dict(
        l5o_r2=r2_l5o, l5o_bEIS_folds=b_folds,
        bEIS_h1=float(b_h1[1]), bEIS_h2=float(b_h2[1]),
        r2_h1_to_h2=r2_1to2, r2_h2_to_h1=r2_2to1,
    )
    print(f"  {rn:24s}: L5O R2={r2_l5o:.3f}, bEIS folds=[{min(b_folds):+.3f},{max(b_folds):+.3f}] | "
          f"H1={b_h1[1]:+.3f}->H2 R2={r2_1to2:.3f}; H2={b_h2[1]:+.3f}->H1 R2={r2_2to1:.3f}")

# -------- K. Lead-Lag Test (EIS_{t-1}, EIS_t, EIS_{t+1}) --------
print("\n=== K. LEAD-LAG TEST (EIS at t-1, t, t+1) ===", flush=True)
results["lead_lag"] = {}
for rn in ["SEP_wide_10_30S_70_110W", "ExtTropics_40S_40N", "NearGlobal_60S_60N"]:
    ii, jj = np.where(REGIONS[rn] & (ocean_frac >= 0.8))
    Xs, ys, ws = [], [], []
    for i, j in zip(ii, jj):
        y = y_net_f[1:-1, i, j]
        X = np.column_stack([
            Xa_f[1:-1, :, i, j],
            Xa_f[:-2, 1, i, j],  # lag: EIS_{t-1}
            Xa_f[2:, 1, i, j],   # lead: EIS_{t+1}
        ])
        ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
        if ok.sum() < 24: continue
        Xs.append(X[ok]); ys.append(y[ok]); ws.append(np.full(ok.sum(), W2[i, j]))
    Xa_p, ya_p, wa_p = np.vstack(Xs), np.concatenate(ys), np.concatenate(ws)
    sw = np.sqrt(wa_p)
    b = np.linalg.solve((Xa_p*sw[:,None]).T @ (Xa_p*sw[:,None]), (Xa_p*sw[:,None]).T @ (ya_p*sw))
    results["lead_lag"][rn] = dict(b_EIS_lag1=float(b[6]), b_EIS_t0=float(b[1]), b_EIS_lead1=float(b[7]),
                                   sum_lags=float(b[1] + b[6] + b[7]))
    print(f"  {rn:24s}: EIS(t-1)={b[6]:+6.3f}, EIS(t)={b[1]:+6.3f}, EIS(t+1)={b[7]:+6.3f}, sum={b[1]+b[6]+b[7]:+6.3f}")

# -------- L. Save small 5x5 maps (b_net EIS, b_sw EIS, b_lw EIS, b_amt, b_tau, vif_EIS) for plots/verification --------
np.savez_compressed(
    f"{OUT_DIR}/pc010528_maps.npz",
    lat=lat, lon=lon, ocean_frac=ocean_frac,
    b_net_eis=b_net[1].astype(np.float32),
    b_sw_eis=b_sw[1].astype(np.float32),
    b_lw_eis=b_lw[1].astype(np.float32),
    b_amt_eis=b_amt[1].astype(np.float32),
    b_tau_eis=b_tau[1].astype(np.float32),
    b_83_02_eis=b_83[1].astype(np.float32),
    vif_eis=vif_f[1].astype(np.float32),
    r2_net=r2_net.astype(np.float32),
)

with open(f"{OUT_DIR}/pc010528_results.json", "w") as f:
    json.dump(results, f, indent=2)
print(f"\nSaved {OUT_DIR}/pc010528_results.json and pc010528_maps.npz", flush=True)

# -------- M. Seasonal stratification (DJF, MAM, JJA, SON) & Cross-reanalysis EIS variance --------
print("\n=== M. SEASONAL STRATIFICATION & CROSS-REANALYSIS EIS VARIANCE ===", flush=True)
seasons = {
    "DJF": np.isin(months, [12, 1, 2]),
    "MAM": np.isin(months, [3, 4, 5]),
    "JJA": np.isin(months, [6, 7, 8]),
    "SON": np.isin(months, [9, 10, 11]),
}
results["seasonal"] = {}
for sname, smask in seasons.items():
    # Use full-period deseasonalized+detrended anomalies restricted to season months
    results["seasonal"][sname] = {}
    row = f"  {sname}: "
    for rn in ["SEP_core_10_30S_70_100W", "SEP_wide_10_30S_70_110W", "ExtTropics_40S_40N", "NearGlobal_60S_60N"]:
        b, _, _, _, _ = fit_grid_ols(Xa_f[smask], y_net_f[smask], REGIONS[rn])
        m, _ = area_mean(b[1], REGIONS[rn])
        results["seasonal"][sname][rn] = m
        row += f"{rn[:6]}={m:+6.3f}  "
    print(row)

# Cross-reanalysis EIS interannual anomaly std (NCEP-1, NCEP-2, ERA5 Myers sigma_xi)
with h5py.File(f"{MYERS_DIR}/Scott_Myers_meteorological_kernels_CERES-FBCT_ERA5.nc", "r") as f:
    era5_sig_eis = np.array(f["sigma_xi"][1], dtype=np.float64)
    era5_sig_eis = np.where(np.abs(era5_sig_eis) > 1e6, np.nan, era5_sig_eis)
eis_n1_anom, _ = deseason_and_climo(align_re("ncep1_eis"))
eis_n2_anom, _ = deseason_and_climo(align_re("ncep2_eis"))
eis_n1_sd = np.nanstd(linear_detrend(eis_n1_anom), axis=0, ddof=1)
eis_n2_sd = np.nanstd(linear_detrend(eis_n2_anom), axis=0, ddof=1)
results["eis_std_comparison"] = {}
for rn in focus_regs:
    s1, _ = area_mean(eis_n1_sd, REGIONS[rn])
    s2, _ = area_mean(eis_n2_sd, REGIONS[rn])
    se5, _ = area_mean(era5_sig_eis, REGIONS[rn])
    results["eis_std_comparison"][rn] = {"ncep1": s1, "ncep2": s2, "era5_myers_1982_2018": se5}
    print(f"  sigma(EIS) {rn:24s}: NCEP1={s1:.3f} K, NCEP2={s2:.3f} K, ERA5={se5:.3f} K")

# SEP EIS linear trend (1983-2017 and 2000-2024) from NCEP-1 and NCEP-2 to connect to JCLI-D-25-0256.1!
results["sep_eis_trend"] = {}
re_y = re["years"].astype(np.int32)
re_m = re["months"].astype(np.int32)
for rtag in ["ncep1", "ncep2"]:
    for win, y0, y1 in [("1983_2017", 1983, 2017), ("2000_2022", 2000, 2022), ("2003_2024", 2003, 2024)]:
        tm = (re_y >= y0) & (re_y <= y1)
        arr = re[f"{rtag}_eis"][tm].astype(np.float64)
        ms = re_m[tm]
        ts = np.full(len(ms), np.nan)
        rm = REGIONS["SEP_wide_10_30S_70_110W"] & (ocean_frac >= 0.8)
        for m in range(1, 13):
            sm = ms == m
            arr[sm] -= np.nanmean(arr[sm], axis=0, keepdims=True)
        for ti in range(len(ms)):
            ok = rm & np.isfinite(arr[ti])
            ts[ti] = (W2[ok] * arr[ti][ok]).sum() / W2[ok].sum()
        ty = re_y[tm] + (ms - 0.5) / 12.0
        ok = np.isfinite(ts)
        x = ty[ok] - ty[ok].mean(); y = ts[ok] - ts[ok].mean()
        b_dec = float((x * y).sum() / (x * x).sum() * 10.0)
        results["sep_eis_trend"][f"{rtag}_{win}"] = b_dec
        print(f"  SEP_wide EIS trend {rtag} {win}: {b_dec:+.3f} K/dec")

# Re-save updated JSON
with open(f"{OUT_DIR}/pc010528_results.json", "w") as f:
    json.dump(results, f, indent=2)
print("Updated pc010528_results.json with seasonal/EIS-variance/SEP-trend diagnostics.", flush=True)
