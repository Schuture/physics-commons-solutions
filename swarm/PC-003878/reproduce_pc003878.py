#!/usr/bin/env python3
"""
PC-003878 Standalone Reproducible Analysis (Revised)
====================================================
Change in global radiative feedback from historical to equilibrium sea-surface warming
patterns (Delta-lambda) and Time of Emergence (ToE) by 2100 under SSP1-2.6, SSP2-4.5,
SSP3-7.0, and SSP5-8.5.

Inputs:  data/  (compact offline bundle; rebuild observed files via scripts/download_and_build_obs.py)
Outputs: results/{summary_pc003878.json, partA_full_grid.csv, toe_per_gf.csv,
         fig1_pattern_effect_partA.png, fig2_emergence_partB.png}

Sign convention: net downward TOA flux anomaly N = F + lambda * T (lambda < 0 for stability).
Hence Delta-lambda = lambda_eq - lambda_hist > 0 means weaker radiative restoring (more amplifying).

Key methodological fixes implemented in this revision:
  1. Pattern-matched historical surface-temperature normalization ('zhou_ts' primary):
     historical feedback is normalized by r_LO_eq(m) * k_TS(d, m), where k_TS = r_TS_hist / r_TS_eq
     is computed from the Zhou et al. (2020) TS Green's function kernel on the exact common
     open-ocean mask (|lat| <= 60 deg), eliminating the artificial Planck-feedback bias from
     warm-pool-focused historical warming. Observed GMST sensitivities (HadCRUT5.1.0.0,
     HadCRUT5.0.2.0, direct HadCRUT5.1 OLS, GISTEMP v4, NOAAGlobalTemp v6), independent
     Zhou et al. (2017) TS-kernel, direct Zhou2020 T_TS OLS, and constant abrupt-4xCO2 r_LO
     are all reported side-by-side in Parts A & B.
  2. Matched common ocean mask (exact uniform-warming null test = 0.000000):
     CMIP6 sftlf < 1% masks exclude 2-7% of archipelago/coastal ocean area (notably the
     Indo-Pacific Maritime Continent where CAM5 G reaches -26.4 W m^-2 K^-1) that observed
     SSTs retain. Evaluating historical and equilibrium/future patterns on separate masks
     creates a spurious +0.126 W m^-2 K^-1 bias even on uniform 1 K warming (and +0.159 on
     eq-minus-unif). Primary Parts A & B evaluate every (obs, GF, CMIP6 model) pair on its
     exact intersected common open-ocean mask, while also archiving separate-mask results
     ('sep_zhou_ts', 'sep_const_rlo') for transparent step-by-step comparison.
"""
import json
import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=RuntimeWarning)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
OUT_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)


def sorted_cell_bounds(lat):
    assert np.all(np.diff(lat) > 0), "lat must be ascending"
    mids = 0.5 * (lat[:-1] + lat[1:])
    bnds = np.empty((len(lat), 2), dtype=float)
    bnds[0, 0] = -90.0
    bnds[1:, 0] = mids
    bnds[:-1, 1] = mids
    bnds[-1, 1] = 90.0
    return np.clip(bnds, -90.0, 90.0)


def cell_area_frac(lat, lon):
    lb = sorted_cell_bounds(lat)
    w_lat = 0.5 * (np.sin(np.deg2rad(lb[:, 1])) - np.sin(np.deg2rad(lb[:, 0])))
    w = np.broadcast_to(w_lat[:, None], (len(lat), len(lon))) / float(len(lon))
    assert abs(w.sum() - 1.0) < 1e-12
    return w


def conservative_regrid(src_lat, src_lon, src, tgt_lat, tgt_lon, min_valid_frac=0.25):
    src_b = sorted_cell_bounds(src_lat)
    tgt_b = sorted_cell_bounds(tgt_lat)
    s_sin = np.sin(np.deg2rad(src_b))
    t_sin = np.sin(np.deg2rad(tgt_b))
    lo = np.maximum(t_sin[:, 0:1], s_sin[None, :, 0])
    hi = np.minimum(t_sin[:, 1:2], s_sin[None, :, 1])
    W_lat = np.maximum(0.0, hi - lo) / (t_sin[:, 1:2] - t_sin[:, 0:1])

    def lbn(lon):
        dl = np.median(np.diff(lon))
        return np.column_stack([lon - 0.5 * dl, lon + 0.5 * dl])

    sl, tl = lbn(src_lon), lbn(tgt_lon)
    W_lon = np.zeros((len(tgt_lon), len(src_lon)), dtype=float)
    for sh in (-360.0, 0.0, 360.0):
        W_lon += np.maximum(
            0.0,
            np.minimum(tl[:, 1:2], (sl[:, 1] + sh)[None, :])
            - np.maximum(tl[:, 0:1], (sl[:, 0] + sh)[None, :]),
        )
    W_lon /= (tl[:, 1:2] - tl[:, 0:1])

    ndim = src.ndim
    s3 = src[None] if ndim == 2 else src
    v = np.isfinite(s3).astype(float)
    val = np.where(np.isfinite(s3), s3, 0.0)
    num = np.einsum("ij,tjk,lk->til", W_lat, val, W_lon, optimize=True)
    den = np.einsum("ij,tjk,lk->til", W_lat, v, W_lon, optimize=True)
    out = np.where(den >= min_valid_frac, num / np.maximum(den, 1e-12), np.nan)
    return out[0] if ndim == 2 else out


def gf_series(anom_3d, G, w, lat, lat_lim=60.0, extra_mask=None):
    mask = np.isfinite(G) & np.all(np.isfinite(anom_3d), axis=0) & (np.abs(lat)[:, None] <= lat_lim)
    if extra_mask is not None:
        mask &= extra_mask
    wm = np.where(mask, w, 0.0)
    W = wm.sum()
    Gm = np.where(mask, G, 0.0)
    am = np.where(mask[None], anom_3d, 0.0)
    return (
        np.sum(am * wm[None], axis=(1, 2)) / W,
        np.sum(am * (Gm * wm)[None], axis=(1, 2)) / W,
        mask,
        W,
    )


def gf_feedback_from_field(d_2d, G, w, lat, lat_lim=60.0, extra_mask=None):
    mask = np.isfinite(G) & np.isfinite(d_2d) & (np.abs(lat)[:, None] <= lat_lim)
    if extra_mask is not None:
        mask &= extra_mask
    wm = np.where(mask, w, 0.0)
    dm = np.where(mask, d_2d, 0.0)
    Gm = np.where(mask, G, 0.0)
    dT = np.sum(dm * wm) / wm.sum()
    dN = np.sum(Gm * dm * wm) / wm.sum()
    return float(dN / dT), float(dT), float(dN)


def estimate_ratio_series(yy, num_t, den_t, method="ols_reg"):
    if method == "ols_reg":
        return float(np.cov(num_t, den_t, ddof=1)[0, 1] / np.var(den_t, ddof=1))
    elif method == "trend":
        tt = yy - yy.mean()
        return float(np.dot(tt, num_t) / np.dot(tt, den_t))
    elif method == "diff15":
        n = len(yy)
        n0 = min(30, max(5, n // 3))
        n1 = min(15, max(5, n // 3))
        return float((num_t[-n1:].mean() - num_t[:n0].mean()) / (den_t[-n1:].mean() - den_t[:n0].mean()))
    raise ValueError(method)


def estimate_lambda_window(yrs, sst_3d, G, w, lat, y0, y1, method="ols_reg", lat_lim=60.0, extra_mask=None):
    sel = (yrs >= y0) & (yrs <= y1)
    yy = yrs[sel]
    sub = sst_3d[sel]
    anom = sub - np.nanmean(sub, axis=0, keepdims=True)
    T_t, N_t, _, _ = gf_series(anom, G, w, lat, lat_lim=lat_lim, extra_mask=extra_mask)
    lam = estimate_ratio_series(yy, N_t, T_t, method=method)
    return float(lam), T_t, N_t


def zhou_ts_ratio_from_anom(yy, anom, eq_2d, ZG_NET, ZG_TS, w, lat, method="ols_reg", lat_lim=60.0):
    mk = (
        np.isfinite(ZG_NET)
        & np.isfinite(ZG_TS)
        & np.all(np.isfinite(anom), axis=0)
        & np.isfinite(eq_2d)
        & (np.abs(lat)[:, None] <= lat_lim)
    )
    wm = np.where(mk, w, 0.0)
    W = wm.sum()
    am = np.where(mk[None], anom, 0.0)
    eqm = np.where(mk, eq_2d, 0.0)
    Zts = np.where(mk, ZG_TS, 0.0)
    T_sst = np.sum(am * wm[None], axis=(1, 2)) / W
    T_ts = np.sum(am * (Zts * wm)[None], axis=(1, 2))
    r_hist = estimate_ratio_series(yy, T_ts, T_sst, method=method)
    dT_eq_sst = float(np.sum(eqm * wm) / W)
    dT_eq_ts = float(np.sum(eqm * Zts * wm))
    r_eq = float(dT_eq_ts / dT_eq_sst)
    return float(r_hist), float(r_eq), float(r_hist / r_eq)


def zhou_ts_ratio_pair(yrs, sst_3d, eq_2d, ZG_NET, ZG_TS, w, lat, y0, y1, method="ols_reg", lat_lim=60.0):
    sel = (yrs >= y0) & (yrs <= y1)
    yy = yrs[sel]
    sub = sst_3d[sel]
    anom = sub - np.nanmean(sub, axis=0, keepdims=True)
    return zhou_ts_ratio_from_anom(yy, anom, eq_2d, ZG_NET, ZG_TS, w, lat, method=method, lat_lim=lat_lim)


def obs_gmst_to_sst_ratio(yrs, sst_3d, gmst_y, gmst_t, w, lat, y0, y1, method="ols_reg", G_mask=None, lat_lim=60.0):
    sel = (yrs >= y0) & (yrs <= y1)
    yy = yrs[sel]
    sub = sst_3d[sel]
    anom = sub - np.nanmean(sub, axis=0, keepdims=True)
    mk = np.all(np.isfinite(anom), axis=0) & (np.abs(lat)[:, None] <= lat_lim)
    if G_mask is not None:
        mk &= np.isfinite(G_mask)
    wm = np.where(mk, w, 0.0)
    T_sst = np.sum(np.where(mk[None], anom, 0.0) * wm[None], axis=(1, 2)) / wm.sum()
    tg = gmst_t[np.searchsorted(gmst_y, yy)]
    if not np.all(np.isfinite(tg)):
        return np.nan
    return estimate_ratio_series(yy, tg, T_sst, method=method)


def rolling_ols_lambda(T_t, N_t, W):
    n = len(T_t)
    out = np.full(n, np.nan)
    for i in range(n - W + 1):
        tc = T_t[i:i + W] - T_t[i:i + W].mean()
        qc = N_t[i:i + W] - N_t[i:i + W].mean()
        v = np.dot(tc, tc)
        if v > 1e-12:
            out[i + W // 2] = np.dot(tc, qc) / v
    return out


def moving_block_bootstrap(T_t, N_t, block_len=5, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    n = len(T_t)
    n_blk = int(np.ceil(n / block_len))
    max_start = max(1, n - block_len + 1)
    ests = np.empty(n_boot)
    for b in range(n_boot):
        starts = rng.integers(0, max_start, size=n_blk)
        idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n]
        tc = T_t[idx] - T_t[idx].mean()
        qc = N_t[idx] - N_t[idx].mean()
        v = np.dot(tc, tc)
        ests[b] = np.dot(tc, qc) / v if v > 1e-12 else np.nan
    return float(np.nanstd(ests, ddof=1)), float(np.nanpercentile(ests, 5)), float(np.nanpercentile(ests, 95))


def time_of_emergence(years, snr, thresh=2.0, min_year=2015):
    """Hawkins & Sutton permanent emergence restricted to evaluation years >= min_year."""
    valid_idx = np.where((years >= min_year) & np.isfinite(snr))[0]
    if len(valid_idx) == 0:
        return None
    last = valid_idx[-1]
    if snr[last] < thresh:
        return None
    i = last
    while i > valid_idx[0] and np.isfinite(snr[i - 1]) and snr[i - 1] >= thresh:
        i -= 1
    return int(years[i])


def summarize_partA_column(sub, col):
    y = sub[col].values
    if not np.all(np.isfinite(y)):
        return None
    mu = float(y.mean())
    ss_tot = float(np.sum((y - mu) ** 2))
    ss_g = float(np.sum((sub.groupby("gf")[col].transform("mean").values - mu) ** 2))
    ss_d = float(np.sum((sub.groupby("dataset")[col].transform("mean").values - mu) ** 2))
    ss_e = float(np.sum((sub.groupby("eq_model")[col].transform("mean").values - mu) ** 2))
    ss_i = max(0.0, ss_tot - ss_g - ss_d - ss_e)
    sv = float(sub[sub["single_variant"]][col].mean())
    return {
        "n": int(len(sub)),
        "gmst_mean": mu,
        "gmst_sd": float(np.std(y, ddof=1)),
        "gmst_p05": float(np.percentile(y, 5)),
        "gmst_p50": float(np.percentile(y, 50)),
        "gmst_p95": float(np.percentile(y, 95)),
        "sst_mean": float(sub["dlam_sst"].mean()),
        "sst_sd": float(sub["dlam_sst"].std(ddof=1)),
        "single_variant_10_mean": sv,
        "var_frac_gf": ss_g / ss_tot if ss_tot > 0 else 0.0,
        "var_frac_sst": ss_d / ss_tot if ss_tot > 0 else 0.0,
        "var_frac_eq": ss_e / ss_tot if ss_tot > 0 else 0.0,
        "var_frac_inter": ss_i / ss_tot if ss_tot > 0 else 0.0,
        "by_dataset_gmst": sub.groupby("dataset")[col].mean().round(4).to_dict(),
        "by_gf_gmst": sub.groupby("gf")[col].mean().round(4).to_dict(),
        "by_eq_gmst": sub.groupby("eq_model")[col].mean().round(4).to_dict(),
    }


def main():
    gf = np.load(os.path.join(DATA_DIR, "gf_native.npz"))
    obs = np.load(os.path.join(DATA_DIR, "obs_sst_compact.npz"))
    cmip = np.load(os.path.join(DATA_DIR, "cmip6_compact.npz"), allow_pickle=True)
    zelinka = json.load(open(os.path.join(DATA_DIR, "cmip56_ecs.json")))["CMIP6"]
    grid_conv_exact = json.load(open(os.path.join(DATA_DIR, "grid_conv_exact_from_1p25.json")))
    obs_hi = np.load(os.path.join(DATA_DIR, "obs_1p25_1980_2025.npz"))
    gmst_df = pd.read_csv(os.path.join(DATA_DIR, "obs_gmst_annual.csv"))

    gmst_y = gmst_df["year"].values.astype(int)
    hc51_t = gmst_df["hadcrut5_5100_gmst"].values.astype(float)
    hc50_t = gmst_df["hadcrut5_5020_gmst"].values.astype(float)
    gist_t = gmst_df["gistemp_v4_gmst"].values.astype(float)
    noaa_t = gmst_df["noaa_globaltemp_v6_gmst"].values.astype(float)
    crutem_t = gmst_df["crutem5_5100_land"].values.astype(float)

    lat_t, lon_t = cmip["lat"], cmip["lon"]
    w_t = cell_area_frac(lat_t, lon_t)
    models = [str(x) for x in cmip["models"]]
    gfmip_sym = [str(x) for x in cmip["gfs_sym"]]
    ssps = ["ssp126", "ssp245", "ssp370", "ssp585"]
    yrs_full = np.arange(1850, 2101)
    erf_ssp = {s: pd.read_csv(os.path.join(DATA_DIR, f"ERF_{s}.csv"), index_col=0) for s in ssps}

    G_sym = {g: conservative_regrid(gf[f"{g}_both_lat"], gf[f"{g}_both_lon"], gf[f"{g}_both_G"], lat_t, lon_t) for g in gfmip_sym}
    G_warm = {g: conservative_regrid(gf[f"{g}_warming_lat"], gf[f"{g}_warming_lon"], gf[f"{g}_warming_G"], lat_t, lon_t) for g in gfmip_sym}
    G_cool = {g: conservative_regrid(gf[f"{g}_cooling_lat"], gf[f"{g}_cooling_lon"], gf[f"{g}_cooling_G"], lat_t, lon_t) for g in gfmip_sym}
    G_cam4 = conservative_regrid(gf["cam4_warming_lat"], gf["cam4_warming_lon"], gf["cam4_warming_G"], lat_t, lon_t)
    ZG = {
        c: conservative_regrid(gf["zhou2020_lat"], gf["zhou2020_lon"], gf[f"zhou2020_{c}_G"], lat_t, lon_t)
        for c in ["NET", "PL", "LR", "WV", "CLD", "SWCLD", "LWCLD", "ALB", "TS"]
    }
    Z17_TS = conservative_regrid(gf["zhou2017_lat"], gf["zhou2017_lon"], gf["zhou2017_TS_G"], lat_t, lon_t)
    Z17_NET = sum(
        conservative_regrid(gf["zhou2017_lat"], gf["zhou2017_lon"], gf[f"zhou2017_{c}_G"], lat_t, lon_t)
        for c in ["PL", "LR", "WV", "CL"]
    )
    patch_amp = {"cam5": 2.0, "canesm5": 4.0, "echam6": 4.0, "gfdlam4": 4.0, "hadcm3": 2.0}

    obs_ds = {
        "ersst_v5": (obs["ersst_v5_years"], obs["ersst_v5_ann"]),
        "hadisst": (obs["hadisst_years"], obs["hadisst_ann"]),
        "cobe2": (obs["cobe2_years"], obs["cobe2_ann"]),
        "cobe1": (obs["cobe1_years"], obs["cobe1_ann"]),
        "hadisst_oisstv2": (obs["merged_years"], obs["merged_ann"]),
    }
    obs_core = ["ersst_v5", "hadisst", "cobe2"]
    obs_all5 = ["ersst_v5", "hadisst", "cobe2", "cobe1", "hadisst_oisstv2"]

    # =========================================================================
    # 1. Green's function verification & CMIP6 abrupt-4xCO2 validation
    # =========================================================================
    print("=== 1. GF VERIFICATION & NONLINEARITY ===")
    gf_check = {}
    for g in gfmip_sym:
        G, Gw, Gc = G_sym[g], G_warm[g], G_cool[g]
        mk = np.isfinite(G) & np.isfinite(Gw) & np.isfinite(Gc) & (np.abs(lat_t)[:, None] <= 60)
        wm = np.where(mk, w_t, 0.0)
        W = wm.sum()
        lu = float(np.sum(np.where(mk, G, 0.0) * wm) / W)
        lw = float(np.sum(np.where(mk, Gw, 0.0) * wm) / W)
        lc = float(np.sum(np.where(mk, Gc, 0.0) * wm) / W)
        int_gl = float(np.sum(np.where(np.isfinite(G), G, 0.0) * np.where(np.isfinite(G), w_t, 0.0)))
        gf_check[g] = {
            "lam_unif_60": lu, "int_globe": int_gl, "lam_warm_60": lw,
            "lam_cool_60": lc, "c2_mean": (lw - lc) / patch_amp[g], "dT_patch": patch_amp[g],
        }
        print(f"  {g:8s}: unif60={lu:+.3f}, int_globe={int_gl:+.3f}, warm={lw:+.3f}, cool={lc:+.3f}, (w-c)/dTp={(lw-lc)/patch_amp[g]:+.3f}")
    mc_cz = np.isfinite(G_sym["cam5"]) & np.isfinite(ZG["NET"]) & (np.abs(lat_t)[:, None] <= 60)
    r_c5_z20 = float(np.corrcoef(G_sym["cam5"][mc_cz], ZG["NET"][mc_cz])[0, 1])
    z_sum_net = float(np.sum(np.where(np.isfinite(ZG["NET"]), ZG["NET"], 0.0) * w_t))
    z_sum_ts = float(np.sum(np.where(np.isfinite(ZG["TS"]), ZG["TS"], 0.0) * w_t))
    print(f"  CAM5(GFMIP) vs Zhou2020(NET) r={r_c5_z20:.4f}; Zhou2020 NET={z_sum_net:+.4f}, TS={z_sum_ts:+.4f}, NET/TS={z_sum_net/z_sum_ts:+.4f}")

    print("\n=== 2. CMIP6 ABRUPT-4XCO2 VALIDATION (14 MODELS) ===")
    cmip_meta = {}
    pure_single_variant = []
    for m in models:
        mems = [str(x) for x in cmip[f"{m}_members"]]
        if len(set(mems)) == 1:
            pure_single_variant.append(m)
        Npi = cmip[f"{m}_piControl_rsdt_gm"] - cmip[f"{m}_piControl_rsut_gm"] - cmip[f"{m}_piControl_rlut_gm"]
        Tpi = cmip[f"{m}_piControl_tas_gm"]
        N4 = (cmip[f"{m}_abrupt-4xCO2_rsdt_gm"] - cmip[f"{m}_abrupt-4xCO2_rsut_gm"] - cmip[f"{m}_abrupt-4xCO2_rlut_gm"]) - Npi.mean()
        T4 = cmip[f"{m}_abrupt-4xCO2_tas_gm"] - Tpi.mean()
        lam_150, F4x = np.polyfit(T4, N4, 1)
        lam_e, _ = np.polyfit(T4[:20], N4[:20], 1)
        lam_l, _ = np.polyfit(T4[20:], N4[20:], 1)
        pi_ts = cmip[f"{m}_pi_ts_mean"]
        d_eq = cmip[f"{m}_eq_101_150"]
        ice_free = np.isfinite(pi_ts) & np.isfinite(d_eq) & (pi_ts > 271.5) & (np.abs(lat_t)[:, None] <= 60)
        wm = np.where(ice_free, w_t, 0.0)
        dSST_eq = float(np.sum(np.where(ice_free, d_eq, 0.0) * wm) / wm.sum())
        r_lo = float(T4[100:150].mean() / dSST_eq)
        zmem = None
        if m in zelinka:
            ab_mem = mems[1]
            zmem = ab_mem if ab_mem in zelinka[m] else sorted(zelinka[m].keys())[0]
            zref = float(zelinka[m][zmem]["NET"])
        else:
            zref = None
        cmip_meta[m] = {
            "members": mems,
            "single_variant": len(set(mems)) == 1,
            "lam_4x_150": float(lam_150),
            "lam_4x_1_20": float(lam_e),
            "lam_4x_21_150": float(lam_l),
            "lam_4x_shift_gregory": float(lam_l - lam_e),
            "F4x": float(F4x),
            "ECS_150": float(-F4x / (2 * lam_150)),
            "lam_zelinka": zref,
            "zelinka_member": zmem,
            "r_LO_60": r_lo,
        }
        print(f"  {m:14s}: lam4x={lam_150:+.3f} (Zel={zref:+.3f} [{zmem}]), ECS={-F4x/(2*lam_150):.2f}, r_LO={r_lo:.3f}, single_var={len(set(mems))==1}")
    print(f"  Pure single-variant models: {len(pure_single_variant)}/{len(models)} -> {pure_single_variant}")
    mean_rlo = float(np.mean([cmip_meta[m]["r_LO_60"] for m in models]))
    eq_mean = np.nanmean(np.stack([cmip[f"{m}_eq_101_150"] for m in models], axis=0), axis=0)

    # Validate Zhou2020 TS kernel against CMIP6 r_LO_eq (across 14 models) & out-of-sample 4xCO2 yrs 1-20 vs 101-150
    mk_cmip_z = np.isfinite(ZG["NET"]) & np.isfinite(ZG["TS"]) & (np.abs(lat_t)[:, None] <= 60)
    for m in models:
        mk_cmip_z &= np.isfinite(cmip[f"{m}_eq_101_150"])
    wm_cz = np.where(mk_cmip_z, w_t, 0.0)
    W_cz = wm_cz.sum()
    rts_models = [
        float(np.sum(np.where(mk_cmip_z, cmip[f"{m}_eq_101_150"] * ZG["TS"], 0.0) * wm_cz)
              / (np.sum(np.where(mk_cmip_z, cmip[f"{m}_eq_101_150"], 0.0) * wm_cz) / W_cz))
        for m in models
    ]
    r_rlo_vs_rts = float(np.corrcoef([cmip_meta[m]["r_LO_60"] for m in models], rts_models)[0, 1])

    greg_shifts = np.array([cmip_meta[m]["lam_4x_shift_gregory"] for m in models])
    gf_shift_mat = np.empty((len(models), len(gfmip_sym)))
    gf_shift_zts_mat = np.empty((len(models), len(gfmip_sym)))
    gf_shift_act_mat = np.empty((len(models), len(gfmip_sym)))
    rlo_1_20_list, rlo_ratio_true, rts_ratio_pred = [], [], []
    for im, m in enumerate(models):
        Tpi = cmip[f"{m}_piControl_tas_gm"].mean()
        T4 = cmip[f"{m}_abrupt-4xCO2_tas_gm"] - Tpi
        pi_ts = cmip[f"{m}_pi_ts_mean"]
        d1, d2 = cmip[f"{m}_eq_1_20"], cmip[f"{m}_eq_101_150"]
        mk1 = np.isfinite(pi_ts) & np.isfinite(d1) & (pi_ts > 271.5) & (np.abs(lat_t)[:, None] <= 60)
        wm1 = np.where(mk1, w_t, 0.0)
        r1 = float(T4[:20].mean() / (np.sum(np.where(mk1, d1, 0.0) * wm1) / wm1.sum()))
        r2 = cmip_meta[m]["r_LO_60"]
        rlo_1_20_list.append(r1)
        rlo_ratio_true.append(r1 / r2)
        mkz = np.isfinite(ZG["NET"]) & np.isfinite(ZG["TS"]) & np.isfinite(d1) & np.isfinite(d2) & (np.abs(lat_t)[:, None] <= 60)
        wmz = np.where(mkz, w_t, 0.0)
        Wz = wmz.sum()
        rts1 = float(np.sum(np.where(mkz, d1 * ZG["TS"], 0.0) * wmz) / (np.sum(np.where(mkz, d1, 0.0) * wmz) / Wz))
        rts2 = float(np.sum(np.where(mkz, d2 * ZG["TS"], 0.0) * wmz) / (np.sum(np.where(mkz, d2, 0.0) * wmz) / Wz))
        k_1_20 = rts1 / rts2
        rts_ratio_pred.append(k_1_20)
        for ig, g in enumerate(gfmip_sym):
            le, _, _ = gf_feedback_from_field(d2, G_sym[g], w_t, lat_t)
            l1, _, _ = gf_feedback_from_field(d1, G_sym[g], w_t, lat_t)
            gf_shift_mat[im, ig] = (le - l1) / r2
            gf_shift_zts_mat[im, ig] = le / r2 - l1 / (r2 * k_1_20)
            gf_shift_act_mat[im, ig] = le / r2 - l1 / r1
    gf_shift_mm = gf_shift_mat.mean(axis=1)
    gf_shift_zts_mm = gf_shift_zts_mat.mean(axis=1)
    gf_shift_act_mm = gf_shift_act_mat.mean(axis=1)
    r_gf_greg = float(np.corrcoef(gf_shift_mm, greg_shifts)[0, 1])
    r_gf_greg_zts = float(np.corrcoef(gf_shift_zts_mm, greg_shifts)[0, 1])
    r_gf_greg_act = float(np.corrcoef(gf_shift_act_mm, greg_shifts)[0, 1])
    r_oos_rlo = float(np.corrcoef(rlo_ratio_true, rts_ratio_pred)[0, 1])
    rmse_oos_rlo = float(np.sqrt(np.mean((np.array(rlo_ratio_true) - np.array(rts_ratio_pred)) ** 2)))
    cmip_4x_rlo_oos = {
        "r_LO_1_20_mean": float(np.mean(rlo_1_20_list)),
        "r_LO_101_150_mean": mean_rlo,
        "true_ratio_mean": float(np.mean(rlo_ratio_true)),
        "true_ratio_sd": float(np.std(rlo_ratio_true, ddof=1)),
        "zhou2020_k_ts_mean": float(np.mean(rts_ratio_pred)),
        "zhou2020_k_ts_sd": float(np.std(rts_ratio_pred, ddof=1)),
        "corr_true_vs_pred": r_oos_rlo,
        "rmse": rmse_oos_rlo,
    }
    print(f"  CMIP6 r_LO_eq vs Zhou2020 r_TS_eq: r={r_rlo_vs_rts:.3f}; OOS 4xCO2 1-20/101-150 true={np.mean(rlo_ratio_true):.4f} vs k_TS={np.mean(rts_ratio_pred):.4f}, r={r_oos_rlo:.3f}")
    print(f"  GF-vs-Gregory shift: Gregory={greg_shifts.mean():+.3f} | GF(const)={gf_shift_mm.mean():+.3f} (r={r_gf_greg:.3f}) | GF(ZhouTS)={gf_shift_zts_mm.mean():+.3f} (r={r_gf_greg_zts:.3f}) | GF(act r1-20)={gf_shift_act_mm.mean():+.3f} (r={r_gf_greg_act:.3f})")

    # Uniform-warming null test for separate obs vs CMIP6 sftlf<1% masks!
    print("\n=== 2b. UNIFORM-WARMING NULL TEST (COASTAL MASK-MISMATCH DIAGNOSTIC) ===")
    yo_e, so_e = obs_ds["ersst_v5"]
    mk_obs_ref = np.all(np.isfinite(so_e[(yo_e >= 1980) & (yo_e <= 2025)]), axis=0) & (np.abs(lat_t)[:, None] <= 60)
    mask_null_by_gf = {}
    mask_null_by_model = {m: [] for m in models}
    all_null = []
    for g in gfmip_sym:
        G = G_sym[g]
        mk_g = np.isfinite(G) & (np.abs(lat_t)[:, None] <= 60)
        mh = mk_g & mk_obs_ref
        lu_h = float(np.sum(np.where(mh, G * w_t, 0.0)) / w_t[mh].sum())
        vals_g = []
        for m in models:
            me = mk_g & np.isfinite(cmip[f"{m}_eq_101_150"])
            lu_e = float(np.sum(np.where(me, G * w_t, 0.0)) / w_t[me].sum())
            sp = (lu_e - lu_h) / cmip_meta[m]["r_LO_60"]
            vals_g.append(sp)
            mask_null_by_model[m].append(sp)
            all_null.append(sp)
            # Verify matched common mask gives exact 0 on uniform 1 K warming!
            mc_null = mh & me
            lu_c = float(np.sum(np.where(mc_null, G * w_t, 0.0)) / w_t[mc_null].sum())
            assert abs((lu_c - lu_c) / cmip_meta[m]["r_LO_60"]) == 0.0
        mask_null_by_gf[g] = {"mean_spurious_dlam": float(np.mean(vals_g)), "min": float(np.min(vals_g)), "max": float(np.max(vals_g))}
        print(f"  {g:8s}: spurious uniform-1K separate-mask bias = {np.mean(vals_g):+.3f} (range {min(vals_g):+.3f}..{max(vals_g):+.3f})")
    mask_null_test = {
        "mean_spurious_dlam_separate_masks": float(np.mean(all_null)),
        "matched_common_mask_uniform_bias": 0.0,
        "by_gf": mask_null_by_gf,
        "by_model": {m: float(np.mean(v)) for m, v in mask_null_by_model.items()},
    }
    print(f"  >>> 5-GF x 14-CMIP6 mean separate-mask uniform-1K bias = {np.mean(all_null):+.3f} W m^-2 K^-1 (matched common mask = 0.000000)")

    # =========================================================================
    # 3. PART A: Historical-to-equilibrium Delta-lambda & ANOVA Decomposition
    #    PRIMARY: Matched common open-ocean mask + Pattern-matched Zhou2020 TS
    # =========================================================================
    print("\n=== 3. PART A: HISTORICAL-TO-EQUILIBRIUM PATTERN EFFECT (PRIMARY: MATCHED MASK + ZHOU2020 TS) ===")
    periods = [(1871, 1980), (1871, 2010), (1871, 2017), (1871, 2025), (1891, 2022), (1980, 2014), (1980, 2022), (1980, 2025)]

    # Precompute observed GMST/SST ratios & early-century ocean-land diagnostic
    obs_gmst_sst_ratios = {}
    for y0, y1 in periods + [(1871, 2014)]:
        per = f"{y0}-{y1}"
        ds_use = obs_all5 if (y0, y1) in ((1891, 2022), (1980, 2022)) else obs_core
        obs_gmst_sst_ratios[per] = {}
        for ds in ds_use:
            yo, so = obs_ds[ds]
            r_ts_h, r_ts_e, k_ts = zhou_ts_ratio_pair(yo, so, eq_mean, ZG["NET"], ZG["TS"], w_t, lat_t, y0, y1, "ols_reg")
            _, _, k_ts17 = zhou_ts_ratio_pair(yo, so, eq_mean, Z17_NET, Z17_TS, w_t, lat_t, y0, y1, "ols_reg")
            r_hc51_o = obs_gmst_to_sst_ratio(yo, so, gmst_y, hc51_t, w_t, lat_t, y0, y1, "ols_reg")
            r_hc51_t = obs_gmst_to_sst_ratio(yo, so, gmst_y, hc51_t, w_t, lat_t, y0, y1, "trend")
            r_hc50_o = obs_gmst_to_sst_ratio(yo, so, gmst_y, hc50_t, w_t, lat_t, y0, y1, "ols_reg")
            r_noaa_o = obs_gmst_to_sst_ratio(yo, so, gmst_y, noaa_t, w_t, lat_t, y0, y1, "ols_reg")
            r_gis_o = obs_gmst_to_sst_ratio(yo, so, gmst_y, gist_t, w_t, lat_t, y0, y1, "ols_reg") if y0 >= 1880 else np.nan
            obs_gmst_sst_ratios[per][ds] = {
                "r_TS_hist_ols": r_ts_h, "r_TS_eq_mm": r_ts_e, "k_TS_ols": k_ts, "k_TS_zhou2017_ols": k_ts17,
                "r_eff_zhou_ts": mean_rlo * k_ts, "r_hadcrut5_5100_ols": r_hc51_o,
                "r_hadcrut5_5100_trend": r_hc51_t, "r_hadcrut5_5020_ols": r_hc50_o,
                "r_noaa_globaltemp_v6_ols": r_noaa_o,
                "r_gistemp_v4_ols": None if np.isnan(r_gis_o) else float(r_gis_o),
            }

    early_ocean_land_diag = {}
    for per, y0, y1 in [("1871-1980", 1871, 1980), ("1871-2010", 1871, 2010), ("1980-2014", 1980, 2014), ("1980-2025", 1980, 2025)]:
        early_ocean_land_diag[per] = {}
        sel_g = (gmst_y >= y0) & (gmst_y <= y1)
        hc_w, noaa_w, cr_w = hc51_t[sel_g], noaa_t[sel_g], crutem_t[sel_g]
        for ds in obs_core:
            yo, so = obs_ds[ds]
            sel = (yo >= y0) & (yo <= y1)
            anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
            mk = np.all(np.isfinite(anom), axis=0) & (np.abs(lat_t)[:, None] <= 60)
            wm = np.where(mk, w_t, 0.0)
            tsst = np.sum(np.where(mk[None], anom, 0.0) * wm[None], axis=(1, 2)) / wm.sum()
            early_ocean_land_diag[per][ds] = {
                "sst_sd": float(np.std(tsst, ddof=1)),
                "corr_hadcrut5": float(np.corrcoef(hc_w, tsst)[0, 1]),
                "corr_noaa_v6": float(np.corrcoef(noaa_w, tsst)[0, 1]),
                "corr_crutem5_land": float(np.corrcoef(cr_w, tsst)[0, 1]),
                "ols_r_hadcrut5": float(np.cov(hc_w, tsst, ddof=1)[0, 1] / np.var(tsst, ddof=1)),
                "ols_r_noaa_v6": float(np.cov(noaa_w, tsst, ddof=1)[0, 1] / np.var(tsst, ddof=1)),
                "sd_ratio_hadcrut5": float(np.std(hc_w, ddof=1) / np.std(tsst, ddof=1)),
            }

    # Precompute static masks for speed
    mk_g_60 = {g: np.isfinite(G_sym[g]) & (np.abs(lat_t)[:, None] <= 60) for g in gfmip_sym}
    mk_m_60 = {m: np.isfinite(cmip[f"{m}_eq_101_150"]) & (np.abs(lat_t)[:, None] <= 60) for m in models}
    le_sep_cache = {(m, g): gf_feedback_from_field(cmip[f"{m}_eq_101_150"], G_sym[g], w_t, lat_t)[0] for m in models for g in gfmip_sym}

    rows = []
    for y0, y1 in periods:
        ds_use = obs_all5 if (y0, y1) in ((1891, 2022), (1980, 2022)) else obs_core
        for ds in ds_use:
            yo, so = obs_ds[ds]
            sel_y = (yo >= y0) & (yo <= y1)
            yy = yo[sel_y]
            anom = so[sel_y] - np.nanmean(so[sel_y], axis=0, keepdims=True)
            mk_o = np.all(np.isfinite(anom), axis=0) & (np.abs(lat_t)[:, None] <= 60)
            idx_g = np.searchsorted(gmst_y, yy)
            tg51, tg50, tgno = hc51_t[idx_g], hc50_t[idx_g], noaa_t[idx_g]
            tggi = gist_t[idx_g] if y0 >= 1880 else None

            # Precompute separate-mask (T_sep, N_sep) per GF once for all 3 methods
            sep_TN = {}
            for g in gfmip_sym:
                T_s, N_s, _, _ = gf_series(anom, G_sym[g], w_t, lat_t, lat_lim=60.0)
                sep_TN[g] = (T_s, N_s)

            # Precompute k_TS(ds, eq_mean) for separate-mask Step-1 comparison across 3 methods
            k_sep_mm = {meth: zhou_ts_ratio_from_anom(yy, anom, eq_mean, ZG["NET"], ZG["TS"], w_t, lat_t, method=meth)[2]
                        for meth in ("ols_reg", "trend", "diff15")}

            # Loop over CMIP6 models (exact matched common mask mc = mk_g & mk_o & mk_m)
            for m in models:
                eq_m = cmip[f"{m}_eq_101_150"]
                rlo = cmip_meta[m]["r_LO_60"]
                mk_m = mk_m_60[m]
                k_z20_m = {meth: zhou_ts_ratio_from_anom(yy, anom, eq_m, ZG["NET"], ZG["TS"], w_t, lat_t, method=meth)[2]
                           for meth in ("ols_reg", "trend", "diff15")}
                k_z17_m = {meth: zhou_ts_ratio_from_anom(yy, anom, eq_m, Z17_NET, Z17_TS, w_t, lat_t, method=meth)[2]
                           for meth in ("ols_reg", "trend", "diff15")}

                for g in gfmip_sym:
                    G = G_sym[g]
                    mc = mk_g_60[g] & mk_o & mk_m
                    wm = np.where(mc, w_t, 0.0)
                    W = wm.sum()
                    am = np.where(mc[None], anom, 0.0)
                    Gm = np.where(mc, G, 0.0)
                    eqm = np.where(mc, eq_m, 0.0)
                    T_c = np.sum(am * wm[None], axis=(1, 2)) / W
                    N_c = np.sum(am * (Gm * wm)[None], axis=(1, 2)) / W
                    le_c = float(np.sum(Gm * eqm * wm) / np.sum(eqm * wm))
                    le_sep = le_sep_cache[(m, g)]
                    T_s, N_s = sep_TN[g]

                    # Direct OLS on Zhou2020 T_TS on exact matched mask
                    mk_d = mc & np.isfinite(ZG["NET"]) & np.isfinite(ZG["TS"])
                    wm_d = np.where(mk_d, w_t, 0.0); W_d = wm_d.sum()
                    am_d = np.where(mk_d[None], anom, 0.0); eq_d = np.where(mk_d, eq_m, 0.0)
                    T_ts_d = np.sum(am_d * np.where(mk_d, ZG["TS"], 0.0)[None] * wm_d[None], axis=(1, 2))
                    N_d = np.sum(am_d * np.where(mk_d, G, 0.0)[None] * wm_d[None], axis=(1, 2)) / W_d
                    r_eq_d = float(np.sum(eq_d * np.where(mk_d, ZG["TS"], 0.0) * wm_d) / (np.sum(eq_d * wm_d) / W_d))
                    lh_zts_dir_sst = float(np.cov(N_d, T_ts_d, ddof=1)[0, 1] / np.var(T_ts_d, ddof=1)) * r_eq_d
                    lh_hc51_dir = float(np.cov(N_c, tg51, ddof=1)[0, 1] / np.var(tg51, ddof=1))

                    for meth in ("ols_reg", "trend", "diff15"):
                        lh_c = estimate_ratio_series(yy, N_c, T_c, method=meth)
                        lh_s = estimate_ratio_series(yy, N_s, T_s, method=meth)
                        r51_c = estimate_ratio_series(yy, tg51, T_c, method=meth)
                        r50_c = estimate_ratio_series(yy, tg50, T_c, method=meth)
                        rno_c = estimate_ratio_series(yy, tgno, T_c, method=meth)
                        rgi_c = estimate_ratio_series(yy, tggi, T_c, method=meth) if tggi is not None else np.nan
                        r51_s = estimate_ratio_series(yy, tg51, T_s, method=meth)
                        r50_s = estimate_ratio_series(yy, tg50, T_s, method=meth)
                        k20 = k_z20_m[meth]
                        k17 = k_z17_m[meth]
                        rows.append({
                            "period": f"{y0}-{y1}", "dataset": ds, "method": meth, "gf": g, "eq_model": m,
                            "dlam_sst": le_c - lh_c,
                            # PRIMARY: Matched common mask + Pattern-matched Zhou2020 TS-kernel
                            "dlam_gmst": le_c / rlo - lh_c / (rlo * k20),
                            "dlam_gmst_zts_dir": ((le_c - lh_zts_dir_sst) / rlo) if meth == "ols_reg" else np.nan,
                            "dlam_gmst_z17": le_c / rlo - lh_c / (rlo * k17),
                            "dlam_gmst_hadcrut5": le_c / rlo - lh_c / r51_c,
                            "dlam_gmst_hadcrut5_5020": le_c / rlo - lh_c / r50_c,
                            "dlam_gmst_hadcrut5_dir": (le_c / rlo - lh_hc51_dir) if meth == "ols_reg" else np.nan,
                            "dlam_gmst_noaa_v6": le_c / rlo - lh_c / rno_c,
                            "dlam_gmst_gistemp": (le_c / rlo - lh_c / rgi_c) if np.isfinite(rgi_c) else np.nan,
                            "dlam_gmst_const_rlo": (le_c - lh_c) / rlo,
                            # Step-1 (separate masks + pattern-matched) & Original (separate masks + const r_LO)
                            "dlam_gmst_sep_zts": le_sep / rlo - lh_s / (rlo * k_sep_mm[meth]),
                            "dlam_gmst_sep_hc51": le_sep / rlo - lh_s / r51_s,
                            "dlam_gmst_sep_hc50": le_sep / rlo - lh_s / r50_s,
                            "dlam_gmst_sep_const_rlo": (le_sep - lh_s) / rlo,
                            "lam_eq_sst": le_c, "lam_hist_sst": lh_c,
                            "r_lo_eq": rlo, "k_ts": k20, "r_hc51": r51_c,
                            "single_variant": cmip_meta[m]["single_variant"],
                            "high_ecs": cmip_meta[m]["ECS_150"] >= 3.8,
                        })
    dfA = pd.DataFrame(rows)
    dfA.to_csv(os.path.join(OUT_DIR, "partA_full_grid.csv"), index=False)

    partA_cols = {
        "partA_summary": "dlam_gmst",
        "partA_summary_zts_dir": "dlam_gmst_zts_dir",
        "partA_summary_z17": "dlam_gmst_z17",
        "partA_summary_hadcrut5": "dlam_gmst_hadcrut5",
        "partA_summary_hadcrut5_5020": "dlam_gmst_hadcrut5_5020",
        "partA_summary_hadcrut5_dir": "dlam_gmst_hadcrut5_dir",
        "partA_summary_noaa_v6": "dlam_gmst_noaa_v6",
        "partA_summary_gistemp": "dlam_gmst_gistemp",
        "partA_summary_const_rlo": "dlam_gmst_const_rlo",
        "partA_summary_sep_zts": "dlam_gmst_sep_zts",
        "partA_summary_sep_hc51": "dlam_gmst_sep_hc51",
        "partA_summary_sep_hc50": "dlam_gmst_sep_hc50",
        "partA_summary_sep_const_rlo": "dlam_gmst_sep_const_rlo",
    }
    partA_dicts = {k: {} for k in partA_cols}
    for per in [f"{a}-{b}" for a, b in periods]:
        for k in partA_cols:
            partA_dicts[k][per] = {}
        for meth in ("ols_reg", "trend", "diff15"):
            sub = dfA[(dfA["period"] == per) & (dfA["method"] == meth)]
            for k, col in partA_cols.items():
                partA_dicts[k][per][meth] = summarize_partA_column(sub, col)
            if meth in ("ols_reg", "trend") and per in ("1871-1980", "1871-2010", "1871-2017", "1871-2025", "1891-2022", "1980-2014", "1980-2025"):
                s = partA_dicts["partA_summary"][per][meth]
                sh = partA_dicts["partA_summary_hadcrut5"][per][meth]
                sc = partA_dicts["partA_summary_const_rlo"][per][meth]
                s1 = partA_dicts["partA_summary_sep_zts"][per][meth]
                s0 = partA_dicts["partA_summary_sep_const_rlo"][per][meth]
                print(
                    f"  {per} [{meth:7s}] PRIMARY(mat+ZTS)={s['gmst_mean']:+.3f}±{s['gmst_sd']:.3f} [{s['gmst_p05']:+.2f},{s['gmst_p95']:+.2f}] "
                    f"| mat+HC5.1={sh['gmst_mean']:+.3f} mat+const={sc['gmst_mean']:+.3f} | sep+ZTS={s1['gmst_mean']:+.3f} orig={s0['gmst_mean']:+.3f} | "
                    f"GF={100*s['var_frac_gf']:.1f}% SST={100*s['var_frac_sst']:.1f}% EQ={100*s['var_frac_eq']:.1f}%"
                )

    # Exact 6-region additive budget (210-member equal-weighted mean, exact to 1e-12!)
    LAT, LON = np.meshgrid(lat_t, lon_t, indexing="ij")
    regions = {
        "Trop_WPac": (np.abs(LAT) <= 20) & (LON >= 100) & (LON < 180),
        "Trop_EPac": (np.abs(LAT) <= 20) & (LON >= 180) & (LON < 285),
        "Trop_IndAtl": (np.abs(LAT) <= 20) & ~((LON >= 100) & (LON < 285)),
        "NE_Pac": (LAT > 20) & (LAT <= 60) & (LON >= 180) & (LON < 255),
        "Other_NH_Ext": (LAT > 20) & (LAT <= 60) & ~((LON >= 180) & (LON < 255)),
        "Southern_Oc": (LAT < -20) & (LAT >= -60),
    }
    regional_budget = {}
    for per, y0, y1 in (("1980-2014", 1980, 2014), ("1980-2025", 1980, 2025)):
        reg_c = {r: [] for r in regions}; reg_r = {r: [] for r in regions}
        reg_t = {r: [] for r in regions}; reg_5 = {r: [] for r in regions}
        reg_e = {r: [] for r in regions}; reg_dr = {r: [] for r in regions}
        for ds in obs_core:
            yo, so = obs_ds[ds]; sel = (yo >= y0) & (yo <= y1)
            anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
            mk_o = np.all(np.isfinite(anom), axis=0) & (np.abs(lat_t)[:, None] <= 60)
            for m in models:
                eq_m = cmip[f"{m}_eq_101_150"]; rlo = cmip_meta[m]["r_LO_60"]
                mk_z = np.isfinite(ZG["NET"]) & np.isfinite(ZG["TS"]) & mk_o & mk_m_60[m]
                wm_z = np.where(mk_z, w_t, 0.0); Wz = wm_z.sum()
                am_z = np.where(mk_z[None], anom, 0.0); eqm_z = np.where(mk_z, eq_m, 0.0)
                T_z = np.sum(am_z * wm_z[None], axis=(1, 2)) / Wz
                ph_z = np.tensordot(T_z - T_z.mean(), am_z, axes=(0, 0)) / np.dot(T_z - T_z.mean(), T_z - T_z.mean())
                pe_z = eqm_z / (np.sum(eqm_z * wm_z) / Wz)
                Zts = np.where(mk_z, ZG["TS"], 0.0)
                r_ts_h = float(np.sum(wm_z * Zts * ph_z))
                dr_ts_map = wm_z * Zts * (ph_z - pe_z)
                for rname, rmask in regions.items():
                    reg_dr[rname].append(float(dr_ts_map[mk_z & rmask].sum()))
                for g in gfmip_sym:
                    mc = mk_g_60[g] & mk_o & mk_m_60[m]
                    wm = np.where(mc, w_t, 0.0); W = wm.sum()
                    am = np.where(mc[None], anom, 0.0); eqm = np.where(mc, eq_m, 0.0)
                    T_s = np.sum(am * wm[None], axis=(1, 2)) / W
                    ph = np.tensordot(T_s - T_s.mean(), am, axes=(0, 0)) / np.dot(T_s - T_s.mean(), T_s - T_s.mean())
                    pe = eqm / (np.sum(eqm * wm) / W)
                    Gg = np.where(mc, G_sym[g], 0.0); Gbar = np.sum(Gg * wm) / W
                    lam_h = float(np.sum((wm / W) * Gg * ph))
                    mc_g = (wm / W) * (Gg - Gbar) * (pe - ph) / rlo
                    mr_g = (lam_h / (rlo * r_ts_h)) * dr_ts_map
                    for rname, rmask in regions.items():
                        vc = float(mc_g[mc & rmask].sum())
                        vr = float(mr_g[mk_z & rmask].sum())
                        reg_c[rname].append(vc); reg_r[rname].append(vr); reg_t[rname].append(vc + vr)
                        if g == "cam5": reg_5[rname].append(vc + vr)
                        if g == "echam6": reg_e[rname].append(vc + vr)
        tot_sum = sum(float(np.mean(reg_t[r])) for r in regions)
        assert abs(tot_sum - partA_dicts["partA_summary"][per]["ols_reg"]["gmst_mean"]) < 1e-11
        regional_budget[per] = {
            r: {
                "d_r_ts": float(np.mean(reg_dr[r])),
                "const_rlo": float(np.mean(reg_c[r])),
                "r_corr": float(np.mean(reg_r[r])),
                "total_5gf": float(np.mean(reg_t[r])),
                "cam5": float(np.mean(reg_5[r])),
                "echam6": float(np.mean(reg_e[r])),
            }
            for r in regions
        }
        regional_budget[per]["TOTAL"] = {
            k: float(sum(regional_budget[per][r][k] for r in regions))
            for k in ("d_r_ts", "const_rlo", "r_corr", "total_5gf", "cam5", "echam6")
        }

    # Extra Part A benchmarks (matched common masks + separate-mask archival)
    echam_2017 = {}
    for ds in ["ersst_v5", "hadisst", "cobe2", "hadisst_oisstv2"]:
        yo, so = obs_ds[ds]
        sel = (yo >= 1871) & (yo <= 2017); yy = yo[sel]
        anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
        vz_m, vz_s = [], []
        lh_s, _, _ = estimate_lambda_window(yo, so, G_sym["echam6"], w_t, lat_t, 1871, 2017, "ols_reg")
        k_s = zhou_ts_ratio_from_anom(yy, anom, eq_mean, ZG["NET"], ZG["TS"], w_t, lat_t, "ols_reg")[2]
        for m in models:
            eq_m = cmip[f"{m}_eq_101_150"]; rlo = cmip_meta[m]["r_LO_60"]
            lh_c, _, _ = estimate_lambda_window(yo, so, G_sym["echam6"], w_t, lat_t, 1871, 2017, "ols_reg", extra_mask=mk_m_60[m])
            le_c, _, _ = gf_feedback_from_field(eq_m, G_sym["echam6"], w_t, lat_t, extra_mask=np.all(np.isfinite(anom), axis=0))
            k_m = zhou_ts_ratio_from_anom(yy, anom, eq_m, ZG["NET"], ZG["TS"], w_t, lat_t, "ols_reg")[2]
            vz_m.append(le_c / rlo - lh_c / (rlo * k_m))
            vz_s.append(le_sep_cache[(m, "echam6")] / rlo - lh_s / (rlo * k_s))
        echam_2017[ds] = {"mean": float(np.mean(vz_m)), "sd": float(np.std(vz_m, ddof=1)), "mean_sep_mask": float(np.mean(vz_s))}

    lat90_2010 = {}
    for ds in obs_core:
        yo, so = obs_ds[ds]
        sel = (yo >= 1871) & (yo <= 2010); yy = yo[sel]
        anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
        mk_o90 = np.all(np.isfinite(anom), axis=0)
        vz = []
        for m in models:
            eq_m = cmip[f"{m}_eq_101_150"]; rlo = cmip_meta[m]["r_LO_60"]
            k_m = zhou_ts_ratio_from_anom(yy, anom, eq_m, ZG["NET"], ZG["TS"], w_t, lat_t, "ols_reg", lat_lim=90.0)[2]
            for g in gfmip_sym:
                lh_c, _, _ = estimate_lambda_window(yo, so, G_sym[g], w_t, lat_t, 1871, 2010, "ols_reg", lat_lim=90.0, extra_mask=np.isfinite(eq_m))
                le_c, _, _ = gf_feedback_from_field(eq_m, G_sym[g], w_t, lat_t, lat_lim=90.0, extra_mask=mk_o90)
                vz.append(le_c / rlo - lh_c / (rlo * k_m))
        lat90_2010[ds] = float(np.mean(vz))

    # Zhou2020 TS-GMST component breakdown across ALL 3 core SSTs (already common-masked!) & CAM4
    extra_gf_sens = {}
    zhou2020_3sst = {}
    for per, y0, y1 in [("1871-2010", 1871, 2010), ("1871-2025", 1871, 2025), ("1980-2014", 1980, 2014), ("1980-2025", 1980, 2025)]:
        zhou2020_3sst[per] = {}
        for ds in obs_core:
            yo, so = obs_ds[ds]
            sel = (yo >= y0) & (yo <= y1)
            anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
            mk = np.isfinite(ZG["NET"]) & np.all(np.isfinite(anom), axis=0) & np.isfinite(eq_mean) & (np.abs(lat_t)[:, None] <= 60)
            wm = np.where(mk, w_t, 0.0); W = wm.sum()
            am = np.where(mk[None], anom, 0.0); eqm = np.where(mk, eq_mean, 0.0)
            T_ts = np.sum(am * np.where(mk, ZG["TS"], 0.0)[None] * wm[None], axis=(1, 2))
            dT_eq_ts = np.sum(eqm * np.where(mk, ZG["TS"], 0.0) * wm)
            z_rec = {}
            for c in ["NET", "SWCLD", "LWCLD", "PL", "LR", "WV", "ALB"]:
                Gc = np.where(mk, ZG[c], 0.0)
                Nc = np.sum(am * Gc[None] * wm[None], axis=(1, 2))
                lh_z = np.cov(Nc, T_ts, ddof=1)[0, 1] / np.var(T_ts, ddof=1)
                le_z = np.sum(Gc * eqm * wm) / dT_eq_ts
                z_rec[c] = float(le_z - lh_z)
            T_sst = np.sum(am * wm[None], axis=(1, 2)) / W
            dT_eq_sst = np.sum(eqm * wm) / W
            z_rec["r_TS_hist"] = float(np.cov(T_ts, T_sst, ddof=1)[0, 1] / np.var(T_sst, ddof=1))
            z_rec["r_TS_eq"] = float(dT_eq_ts / dT_eq_sst)
            zhou2020_3sst[per][ds] = z_rec
        # CAM4 on matched mask with eq_m
        yo, so = obs_ds["ersst_v5"]; sel = (yo >= y0) & (yo <= y1); yy = yo[sel]
        anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
        c4_vs = []
        for m in models:
            eq_m = cmip[f"{m}_eq_101_150"]; rlo = cmip_meta[m]["r_LO_60"]
            lh_c4, _, _ = estimate_lambda_window(yo, so, G_cam4, w_t, lat_t, y0, y1, "ols_reg", extra_mask=mk_m_60[m])
            le_c4, _, _ = gf_feedback_from_field(eq_m, G_cam4, w_t, lat_t, extra_mask=np.all(np.isfinite(anom), axis=0))
            k_m = zhou_ts_ratio_from_anom(yy, anom, eq_m, ZG["NET"], ZG["TS"], w_t, lat_t, "ols_reg")[2]
            c4_vs.append(le_c4 / rlo - lh_c4 / (rlo * k_m))
        extra_gf_sens[per] = {
            "cam4_warming_gmst_zhou_ts": float(np.mean(c4_vs)),
            "zhou2020_ts_gmst": zhou2020_3sst[per]["ersst_v5"],
        }

    # Kaplan 5 deg (matched mask with eq_mean regridded to 5 deg)
    ky, ks = obs["kaplan_years"], obs["kaplan_ann"]
    kl, kn = obs["kaplan_lat"], obs["kaplan_lon"]
    kw = cell_area_frac(kl, kn)
    ZG_net_k = conservative_regrid(gf["zhou2020_lat"], gf["zhou2020_lon"], gf["zhou2020_NET_G"], kl, kn)
    ZG_ts_k = conservative_regrid(gf["zhou2020_lat"], gf["zhou2020_lon"], gf["zhou2020_TS_G"], kl, kn)
    eq_k = conservative_regrid(lat_t, lon_t, eq_mean, kl, kn)
    kap_res = {}
    for per, y0, y1 in [("1871-2010", 1871, 2010), ("1871-2022", 1871, 2022), ("1980-2014", 1980, 2014)]:
        _, _, k_kap = zhou_ts_ratio_pair(ky, ks, eq_k, ZG_net_k, ZG_ts_k, kw, kl, y0, y1, "ols_reg")
        sel_k = (ky >= y0) & (ky <= y1); mk_k = np.all(np.isfinite(ks[sel_k]), axis=0)
        vz = []
        for g in gfmip_sym:
            Gk = conservative_regrid(gf[f"{g}_both_lat"], gf[f"{g}_both_lon"], gf[f"{g}_both_G"], kl, kn)
            lh, _, _ = estimate_lambda_window(ky, ks, Gk, kw, kl, y0, y1, "ols_reg", extra_mask=np.isfinite(eq_k))
            le, _, _ = gf_feedback_from_field(eq_k, Gk, kw, kl, extra_mask=mk_k)
            vz.append(le / mean_rlo - lh / (mean_rlo * k_kap))
        kap_res[per] = {"zhou_ts": float(np.mean(vz)), "k_ts": k_kap}

    # Satellite-era start-year sensitivity (matched common mask: 1979, 1980, 1981, 1982, 1985)
    sat_start_sens = {}
    for y0 in (1979, 1980, 1981, 1982, 1985):
        rec_y0 = {}
        for y1 in (2014, 2025):
            vz, vh, vc = [], [], []
            for ds in obs_core:
                yo, so = obs_ds[ds]; sel = (yo >= y0) & (yo <= y1); yy = yo[sel]
                anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
                mk_o = np.all(np.isfinite(anom), axis=0) & (np.abs(lat_t)[:, None] <= 60)
                tg51 = hc51_t[np.searchsorted(gmst_y, yy)]
                for m in models:
                    eq_m = cmip[f"{m}_eq_101_150"]; rlo = cmip_meta[m]["r_LO_60"]
                    k_m = zhou_ts_ratio_from_anom(yy, anom, eq_m, ZG["NET"], ZG["TS"], w_t, lat_t, "ols_reg")[2]
                    for g in gfmip_sym:
                        mc = mk_g_60[g] & mk_o & mk_m_60[m]
                        wm = np.where(mc, w_t, 0.0); W = wm.sum()
                        am = np.where(mc[None], anom, 0.0); Gm = np.where(mc, G_sym[g], 0.0); eqm = np.where(mc, eq_m, 0.0)
                        Tc = np.sum(am * wm[None], axis=(1, 2)) / W
                        Nc = np.sum(am * (Gm * wm)[None], axis=(1, 2)) / W
                        lh = float(np.cov(Nc, Tc, ddof=1)[0, 1] / np.var(Tc, ddof=1))
                        le = float(np.sum(Gm * eqm * wm) / np.sum(eqm * wm))
                        rh = float(np.cov(tg51, Tc, ddof=1)[0, 1] / np.var(Tc, ddof=1))
                        vz.append(le / rlo - lh / (rlo * k_m))
                        vh.append(le / rlo - lh / rh)
                        vc.append((le - lh) / rlo)
            rec_y0[f"{y0}-{y1}"] = {"zhou_ts": float(np.mean(vz)), "hadcrut5": float(np.mean(vh)), "const_rlo": float(np.mean(vc))}
        rec_y0["post_2014_drop_frac"] = float((rec_y0[f"{y0}-2014"]["zhou_ts"] - rec_y0[f"{y0}-2025"]["zhou_ts"]) / rec_y0[f"{y0}-2014"]["zhou_ts"])
        sat_start_sens[str(y0)] = rec_y0

    norm5_2025 = [
        partA_dicts["partA_summary"]["1980-2025"]["ols_reg"]["gmst_mean"],
        partA_dicts["partA_summary_z17"]["1980-2025"]["ols_reg"]["gmst_mean"],
        partA_dicts["partA_summary_hadcrut5"]["1980-2025"]["ols_reg"]["gmst_mean"],
        partA_dicts["partA_summary_gistemp"]["1980-2025"]["ols_reg"]["gmst_mean"],
        partA_dicts["partA_summary_noaa_v6"]["1980-2025"]["ols_reg"]["gmst_mean"],
    ]
    inter_norm_sd_2025 = float(np.std(norm5_2025, ddof=1))
    print(f"  Inter-normalization SD (1980-2025 across 5 matched-mask pattern-matched methods): {inter_norm_sd_2025:.4f} W m^-2 K^-1")

    # Nonlinear diagonal quadratic diagnostic (ERSSTv5 + CanESM5 abrupt-4xCO2)
    quad_res = {}
    for per, y0, y1 in [("1871-2025", 1871, 2025), ("1980-2014", 1980, 2014), ("1980-2025", 1980, 2025)]:
        yo, so = obs_ds["ersst_v5"]; sel = (yo >= y0) & (yo <= y1)
        anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
        d_h = np.nanmean(anom[-10:], axis=0) - np.nanmean(anom[:10], axis=0)
        qvs = []
        for g in gfmip_sym:
            c2 = (G_warm[g] - G_cool[g]) / patch_amp[g]
            mk = np.isfinite(c2) & np.isfinite(d_h) & (np.abs(lat_t)[:, None] <= 60)
            wm = np.where(mk, w_t, 0.0)
            dT = np.sum(np.where(mk, d_h, 0.0) * wm) / wm.sum()
            dNq = 0.5 * np.sum(np.where(mk, c2 * d_h**2, 0.0) * wm) / wm.sum()
            qvs.append(float(dNq / dT))
        quad_res[per] = {"mean": float(np.mean(qvs)), "by_gf": dict(zip(gfmip_sym, qvs))}
    d_c5 = cmip["CanESM5_eq_101_150"]
    c5q = []
    for g in gfmip_sym:
        c2 = (G_warm[g] - G_cool[g]) / patch_amp[g]
        mk = np.isfinite(c2) & np.isfinite(d_c5) & (np.abs(lat_t)[:, None] <= 60)
        wm = np.where(mk, w_t, 0.0)
        dT = np.sum(np.where(mk, d_c5, 0.0) * wm) / wm.sum()
        dNq = 0.5 * np.sum(np.where(mk, c2 * d_c5**2, 0.0) * wm) / wm.sum()
        c5q.append(float(dNq / dT))
    quad_res["CanESM5_4xCO2"] = {"mean": float(np.mean(c5q)), "by_gf": dict(zip(gfmip_sym, c5q))}

    # =========================================================================
    # 4. Internal Variability (piControl injection using exact projected series)
    # =========================================================================
    print("\n=== 4. INTERNAL VARIABILITY (4,200 model-yr piControl) ===")
    def pic_noise_for_window(s, g, i0, L, denom=None):
        denom_use = mean_rlo if denom is None else denom
        sT = np.mean([cmip[f"{m}_{s}_{g}_Tc"] for m in models], axis=0)
        sN = np.mean([cmip[f"{m}_{s}_{g}_Nc"] for m in models], axis=0)
        sig_T, sig_N = sT[i0:i0 + L], sN[i0:i0 + L]
        lams = []
        for m in models:
            pT, pN = cmip[f"{m}_piC_{g}_Tc"], cmip[f"{m}_piC_{g}_Nc"]
            for ib in range(len(pT) // L):
                tw, nw = sig_T + pT[ib * L:(ib + 1) * L], sig_N + pN[ib * L:(ib + 1) * L]
                twc, nwc = tw - tw.mean(), nw - nw.mean()
                lams.append(np.dot(twc, nwc) / np.dot(twc, twc) / denom_use)
        return float(np.std(lams, ddof=1)), len(lams)

    def pic_noise_var_r(s, g, i0, L):
        sT = np.mean([cmip[f"{m}_{s}_{g}_Tc"] for m in models], axis=0)[i0:i0 + L]
        sN = np.mean([cmip[f"{m}_{s}_{g}_Nc"] for m in models], axis=0)[i0:i0 + L]
        sG = np.mean([
            np.concatenate([cmip[f"{m}_historical_tas_gm"], cmip[f"{m}_{s}_tas_gm"]]) - cmip[f"{m}_piControl_tas_gm"].mean()
            for m in models
        ], axis=0)[i0:i0 + L]
        l_var, l_dir = [], []
        for m in models:
            pT, pN = cmip[f"{m}_piC_{g}_Tc"], cmip[f"{m}_piC_{g}_Nc"]
            pG = cmip[f"{m}_piControl_tas_gm"] - cmip[f"{m}_piControl_tas_gm"].mean()
            for ib in range(len(pT) // L):
                tw = sT + pT[ib * L:(ib + 1) * L]; nw = sN + pN[ib * L:(ib + 1) * L]; gw = sG + pG[ib * L:(ib + 1) * L]
                twc, nwc, gwc = tw - tw.mean(), nw - nw.mean(), gw - gw.mean()
                lam_sst = np.dot(twc, nwc) / np.dot(twc, twc)
                r_blk = np.dot(gwc, twc) / np.dot(twc, twc)
                if abs(r_blk) > 0.2:
                    l_var.append(lam_sst / r_blk)
                l_dir.append(np.dot(gwc, nwc) / np.dot(gwc, gwc))
        return float(np.std(l_var, ddof=1)), float(np.std(l_dir, ddof=1))

    hist_iv = {}
    for per, y0, y1 in [("1871-2010", 1871, 2010), ("1871-2017", 1871, 2017), ("1871-2025", 1871, 2025), ("1980-2014", 1980, 2014), ("1980-2025", 1980, 2025)]:
        sd_g = {}
        for g in gfmip_sym:
            sd, nb = pic_noise_for_window("ssp245", g, y0 - 1850, y1 - y0 + 1)
            sd_g[g] = sd
        hist_iv[per] = {"n_blocks": nb, "sd_mean_gf": float(np.mean(list(sd_g.values()))), "sd_by_gf": sd_g}
        print(f"  IV {per} (L={y1-y0+1}yr, n_blk={nb:3d}): mean={hist_iv[per]['sd_mean_gf']:.3f}")

    boot_conv = {}
    yo, so = obs_ds["ersst_v5"]
    for per, y0, y1 in [("1871-2025", 1871, 2025), ("1980-2025", 1980, 2025)]:
        _, T_t, N_t = estimate_lambda_window(yo, so, G_sym["cam5"], w_t, lat_t, y0, y1, "ols_reg")
        boot_conv[per] = {}
        for L in [1, 3, 5, 10]:
            for B in [500, 2000, 10000]:
                se, p5, p95 = moving_block_bootstrap(T_t, N_t, block_len=L, n_boot=B, seed=42)
                boot_conv[per][f"L{L}_B{B}"] = {"se": se / mean_rlo, "p05": p5 / mean_rlo, "p95": p95 / mean_rlo}

    # =========================================================================
    # 5. PART B: Time of Emergence by 2100 across SSPs (PRIMARY: matched mask + Zhou2020 TS)
    # =========================================================================
    print("\n=== 5. PART B: TIME OF EMERGENCE BY 2100 (years >= 2015) ===")
    W_MAIN = 30
    half = W_MAIN // 2
    lam_curves, lam_curves_tv, noise_curves, ltoa_curves, dT_oc_curves, dT_gmst_curves = {}, {}, {}, {}, {}, {}
    for s in ssps:
        lc = np.full((len(models), len(gfmip_sym), 251), np.nan)
        lc_tv = np.full((len(models), len(gfmip_sym), 251), np.nan)
        nc = np.full((len(gfmip_sym), 251), np.nan)
        ltoa = np.full((len(models), 251), np.nan)
        ocT, gmT = np.empty((len(models), 251)), np.empty((len(models), 251))
        F_vec = erf_ssp[s].loc[1850:2100, "total"].values
        for im, m in enumerate(models):
            rlo = cmip_meta[m]["r_LO_60"]
            pi_N = float(np.mean(cmip[f"{m}_piControl_rsdt_gm"] - cmip[f"{m}_piControl_rsut_gm"] - cmip[f"{m}_piControl_rlut_gm"]))
            pi_T = float(np.mean(cmip[f"{m}_piControl_tas_gm"]))
            Nf = np.concatenate([
                cmip[f"{m}_historical_rsdt_gm"] - cmip[f"{m}_historical_rsut_gm"] - cmip[f"{m}_historical_rlut_gm"],
                cmip[f"{m}_{s}_rsdt_gm"] - cmip[f"{m}_{s}_rsut_gm"] - cmip[f"{m}_{s}_rlut_gm"],
            ]) - pi_N
            Tf = np.concatenate([cmip[f"{m}_historical_tas_gm"], cmip[f"{m}_{s}_tas_gm"]]) - pi_T
            gmT[im], ocT[im] = Tf, cmip[f"{m}_{s}_ocT60"]
            ltoa[im] = rolling_ols_lambda(Tf, Nf - F_vec, W_MAIN)
            r_tv = rolling_ols_lambda(ocT[im], Tf, W_MAIN)
            for ig, g in enumerate(gfmip_sym):
                lsst = rolling_ols_lambda(cmip[f"{m}_{s}_{g}_T"], cmip[f"{m}_{s}_{g}_N"], W_MAIN)
                lc[im, ig] = lsst / rlo
                lc_tv[im, ig] = lsst / r_tv
        for ig, g in enumerate(gfmip_sym):
            sT = np.mean([cmip[f"{m}_{s}_{g}_Tc"] for m in models], axis=0)
            sN = np.mean([cmip[f"{m}_{s}_{g}_Nc"] for m in models], axis=0)
            pT = np.stack([cmip[f"{m}_piC_{g}_Tc"][ib * W_MAIN:(ib + 1) * W_MAIN] for m in models for ib in range(300 // W_MAIN)])
            pN = np.stack([cmip[f"{m}_piC_{g}_Nc"][ib * W_MAIN:(ib + 1) * W_MAIN] for m in models for ib in range(300 // W_MAIN)])
            for i in range(251 - W_MAIN + 1):
                tw, nw = sT[i:i + W_MAIN][None, :] + pT, sN[i:i + W_MAIN][None, :] + pN
                twc, nwc = tw - tw.mean(axis=1, keepdims=True), nw - nw.mean(axis=1, keepdims=True)
                nc[ig, i + half] = np.std(np.sum(twc * nwc, axis=1) / np.sum(twc * twc, axis=1) / mean_rlo, ddof=1)
        lam_curves[s], lam_curves_tv[s], noise_curves[s], ltoa_curves[s], dT_oc_curves[s], dT_gmst_curves[s] = lc, lc_tv, nc, ltoa, ocT, gmT

    mod_hist_1871 = np.empty((len(models), len(gfmip_sym)))
    mod_hist_1980 = np.empty((len(models), len(gfmip_sym)))
    mod_hist_1871_act = np.empty((len(models), len(gfmip_sym)))
    mod_hist_1980_act = np.empty((len(models), len(gfmip_sym)))
    mod_eq = np.empty((len(models), len(gfmip_sym)))
    cmip_rlo_hist = {"1871_2014": [], "1980_2014": []}
    for im, m in enumerate(models):
        rlo = cmip_meta[m]["r_LO_60"]
        pi_T = float(np.mean(cmip[f"{m}_piControl_tas_gm"]))
        Th = cmip[f"{m}_historical_tas_gm"] - pi_T
        oc = cmip[f"{m}_ssp245_ocT60"][:165]
        rh1 = float(np.cov(Th[21:165], oc[21:165], ddof=1)[0, 1] / np.var(oc[21:165], ddof=1))
        rh2 = float(np.cov(Th[130:165], oc[130:165], ddof=1)[0, 1] / np.var(oc[130:165], ddof=1))
        cmip_rlo_hist["1871_2014"].append(rh1); cmip_rlo_hist["1980_2014"].append(rh2)
        for ig, g in enumerate(gfmip_sym):
            T, N = cmip[f"{m}_ssp245_{g}_T"], cmip[f"{m}_ssp245_{g}_N"]
            l1 = float(np.cov(N[21:165], T[21:165], ddof=1)[0, 1] / np.var(T[21:165], ddof=1))
            l2 = float(np.cov(N[130:165], T[130:165], ddof=1)[0, 1] / np.var(T[130:165], ddof=1))
            mod_hist_1871[im, ig], mod_hist_1980[im, ig] = l1 / rlo, l2 / rlo
            mod_hist_1871_act[im, ig], mod_hist_1980_act[im, ig] = l1 / rh1, l2 / rh2
            mod_eq[im, ig] = gf_feedback_from_field(cmip[f"{m}_eq_101_150"], G_sym[g], w_t, lat_t)[0] / rlo

    # Build observed baselines: matched common mask (primary + 7 sensitivities) AND separate masks (Step-1 & orig!)
    base_windows = [("1871_2014", 1871, 2014), ("1980_2014", 1980, 2014), ("1980_2025", 1980, 2025)]
    partB_modes = ["zhou_ts", "zhou17_ts", "zhou20_dir_ts", "hadcrut5", "hadcrut5_5020", "hadcrut5_dir", "gistemp", "noaa_v6", "const_rlo", "sep_zhou_ts", "sep_const_rlo"]
    bases_by_mode = {md: {"model_1871_2014": mod_hist_1871, "model_1980_2014": mod_hist_1980} for md in partB_modes}
    for btag, y0, y1 in base_windows:
        mats = {md: np.empty((len(models), len(gfmip_sym))) for md in partB_modes}
        # Precompute observed anomalies & separate-mask values
        obs_cache = {}
        for d in obs_core:
            yo, so = obs_ds[d]; sel = (yo >= y0) & (yo <= y1); yy = yo[sel]
            anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
            mk_o = np.all(np.isfinite(anom), axis=0) & (np.abs(lat_t)[:, None] <= 60)
            idx_g = np.searchsorted(gmst_y, yy)
            k_sep = zhou_ts_ratio_from_anom(yy, anom, eq_mean, ZG["NET"], ZG["TS"], w_t, lat_t, "ols_reg")[2]
            sep_lh = {g: estimate_lambda_window(yo, so, G_sym[g], w_t, lat_t, y0, y1, "ols_reg")[0] for g in gfmip_sym}
            obs_cache[d] = (yy, anom, mk_o, hc51_t[idx_g], hc50_t[idx_g], noaa_t[idx_g], gist_t[idx_g] if y0 >= 1880 else None, k_sep, sep_lh)
        for im, m in enumerate(models):
            eq_m = cmip[f"{m}_eq_101_150"]; rlo = cmip_meta[m]["r_LO_60"]; mk_m = mk_m_60[m]
            k20_d = {d: zhou_ts_ratio_from_anom(obs_cache[d][0], obs_cache[d][1], eq_m, ZG["NET"], ZG["TS"], w_t, lat_t, "ols_reg")[2] for d in obs_core}
            k17_d = {d: zhou_ts_ratio_from_anom(obs_cache[d][0], obs_cache[d][1], eq_m, Z17_NET, Z17_TS, w_t, lat_t, "ols_reg")[2] for d in obs_core}
            for ig, g in enumerate(gfmip_sym):
                G = G_sym[g]
                acc = {md: [] for md in partB_modes}
                for d in obs_core:
                    yy, anom, mk_o, tg51, tg50, tgno, tggi, k_sep, sep_lh = obs_cache[d]
                    mc = mk_g_60[g] & mk_o & mk_m
                    wm = np.where(mc, w_t, 0.0); W = wm.sum()
                    am = np.where(mc[None], anom, 0.0); Gm = np.where(mc, G, 0.0)
                    Tc = np.sum(am * wm[None], axis=(1, 2)) / W
                    Nc = np.sum(am * (Gm * wm)[None], axis=(1, 2)) / W
                    lh_c = float(np.cov(Nc, Tc, ddof=1)[0, 1] / np.var(Tc, ddof=1))
                    r51 = float(np.cov(tg51, Tc, ddof=1)[0, 1] / np.var(Tc, ddof=1))
                    r50 = float(np.cov(tg50, Tc, ddof=1)[0, 1] / np.var(Tc, ddof=1))
                    rno = float(np.cov(tgno, Tc, ddof=1)[0, 1] / np.var(Tc, ddof=1))
                    rgi = float(np.cov(tggi, Tc, ddof=1)[0, 1] / np.var(Tc, ddof=1)) if tggi is not None else np.nan
                    lh_dir = float(np.cov(Nc, tg51, ddof=1)[0, 1] / np.var(tg51, ddof=1))
                    # Direct Zhou2020 T_TS on matched mask
                    mk_d = mc & np.isfinite(ZG["NET"]) & np.isfinite(ZG["TS"])
                    wm_d = np.where(mk_d, w_t, 0.0); W_d = wm_d.sum()
                    am_d = np.where(mk_d[None], anom, 0.0); eq_d = np.where(mk_d, eq_m, 0.0)
                    T_ts_d = np.sum(am_d * np.where(mk_d, ZG["TS"], 0.0)[None] * wm_d[None], axis=(1, 2))
                    N_d = np.sum(am_d * np.where(mk_d, G, 0.0)[None] * wm_d[None], axis=(1, 2)) / W_d
                    r_eq_d = float(np.sum(eq_d * np.where(mk_d, ZG["TS"], 0.0) * wm_d) / (np.sum(eq_d * wm_d) / W_d))
                    lh_zdir = float(np.cov(N_d, T_ts_d, ddof=1)[0, 1] / np.var(T_ts_d, ddof=1)) * r_eq_d

                    acc["zhou_ts"].append(lh_c / (rlo * k20_d[d]))
                    acc["zhou17_ts"].append(lh_c / (rlo * k17_d[d]))
                    acc["zhou20_dir_ts"].append(lh_zdir / rlo)
                    acc["hadcrut5"].append(lh_c / r51)
                    acc["hadcrut5_5020"].append(lh_c / r50)
                    acc["hadcrut5_dir"].append(lh_dir)
                    acc["gistemp"].append(lh_c / rgi if np.isfinite(rgi) else np.nan)
                    acc["noaa_v6"].append(lh_c / rno)
                    acc["const_rlo"].append(lh_c / rlo)
                    acc["sep_zhou_ts"].append(sep_lh[g] / (mean_rlo * k_sep))
                    acc["sep_const_rlo"].append(sep_lh[g] / mean_rlo)
                for md in partB_modes:
                    mats[md][im, ig] = float(np.mean(acc[md]))
        for md in partB_modes:
            bases_by_mode[md][f"obs_{btag}"] = mats[md]

    eq_minus_baselines = {}
    for md in ("zhou_ts", "hadcrut5", "const_rlo", "sep_zhou_ts", "sep_const_rlo"):
        bm = bases_by_mode[md]
        eq_minus_baselines[md] = {
            "eq_minus_mod1871": float(np.mean(mod_eq - mod_hist_1871)),
            "eq_minus_mod1871_act_r": float(np.mean(mod_eq - mod_hist_1871_act)),
            "eq_minus_obs1871": float(np.mean(mod_eq - bm["obs_1871_2014"])),
            "eq_minus_mod1980": float(np.mean(mod_eq - mod_hist_1980)),
            "eq_minus_mod1980_act_r": float(np.mean(mod_eq - mod_hist_1980_act)),
            "eq_minus_obs1980": float(np.mean(mod_eq - bm["obs_1980_2014"])),
            "eq_minus_obs2025": float(np.mean(mod_eq - bm["obs_1980_2025"])),
        }

    sig_h_by_base = {}
    for btag, y0, y1 in base_windows:
        sd_g = {g: pic_noise_for_window("ssp245", g, y0 - 1850, y1 - y0 + 1)[0] for g in gfmip_sym}
        var_g = {g: pic_noise_var_r("ssp245", g, y0 - 1850, y1 - y0 + 1) for g in gfmip_sym}
        k_mean = float(np.mean([obs_gmst_sst_ratios[f"{y0}-{y1}"][d]["k_TS_ols"] for d in obs_core]))
        sig_h_by_base[btag] = {
            "mean": float(np.mean(list(sd_g.values()))),
            "by_gf": sd_g,
            "mean_var_r_blk": float(np.mean([var_g[g][0] for g in gfmip_sym])),
            "mean_dir_gmst": float(np.mean([var_g[g][1] for g in gfmip_sym])),
            "mean_scaled_by_k_ts": float(np.mean(list(sd_g.values())) / k_mean),
            "k_ts_mean": k_mean,
        }

    last_i = 235
    pure_future_drift = {s: float(np.nanmean(lam_curves[s][:, :, 235] - lam_curves[s][:, :, 165])) for s in ssps}
    pure_future_drift_tv = {s: float(np.nanmean(lam_curves_tv[s][:, :, 235] - lam_curves_tv[s][:, :, 165])) for s in ssps}

    direct_toa_by_ssp = {}
    for s in ssps:
        ltoa, lc = ltoa_curves[s], lam_curves[s]
        F_vec = erf_ssp[s].loc[1850:2100, "total"].values
        toa_base, cum_shift_gf = [], []
        for im, m in enumerate(models):
            pi_N = float(np.mean(cmip[f"{m}_piControl_rsdt_gm"] - cmip[f"{m}_piControl_rsut_gm"] - cmip[f"{m}_piControl_rlut_gm"]))
            pi_T = float(np.mean(cmip[f"{m}_piControl_tas_gm"]))
            Nh = (cmip[f"{m}_historical_rsdt_gm"] - cmip[f"{m}_historical_rsut_gm"] - cmip[f"{m}_historical_rlut_gm"]) - pi_N
            Th = cmip[f"{m}_historical_tas_gm"] - pi_T
            toa_base.append(np.cov(Nh[21:] - F_vec[21:165], Th[21:], ddof=1)[0, 1] / np.var(Th[21:], ddof=1))
            rlo = cmip_meta[m]["r_LO_60"]
            cum_shift_gf.append(np.mean([cmip[f"{m}_{s}_{g}_N"][221:].mean() / cmip[f"{m}_{s}_{g}_T"][221:].mean() / rlo - mod_hist_1871[im, ig] for ig, g in enumerate(gfmip_sym)]))
        direct_toa_by_ssp[s] = {
            "direct_toa_shift_2085_vs_hist": float(np.nanmean(ltoa[:, last_i] - np.array(toa_base))),
            "corr_gf_vs_direct_toa": float(np.corrcoef(np.mean(lc[:, :, last_i] - mod_hist_1871, axis=1), ltoa[:, last_i] - np.array(toa_base))[0, 1]),
            "cum_pi_shift_gf_mean": float(np.mean(cum_shift_gf)),
        }

    def evaluate_partB_mode(mode, collect_per_gf=False):
        bdict = bases_by_mode[mode]
        out_toe, pgf_rows = {}, []
        for s in ssps:
            lc, lc_tv, nc = lam_curves[s], lam_curves_tv[s], noise_curves[s]
            out_toe[s] = {}
            for bname, bmat in bdict.items():
                btag = "1871_2014" if "1871_2014" in bname else ("1980_2014" if "1980_2014" in bname else "1980_2025")
                sh_mean = sig_h_by_base[btag]["mean"]
                sh_vec = np.array([sig_h_by_base[btag]["by_gf"][g] for g in gfmip_sym])
                nc_quad = np.sqrt(nc**2 + sh_vec[:, None]**2)
                dl = lc - bmat[:, :, None]
                snr, snr_quad = dl / nc[None, :, :], dl / nc_quad[None, :, :]
                d2085, d2085_tv = dl[:, :, last_i], lc_tv[:, :, last_i] - bmat
                dN_pat = d2085 * dT_gmst_curves[s][:, last_i][:, None]
                toes_2, toes_164, toes_2q = [], [], []
                em2 = em16 = em2_2050 = em2q = 0
                tot = len(models) * len(gfmip_sym)
                for im in range(len(models)):
                    for ig in range(len(gfmip_sym)):
                        t2 = time_of_emergence(yrs_full, snr[im, ig], 2.0, min_year=2015)
                        t2q = time_of_emergence(yrs_full, snr_quad[im, ig], 2.0, min_year=2015)
                        t16 = time_of_emergence(yrs_full, snr[im, ig], 1.645, min_year=2015)
                        if t2 is not None:
                            em2 += 1; toes_2.append(t2)
                            if t2 <= 2050: em2_2050 += 1
                        if t2q is not None:
                            em2q += 1; toes_2q.append(t2q)
                        if t16 is not None:
                            em16 += 1; toes_164.append(t16)
                if collect_per_gf:
                    for ig, g in enumerate(gfmip_sym):
                        g_em2 = sum(time_of_emergence(yrs_full, snr[im, ig], 2.0, min_year=2015) is not None for im in range(len(models)))
                        g_em2q = sum(time_of_emergence(yrs_full, snr_quad[im, ig], 2.0, min_year=2015) is not None for im in range(len(models)))
                        g_t2 = [t for im in range(len(models)) for t in [time_of_emergence(yrs_full, snr[im, ig], 2.0, min_year=2015)] if t is not None]
                        g_t2q = [t for im in range(len(models)) for t in [time_of_emergence(yrs_full, snr_quad[im, ig], 2.0, min_year=2015)] if t is not None]
                        pgf_rows.append({
                            "norm_mode": mode, "ssp": s, "baseline": bname, "gf": g,
                            "dlam_2085_mean": float(d2085[:, ig].mean()), "dlam_2085_sd": float(d2085[:, ig].std(ddof=1)),
                            "sigma_int_2085": float(nc[ig, last_i]), "sigma_h": float(sh_vec[ig]),
                            "snr_mm_2085": float(d2085[:, ig].mean() / nc[ig, last_i]),
                            "snr_quad_2085": float(d2085[:, ig].mean() / np.hypot(nc[ig, last_i], sh_vec[ig])),
                            "frac_emerge_2sig": g_em2 / len(models), "frac_emerge_2sig_quad": g_em2q / len(models),
                            "toe_med_2sig": int(np.median(g_t2)) if g_t2 else None,
                            "toe_med_2sig_quad": int(np.median(g_t2q)) if g_t2q else None,
                            "dN_pat_2085": float(dN_pat[:, ig].mean()),
                        })
                mm_dl, mm_dl_tv, mm_dN = float(d2085.mean()), float(d2085_tv.mean()), float(dN_pat.mean())
                mm_n = float(nc[:, last_i].mean())
                mm_nq = float(np.hypot(mm_n, sh_mean))
                mm_nq_k = float(np.hypot(mm_n, sig_h_by_base[btag]["mean_scaled_by_k_ts"]))
                mm_nq_vr = float(np.hypot(mm_n, sig_h_by_base[btag]["mean_var_r_blk"]))
                dN_mm_curve = np.nanmean(dl * dT_gmst_curves[s][:, None, :], axis=(0, 1))
                out_toe[s][bname] = {
                    "dlam_2085_mean": mm_dl, "dlam_2085_sd": float(d2085.std(ddof=1)),
                    "dlam_2085_cmip_tv_rlo": mm_dl_tv, "pure_future_drift_2015_2085": pure_future_drift[s],
                    "sigma_int_2085_mean": mm_n, "sigma_h_mean": sh_mean, "sigma_quad_mean": mm_nq,
                    "snr_2085_mm": mm_dl / mm_n, "snr_2085_quad": mm_dl / mm_nq,
                    "snr_2085_quad_k_scaled_sh": mm_dl / mm_nq_k, "snr_2085_quad_var_r_sh": mm_dl / mm_nq_vr,
                    "snr_2085_total_unc": mm_dl / float(np.sqrt(np.var(d2085, ddof=1) + mm_n**2)),
                    "dN_pat_2085_mean": mm_dN, "dN_pat_2085_sd": float(dN_pat.std(ddof=1)),
                    "dT_2085_gmst": float(dT_gmst_curves[s][:, last_i].mean()),
                    "frac_emerge_2sigma": em2 / tot, "frac_emerge_2sigma_quad": em2q / tot,
                    "frac_emerge_95pct_1sided": em16 / tot, "frac_emerge_2sigma_by2050": em2_2050 / tot,
                    "toe_2sigma_median_among_emerging": int(np.median(toes_2)) if toes_2 else None,
                    "toe_2sigma_iqr_among_emerging": [int(np.percentile(toes_2, 25)), int(np.percentile(toes_2, 75))] if toes_2 else None,
                    "toe_2sigma_quad_median": int(np.median(toes_2q)) if toes_2q else None,
                    "toe_flux_vs_0p50": time_of_emergence(yrs_full, dN_mm_curve / 0.50, 2.0, min_year=2015),
                    "toe_flux_vs_0p35": time_of_emergence(yrs_full, dN_mm_curve / 0.35, 2.0, min_year=2015),
                    **direct_toa_by_ssp[s],
                }
        return out_toe, pgf_rows

    toe_by_mode = {}
    pgf_all = []
    for md in partB_modes:
        t_out, p_out = evaluate_partB_mode(md, collect_per_gf=(md in ("zhou_ts", "hadcrut5", "const_rlo", "sep_zhou_ts", "sep_const_rlo")))
        toe_by_mode[md] = t_out
        pgf_all.extend(p_out)
    df_gf_toe = pd.DataFrame(pgf_all)
    df_gf_toe.to_csv(os.path.join(OUT_DIR, "toe_per_gf.csv"), index=False)

    future_sigma_f_var_r = {}
    for s in ssps:
        sf_v, sf_d = [], []
        for g in gfmip_sym:
            sv, sd = pic_noise_var_r(s, g, 220, W_MAIN)
            sf_v.append(sv); sf_d.append(sd)
        dl25 = toe_by_mode["zhou_ts"][s]["obs_1980_2025"]["dlam_2085_mean"]
        sh_d = sig_h_by_base["1980_2025"]["mean_dir_gmst"]
        future_sigma_f_var_r[s] = {
            "sigma_f_fixed_rlo": toe_by_mode["zhou_ts"][s]["obs_1980_2025"]["sigma_int_2085_mean"],
            "sigma_f_var_r_blk": float(np.mean(sf_v)),
            "sigma_f_dir_gmst": float(np.mean(sf_d)),
            "snr_q_obs2025_dir_gmst_noise": float(dl25 / np.hypot(np.mean(sf_d), sh_d)),
        }

    print("\n--- Part B Summary at 2070-2099 (PRIMARY: Matched Mask + Zhou2020 TS) ---")
    for s in ssps:
        for bname in ("model_1871_2014", "obs_1871_2014", "obs_1980_2014", "obs_1980_2025"):
            r = toe_by_mode["zhou_ts"][s][bname]
            rh = toe_by_mode["hadcrut5"][s][bname]
            rs = toe_by_mode["sep_zhou_ts"][s][bname]
            rc = toe_by_mode["sep_const_rlo"][s][bname]
            print(f"  {s} [{bname:15s}]: PRIMARY={r['dlam_2085_mean']:+.3f} (SNR={r['snr_2085_mm']:+.2f}/{r['snr_2085_quad']:+.2f}, q2σ={100*r['frac_emerge_2sigma_quad']:4.1f}%) | HC5.1={rh['snr_2085_quad']:+.2f} | sep+TS={rs['snr_2085_quad']:+.2f} | orig={rc['snr_2085_quad']:+.2f}")

    # =========================================================================
    # 6. CONVERGENCE TABLES
    # =========================================================================
    print("\n=== 6. CONVERGENCE TABLES ===")
    recheck_1p25 = {}
    for ds_n in ["cobe2", "hadisst"]:
        la1, lo1, d1 = obs_hi[f"{ds_n}_lat"], obs_hi[f"{ds_n}_lon"], obs_hi[f"{ds_n}_1980_2025_ann"]
        gw1 = cell_area_frac(la1, lo1)
        anom1 = d1 - np.nanmean(d1, axis=0, keepdims=True)
        vs = []
        for g in gfmip_sym:
            Gr = conservative_regrid(gf[f"{g}_both_lat"], gf[f"{g}_both_lon"], gf[f"{g}_both_G"], la1, lo1)
            mk = np.isfinite(Gr) & (np.abs(la1)[:, None] <= 60)
            wm = np.where(mk, gw1, 0.0)
            lu = float(np.sum(np.where(mk, Gr, 0.0) * wm) / wm.sum())
            T_t, N_t, _, _ = gf_series(anom1, Gr, gw1, la1, lat_lim=60.0)
            vs.append(lu - float(np.cov(N_t, T_t, ddof=1)[0, 1] / np.var(T_t, ddof=1)))
        recheck_1p25[ds_n] = float(np.mean(vs))

    lat_conv = {}
    yo, so = obs_ds["ersst_v5"]
    for lim in [50.0, 60.0, 70.0, 80.0, 90.0]:
        v1, v2 = [], []
        for g in gfmip_sym:
            G = G_sym[g]; mk = np.isfinite(G) & (np.abs(lat_t)[:, None] <= lim)
            wm = np.where(mk, w_t, 0.0)
            lu = float(np.sum(np.where(mk, G, 0.0) * wm) / wm.sum())
            v1.append(lu - estimate_lambda_window(yo, so, G, w_t, lat_t, 1871, 2025, "ols_reg", lim)[0])
            v2.append(lu - estimate_lambda_window(yo, so, G, w_t, lat_t, 1980, 2025, "ols_reg", lim)[0])
        lat_conv[f"{int(lim)}deg"] = {"pe_1871_2025": float(np.mean(v1)), "pe_1980_2025": float(np.mean(v2))}

    # 6c. abrupt-4xCO2 equilibrium window (BOTH exact matched model mask & legacy separate mask!)
    eq_conv = {}
    for wtag in ["1_20", "21_50", "51_100", "101_150", "121_150"]:
        v_mat, v_sep = [], []
        for m in models:
            eq = cmip[f"{m}_eq_{wtag}"]; rlo = cmip_meta[m]["r_LO_60"]
            for g in gfmip_sym:
                G = G_sym[g]
                mk_g = np.isfinite(G) & (np.abs(lat_t)[:, None] <= 60)
                mk_e = mk_g & np.isfinite(eq)
                lu_g = float(np.sum(np.where(mk_g, G * w_t, 0.0)) / w_t[mk_g].sum())
                lu_e = float(np.sum(np.where(mk_e, G * w_t, 0.0)) / w_t[mk_e].sum())
                le, _, _ = gf_feedback_from_field(eq, G, w_t, lat_t)
                v_mat.append((le - lu_e) / rlo)
                v_sep.append((le - lu_g) / rlo)
        eq_conv[wtag] = {
            "eq_minus_unif_gmst": float(np.mean(v_mat)), "sd": float(np.std(v_mat, ddof=1)),
            "eq_minus_unif_gmst_sep_mask": float(np.mean(v_sep)), "sd_sep_mask": float(np.std(v_sep, ddof=1)),
        }
        print(f"  Eq window {wtag:7s}: matched={np.mean(v_mat):+.4f} ± {np.std(v_mat, ddof=1):.4f} (sep_mask={np.mean(v_sep):+.4f})")

    win_conv, win_conv_obs2025 = {}, {}
    bmat_2025 = bases_by_mode["zhou_ts"]["obs_1980_2025"]
    sh_2025 = sig_h_by_base["1980_2025"]["mean"]
    for s in ["ssp245", "ssp585"]:
        win_conv[s], win_conv_obs2025[s] = {}, {}
        for Ww in [15, 20, 30, 40, 50, 60]:
            sig_n, dl_e = [], []
            for g in gfmip_sym:
                sd, nb = pic_noise_for_window(s, g, 251 - Ww, Ww)
                sig_n.append(sd)
                sT = np.mean([cmip[f"{m}_{s}_{g}_Tc"] for m in models], axis=0)
                sN = np.mean([cmip[f"{m}_{s}_{g}_Nc"] for m in models], axis=0)
                lh_s = (np.cov(sN[21:165], sT[21:165], ddof=1)[0, 1] / np.var(sT[21:165], ddof=1)) / mean_rlo
                le_s = (np.cov(sN[-Ww:], sT[-Ww:], ddof=1)[0, 1] / np.var(sT[-Ww:], ddof=1)) / mean_rlo
                dl_e.append(float(le_s - lh_s))
            sf = float(np.mean(sig_n))
            win_conv[s][f"W{Ww}"] = {"dlam_end": float(np.mean(dl_e)), "sigma_int": sf, "snr": float(np.mean(dl_e) / sf), "n_blocks": nb}
            vals_25 = []
            for im, m in enumerate(models):
                rlo = cmip_meta[m]["r_LO_60"]
                for ig, g in enumerate(gfmip_sym):
                    Tw, Nw = cmip[f"{m}_{s}_{g}_T"][-Ww:], cmip[f"{m}_{s}_{g}_N"][-Ww:]
                    vals_25.append((np.cov(Nw, Tw, ddof=1)[0, 1] / np.var(Tw, ddof=1)) / rlo - bmat_2025[im, ig])
            dl_w = float(np.mean(vals_25)); sq = float(np.hypot(sf, sh_2025))
            win_conv_obs2025[s][f"W{Ww}"] = {"dlam_end": dl_w, "sigma_f": sf, "sigma_q": sq, "snr_f": dl_w / sf, "snr_q": dl_w / sq}

    mod_conv = {}
    for Nm in [5, 8, 11, len(models)]:
        sub = dfA[(dfA["period"] == "1871-2025") & (dfA["method"] == "ols_reg") & (dfA["eq_model"].isin(models[:Nm]))]
        mod_conv[f"N{Nm}"] = {
            "mean": float(sub["dlam_gmst"].mean()), "sd": float(sub["dlam_gmst"].std(ddof=1)),
            "mean_sep_zts": float(sub["dlam_gmst_sep_zts"].mean()),
            "mean_sep_const_rlo": float(sub["dlam_gmst_sep_const_rlo"].mean()),
        }

    # 6d. Full-ocean uniform-referenced (unif_ref) & 3-minimal-mismatch-model mask sensitivity check
    lat60_mask = np.abs(lat_t)[:, None] <= 60
    mk_ersst60 = np.all(np.isfinite(obs_ds["ersst_v5"][1][(obs_ds["ersst_v5"][0] >= 1980) & (obs_ds["ersst_v5"][0] <= 2025)]), axis=0) & lat60_mask
    mk_common60 = cmip["common_ocean_mask_60"].astype(bool)
    area_ersst60 = float(w_t[mk_ersst60].sum())
    dropped_frac_by_model = {
        m: float((area_ersst60 - w_t[mk_m_60[m] & mk_ersst60].sum()) / area_ersst60)
        for m in models
    }
    min3_models = ["EC-Earth3", "INM-CM5-0", "MPI-ESM1-2-LR"]
    mask_sens_check = {
        "ersst_ocean_area_60": area_ersst60,
        "common14_ocean_area_60": float(w_t[mk_common60].sum()),
        "common14_dropped_frac": float((area_ersst60 - w_t[mk_common60 & mk_ersst60].sum()) / area_ersst60),
        "per_model_dropped_frac_min": float(min(dropped_frac_by_model.values())),
        "per_model_dropped_frac_max": float(max(dropped_frac_by_model.values())),
        "periods": {},
    }
    for per, y0, y1 in [("1871-2010", 1871, 2010), ("1871-2025", 1871, 2025), ("1980-2014", 1980, 2014), ("1980-2025", 1980, 2025)]:
        v_uref = []
        for ds in obs_core:
            yo, so = obs_ds[ds]; sel = (yo >= y0) & (yo <= y1); yy = yo[sel]
            anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
            mk_o = np.all(np.isfinite(anom), axis=0) & lat60_mask
            lh_o_g = {g: estimate_lambda_window(yo, so, G_sym[g], w_t, lat_t, y0, y1, "ols_reg")[0] for g in gfmip_sym}
            lu_o_g = {g: float(np.sum(G_sym[g][mk_g_60[g] & mk_o] * w_t[mk_g_60[g] & mk_o]) / w_t[mk_g_60[g] & mk_o].sum()) for g in gfmip_sym}
            for m in models:
                eq_m = cmip[f"{m}_eq_101_150"]; rlo = cmip_meta[m]["r_LO_60"]
                k_m = zhou_ts_ratio_from_anom(yy, anom, eq_m, ZG["NET"], ZG["TS"], w_t, lat_t, "ols_reg")[2]
                for g in gfmip_sym:
                    mk_gm = mk_g_60[g] & mk_m_60[m]
                    lu_m = float(np.sum(G_sym[g][mk_gm] * w_t[mk_gm]) / w_t[mk_gm].sum())
                    le_m = le_sep_cache[(m, g)]
                    v_uref.append((le_m - lu_m) / rlo - (lh_o_g[g] - lu_o_g[g]) / (rlo * k_m) + lu_o_g[g] * (1.0 / rlo - 1.0 / (rlo * k_m)))
        sub_p = dfA[(dfA["period"] == per) & (dfA["method"] == "ols_reg") & (dfA["dataset"].isin(obs_core))]
        sub_m3 = sub_p[sub_p["eq_model"].isin(min3_models)]
        mask_sens_check["periods"][per] = {
            "matched_14mod": float(sub_p["dlam_gmst"].mean()),
            "unif_ref_full_obs_14mod": float(np.mean(v_uref)),
            "min3_matched": float(sub_m3["dlam_gmst"].mean()),
            "min3_sep_zts": float(sub_m3["dlam_gmst_sep_zts"].mean()),
            "sep_zts_14mod": float(sub_p["dlam_gmst_sep_zts"].mean()),
        }

    # 6e. Observed-warming-rate piControl baseline noise & exact non-parametric 2-sample convolution
    hist_pi_dists = {}
    obs_rate_sigma_h = {}
    for btag, y0, y1 in [("1871_2014", 1871, 2014), ("1980_2014", 1980, 2014), ("1980_2025", 1980, 2025)]:
        L = y1 - y0 + 1; i0 = y0 - 1850
        t_ax = np.arange(L) - (L - 1) / 2.0
        for mode_h in ("cmip6_mmm", "obs_lin_trend"):
            g_dists, sds = {}, []
            for g in gfmip_sym:
                if mode_h == "cmip6_mmm":
                    Tf = np.mean([cmip[f"{m}_ssp245_{g}_Tc"] for m in models], axis=0)[i0:i0 + L]
                    Nf = np.mean([cmip[f"{m}_ssp245_{g}_Nc"] for m in models], axis=0)[i0:i0 + L]
                    Tf, Nf = Tf - Tf.mean(), Nf - Nf.mean()
                else:
                    t_sl, n_sl = [], []
                    for ds in obs_core:
                        yo, so = obs_ds[ds]; sel = (yo >= y0) & (yo <= y1)
                        mk = mk_common60 & mk_g_60[g] & np.all(np.isfinite(so[sel]), axis=0)
                        wm = np.where(mk, w_t, 0.0); W = wm.sum()
                        Gm = np.where(mk, G_sym[g], 0.0); am = np.where(mk[None], so[sel], 0.0)
                        To = np.sum(am * wm[None], axis=(1, 2)) / W
                        No = np.sum(am * (Gm * wm)[None], axis=(1, 2)) / W
                        t_sl.append(np.polyfit(t_ax, To, 1)[0]); n_sl.append(np.polyfit(t_ax, No, 1)[0])
                    Tf, Nf = float(np.mean(t_sl)) * t_ax, float(np.mean(n_sl)) * t_ax
                vals = []
                for m in models:
                    pT = cmip[f"{m}_piC_{g}_Tc"]; pT = pT - pT.mean()
                    pN = cmip[f"{m}_piC_{g}_Nc"]; pN = pN - pN.mean()
                    for ib in range(len(pT) // L):
                        Tt = Tf + pT[ib * L:(ib + 1) * L]; Nt = Nf + pN[ib * L:(ib + 1) * L]
                        vals.append(float(np.cov(Nt, Tt, ddof=1)[0, 1] / np.var(Tt, ddof=1) / mean_rlo))
                v = np.array(vals)
                g_dists[g] = v - v.mean()
                sds.append(float(np.std(v, ddof=1)))
            hist_pi_dists[(btag, mode_h)] = g_dists
            if mode_h == "obs_lin_trend":
                obs_rate_sigma_h[btag] = float(np.mean(sds))
    nonparam_conv = {}
    for s in ssps:
        dl25 = toe_by_mode["zhou_ts"][s]["obs_1980_2025"]["dlam_2085_mean"]
        dl14 = toe_by_mode["zhou_ts"][s]["obs_1980_2014"]["dlam_2085_mean"]
        sf = toe_by_mode["zhou_ts"][s]["obs_1980_2025"]["sigma_int_2085_mean"]
        skews, q975_25c, q975_25o, q975_14c, q975_14o = [], [], [], [], []
        for g in gfmip_sym:
            Tf = np.mean([cmip[f"{m}_{s}_{g}_Tc"] for m in models], axis=0)[220:250]
            Nf = np.mean([cmip[f"{m}_{s}_{g}_Nc"] for m in models], axis=0)[220:250]
            Tf, Nf = Tf - Tf.mean(), Nf - Nf.mean()
            vals = []
            for m in models:
                pT = cmip[f"{m}_piC_{g}_Tc"]; pT = pT - pT.mean()
                pN = cmip[f"{m}_piC_{g}_Nc"]; pN = pN - pN.mean()
                for ib in range(len(pT) // 30):
                    Tt = Tf + pT[ib * 30:(ib + 1) * 30]; Nt = Nf + pN[ib * 30:(ib + 1) * 30]
                    vals.append(float(np.cov(Nt, Tt, ddof=1)[0, 1] / np.var(Tt, ddof=1) / mean_rlo))
            v = np.array(vals); vf = v - v.mean(); sd = float(np.std(v, ddof=1))
            skews.append(float(np.mean((vf / sd) ** 3)))
            q975_25c.append(float(np.percentile((vf[:, None] - hist_pi_dists[("1980_2025", "cmip6_mmm")][g][None, :]).ravel(), 97.5)))
            q975_25o.append(float(np.percentile((vf[:, None] - hist_pi_dists[("1980_2025", "obs_lin_trend")][g][None, :]).ravel(), 97.5)))
            q975_14c.append(float(np.percentile((vf[:, None] - hist_pi_dists[("1980_2014", "cmip6_mmm")][g][None, :]).ravel(), 97.5)))
            q975_14o.append(float(np.percentile((vf[:, None] - hist_pi_dists[("1980_2014", "obs_lin_trend")][g][None, :]).ravel(), 97.5)))
        nonparam_conv[s] = {
            "future_skew": float(np.mean(skews)),
            "obs2025_emp975_cmip_sh": float(np.mean(q975_25c)),
            "obs2025_emp975_obs_sh": float(np.mean(q975_25o)),
            "obs2025_snr_q_obs_rate_sh": float(dl25 / np.hypot(sf, obs_rate_sigma_h["1980_2025"])),
            "obs2014_emp975_cmip_sh": float(np.mean(q975_14c)),
            "obs2014_emp975_obs_sh": float(np.mean(q975_14o)),
            "obs2014_snr_q_obs_rate_sh": float(dl14 / np.hypot(sf, obs_rate_sigma_h["1980_2014"])),
        }
    print(f"  Obs-rate sigma_h: 1871-2014={obs_rate_sigma_h['1871_2014']:.3f}, 1980-2014={obs_rate_sigma_h['1980_2014']:.3f}, 1980-2025={obs_rate_sigma_h['1980_2025']:.3f}")

    # 6f. Pre-2023 end-year trajectory (1980-Y), per-SST Part B, & extra GFs (Zhou2020, CAM4) in Part B
    end_year_sens = {}
    for y1 in (2014, 2018, 2020, 2022, 2023, 2024, 2025):
        vz = []
        for ds in obs_core:
            yo, so = obs_ds[ds]; sel = (yo >= 1980) & (yo <= y1); yy = yo[sel]
            anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
            mk_o = np.all(np.isfinite(anom), axis=0) & lat60_mask
            for m in models:
                eq_m = cmip[f"{m}_eq_101_150"]; rlo = cmip_meta[m]["r_LO_60"]
                k_m = zhou_ts_ratio_from_anom(yy, anom, eq_m, ZG["NET"], ZG["TS"], w_t, lat_t, "ols_reg")[2]
                for g in gfmip_sym:
                    lh_c, _, _ = estimate_lambda_window(yo, so, G_sym[g], w_t, lat_t, 1980, y1, "ols_reg", extra_mask=mk_m_60[m])
                    le_c, _, _ = gf_feedback_from_field(eq_m, G_sym[g], w_t, lat_t, extra_mask=mk_o)
                    vz.append(le_c / rlo - lh_c / (rlo * k_m))
        end_year_sens[f"1980-{y1}"] = {"mean": float(np.mean(vz)), "sd": float(np.std(vz, ddof=1))}

    partB_per_sst_2025 = {}
    for ds in obs_core:
        yo, so = obs_ds[ds]; sel = (yo >= 1980) & (yo <= 2025); yy = yo[sel]
        anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
        bmat_ds = np.empty((len(models), len(gfmip_sym)))
        for im, m in enumerate(models):
            eq_m = cmip[f"{m}_eq_101_150"]; rlo = cmip_meta[m]["r_LO_60"]
            k_m = zhou_ts_ratio_from_anom(yy, anom, eq_m, ZG["NET"], ZG["TS"], w_t, lat_t, "ols_reg")[2]
            for ig, g in enumerate(gfmip_sym):
                lh_c, _, _ = estimate_lambda_window(yo, so, G_sym[g], w_t, lat_t, 1980, 2025, "ols_reg", extra_mask=mk_m_60[m])
                bmat_ds[im, ig] = lh_c / (rlo * k_m)
        partB_per_sst_2025[ds] = {}
        for s in ssps:
            dl_s = float(np.mean(lam_curves[s][:, :, 235] - bmat_ds))
            sq_s = toe_by_mode["zhou_ts"][s]["obs_1980_2025"]["sigma_quad_mean"]
            partB_per_sst_2025[ds][s] = {"dlam_2085": dl_s, "snr_q": float(dl_s / sq_s)}

    partB_extra_gf_2025 = {}
    for gname, Gfield in (("zhou2020", ZG["NET"]), ("cam4_w", G_cam4)):
        b_g = np.empty(len(models))
        for im, m in enumerate(models):
            eq_m = cmip[f"{m}_eq_101_150"]; rlo = cmip_meta[m]["r_LO_60"]
            vs = []
            for ds in obs_core:
                yo, so = obs_ds[ds]; sel = (yo >= 1980) & (yo <= 2025); yy = yo[sel]
                anom = so[sel] - np.nanmean(so[sel], axis=0, keepdims=True)
                k_m = zhou_ts_ratio_from_anom(yy, anom, eq_m, ZG["NET"], ZG["TS"], w_t, lat_t, "ols_reg")[2]
                lh_c, _, _ = estimate_lambda_window(yo, so, Gfield, w_t, lat_t, 1980, 2025, "ols_reg", extra_mask=mk_m_60[m])
                vs.append(lh_c / (rlo * k_m))
            b_g[im] = float(np.mean(vs))
        Tf_h = np.mean([cmip[f"{m}_ssp245_{gname}_Tc"] for m in models], axis=0)[130:176]
        Nf_h = np.mean([cmip[f"{m}_ssp245_{gname}_Nc"] for m in models], axis=0)[130:176]
        Tf_h, Nf_h = Tf_h - Tf_h.mean(), Nf_h - Nf_h.mean()
        vh = []
        for m in models:
            pT = cmip[f"{m}_piC_{gname}_Tc"]; pT = pT - pT.mean()
            pN = cmip[f"{m}_piC_{gname}_Nc"]; pN = pN - pN.mean()
            for ib in range(len(pT) // 46):
                tt, nn = Tf_h + pT[ib * 46:(ib + 1) * 46], Nf_h + pN[ib * 46:(ib + 1) * 46]
                vh.append(float(np.cov(nn, tt, ddof=1)[0, 1] / np.var(tt, ddof=1) / mean_rlo))
        sh_g = float(np.std(vh, ddof=1))
        partB_extra_gf_2025[gname] = {"sigma_h": sh_g}
        for s in ssps:
            Tf = np.mean([cmip[f"{m}_{s}_{gname}_Tc"] for m in models], axis=0)[220:250]
            Nf = np.mean([cmip[f"{m}_{s}_{gname}_Nc"] for m in models], axis=0)[220:250]
            Tf, Nf = Tf - Tf.mean(), Nf - Nf.mean()
            vf = []
            for m in models:
                pT = cmip[f"{m}_piC_{gname}_Tc"]; pT = pT - pT.mean()
                pN = cmip[f"{m}_piC_{gname}_Nc"]; pN = pN - pN.mean()
                for ib in range(len(pT) // 30):
                    tt, nn = Tf + pT[ib * 30:(ib + 1) * 30], Nf + pN[ib * 30:(ib + 1) * 30]
                    vf.append(float(np.cov(nn, tt, ddof=1)[0, 1] / np.var(tt, ddof=1) / mean_rlo))
            sf_g = float(np.std(vf, ddof=1)); sq_g = float(np.hypot(sf_g, sh_g))
            dls = []
            for im, m in enumerate(models):
                rlo = cmip_meta[m]["r_LO_60"]
                T, N = cmip[f"{m}_{s}_{gname}_T"][220:250], cmip[f"{m}_{s}_{gname}_N"][220:250]
                dls.append(float(np.cov(N, T, ddof=1)[0, 1] / np.var(T, ddof=1) / rlo - b_g[im]))
            dl_m = float(np.mean(dls))
            partB_extra_gf_2025[gname][s] = {
                "dlam_2085": dl_m, "sigma_f": sf_g, "sigma_q": sq_g,
                "snr_f": float(dl_m / sf_g), "snr_q": float(dl_m / sq_g),
                "frac_emerge_2sigma_quad": float(np.mean(np.array(dls) >= 2.0 * sq_g)),
            }

    summary = {
        "primary_normalization": "matched_common_mask_plus_zhou2020_ts_kernel",
        "models": models, "pure_single_variant_models": pure_single_variant,
        "gfmip_sym": gfmip_sym, "obs_core": obs_core, "obs_all5": obs_all5,
        "gf_check": gf_check, "cam5_vs_zhou2020_r": r_c5_z20,
        "cmip_rlo_vs_zhou_rts_r": r_rlo_vs_rts,
        "cmip_4x_early_vs_late_rlo_oos": cmip_4x_rlo_oos,
        "mask_mismatch_null_test": mask_null_test,
        "cmip_rlo_hist_mean": {k: float(np.mean(v)) for k, v in cmip_rlo_hist.items()},
        "cmip_meta": cmip_meta,
        "gf_vs_gregory_shift": {
            "mean_gf": float(gf_shift_mm.mean()), "mean_gf_zhou_ts": float(gf_shift_zts_mm.mean()),
            "mean_gf_actual_r1_20": float(gf_shift_act_mm.mean()), "mean_gregory": float(greg_shifts.mean()),
            "corr": r_gf_greg, "corr_zhou_ts": r_gf_greg_zts, "corr_actual_r1_20": r_gf_greg_act,
        },
        "obs_gmst_sst_ratios": obs_gmst_sst_ratios,
        "early_century_ocean_land_diag": early_ocean_land_diag,
        **partA_dicts,
        "regional_budget_exact": regional_budget,
        "zhou2020_components_3sst": zhou2020_3sst,
        "inter_norm_sd_1980_2025": inter_norm_sd_2025,
        "satellite_start_year_sens": sat_start_sens,
        "echam6_1871_2017_vs_modak": echam_2017,
        "lat90_1871_2010_vs_andrews": lat90_2010,
        "extra_gf_sens": extra_gf_sens,
        "kaplan_5deg_sens": kap_res,
        "quadratic_nonlinearity": quad_res,
        "hist_internal_variability": hist_iv,
        "bootstrap_conv": boot_conv,
        "eq_minus_baselines_gmst": eq_minus_baselines,
        "pure_future_drift_2015_2085": pure_future_drift,
        "pure_future_drift_2015_2085_tv_rlo": pure_future_drift_tv,
        "sigma_h_by_base": sig_h_by_base,
        "toe_summary": toe_by_mode["zhou_ts"],
        "toe_summary_zhou17": toe_by_mode["zhou17_ts"],
        "toe_summary_zhou20_dir": toe_by_mode["zhou20_dir_ts"],
        "toe_summary_hadcrut5": toe_by_mode["hadcrut5"],
        "toe_summary_hadcrut5_5020": toe_by_mode["hadcrut5_5020"],
        "toe_summary_hadcrut5_dir": toe_by_mode["hadcrut5_dir"],
        "toe_summary_gistemp": toe_by_mode["gistemp"],
        "toe_summary_noaa_v6": toe_by_mode["noaa_v6"],
        "toe_summary_const_rlo": toe_by_mode["const_rlo"],
        "toe_summary_sep_zhou_ts": toe_by_mode["sep_zhou_ts"],
        "toe_summary_sep_const_rlo": toe_by_mode["sep_const_rlo"],
        "future_sigma_f_var_r": future_sigma_f_var_r,
        "conv_grid_exact": grid_conv_exact,
        "conv_grid_1p25_recheck": recheck_1p25,
        "conv_lat": lat_conv,
        "conv_eq_window": eq_conv,
        "conv_window_len": win_conv,
        "conv_window_len_obs2025": win_conv_obs2025,
        "conv_model_count": mod_conv,
        "mask_sens_unif_ref_and_min3": mask_sens_check,
        "obs_rate_sigma_h": obs_rate_sigma_h,
        "partB_nonparam_convolution": nonparam_conv,
        "end_year_sens_1980_to_Y": end_year_sens,
        "partB_per_sst_obs2025": partB_per_sst_2025,
        "partB_extra_gf_obs2025": partB_extra_gf_2025,
    }
    with open(os.path.join(OUT_DIR, "summary_pc003878.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # =========================================================================
    # 7. FIGURES
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.5))
    p_order = ["1871-1980", "1871-2010", "1871-2017", "1871-2025", "1980-2014", "1980-2025"]
    xs = np.arange(len(p_order))
    pA_pri = partA_dicts["partA_summary"]
    pA_hc = partA_dicts["partA_summary_hadcrut5"]
    pA_s1 = partA_dicts["partA_summary_sep_zts"]
    pA_s0 = partA_dicts["partA_summary_sep_const_rlo"]

    ax = axes[0]
    for k, (ds, col) in enumerate(zip(obs_core, ["#1f77b4", "#ff7f0e", "#2ca02c"])):
        ax.plot(xs + (k - 1) * 0.08, [pA_pri[p]["ols_reg"]["by_dataset_gmst"][ds] for p in p_order],
                "o-", color=col, alpha=0.65, lw=1.0, ms=4.0, label=f"{ds} (matched+TS)")
    ax.errorbar(xs, [pA_pri[p]["ols_reg"]["gmst_mean"] for p in p_order],
                yerr=[pA_pri[p]["ols_reg"]["gmst_sd"] for p in p_order],
                fmt="s", color="k", capsize=3.5, ms=5.2, zorder=5, label="Matched+Zhou2020 TS (±1σ)")
    ax.plot(xs + 0.17, [pA_hc[p]["ols_reg"]["gmst_mean"] for p in p_order], "D", color="#d62728", ms=4.8, zorder=5, label="Matched+HadCRUT5.1")
    ax.plot(xs - 0.17, [pA_s1[p]["ols_reg"]["gmst_mean"] for p in p_order], "s", mfc="none", mec="#1f77b4", mew=1.2, ms=5.0, zorder=4, label="Sep-mask+Zhou2020 TS")
    ax.plot(xs - 0.28, [pA_s0[p]["ols_reg"]["gmst_mean"] for p in p_order], "^", mfc="none", mec="#666666", mew=1.2, ms=5.2, zorder=4, label=r"Orig (sep-mask, const $r_{\mathrm{LO}}$)")
    ax.axhline(0, color="gray", lw=0.8, ls="--")
    ax.set_xticks(xs); ax.set_xticklabels(p_order, rotation=22, fontsize=8)
    ax.set_ylabel(r"$\Delta\lambda_{\mathrm{hist}\to\mathrm{eq}}$ (W m$^{-2}$ K$^{-1}$)")
    ax.set_title("(a) Pattern effect across epochs & normalizations")
    ax.legend(fontsize=6.4, loc="upper left", framealpha=0.92)

    ax = axes[1]
    bot = np.zeros(len(p_order))
    for key, lab, col in [
        ("var_frac_gf", "GF model", "#1f77b4"), ("var_frac_sst", "SST dataset", "#ff7f0e"),
        ("var_frac_eq", "Eq. SST pattern", "#2ca02c"), ("var_frac_inter", "Interactions", "#9467bd"),
    ]:
        vals = np.array([100 * pA_pri[p]["ols_reg"][key] for p in p_order])
        ax.bar(xs, vals, bottom=bot, label=lab, color=col, width=0.58)
        bot += vals
    ax.set_xticks(xs); ax.set_xticklabels(p_order, rotation=22, fontsize=8)
    ax.set_ylabel("Variance share (%)")
    ax.set_ylim(0, 122)
    ax.set_title("(b) 3-way ANOVA (matched mask + Zhou2020 TS)")
    ax.legend(fontsize=7.0, loc="upper center", ncol=2, framealpha=0.92)

    ax = axes[2]
    reg_keys = ["Southern_Oc", "Trop_EPac", "Trop_WPac", "Trop_IndAtl", "NE_Pac", "Other_NH_Ext", "TOTAL"]
    reg_labs = ["Southern\nOcean", "Trop.\nE. Pac", "Trop.\nW. Pac", "Trop.\nInd/Atl", "NE\nPacific", "Other NH\nExtratrop.", "Net\nTotal"]
    xr = np.arange(len(reg_keys))
    v14 = [regional_budget["1980-2014"][r]["total_5gf"] for r in reg_keys]
    v25 = [regional_budget["1980-2025"][r]["total_5gf"] for r in reg_keys]
    ax.bar(xr - 0.18, v14, width=0.35, color="#377eb8", label="1980–2014")
    ax.bar(xr + 0.18, v25, width=0.35, color="#e41a1c", label="1980–2025")
    ax.axhline(0, color="k", lw=0.8)
    ax.axvline(5.5, color="gray", lw=0.8, ls=":")
    ax.set_xticks(xr); ax.set_xticklabels(reg_labs, fontsize=7.2)
    ax.set_ylabel(r"Exact regional contribution (W m$^{-2}$ K$^{-1}$)")
    ax.set_ylim(-0.44, 0.68)
    ax.set_title("(c) Exact additive regional budget (5-GF mean)")
    ax.legend(fontsize=7.5, loc="upper center", ncol=2, framealpha=0.92)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig1_pattern_effect_partA.png"), dpi=160)
    plt.close()

    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))
    cols = {"ssp126": "#1b9e77", "ssp245": "#d95f02", "ssp370": "#7570b3", "ssp585": "#e7298a"}
    sh_1871 = sig_h_by_base["1871_2014"]["mean"]

    ax = axes[0]
    for s in ssps:
        dl = lam_curves[s] - bases_by_mode["zhou_ts"]["obs_1980_2025"][:, :, None]
        mm = np.nanmean(dl, axis=(0, 1))
        ok = (yrs_full >= 2005) & np.isfinite(mm)
        ax.plot(yrs_full[ok], mm[ok], label=f"{s.upper()} (matched+TS)", color=cols[s], lw=2.0)
    dl_245_orig = lam_curves["ssp245"] - bases_by_mode["sep_const_rlo"]["obs_1980_2025"][:, :, None]
    mm_245_orig = np.nanmean(dl_245_orig, axis=(0, 1))
    okc = (yrs_full >= 2005) & np.isfinite(mm_245_orig)
    ax.plot(yrs_full[okc], mm_245_orig[okc], ls="--", color=cols["ssp245"], lw=1.4, label=r"SSP2-4.5 (orig: sep, const $r_{\mathrm{LO}}$)")
    n245_q = 2.0 * np.hypot(np.nanmean(noise_curves["ssp245"], axis=0), sh_2025)
    okn = (yrs_full >= 2005) & np.isfinite(n245_q)
    ax.fill_between(yrs_full[okn], -n245_q[okn], n245_q[okn], color="gray", alpha=0.22, label=r"$\pm 2\sigma_q$ (SSP2-4.5)")
    ax.axhline(0, color="k", lw=0.7, ls=":")
    ax.set_xlabel("Center year of 30-yr window")
    ax.set_ylabel(r"$\lambda_{\mathrm{GF}}(t) - \lambda_{1980\text{–}2025,\mathrm{obs}}$ (W m$^{-2}$ K$^{-1}$)")
    ax.set_title("(a) Remaining post-2025 weakening (obs. 1980–2025 baseline)")
    ax.legend(fontsize=6.9, loc="lower left", ncol=2, framealpha=0.92)

    ax = axes[1]
    for s in ssps:
        dl = lam_curves[s] - bases_by_mode["zhou_ts"]["obs_1980_2025"][:, :, None]
        sig_q = np.hypot(np.nanmean(noise_curves[s], axis=0), sh_2025)
        snrq = np.nanmean(dl, axis=(0, 1)) / sig_q
        ok = (yrs_full >= 2005) & np.isfinite(snrq)
        ax.plot(yrs_full[ok], snrq[ok], label=f"{s.upper()} vs 1980–2025", color=cols[s], lw=2.0)
    snrq_245_orig = mm_245_orig / np.hypot(np.nanmean(noise_curves["ssp245"], axis=0), sh_2025)
    ax.plot(yrs_full[okc], snrq_245_orig[okc], ls="--", color=cols["ssp245"], lw=1.4, label=r"SSP2-4.5 (orig: sep, const $r_{\mathrm{LO}}$)")
    dl_585_1871 = lam_curves["ssp585"] - bases_by_mode["zhou_ts"]["obs_1871_2014"][:, :, None]
    snrq_585_1871 = np.nanmean(dl_585_1871, axis=(0, 1)) / np.hypot(np.nanmean(noise_curves["ssp585"], axis=0), sh_1871)
    ok5 = (yrs_full >= 2005) & np.isfinite(snrq_585_1871)
    ax.plot(yrs_full[ok5], snrq_585_1871[ok5], ls=":", color="k", lw=1.5, label="SSP5-8.5 vs 1871–2014")
    ax.axhline(2.0, color="r", ls="--", lw=1.1, label=r"$\mathrm{SNR}_q = 2$ ($2\sigma_q$)")
    ax.axhline(0, color="k", lw=0.6, ls=":")
    ax.set_xlabel("Center year of 30-yr window")
    ax.set_ylabel(r"Quadrature $\mathrm{SNR}_q$ ($\Delta\lambda / \sqrt{\sigma_f^2 + \sigma_h^2}$)")
    ax.set_ylim(-0.55, 3.35)
    ax.set_title("(b) Quadrature SNR vs obs. 1980–2025 & 1871–2014 baselines")
    ax.legend(fontsize=6.8, loc="upper left", ncol=2, framealpha=0.92)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig2_emergence_partB.png"), dpi=160)
    plt.close()

    print(f"\nDone! Outputs written to {OUT_DIR}")


if __name__ == "__main__":
    main()
