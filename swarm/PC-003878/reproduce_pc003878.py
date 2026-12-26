#!/usr/bin/env python3
"""
PC-003878 Standalone Reproducible Analysis
===========================================
Change in global radiative feedback from historical to equilibrium sea-surface warming
patterns (Delta-lambda) and Time of Emergence (ToE) by 2100 under SSP1-2.6, SSP2-4.5,
SSP3-7.0, and SSP5-8.5.

Inputs:  submission/PC-003878/data/  (compact offline bundle)
Outputs: submission/PC-003878/results/{summary_pc003878.json, partA_full_grid.csv,
         toe_per_gf.csv, fig1_pattern_effect_partA.png, fig2_emergence_partB.png}

Sign convention: net downward TOA flux anomaly N = F + lambda * T (lambda < 0 for stability).
Hence Delta-lambda = lambda_eq - lambda_hist > 0 means weaker radiative restoring (more amplifying).
"""
import os, json, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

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
            np.minimum(tl[:, 1:2], (sl[:, 1] + sh)[None, :]) - np.maximum(tl[:, 0:1], (sl[:, 0] + sh)[None, :]),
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


def gf_series(anom_3d, G, w, lat, lat_lim=60.0):
    mask = np.isfinite(G) & np.all(np.isfinite(anom_3d), axis=0) & (np.abs(lat)[:, None] <= lat_lim)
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


def gf_feedback_from_field(d_2d, G, w, lat, lat_lim=60.0):
    mask = np.isfinite(G) & np.isfinite(d_2d) & (np.abs(lat)[:, None] <= lat_lim)
    wm = np.where(mask, w, 0.0)
    dm = np.where(mask, d_2d, 0.0)
    Gm = np.where(mask, G, 0.0)
    dT = np.sum(dm * wm) / wm.sum()
    dN = np.sum(Gm * dm * wm) / wm.sum()
    return float(dN / dT), float(dT), float(dN)


def estimate_lambda_window(yrs, sst_3d, G, w, lat, y0, y1, method="ols_reg", lat_lim=60.0):
    sel = (yrs >= y0) & (yrs <= y1)
    yy = yrs[sel]
    sub = sst_3d[sel]
    anom = sub - np.nanmean(sub, axis=0, keepdims=True)
    T_t, N_t, _, _ = gf_series(anom, G, w, lat, lat_lim=lat_lim)
    if method == "ols_reg":
        lam = np.cov(N_t, T_t, ddof=1)[0, 1] / np.var(T_t, ddof=1)
    elif method == "trend":
        tt = yy - yy.mean()
        d = np.dot(tt, tt)
        lam = (np.dot(tt, N_t) / d) / (np.dot(tt, T_t) / d)
    elif method == "diff15":
        n = len(yy)
        n0 = min(30, max(5, n // 3))
        n1 = min(15, max(5, n // 3))
        lam = (N_t[-n1:].mean() - N_t[:n0].mean()) / (T_t[-n1:].mean() - T_t[:n0].mean())
    else:
        raise ValueError(method)
    return float(lam), T_t, N_t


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


def main():
    gf = np.load(os.path.join(DATA_DIR, "gf_native.npz"))
    obs = np.load(os.path.join(DATA_DIR, "obs_sst_compact.npz"))
    cmip = np.load(os.path.join(DATA_DIR, "cmip6_compact.npz"), allow_pickle=True)
    zelinka = json.load(open(os.path.join(DATA_DIR, "cmip56_ecs.json")))["CMIP6"]
    grid_conv_exact = json.load(open(os.path.join(DATA_DIR, "grid_conv_exact_from_1p25.json")))
    obs_hi = np.load(os.path.join(DATA_DIR, "obs_1p25_1980_2025.npz"))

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
    ZG = {c: conservative_regrid(gf["zhou2020_lat"], gf["zhou2020_lon"], gf[f"zhou2020_{c}_G"], lat_t, lon_t)
          for c in ["NET", "PL", "LR", "WV", "CLD", "SWCLD", "LWCLD", "ALB", "TS"]}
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
        wm = np.where(mk, w_t, 0.0); W = wm.sum()
        lu = float(np.sum(np.where(mk, G, 0.0) * wm) / W)
        lw = float(np.sum(np.where(mk, Gw, 0.0) * wm) / W)
        lc = float(np.sum(np.where(mk, Gc, 0.0) * wm) / W)
        int_gl = float(np.sum(np.where(np.isfinite(G), G, 0.0) * np.where(np.isfinite(G), w_t, 0.0)))
        gf_check[g] = {"lam_unif_60": lu, "int_globe": int_gl, "lam_warm_60": lw, "lam_cool_60": lc, "c2_mean": (lw - lc) / patch_amp[g], "dT_patch": patch_amp[g]}
        print(f"  {g:8s}: unif60={lu:+.3f}, int_globe={int_gl:+.3f}, warm={lw:+.3f}, cool={lc:+.3f}, (w-c)/dTp={(lw-lc)/patch_amp[g]:+.3f}")
    mc = np.isfinite(G_sym["cam5"]) & np.isfinite(ZG["NET"]) & (np.abs(lat_t)[:, None] <= 60)
    r_c5_z20 = float(np.corrcoef(G_sym["cam5"][mc], ZG["NET"][mc])[0, 1])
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

    # Cross-validation: GF(eq 101-150 - early 1-20)/r_LO vs Gregory(21-150 - 1-20)
    greg_shifts = np.array([cmip_meta[m]["lam_4x_shift_gregory"] for m in models])
    gf_shift_mat = np.empty((len(models), len(gfmip_sym)))
    for ig, g in enumerate(gfmip_sym):
        for im, m in enumerate(models):
            le, _, _ = gf_feedback_from_field(cmip[f"{m}_eq_101_150"], G_sym[g], w_t, lat_t)
            l1, _, _ = gf_feedback_from_field(cmip[f"{m}_eq_1_20"], G_sym[g], w_t, lat_t)
            gf_shift_mat[im, ig] = (le - l1) / cmip_meta[m]["r_LO_60"]
    gf_shift_mm = gf_shift_mat.mean(axis=1)
    r_gf_greg = float(np.corrcoef(gf_shift_mm, greg_shifts)[0, 1])
    print(f"  GF-mean(101-150 vs 1-20)={gf_shift_mm.mean():+.3f} vs Gregory(21-150 vs 1-20)={greg_shifts.mean():+.3f}, r={r_gf_greg:.3f}")

    # =========================================================================
    # 3. PART A: Historical-to-equilibrium Delta-lambda & ANOVA Decomposition
    # =========================================================================
    print("\n=== 3. PART A: HISTORICAL-TO-EQUILIBRIUM PATTERN EFFECT ===")
    periods = [(1871, 1980), (1871, 2010), (1871, 2017), (1871, 2025), (1891, 2022), (1980, 2014), (1980, 2022), (1980, 2025)]
    rows = []
    for y0, y1 in periods:
        ds_use = obs_all5 if (y0, y1) == (1891, 2022) else (["ersst_v5", "hadisst", "cobe2", "cobe1", "hadisst_oisstv2"] if (y0, y1) == (1980, 2022) else obs_core)
        for ds in ds_use:
            yo, so = obs_ds[ds]
            for meth in ["ols_reg", "trend", "diff15"]:
                for g in gfmip_sym:
                    lh, _, _ = estimate_lambda_window(yo, so, G_sym[g], w_t, lat_t, y0, y1, method=meth)
                    for m in models:
                        leq, _, _ = gf_feedback_from_field(cmip[f"{m}_eq_101_150"], G_sym[g], w_t, lat_t)
                        rlo = cmip_meta[m]["r_LO_60"]
                        rows.append({
                            "period": f"{y0}-{y1}", "dataset": ds, "method": meth, "gf": g, "eq_model": m,
                            "dlam_sst": leq - lh, "dlam_gmst": (leq - lh) / rlo,
                            "lam_eq_sst": leq, "lam_hist_sst": lh,
                            "single_variant": cmip_meta[m]["single_variant"],
                            "high_ecs": cmip_meta[m]["ECS_150"] >= 3.8,
                        })
    dfA = pd.DataFrame(rows)
    dfA.to_csv(os.path.join(OUT_DIR, "partA_full_grid.csv"), index=False)

    partA_summary = {}
    for per in [f"{a}-{b}" for a, b in periods]:
        partA_summary[per] = {}
        for meth in ["ols_reg", "trend", "diff15"]:
            sub = dfA[(dfA["period"] == per) & (dfA["method"] == meth)]
            y = sub["dlam_gmst"].values
            mu = float(y.mean())
            ss_tot = float(np.sum((y - mu) ** 2))
            ss_g = float(np.sum((sub.groupby("gf")["dlam_gmst"].transform("mean").values - mu) ** 2))
            ss_d = float(np.sum((sub.groupby("dataset")["dlam_gmst"].transform("mean").values - mu) ** 2))
            ss_e = float(np.sum((sub.groupby("eq_model")["dlam_gmst"].transform("mean").values - mu) ** 2))
            ss_i = max(0.0, ss_tot - ss_g - ss_d - ss_e)
            # Single-variant sensitivity
            sv = sub[sub["single_variant"]]["dlam_gmst"].mean()
            partA_summary[per][meth] = {
                "n": int(len(sub)),
                "gmst_mean": mu,
                "gmst_sd": float(np.std(y, ddof=1)),
                "gmst_p05": float(np.percentile(y, 5)),
                "gmst_p50": float(np.percentile(y, 50)),
                "gmst_p95": float(np.percentile(y, 95)),
                "sst_mean": float(sub["dlam_sst"].mean()),
                "sst_sd": float(sub["dlam_sst"].std(ddof=1)),
                "single_variant_10_mean": float(sv),
                "var_frac_gf": ss_g / ss_tot,
                "var_frac_sst": ss_d / ss_tot,
                "var_frac_eq": ss_e / ss_tot,
                "var_frac_inter": ss_i / ss_tot,
                "by_dataset_gmst": sub.groupby("dataset")["dlam_gmst"].mean().round(4).to_dict(),
                "by_gf_gmst": sub.groupby("gf")["dlam_gmst"].mean().round(4).to_dict(),
                "by_eq_gmst": sub.groupby("eq_model")["dlam_gmst"].mean().round(4).to_dict(),
            }
            if meth in ("ols_reg", "trend") and per in ("1871-1980", "1871-2010", "1871-2017", "1871-2025", "1891-2022", "1980-2014", "1980-2025"):
                s = partA_summary[per][meth]
                print(f"  {per} [{meth:7s}] GMST={s['gmst_mean']:+.3f}±{s['gmst_sd']:.3f} [{s['gmst_p05']:+.2f},{s['gmst_p95']:+.2f}] (10sv={sv:+.3f}) | GF={100*s['var_frac_gf']:.1f}% SST={100*s['var_frac_sst']:.1f}% EQ={100*s['var_frac_eq']:.1f}% INT={100*s['var_frac_inter']:.1f}%")

    # Extra Part A benchmarks:
    # (a) ECHAM6 1871-2017 across all 4 datasets incl. merged HadISST+OISSTv2 (vs Modak & Mauritsen 2023)
    echam_2017 = {}
    for ds in ["ersst_v5", "hadisst", "cobe2", "hadisst_oisstv2"]:
        lh, _, _ = estimate_lambda_window(obs_ds[ds][0], obs_ds[ds][1], G_sym["echam6"], w_t, lat_t, 1871, 2017, "ols_reg")
        vals = [(gf_feedback_from_field(cmip[f"{m}_eq_101_150"], G_sym["echam6"], w_t, lat_t)[0] - lh) / cmip_meta[m]["r_LO_60"] for m in models]
        echam_2017[ds] = {"mean": float(np.mean(vals)), "sd": float(np.std(vals, ddof=1))}
    # (b) 1871-2010 with ±90 deg (vs Andrews 2022)
    lat90_2010 = {}
    for ds in obs_core:
        vs = []
        for g in gfmip_sym:
            lh, _, _ = estimate_lambda_window(obs_ds[ds][0], obs_ds[ds][1], G_sym[g], w_t, lat_t, 1871, 2010, "ols_reg", lat_lim=90.0)
            for m in models:
                le, _, _ = gf_feedback_from_field(cmip[f"{m}_eq_101_150"], G_sym[g], w_t, lat_t, lat_lim=90.0)
                vs.append((le - lh) / cmip_meta[m]["r_LO_60"])
        lat90_2010[ds] = float(np.mean(vs))
    # (c) CAM4 (warming-only) & Zhou2020 (TS-GMST) & Kaplan (5 deg) sensitivity
    extra_gf_sens = {}
    eq_mean = np.nanmean(np.stack([cmip[f"{m}_eq_101_150"] for m in models], axis=0), axis=0)
    for per, y0, y1 in [("1871-2010", 1871, 2010), ("1871-2025", 1871, 2025), ("1980-2014", 1980, 2014), ("1980-2025", 1980, 2025)]:
        yo, so = obs_ds["ersst_v5"]
        lh_c4, _, _ = estimate_lambda_window(yo, so, G_cam4, w_t, lat_t, y0, y1, "ols_reg")
        le_c4, _, _ = gf_feedback_from_field(eq_mean, G_cam4, w_t, lat_t)
        # Zhou2020 TS-normalized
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
        extra_gf_sens[per] = {"cam4_warming_gmst": float((le_c4 - lh_c4) / mean_rlo), "zhou2020_ts_gmst": z_rec}
    # (d) Kaplan 5 deg (1871-2022 vs ERSSTv5 masked to Kaplan)
    ky, ks = obs["kaplan_years"], obs["kaplan_ann"]
    kl, kn = obs["kaplan_lat"], obs["kaplan_lon"]
    kw = cell_area_frac(kl, kn)
    kap_res = {}
    for per, y0, y1 in [("1871-2010", 1871, 2010), ("1871-2022", 1871, 2022), ("1980-2014", 1980, 2014)]:
        vs = []
        for g in gfmip_sym:
            Gk = conservative_regrid(gf[f"{g}_both_lat"], gf[f"{g}_both_lon"], gf[f"{g}_both_G"], kl, kn)
            lh, _, _ = estimate_lambda_window(ky, ks, Gk, kw, kl, y0, y1, "ols_reg")
            eq_k = conservative_regrid(lat_t, lon_t, eq_mean, kl, kn)
            le, _, _ = gf_feedback_from_field(eq_k, Gk, kw, kl)
            vs.append((le - lh) / mean_rlo)
        kap_res[per] = float(np.mean(vs))
    print(f"  ECHAM6 1871-2017 GMST: { {k: round(v['mean'],3) for k,v in echam_2017.items()} }")
    print(f"  ±90deg 1871-2010 GMST: { {k: round(v,3) for k,v in lat90_2010.items()} }")
    print(f"  Kaplan 5deg GMST: { {k: round(v,3) for k,v in kap_res.items()} }")

    # (e) Nonlinear diagonal quadratic diagnostic (ERSSTv5 + CanESM5 abrupt-4xCO2)
    quad_res = {}
    for per, y0, y1 in [("1871-2025", 1871, 2025), ("1980-2014", 1980, 2014), ("1980-2025", 1980, 2025)]:
        yo, so = obs_ds["ersst_v5"]
        sel = (yo >= y0) & (yo <= y1)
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
    # Helper: compute piControl noise sigma_int for window [i0, i0+L) on MM forced signal (common_oc mask!)
    def pic_noise_for_window(s, g, i0, L):
        # Multi-model mean forced signal on common_oc mask
        sT = np.mean([cmip[f"{m}_{s}_{g}_Tc"] for m in models], axis=0)
        sN = np.mean([cmip[f"{m}_{s}_{g}_Nc"] for m in models], axis=0)
        sig_T = sT[i0:i0 + L]
        sig_N = sN[i0:i0 + L]
        lams = []
        for m in models:
            pT = cmip[f"{m}_piC_{g}_Tc"]
            pN = cmip[f"{m}_piC_{g}_Nc"]
            nb = len(pT) // L
            for ib in range(nb):
                tw = sig_T + pT[ib * L:(ib + 1) * L]
                nw = sig_N + pN[ib * L:(ib + 1) * L]
                twc = tw - tw.mean(); nwc = nw - nw.mean()
                lams.append(np.dot(twc, nwc) / np.dot(twc, twc) / mean_rlo)
        return float(np.std(lams, ddof=1)), len(lams)

    hist_iv = {}
    for per, y0, y1 in [("1871-2010", 1871, 2010), ("1871-2017", 1871, 2017), ("1871-2025", 1871, 2025), ("1980-2014", 1980, 2014), ("1980-2025", 1980, 2025)]:
        sd_g = {}
        for g in gfmip_sym:
            sd, nb = pic_noise_for_window("ssp245", g, y0 - 1850, y1 - y0 + 1)
            sd_g[g] = sd
        hist_iv[per] = {"n_blocks": nb, "sd_mean_gf": float(np.mean(list(sd_g.values()))), "sd_by_gf": sd_g}
        print(f"  IV {per} (L={y1-y0+1}yr, n_blk={nb:3d}): mean={hist_iv[per]['sd_mean_gf']:.3f} | " + " ".join(f"{g}={v:.2f}" for g, v in sd_g.items()))

    # Moving-block bootstrap convergence (ERSSTv5, CAM5)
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
    # 5. PART B: Time of Emergence by 2100 across SSPs (overall + per-GF!)
    # =========================================================================
    print("\n=== 5. PART B: TIME OF EMERGENCE BY 2100 (years >= 2015) ===")
    W_MAIN = 30
    half = W_MAIN // 2
    lam_curves = {}
    noise_curves = {}
    ltoa_curves = {}
    dT_oc_curves = {}
    dT_gmst_curves = {}
    for s in ssps:
        lc = np.full((len(models), len(gfmip_sym), 251), np.nan)
        nc = np.full((len(gfmip_sym), 251), np.nan)
        ltoa = np.full((len(models), 251), np.nan)
        ocT = np.empty((len(models), 251))
        gmT = np.empty((len(models), 251))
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
            gmT[im] = Tf
            ocT[im] = cmip[f"{m}_{s}_ocT60"]
            ltoa[im] = rolling_ols_lambda(Tf, Nf - F_vec, W_MAIN)
            for ig, g in enumerate(gfmip_sym):
                lc[im, ig] = rolling_ols_lambda(cmip[f"{m}_{s}_{g}_T"], cmip[f"{m}_{s}_{g}_N"], W_MAIN) / rlo
        # Vectorized piControl noise curve (exact 140 non-overlapping 30-yr blocks)
        for ig, g in enumerate(gfmip_sym):
            sT = np.mean([cmip[f"{m}_{s}_{g}_Tc"] for m in models], axis=0)
            sN = np.mean([cmip[f"{m}_{s}_{g}_Nc"] for m in models], axis=0)
            pT_list, pN_list = [], []
            for m in models:
                pt = cmip[f"{m}_piC_{g}_Tc"]; pn = cmip[f"{m}_piC_{g}_Nc"]
                for ib in range(len(pt) // W_MAIN):
                    pT_list.append(pt[ib * W_MAIN:(ib + 1) * W_MAIN])
                    pN_list.append(pn[ib * W_MAIN:(ib + 1) * W_MAIN])
            pT = np.stack(pT_list, axis=0)
            pN = np.stack(pN_list, axis=0)
            for i in range(251 - W_MAIN + 1):
                tw = sT[i:i + W_MAIN][None, :] + pT
                nw = sN[i:i + W_MAIN][None, :] + pN
                twc = tw - tw.mean(axis=1, keepdims=True)
                nwc = nw - nw.mean(axis=1, keepdims=True)
                lams = np.sum(twc * nwc, axis=1) / np.sum(twc * twc, axis=1) / mean_rlo
                nc[ig, i + half] = np.std(lams, ddof=1)
        lam_curves[s] = lc
        noise_curves[s] = nc
        ltoa_curves[s] = ltoa
        dT_oc_curves[s] = ocT
        dT_gmst_curves[s] = gmT

    # Baselines (per K GMST)
    mod_unif = np.array([gf_check[g]["lam_unif_60"] for g in gfmip_sym])
    mod_hist_1871 = np.empty((len(models), len(gfmip_sym)))
    mod_hist_1980 = np.empty((len(models), len(gfmip_sym)))
    mod_eq = np.empty((len(models), len(gfmip_sym)))
    for ig, g in enumerate(gfmip_sym):
        for im, m in enumerate(models):
            rlo = cmip_meta[m]["r_LO_60"]
            T = cmip[f"{m}_ssp245_{g}_T"]; N = cmip[f"{m}_ssp245_{g}_N"]
            t1, n1 = T[21:165], N[21:165]  # 1871-2014
            t2, n2 = T[130:165], N[130:165]  # 1980-2014
            mod_hist_1871[im, ig] = (np.cov(n1, t1, ddof=1)[0, 1] / np.var(t1, ddof=1)) / rlo
            mod_hist_1980[im, ig] = (np.cov(n2, t2, ddof=1)[0, 1] / np.var(t2, ddof=1)) / rlo
            mod_eq[im, ig] = gf_feedback_from_field(cmip[f"{m}_eq_101_150"], G_sym[g], w_t, lat_t)[0] / rlo

    # Observed baselines (unif - hist) averaged over 3 core complete datasets
    obs_pe = {}
    for btag, y0, y1 in [("1871_2014", 1871, 2014), ("1980_2014", 1980, 2014), ("1980_2025", 1980, 2025)]:
        arr = []
        for ig, g in enumerate(gfmip_sym):
            vals = [(mod_unif[ig] - estimate_lambda_window(obs_ds[d][0], obs_ds[d][1], G_sym[g], w_t, lat_t, y0, y1, "ols_reg")[0]) / mean_rlo for d in obs_core]
            arr.append(float(np.mean(vals)))
        obs_pe[btag] = np.array(arr)
    obs_bases = {
        "model_1871_2014": mod_hist_1871,
        "model_1980_2014": mod_hist_1980,
        "obs_1871_2014": np.broadcast_to((mod_unif / mean_rlo - obs_pe["1871_2014"])[None, :], mod_eq.shape).copy(),
        "obs_1980_2014": np.broadcast_to((mod_unif / mean_rlo - obs_pe["1980_2014"])[None, :], mod_eq.shape).copy(),
        "obs_1980_2025": np.broadcast_to((mod_unif / mean_rlo - obs_pe["1980_2025"])[None, :], mod_eq.shape).copy(),
    }

    # Check obs vs model baseline offset
    obs_eq_1871 = float(np.mean(mod_eq - obs_bases["obs_1871_2014"]))
    obs_eq_1980 = float(np.mean(mod_eq - obs_bases["obs_1980_2014"]))
    obs_eq_2025 = float(np.mean(mod_eq - obs_bases["obs_1980_2025"]))
    print(f"  Eq - model(1871-2014)={float(np.mean(mod_eq-mod_hist_1871)):+.3f} vs Eq - obs(1871-2014)={obs_eq_1871:+.3f}")
    print(f"  Eq - model(1980-2014)={float(np.mean(mod_eq-mod_hist_1980)):+.3f} vs Eq - obs(1980-2014)={obs_eq_1980:+.3f} vs Eq - obs(1980-2025)={obs_eq_2025:+.3f}")

    # Summary + per-GF emergence table (strictly min_year=2015!)
    last_i = 235  # center year 2085 (window 2070-2099, or 2071-2100 -> 2085 = index 235)
    assert np.isfinite(noise_curves["ssp245"][0, last_i])
    toe_summary = {}
    per_gf_rows = []
    # Precompute historical baseline internal-variability noise (sigma_h) for quadrature SNR
    # Note: 1871-2014 (L=144 yr) shares identical 28-block piControl pool with 1871-2010/2017; compute exact L=144!
    sig_h_by_base = {}
    for btag, y0, y1 in [("1871_2014", 1871, 2014), ("1980_2014", 1980, 2014), ("1980_2025", 1980, 2025)]:
        sd_g = {g: pic_noise_for_window("ssp245", g, y0 - 1850, y1 - y0 + 1)[0] for g in gfmip_sym}
        sig_h_by_base[btag] = {"mean": float(np.mean(list(sd_g.values()))), "by_gf": sd_g}
        print(f"  Baseline sigma_h {btag}: mean={sig_h_by_base[btag]['mean']:.3f}")

    # Pure future 2015->2085 drift (lam_GF(2085) - lam_GF(2015), center years of 2000-2029 vs 2070-2099!)
    pure_future_drift = {}
    for s in ssps:
        pure_future_drift[s] = float(np.nanmean(lam_curves[s][:, :, 235] - lam_curves[s][:, :, 165]))
        print(f"  Pure future drift {s} (2085 minus 2015 center yr): {pure_future_drift[s]:+.3f} W m^-2 K_GMST^-1")

    for s in ssps:
        lc = lam_curves[s]; nc = noise_curves[s]; ltoa = ltoa_curves[s]
        toe_summary[s] = {}
        F_vec = erf_ssp[s].loc[1850:2100, "total"].values
        # Direct CMIP6 TOA shift (2070-2099 minus 1871-2014)
        toa_base = []
        cum_shift_gf = []
        for im, m in enumerate(models):
            pi_N = float(np.mean(cmip[f"{m}_piControl_rsdt_gm"] - cmip[f"{m}_piControl_rsut_gm"] - cmip[f"{m}_piControl_rlut_gm"]))
            pi_T = float(np.mean(cmip[f"{m}_piControl_tas_gm"]))
            Nh = (cmip[f"{m}_historical_rsdt_gm"] - cmip[f"{m}_historical_rsut_gm"] - cmip[f"{m}_historical_rlut_gm"]) - pi_N
            Th = cmip[f"{m}_historical_tas_gm"] - pi_T
            tb = np.cov(Nh[21:] - F_vec[21:165], Th[21:], ddof=1)[0, 1] / np.var(Th[21:], ddof=1)
            toa_base.append(tb)
            # Cumulative-from-PI check: N_GF(2071-2100)/T_GF(2071-2100) minus 1871-2014 OLS
            rlo = cmip_meta[m]["r_LO_60"]
            cs = []
            for ig, g in enumerate(gfmip_sym):
                Tc = cmip[f"{m}_{s}_{g}_T"]; Nc = cmip[f"{m}_{s}_{g}_N"]
                l_cum = Nc[221:].mean() / Tc[221:].mean() / rlo
                cs.append(l_cum - mod_hist_1871[im, ig])
            cum_shift_gf.append(np.mean(cs))
        toa_shift = float(np.nanmean(ltoa[:, last_i] - np.array(toa_base)))
        r_gf_toa = float(np.corrcoef(np.mean(lc[:, :, last_i] - mod_hist_1871, axis=1), ltoa[:, last_i] - np.array(toa_base))[0, 1])

        for bname, bmat in obs_bases.items():
            btag = "1871_2014" if "1871_2014" in bname else ("1980_2014" if "1980_2014" in bname else "1980_2025")
            sh_mean = sig_h_by_base[btag]["mean"]
            sh_vec = np.array([sig_h_by_base[btag]["by_gf"][g] for g in gfmip_sym])
            nc_quad = np.sqrt(nc**2 + sh_vec[:, None]**2)

            dl = lc - bmat[:, :, None]
            snr = dl / nc[None, :, :]
            snr_quad = dl / nc_quad[None, :, :]
            d2085 = dl[:, :, last_i]
            n2085 = nc[:, last_i][None, :]
            # FIXED: multiply Delta-lambda [W m^-2 K_GMST^-1] by dT_GMST [K_GMST], NOT dT_oc [K_SST]!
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
            # Per-GF stats (key check: does emergence survive the weakest GF?)
            for ig, g in enumerate(gfmip_sym):
                g_em2 = sum(time_of_emergence(yrs_full, snr[im, ig], 2.0, min_year=2015) is not None for im in range(len(models)))
                g_em2q = sum(time_of_emergence(yrs_full, snr_quad[im, ig], 2.0, min_year=2015) is not None for im in range(len(models)))
                g_t2 = [time_of_emergence(yrs_full, snr[im, ig], 2.0, min_year=2015) for im in range(len(models))]
                g_t2 = [x for x in g_t2 if x is not None]
                per_gf_rows.append({
                    "ssp": s, "baseline": bname, "gf": g,
                    "dlam_2085_mean": float(d2085[:, ig].mean()),
                    "dlam_2085_sd": float(d2085[:, ig].std(ddof=1)),
                    "sigma_int_2085": float(nc[ig, last_i]),
                    "sigma_h": float(sh_vec[ig]),
                    "snr_mm_2085": float(d2085[:, ig].mean() / nc[ig, last_i]),
                    "snr_quad_2085": float(d2085[:, ig].mean() / np.hypot(nc[ig, last_i], sh_vec[ig])),
                    "frac_emerge_2sig": g_em2 / len(models),
                    "frac_emerge_2sig_quad": g_em2q / len(models),
                    "toe_med_2sig": int(np.median(g_t2)) if g_t2 else None,
                    "dN_pat_2085": float(dN_pat[:, ig].mean()),
                })
            # Flux-space emergence vs sigma_obs = 0.50 and 0.35 W m-2 using dT_GMST!
            mm_dN = float(dN_pat.mean())
            mm_dl = float(d2085.mean())
            mm_n = float(nc[:, last_i].mean())
            mm_nq = float(np.hypot(mm_n, sh_mean))
            dN_mm_curve = np.nanmean(dl * dT_gmst_curves[s][:, None, :], axis=(0, 1))
            toe_f050 = time_of_emergence(yrs_full, dN_mm_curve / 0.50, 2.0, min_year=2015)
            toe_f035 = time_of_emergence(yrs_full, dN_mm_curve / 0.35, 2.0, min_year=2015)
            toe_summary[s][bname] = {
                "dlam_2085_mean": mm_dl,
                "dlam_2085_sd": float(d2085.std(ddof=1)),
                "pure_future_drift_2015_2085": pure_future_drift[s],
                "sigma_int_2085_mean": mm_n,
                "sigma_h_mean": sh_mean,
                "sigma_quad_mean": mm_nq,
                "snr_2085_mm": mm_dl / mm_n,
                "snr_2085_quad": mm_dl / mm_nq,
                "snr_2085_total_unc": mm_dl / float(np.sqrt(np.var(d2085, ddof=1) + mm_n**2)),
                "dN_pat_2085_mean": mm_dN,
                "dN_pat_2085_sd": float(dN_pat.std(ddof=1)),
                "dT_2085_gmst": float(dT_gmst_curves[s][:, last_i].mean()),
                "frac_emerge_2sigma": em2 / tot,
                "frac_emerge_2sigma_quad": em2q / tot,
                "frac_emerge_95pct_1sided": em16 / tot,
                "frac_emerge_2sigma_by2050": em2_2050 / tot,
                "toe_2sigma_median_among_emerging": int(np.median(toes_2)) if toes_2 else None,
                "toe_2sigma_iqr_among_emerging": [int(np.percentile(toes_2, 25)), int(np.percentile(toes_2, 75))] if toes_2 else None,
                "toe_2sigma_quad_median": int(np.median(toes_2q)) if toes_2q else None,
                "toe_flux_vs_0p50": toe_f050,
                "toe_flux_vs_0p35": toe_f035,
                "direct_toa_shift_2085_vs_hist": toa_shift,
                "corr_gf_vs_direct_toa": r_gf_toa,
                "cum_pi_shift_gf_mean": float(np.mean(cum_shift_gf)),
            }
            if bname in ("model_1871_2014", "obs_1871_2014", "obs_1980_2014", "obs_1980_2025"):
                r = toe_summary[s][bname]
                print(f"  {s} [{bname:15s}]: dlam={r['dlam_2085_mean']:+.3f}±{r['dlam_2085_sd']:.3f}, sig_f={r['sigma_int_2085_mean']:.3f}, sig_q={r['sigma_quad_mean']:.3f}, SNR_f={r['snr_2085_mm']:+.2f}, SNR_q={r['snr_2085_quad']:+.2f}, frac2σ={100*r['frac_emerge_2sigma']:5.1f}% (q:{100*r['frac_emerge_2sigma_quad']:5.1f}%), dN={r['dN_pat_2085_mean']:+.2f} W/m² (fT@0.5={r['toe_flux_vs_0p50']}, @0.35={r['toe_flux_vs_0p35']})")

    df_gf_toe = pd.DataFrame(per_gf_rows)
    df_gf_toe.to_csv(os.path.join(OUT_DIR, "toe_per_gf.csv"), index=False)

    print("\n--- Per-GF Emergence check at 2070-2099 (obs_1980_2014 & obs_1980_2025, SSP2-4.5 & SSP5-8.5) ---")
    sub_pg = df_gf_toe[(df_gf_toe["ssp"].isin(["ssp245", "ssp585"])) & (df_gf_toe["baseline"].isin(["obs_1980_2014", "obs_1980_2025"]))]
    for _, rw in sub_pg.iterrows():
        print(f"  {rw['ssp']} {rw['baseline']} {rw['gf']:8s}: dlam={rw['dlam_2085_mean']:+.3f}, sig={rw['sigma_int_2085']:.3f}, SNR={rw['snr_mm_2085']:+.2f}, frac2σ={100*rw['frac_emerge_2sig']:5.1f}%, ToE={rw['toe_med_2sig']}")

    # =========================================================================
    # 6. CONVERGENCE TABLES
    # =========================================================================
    print("\n=== 6. CONVERGENCE TABLES ===")
    # 6a. Spatial grid (exact 10/5/2.5/1.25 deg, plus independent recompute of 1980-2025 from bundled obs_1p25_1980_2025.npz!)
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
    print("  1.25deg recheck (1980-2025):", {k: round(v, 4) for k, v in recheck_1p25.items()}, "vs stored:", {k: round(grid_conv_exact[k]["1.25deg"]["1980_2025"], 4) for k in ["cobe2", "hadisst"]})

    # 6b. Latitude truncation (±50..±90 deg)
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
        print(f"  Lat ±{int(lim)}deg: 1871-2025={np.mean(v1):+.4f}, 1980-2025={np.mean(v2):+.4f}")

    # 6c. abrupt-4xCO2 equilibrium window
    eq_conv = {}
    for wtag in ["1_20", "21_50", "51_100", "101_150", "121_150"]:
        vs = []
        for m in models:
            for g in gfmip_sym:
                G = G_sym[g]; mk = np.isfinite(G) & (np.abs(lat_t)[:, None] <= 60)
                wm = np.where(mk, w_t, 0.0)
                lu = float(np.sum(np.where(mk, G, 0.0) * wm) / wm.sum())
                le, _, _ = gf_feedback_from_field(cmip[f"{m}_eq_{wtag}"], G, w_t, lat_t)
                vs.append((le - lu) / cmip_meta[m]["r_LO_60"])
        eq_conv[wtag] = {"eq_minus_unif_gmst": float(np.mean(vs)), "sd": float(np.std(vs, ddof=1))}
        print(f"  Eq window {wtag:7s}: {np.mean(vs):+.4f} ± {np.std(vs, ddof=1):.4f}")

    # 6d. Window length W convergence (15..60 yr) on SSP2-4.5 & SSP5-8.5
    win_conv = {}
    for s in ["ssp245", "ssp585"]:
        win_conv[s] = {}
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
            win_conv[s][f"W{Ww}"] = {"dlam_end": float(np.mean(dl_e)), "sigma_int": float(np.mean(sig_n)), "snr": float(np.mean(dl_e) / np.mean(sig_n)), "n_blocks": nb}
            print(f"  Win {s} W={Ww:2d}yr (n_blk={nb:3d}): dlam={np.mean(dl_e):+.3f}, sig={np.mean(sig_n):.3f}, SNR={np.mean(dl_e)/np.mean(sig_n):+.2f}")

    # 6e. Model count truncation
    mod_conv = {}
    for Nm in [5, 8, 11, len(models)]:
        sub = dfA[(dfA["period"] == "1871-2025") & (dfA["method"] == "ols_reg") & (dfA["eq_model"].isin(models[:Nm]))]
        mod_conv[f"N{Nm}"] = {"mean": float(sub["dlam_gmst"].mean()), "sd": float(sub["dlam_gmst"].std(ddof=1))}
        print(f"  Models N={Nm:2d}: 1871-2025 dlam_gmst={sub['dlam_gmst'].mean():+.4f} ± {sub['dlam_gmst'].std(ddof=1):.4f}")

    # Save summary JSON
    summary = {
        "models": models,
        "pure_single_variant_models": pure_single_variant,
        "gfmip_sym": gfmip_sym,
        "obs_core": obs_core,
        "obs_all5": obs_all5,
        "gf_check": gf_check,
        "cam5_vs_zhou2020_r": r_c5_z20,
        "cmip_meta": cmip_meta,
        "gf_vs_gregory_shift": {"mean_gf": float(gf_shift_mm.mean()), "mean_gregory": float(greg_shifts.mean()), "corr": r_gf_greg},
        "partA_summary": partA_summary,
        "echam6_1871_2017_vs_modak": echam_2017,
        "lat90_1871_2010_vs_andrews": lat90_2010,
        "extra_gf_sens": extra_gf_sens,
        "kaplan_5deg_sens": kap_res,
        "quadratic_nonlinearity": quad_res,
        "hist_internal_variability": hist_iv,
        "bootstrap_conv": boot_conv,
        "obs_pe_unif_minus_hist_gmst": {k: dict(zip(gfmip_sym, [float(x) for x in v])) for k, v in obs_pe.items()},
        "eq_minus_baselines_gmst": {"eq_minus_mod1871": float(np.mean(mod_eq - mod_hist_1871)), "eq_minus_obs1871": obs_eq_1871, "eq_minus_mod1980": float(np.mean(mod_eq - mod_hist_1980)), "eq_minus_obs1980": obs_eq_1980, "eq_minus_obs2025": obs_eq_2025},
        "pure_future_drift_2015_2085": pure_future_drift,
        "sigma_h_by_base": sig_h_by_base,
        "toe_summary": toe_summary,
        "conv_grid_exact": grid_conv_exact,
        "conv_grid_1p25_recheck": recheck_1p25,
        "conv_lat": lat_conv,
        "conv_eq_window": eq_conv,
        "conv_window_len": win_conv,
        "conv_model_count": mod_conv,
    }
    with open(os.path.join(OUT_DIR, "summary_pc003878.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # Figures
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
    p_order = ["1871-1980", "1871-2010", "1871-2017", "1871-2025", "1980-2014", "1980-2025"]
    xs = np.arange(len(p_order))
    ax = axes[0]
    for k, ds in enumerate(obs_core):
        ax.plot(xs + (k - 1) * 0.14, [partA_summary[p]["ols_reg"]["by_dataset_gmst"][ds] for p in p_order], "o-", label=ds, ms=5)
    means = [partA_summary[p]["ols_reg"]["gmst_mean"] for p in p_order]
    sds = [partA_summary[p]["ols_reg"]["gmst_sd"] for p in p_order]
    ax.errorbar(xs, means, yerr=sds, fmt="s", color="k", capsize=4, label="Mean ± 1σ")
    ax.axhline(0, color="gray", lw=0.8, ls="--")
    ax.set_xticks(xs); ax.set_xticklabels(p_order, rotation=20, fontsize=8)
    ax.set_ylabel(r"$\Delta\lambda_{\mathrm{hist}\to\mathrm{eq}}$ (W m$^{-2}$ K$^{-1}$)")
    ax.set_title("(a) Historical-to-equilibrium pattern effect (OLS reg.)")
    ax.legend(fontsize=7.5, loc="upper left")

    ax = axes[1]
    bot = np.zeros(len(p_order))
    for key, lab, col in [("var_frac_gf", "GF model", "#1f77b4"), ("var_frac_sst", "SST dataset", "#ff7f0e"), ("var_frac_eq", "Eq. SST pattern", "#2ca02c"), ("var_frac_inter", "Interactions", "#9467bd")]:
        vals = np.array([100 * partA_summary[p]["ols_reg"][key] for p in p_order])
        ax.bar(xs, vals, bottom=bot, label=lab, color=col, width=0.6)
        bot += vals
    ax.set_xticks(xs); ax.set_xticklabels(p_order, rotation=20, fontsize=8)
    ax.set_ylabel("Variance share (%)")
    ax.set_title("(b) ANOVA variance share (excl. internal var.)")
    ax.legend(fontsize=7.5, loc="upper right")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig1_pattern_effect_partA.png"), dpi=160)
    plt.close()

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
    cols = {"ssp126": "#1b9e77", "ssp245": "#d95f02", "ssp370": "#7570b3", "ssp585": "#e7298a"}
    ax = axes[0]
    for s in ssps:
        dl = lam_curves[s] - obs_bases["obs_1980_2014"][:, :, None]
        mm = np.nanmean(dl, axis=(0, 1))
        ok = (yrs_full >= 2005) & np.isfinite(mm)
        ax.plot(yrs_full[ok], mm[ok], label=s.upper(), color=cols[s], lw=2)
    n245 = 2.0 * np.nanmean(noise_curves["ssp245"], axis=0)
    okn = (yrs_full >= 2005) & np.isfinite(n245)
    ax.fill_between(yrs_full[okn], -n245[okn], n245[okn], color="gray", alpha=0.22, label=r"$\pm 2\sigma_{\mathrm{int}}$ (SSP2-4.5)")
    ax.axhline(0, color="k", lw=0.7, ls="--")
    ax.set_xlabel("Center year of 30-yr window")
    ax.set_ylabel(r"$\lambda_{\mathrm{GF}}(t) - \lambda_{1980\text{–}2014,\mathrm{obs}}$ (W m$^{-2}$ K$^{-1}$)")
    ax.set_title("(a) Weakening vs obs. 1980–2014 baseline")
    ax.legend(fontsize=7.5, loc="upper left")

    ax = axes[1]
    for s in ssps:
        dl = lam_curves[s] - obs_bases["obs_1871_2014"][:, :, None]
        snr = np.nanmean(dl, axis=(0, 1)) / np.nanmean(noise_curves[s], axis=0)
        ok = (yrs_full >= 2005) & np.isfinite(snr)
        ax.plot(yrs_full[ok], snr[ok], label=s.upper(), color=cols[s], lw=2)
    ax.axhline(2.0, color="r", ls="--", lw=1, label=r"SNR = 2 ($2\sigma_{\mathrm{int}}$)")
    ax.axhline(0, color="k", lw=0.7, ls=":")
    ax.set_xlabel("Center year of 30-yr window")
    ax.set_ylabel(r"Multi-model mean SNR ($\Delta\lambda / \sigma_{\mathrm{int}}$)")
    ax.set_title("(b) SNR vs obs. 1871–2014 century baseline")
    ax.legend(fontsize=7.5, loc="upper left")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig2_emergence_partB.png"), dpi=160)
    plt.close()

    print(f"\nDone! Outputs written to {OUT_DIR}")


if __name__ == "__main__":
    main()
