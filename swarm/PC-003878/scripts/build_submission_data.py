#!/usr/bin/env python3
"""Build compact self-contained data bundle for submission/PC-003878/data/."""
import os, glob, json, shutil
import numpy as np
import pandas as pd

SUB_DATA = "submission/PC-003878/data"
os.makedirs(SUB_DATA, exist_ok=True)
PROC = ".tmp/pattern-eff/data/processed"
CMIP_DIR = ".tmp/pattern-eff/data/cmip6"

# 1. Copy gf_native.npz (0.86 MB)
shutil.copy(os.path.join(PROC, "gf_native.npz"), os.path.join(SUB_DATA, "gf_native.npz"))

# 2. Compact obs_sst_compact.npz (2.5 deg for ERSSTv5, HadISST1, COBE2, COBE1, HadISST+OISSTv2; 5 deg Kaplan)
obs = np.load(os.path.join(PROC, "obs_sst_annual.npz"))
mrg = np.load(os.path.join(PROC, "hadisst_oisstv2_merged.npz"))
np.savez_compressed(
    os.path.join(SUB_DATA, "obs_sst_compact.npz"),
    tgt_lat_2p5=obs["tgt_lat_2p5"], tgt_lon_2p5=obs["tgt_lon_2p5"],
    ersst_v5_years=obs["ersst_v5_years"], ersst_v5_ann=obs["ersst_v5_ann"].astype(np.float16),
    hadisst_years=obs["hadisst_years"], hadisst_ann=obs["hadisst_ann"].astype(np.float16),
    cobe2_years=obs["cobe2_years"], cobe2_ann=obs["cobe2_ann"].astype(np.float16),
    cobe1_years=obs["cobe1_years"], cobe1_ann=obs["cobe1_ann"].astype(np.float16),
    kaplan_lat=obs["kaplan_lat"], kaplan_lon=obs["kaplan_lon"],
    kaplan_years=obs["kaplan_years"], kaplan_ann=obs["kaplan_ann"].astype(np.float16),
    merged_years=mrg["years"], merged_ann=mrg["ann"].astype(np.float16),
)

# Wait: verify float16 precision vs float32! (SST range -2 to +35 C -> float16 step ~0.015 C -> check max diff!)
# Better: use float32 rounded? No, float32 delta from climatology or test float16 error directly!
diff_e = np.nanmax(np.abs(obs["ersst_v5_ann"] - obs["ersst_v5_ann"].astype(np.float16).astype(np.float32)))
print(f"float16 max abs err on raw ERSSTv5: {diff_e:.4f} K (if >0.005, store float32 anomalies!)")
# Store exact float32 anomalies relative to 1961-1990 mean? No, check size of float32 obs_sst_compact!
np.savez_compressed(
    os.path.join(SUB_DATA, "obs_sst_compact.npz"),
    tgt_lat_2p5=obs["tgt_lat_2p5"], tgt_lon_2p5=obs["tgt_lon_2p5"],
    ersst_v5_years=obs["ersst_v5_years"], ersst_v5_ann=obs["ersst_v5_ann"].astype(np.float32),
    hadisst_years=obs["hadisst_years"], hadisst_ann=obs["hadisst_ann"].astype(np.float32),
    cobe2_years=obs["cobe2_years"], cobe2_ann=obs["cobe2_ann"].astype(np.float32),
    cobe1_years=obs["cobe1_years"], cobe1_ann=obs["cobe1_ann"].astype(np.float32),
    kaplan_lat=obs["kaplan_lat"], kaplan_lon=obs["kaplan_lon"],
    kaplan_years=obs["kaplan_years"], kaplan_ann=obs["kaplan_ann"].astype(np.float32),
    merged_years=mrg["years"], merged_ann=mrg["ann"].astype(np.float32),
)

# 3. For 1.25 deg grid convergence test, store EXACT covariance/mean 2D fields (only ~0.5 MB instead of 29 MB!)
import sys
sys.path.insert(0, ".tmp/pattern-eff")
from analyze_pc003878 import cell_area_frac, conservative_regrid, make_grid, gf_series
gf = np.load(os.path.join(PROC, "gf_native.npz"))
gfmip_sym = ["cam5", "canesm5", "echam6", "gfdlam4", "hadcm3"]
grid_conv_exact = {}
for ds_n in ["cobe2", "hadisst"]:
    hi = np.load(os.path.join(PROC, f"{ds_n}_1p25.npz"))
    src_d, src_y, src_la, src_lo = hi["ann"], hi["years"], hi["lat"], hi["lon"]
    grid_conv_exact[ds_n] = {}
    for ddeg in [10.0, 5.0, 2.5, 1.25]:
        gl, gn = make_grid(ddeg)
        gw = cell_area_frac(gl, gn)
        s_r = conservative_regrid(src_la, src_lo, src_d, gl, gn, min_valid_frac=0.5) if ddeg > 1.25 else src_d
        res = {}
        for ptag, y0, y1 in [("1871_2025", 1871, 2025), ("1980_2025", 1980, 2025)]:
            sel = (src_y >= y0) & (src_y <= y1)
            anom = s_r[sel] - np.nanmean(s_r[sel], axis=0, keepdims=True)
            vs = []
            for g in gfmip_sym:
                G_r = conservative_regrid(gf[f"{g}_both_lat"], gf[f"{g}_both_lon"], gf[f"{g}_both_G"], gl, gn, min_valid_frac=0.25)
                mk = np.isfinite(G_r) & (np.abs(gl)[:, None] <= 60)
                wm = np.where(mk, gw, 0.0)
                lu = float(np.sum(np.where(mk, G_r, 0.0) * wm) / wm.sum())
                T_t, N_t, _, _ = gf_series(anom, G_r, gw, gl, lat_lim=60.0)
                lh = float(np.cov(N_t, T_t, ddof=1)[0, 1] / np.var(T_t, ddof=1))
                vs.append(lu - lh)
            res[ptag] = float(np.mean(vs))
        grid_conv_exact[ds_n][f"{ddeg}deg"] = res
with open(os.path.join(SUB_DATA, "grid_conv_exact_from_1p25.json"), "w") as f:
    json.dump(grid_conv_exact, f, indent=2)

# Also save exact COBE2/HadISST 1.25 deg period covariance 2D maps for independent re-check of 1.25 deg!
maps = {}
for ds_n in ["cobe2", "hadisst"]:
    hi = np.load(os.path.join(PROC, f"{ds_n}_1p25.npz"))
    maps[f"{ds_n}_lat"] = hi["lat"]
    maps[f"{ds_n}_lon"] = hi["lon"]
    src_y = hi["years"]; src_d = hi["ann"]
    # Store 2.5 deg? No, 1.25 deg ONLY needed for covariance test: save Cov(SST_i, T_global) * (n-1) / Var(T_global)
    # Wait: T_global depends on mask of each GF, so just store top-PC or full 1.25 deg float32 1980-2025 (46 yr) + decadal 1871-2025?
    # Better: store 1.25 deg cov(SST_i, T_gfmask) for each GF? Let's check exact size of compact maps first.
    sel = (src_y >= 1980) & (src_y <= 2025)
    maps[f"{ds_n}_1980_2025_ann"] = src_d[sel].astype(np.float32)
np.savez_compressed(os.path.join(SUB_DATA, "obs_1p25_1980_2025.npz"), **maps)

# 4. Compact CMIP6 bundle: 14 models' eq patterns (all 5 windows), global means, and EXACT GF-projected (T, N) series
# for historical+SSPs (251 yr) and piControl (300 yr) for ALL 5 GFMIP sym GFs + Zhou2020 + CAM4!
lat_t, lon_t = obs["tgt_lat_2p5"], obs["tgt_lon_2p5"]
w_t = cell_area_frac(lat_t, lon_t)
G_sym = {g: conservative_regrid(gf[f"{g}_both_lat"], gf[f"{g}_both_lon"], gf[f"{g}_both_G"], lat_t, lon_t) for g in gfmip_sym}
G_cam4 = conservative_regrid(gf["cam4_warming_lat"], gf["cam4_warming_lon"], gf["cam4_warming_G"], lat_t, lon_t)
G_z20 = conservative_regrid(gf["zhou2020_lat"], gf["zhou2020_lon"], gf["zhou2020_NET_G"], lat_t, lon_t)
G_all = dict(G_sym); G_all["cam4_w"] = G_cam4; G_all["zhou2020"] = G_z20

models = sorted(os.path.basename(fp).replace(".npz", "") for fp in glob.glob(os.path.join(CMIP_DIR, "*.npz")))
ssps = ["ssp126", "ssp245", "ssp370", "ssp585"]
pack = {
    "lat": lat_t, "lon": lon_t,
    "models": np.array(models),
    "gfs_sym": np.array(gfmip_sym),
    "gfs_all": np.array(list(G_all.keys())),
}
# Common ocean mask across all 14 models' piControl & historical & SSPs (for exact piControl chunk projection!)
cmip_objs = {m: np.load(os.path.join(CMIP_DIR, f"{m}.npz"), allow_pickle=True) for m in models}
common_oc = np.broadcast_to(np.abs(lat_t)[:, None] <= 60, (len(lat_t), len(lon_t))).copy()
for m in models:
    z = cmip_objs[m]
    common_oc &= np.all(np.isfinite(z["piControl_ts_2d"]), axis=0)
    common_oc &= np.all(np.isfinite(z["historical_ts_2d"]), axis=0)
    for s in ssps:
        common_oc &= np.all(np.isfinite(z[f"{s}_ts_2d"]), axis=0)
pack["common_ocean_mask_60"] = common_oc

eq_wins = [("1_20", 0, 20), ("21_50", 20, 50), ("51_100", 50, 100), ("101_150", 100, 150), ("121_150", 120, 150)]
for m in models:
    z = cmip_objs[m]
    pi_ts = np.nanmean(z["piControl_ts_2d"], axis=0)
    pi_anom = z["piControl_ts_2d"] - pi_ts[None]
    # Store members
    pack[f"{m}_members"] = np.array([str(z[f"{e}_member"]) for e in ["piControl", "abrupt-4xCO2", "historical"] + ssps])
    # Store global-mean time series
    for e in ["piControl", "abrupt-4xCO2", "historical"] + ssps:
        for v in ["ts", "tas", "rsdt", "rsut", "rlut"]:
            pack[f"{m}_{e}_{v}_gm"] = z[f"{e}_{v}_gm"].astype(np.float32)
    # Store 2D eq patterns for all 5 windows + pi_ts mean (for ice-free mask & r_LO)
    pack[f"{m}_pi_ts_mean"] = pi_ts.astype(np.float32)
    for wtag, a, b in eq_wins:
        pack[f"{m}_eq_{wtag}"] = (np.nanmean(z["abrupt-4xCO2_ts_2d"][a:b], axis=0) - pi_ts).astype(np.float32)
    # Store EXACT GF-projected (T, N) series for piControl (300 yr) and hist+SSP (251 yr) on BOTH per-model mask and common_oc mask!
    for g, G in G_all.items():
        # Per-model mask (for rolling lambda_GF curves)
        for s in ssps:
            ts_f = np.concatenate([z["historical_ts_2d"], z[f"{s}_ts_2d"]], axis=0) - pi_ts[None]
            T_s, N_s, _, _ = gf_series(ts_f, G, w_t, lat_t, lat_lim=60.0)
            pack[f"{m}_{s}_{g}_T"] = T_s.astype(np.float32)
            pack[f"{m}_{s}_{g}_N"] = N_s.astype(np.float32)
            # Also common_oc mask for exact piControl noise injection!
            T_c, N_c, _, _ = gf_series(ts_f, G, w_t, lat_t, lat_lim=60.0, extra_mask=common_oc)
            pack[f"{m}_{s}_{g}_Tc"] = T_c.astype(np.float32)
            pack[f"{m}_{s}_{g}_Nc"] = N_c.astype(np.float32)
        T_p, N_p, _, _ = gf_series(pi_anom, G, w_t, lat_t, lat_lim=60.0, extra_mask=common_oc)
        pack[f"{m}_piC_{g}_Tc"] = T_p.astype(np.float32)
        pack[f"{m}_piC_{g}_Nc"] = N_p.astype(np.float32)
    # Also store hist+SSP ocean-mean T_60 for dN_pat flux computation
    for s in ssps:
        ts_f = np.concatenate([z["historical_ts_2d"], z[f"{s}_ts_2d"]], axis=0) - pi_ts[None]
        mk_t = np.all(np.isfinite(ts_f), axis=0) & (np.abs(lat_t)[:, None] <= 60)
        wm_t = np.where(mk_t, w_t, 0.0)
        pack[f"{m}_{s}_ocT60"] = (np.sum(np.where(mk_t[None], ts_f, 0.0) * wm_t[None], axis=(1, 2)) / wm_t.sum()).astype(np.float32)
    print(f"  packed {m}")

np.savez_compressed(os.path.join(SUB_DATA, "cmip6_compact.npz"), **pack)

# 5. Copy AR6 SSP ERFs & Zelinka CMIP6 JSON
for s in ssps:
    shutil.copy(f".tmp/pattern-eff/data/ERF_{s}.csv", os.path.join(SUB_DATA, f"ERF_{s}.csv"))
shutil.copy(".tmp/pattern-eff/data/cmip56_ecs.json", os.path.join(SUB_DATA, "cmip56_ecs.json"))
shutil.copy(".tmp/pattern-eff/data/ERF_best_1750-2024.csv", os.path.join(SUB_DATA, "ERF_best_1750-2024.csv"))

# Print sizes
tot = 0
for fn in sorted(os.listdir(SUB_DATA)):
    sz = os.path.getsize(os.path.join(SUB_DATA, fn))
    tot += sz
    print(f"  {fn:32s}: {sz/1e6:.2f} MB")
print(f"TOTAL submission/PC-003878/data/: {tot/1e6:.2f} MB")
