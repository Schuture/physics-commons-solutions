#!/usr/bin/env python3
"""
Build the compact self-contained offline data bundle in data/ from intermediate
extracted GF, observed SST, and CMIP6 directories.

For rebuilding observed SST files (obs_sst_compact.npz, obs_1p25_1980_2025.npz,
grid_conv_exact_from_1p25.json, obs_gmst_annual.csv) directly from public URLs,
see scripts/download_and_build_obs.py.

All grid/regridding helpers are imported locally from scripts/download_and_build_obs.py
(no external analyze_pc003878 module required).
"""
import argparse
import glob
import json
import os
import shutil
import sys

import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(SCRIPT_DIR)
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

from download_and_build_obs import (
    cell_area_frac,
    conservative_regrid,
    gf_series,
    make_grid,
)


def build_submission_data(proc_dir, cmip_dir, aux_dir, data_dir):
    os.makedirs(data_dir, exist_ok=True)

    # 1. Copy gf_native.npz
    gf_src = os.path.join(proc_dir, "gf_native.npz")
    gf_dst = os.path.join(data_dir, "gf_native.npz")
    if os.path.exists(gf_src) and os.path.abspath(gf_src) != os.path.abspath(gf_dst):
        shutil.copy(gf_src, gf_dst)
    gf = np.load(gf_dst)

    # 2. Compact obs_sst_compact.npz (float32 for full precision)
    obs_ann_path = os.path.join(proc_dir, "obs_sst_annual.npz")
    mrg_path = os.path.join(proc_dir, "hadisst_oisstv2_merged.npz")
    if os.path.exists(obs_ann_path) and os.path.exists(mrg_path):
        obs = np.load(obs_ann_path)
        mrg = np.load(mrg_path)
        np.savez_compressed(
            os.path.join(data_dir, "obs_sst_compact.npz"),
            tgt_lat_2p5=obs["tgt_lat_2p5"],
            tgt_lon_2p5=obs["tgt_lon_2p5"],
            ersst_v5_years=obs["ersst_v5_years"],
            ersst_v5_ann=obs["ersst_v5_ann"].astype(np.float32),
            hadisst_years=obs["hadisst_years"],
            hadisst_ann=obs["hadisst_ann"].astype(np.float32),
            cobe2_years=obs["cobe2_years"],
            cobe2_ann=obs["cobe2_ann"].astype(np.float32),
            cobe1_years=obs["cobe1_years"],
            cobe1_ann=obs["cobe1_ann"].astype(np.float32),
            kaplan_lat=obs["kaplan_lat"],
            kaplan_lon=obs["kaplan_lon"],
            kaplan_years=obs["kaplan_years"],
            kaplan_ann=obs["kaplan_ann"].astype(np.float32),
            merged_years=mrg["years"],
            merged_ann=mrg["ann"].astype(np.float32),
        )
        lat_t, lon_t = obs["tgt_lat_2p5"], obs["tgt_lon_2p5"]
    else:
        obs_c = np.load(os.path.join(data_dir, "obs_sst_compact.npz"))
        lat_t, lon_t = obs_c["tgt_lat_2p5"], obs_c["tgt_lon_2p5"]

    # 3. 1.25 deg grid convergence table & 1980-2025 1.25 deg bundle
    gfmip_sym = ["cam5", "canesm5", "echam6", "gfdlam4", "hadcm3"]
    hi_files_exist = all(os.path.exists(os.path.join(proc_dir, f"{d}_1p25.npz")) for d in ("cobe2", "hadisst"))
    if hi_files_exist:
        grid_conv_exact = {}
        maps = {}
        for ds_n in ("cobe2", "hadisst"):
            hi = np.load(os.path.join(proc_dir, f"{ds_n}_1p25.npz"))
            src_d, src_y, src_la, src_lo = hi["ann"], hi["years"], hi["lat"], hi["lon"]
            grid_conv_exact[ds_n] = {}
            for ddeg in (10.0, 5.0, 2.5, 1.25):
                gl, gn = make_grid(ddeg)
                gw = cell_area_frac(gl, gn)
                s_r = conservative_regrid(src_la, src_lo, src_d, gl, gn, min_valid_frac=0.5) if ddeg > 1.25 else src_d
                res = {}
                for ptag, y0, y1 in (("1871_2025", 1871, 2025), ("1980_2025", 1980, 2025)):
                    sel = (src_y >= y0) & (src_y <= y1)
                    anom = s_r[sel] - np.nanmean(s_r[sel], axis=0, keepdims=True)
                    vs = []
                    for g in gfmip_sym:
                        G_r = conservative_regrid(
                            gf[f"{g}_both_lat"], gf[f"{g}_both_lon"], gf[f"{g}_both_G"], gl, gn, min_valid_frac=0.25
                        )
                        mk = np.isfinite(G_r) & (np.abs(gl)[:, None] <= 60.0)
                        wm = np.where(mk, gw, 0.0)
                        lu = float(np.sum(np.where(mk, G_r, 0.0) * wm) / wm.sum())
                        T_t, N_t, _, _ = gf_series(anom, G_r, gw, gl, lat_lim=60.0)
                        lh = float(np.cov(N_t, T_t, ddof=1)[0, 1] / np.var(T_t, ddof=1))
                        vs.append(lu - lh)
                    res[ptag] = float(np.mean(vs))
                grid_conv_exact[ds_n][f"{ddeg}deg"] = res
            maps[f"{ds_n}_lat"] = src_la
            maps[f"{ds_n}_lon"] = src_lo
            sel = (src_y >= 1980) & (src_y <= 2025)
            maps[f"{ds_n}_1980_2025_ann"] = src_d[sel].astype(np.float32)

        with open(os.path.join(data_dir, "grid_conv_exact_from_1p25.json"), "w") as f:
            json.dump(grid_conv_exact, f, indent=2)
        np.savez_compressed(os.path.join(data_dir, "obs_1p25_1980_2025.npz"), **maps)

    # 4. Compact CMIP6 bundle (if per-model raw CMIP6 .npz files are present)
    cmip_files = sorted(glob.glob(os.path.join(cmip_dir, "*.npz")))
    if cmip_files:
        w_t = cell_area_frac(lat_t, lon_t)
        G_sym = {g: conservative_regrid(gf[f"{g}_both_lat"], gf[f"{g}_both_lon"], gf[f"{g}_both_G"], lat_t, lon_t, min_valid_frac=0.25) for g in gfmip_sym}
        G_cam4 = conservative_regrid(gf["cam4_warming_lat"], gf["cam4_warming_lon"], gf["cam4_warming_G"], lat_t, lon_t, min_valid_frac=0.25)
        G_z20 = conservative_regrid(gf["zhou2020_lat"], gf["zhou2020_lon"], gf["zhou2020_NET_G"], lat_t, lon_t, min_valid_frac=0.25)
        G_all = dict(G_sym)
        G_all["cam4_w"] = G_cam4
        G_all["zhou2020"] = G_z20

        models = sorted(os.path.basename(fp).replace(".npz", "") for fp in cmip_files)
        ssps = ["ssp126", "ssp245", "ssp370", "ssp585"]
        pack = {
            "lat": lat_t,
            "lon": lon_t,
            "models": np.array(models),
            "gfs_sym": np.array(gfmip_sym),
            "gfs_all": np.array(list(G_all.keys())),
        }
        cmip_objs = {m: np.load(os.path.join(cmip_dir, f"{m}.npz"), allow_pickle=True) for m in models}
        common_oc = np.broadcast_to(np.abs(lat_t)[:, None] <= 60.0, (len(lat_t), len(lon_t))).copy()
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
            pack[f"{m}_members"] = np.array([str(z[f"{e}_member"]) for e in ["piControl", "abrupt-4xCO2", "historical"] + ssps])
            for e in ["piControl", "abrupt-4xCO2", "historical"] + ssps:
                for v in ("ts", "tas", "rsdt", "rsut", "rlut"):
                    pack[f"{m}_{e}_{v}_gm"] = z[f"{e}_{v}_gm"].astype(np.float32)
            pack[f"{m}_pi_ts_mean"] = pi_ts.astype(np.float32)
            for wtag, a, b in eq_wins:
                pack[f"{m}_eq_{wtag}"] = (np.nanmean(z["abrupt-4xCO2_ts_2d"][a:b], axis=0) - pi_ts).astype(np.float32)
            for g, G in G_all.items():
                for s in ssps:
                    ts_f = np.concatenate([z["historical_ts_2d"], z[f"{s}_ts_2d"]], axis=0) - pi_ts[None]
                    T_s, N_s, _, _ = gf_series(ts_f, G, w_t, lat_t, lat_lim=60.0)
                    pack[f"{m}_{s}_{g}_T"] = T_s.astype(np.float32)
                    pack[f"{m}_{s}_{g}_N"] = N_s.astype(np.float32)
                    T_c, N_c, _, _ = gf_series(ts_f, G, w_t, lat_t, lat_lim=60.0, extra_mask=common_oc)
                    pack[f"{m}_{s}_{g}_Tc"] = T_c.astype(np.float32)
                    pack[f"{m}_{s}_{g}_Nc"] = N_c.astype(np.float32)
                T_p, N_p, _, _ = gf_series(pi_anom, G, w_t, lat_t, lat_lim=60.0, extra_mask=common_oc)
                pack[f"{m}_piC_{g}_Tc"] = T_p.astype(np.float32)
                pack[f"{m}_piC_{g}_Nc"] = N_p.astype(np.float32)
            for s in ssps:
                ts_f = np.concatenate([z["historical_ts_2d"], z[f"{s}_ts_2d"]], axis=0) - pi_ts[None]
                mk_t = np.all(np.isfinite(ts_f), axis=0) & (np.abs(lat_t)[:, None] <= 60.0)
                wm_t = np.where(mk_t, w_t, 0.0)
                pack[f"{m}_{s}_ocT60"] = (
                    np.sum(np.where(mk_t[None], ts_f, 0.0) * wm_t[None], axis=(1, 2)) / wm_t.sum()
                ).astype(np.float32)
            print(f"  packed {m}")
        np.savez_compressed(os.path.join(data_dir, "cmip6_compact.npz"), **pack)

    # 5. Copy auxiliary AR6 ERF & Zelinka files if present in aux_dir
    for fn in ("ERF_ssp126.csv", "ERF_ssp245.csv", "ERF_ssp370.csv", "ERF_ssp585.csv", "cmip56_ecs.json", "ERF_best_1750-2024.csv", "obs_gmst_annual.csv"):
        src = os.path.join(aux_dir, fn)
        dst = os.path.join(data_dir, fn)
        if os.path.exists(src) and os.path.abspath(src) != os.path.abspath(dst):
            shutil.copy(src, dst)

    tot = 0
    for fn in sorted(os.listdir(data_dir)):
        sz = os.path.getsize(os.path.join(data_dir, fn))
        tot += sz
        print(f"  {fn:34s}: {sz/1e6:.2f} MB")
    print(f"TOTAL {data_dir}: {tot/1e6:.2f} MB")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--proc-dir", default=os.path.join(BASE_DIR, "raw_cache", "processed"))
    ap.add_argument("--cmip-dir", default=os.path.join(BASE_DIR, "raw_cache", "cmip6"))
    ap.add_argument("--aux-dir", default=os.path.join(BASE_DIR, "raw_cache"))
    ap.add_argument("--data-dir", default=os.path.join(BASE_DIR, "data"))
    args = ap.parse_args()
    build_submission_data(args.proc_dir, args.cmip_dir, args.aux_dir, args.data_dir)


if __name__ == "__main__":
    main()
