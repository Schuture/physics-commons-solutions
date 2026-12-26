#!/usr/bin/env python3
"""Fetch MIROC-ES2L (64x128) lgm, piControl, and abrupt-4xCO2 climatologies + global TS.

Saves compact .npz monthly 12-month climatologies (for exact grid-cell Taylor 2007 APRP
and LW decomposition) plus annual global-mean time series (for abrupt-4xCO2 Gregory/2L-EBM
and lgm equilibration check). No full 3D time series are written to disk.
"""
import json, os, sys, time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.abspath(".tmp/co2-state"))
import fetch_cmip6_ts as F

CAT = ".tmp/co2-state/pangeo-cmip6.csv"
OUT = sys.argv[1] if len(sys.argv) > 1 else ".tmp/co2-state-1251/miroc_data"
os.makedirs(OUT, exist_ok=True)


def fetch_var_3d_chunks(gs_url, var, year_slice=None):
    """Stream 3D array (monthly), return optional annual global mean + 12-month clim."""
    zm = F.get_zmeta(gs_url)
    meta = zm[f"{var}/.zarray"]
    fv = meta.get("fill_value", None)
    shape = meta["shape"]
    chunks = meta["chunks"]
    nt, nlat, nlon = shape
    assert chunks[1] == nlat and chunks[2] == nlon, f"Unexpected chunking {shape} {chunks}"
    nchunks = int(np.ceil(nt / chunks[0]))
    parts = []
    for ci in range(nchunks):
        t0 = ci * chunks[0]
        t1 = min(nt, t0 + chunks[0])
        c = F.read_chunk(gs_url, var, f"{ci}.0.0", meta)[: t1 - t0].astype(np.float64)
        if fv is not None and not (isinstance(fv, str) and fv == "NaN"):
            c[c == fv] = np.nan
        c[np.abs(c) > 1e15] = np.nan
        parts.append(c)
    arr = np.concatenate(parts, axis=0)
    if year_slice is not None:
        m0, m1 = year_slice[0] * 12, year_slice[1] * 12
        sub = arr[m0:m1]
    else:
        sub = arr
    return arr, sub, zm[".zattrs"], zm.get("time/.zattrs", {})


def clim_12(sub):
    ny = sub.shape[0] // 12
    return np.nanmean(sub[: ny * 12].reshape(ny, 12, sub.shape[1], sub.shape[2]), axis=0)


def ann_gm(arr, w, cal=""):
    ny = arr.shape[0] // 12
    a = arr[: ny * 12].reshape(ny, 12, arr.shape[1], arr.shape[2])
    # monthly global mean
    wsum = float(w.sum())
    if np.isnan(a).any():
        valid = ~np.isnan(a)
        mgm = np.where(valid, a * w[None, None, :, :], 0.0).sum(axis=(2, 3)) / np.where(valid, w[None, None, :, :], 0.0).sum(axis=(2, 3))
    else:
        mgm = (a * w[None, None, :, :]).sum(axis=(2, 3)) / wsum
    return F.annual_mean(mgm.reshape(-1), cal)


def main():
    df_all = pd.read_csv(CAT)
    m = "MIROC-ES2L"
    mem = "r1i1p1f2"
    df_m = df_all[(df_all.source_id == m) & (df_all.member_id == mem)].copy()

    # fx fields from piControl
    fx = {}
    for v in ["areacella", "sftlf", "orog"]:
        r = df_m[(df_m.experiment_id == "piControl") & (df_m.table_id == "fx") & (df_m.variable_id == v)].iloc[0]
        zm = F.get_zmeta(r.zstore)
        fx[v] = F.fetch_var_nd(r.zstore, zm, v).astype(np.float64)
        if v == "areacella":
            fx["lat"] = F.fetch_var_nd(r.zstore, zm, "lat").astype(np.float64)
            fx["lon"] = F.fetch_var_nd(r.zstore, zm, "lon").astype(np.float64)
    w = fx["areacella"]
    print(f"Loaded fx: areacella sum={w.sum():.4e}, sftlf range=[{np.nanmin(fx['sftlf']):.1f},{np.nanmax(fx['sftlf']):.1f}], shape={w.shape}", flush=True)

    aprp_vars = ["tas", "ts", "rsdt", "rsut", "rsutcs", "rsds", "rsus", "rlut", "rlutcs", "rlds", "rlus", "clt"]
    clim_store = {"areacella": w, "sftlf": fx["sftlf"], "orog": fx["orog"], "lat": fx["lat"], "lon": fx["lon"]}

    # lgm: 100 yr (also save last 50 yr AND yrs 21-50 for convergence check!)
    t0 = time.time()
    lgm_gm = {}
    for v in aprp_vars:
        r = df_m[(df_m.experiment_id == "lgm") & (df_m.table_id == "Amon") & (df_m.variable_id == v)].iloc[0]
        arr, _, za, ta = fetch_var_3d_chunks(r.zstore, v)
        clim_store[f"lgm_all_{v}"] = clim_12(arr)
        clim_store[f"lgm_last50_{v}"] = clim_12(arr[50*12:])
        clim_store[f"lgm_last30_{v}"] = clim_12(arr[70*12:])
        lgm_gm[v] = ann_gm(arr, w, ta.get("calendar", ""))
    pd.DataFrame({"year_idx": np.arange(1, len(lgm_gm["tas"]) + 1), **lgm_gm}).to_csv(os.path.join(OUT, "miroc_es2l_lgm_gm.csv"), index=False, float_format="%.6f")
    print(f"[OK] lgm ({len(lgm_gm['tas'])} yr, 12 vars) in {time.time()-t0:.1f}s", flush=True)

    # piControl: 500 yr -> save global TS for full 500 yr, and 12-month clim for last 100 yr AND last 200 yr (plus yrs 0-100!)
    t0 = time.time()
    pi_gm = {}
    for v in aprp_vars:
        r = df_m[(df_m.experiment_id == "piControl") & (df_m.table_id == "Amon") & (df_m.variable_id == v)].iloc[0]
        arr, _, za, ta = fetch_var_3d_chunks(r.zstore, v)
        clim_store[f"pi_last200_{v}"] = clim_12(arr[300*12:])
        clim_store[f"pi_last100_{v}"] = clim_12(arr[400*12:])
        clim_store[f"pi_first100_{v}"] = clim_12(arr[:100*12])
        pi_gm[v] = ann_gm(arr, w, ta.get("calendar", ""))
    pd.DataFrame({"year_idx": np.arange(1, len(pi_gm["tas"]) + 1), **pi_gm}).to_csv(os.path.join(OUT, "miroc_es2l_pi_gm.csv"), index=False, float_format="%.6f")
    print(f"[OK] piControl ({len(pi_gm['tas'])} yr, 12 vars) in {time.time()-t0:.1f}s", flush=True)

    # piControl siconc (last 100 yr) for sea-ice diagnostic
    r_si = df_m[(df_m.experiment_id == "piControl") & (df_m.table_id == "SImon") & (df_m.variable_id == "siconc")]
    if len(r_si) > 0:
        zm_si = F.get_zmeta(r_si.iloc[0].zstore)
        print("piC siconc shape:", zm_si["siconc/.zarray"]["shape"], flush=True)

    # abrupt-4xCO2: 150 yr (global TS + last 30 yr clim for APRP comparison!)
    t0 = time.time()
    a4_gm = {}
    for v in aprp_vars:
        r = df_m[(df_m.experiment_id == "abrupt-4xCO2") & (df_m.table_id == "Amon") & (df_m.variable_id == v)].iloc[0]
        arr, _, za, ta = fetch_var_3d_chunks(r.zstore, v)
        clim_store[f"a4_last30_{v}"] = clim_12(arr[120*12:])
        clim_store[f"a4_last50_{v}"] = clim_12(arr[100*12:])
        a4_gm[v] = ann_gm(arr, w, ta.get("calendar", ""))
    pd.DataFrame({"year_idx": np.arange(1, len(a4_gm["tas"]) + 1), **a4_gm}).to_csv(os.path.join(OUT, "miroc_es2l_4x_gm.csv"), index=False, float_format="%.6f")
    print(f"[OK] abrupt-4xCO2 ({len(a4_gm['tas'])} yr, 12 vars) in {time.time()-t0:.1f}s", flush=True)

    # Save compressed float32 clim npz (tiny: ~1-2 MB!)
    save_dict = {k: np.asarray(v, dtype=np.float32) for k, v in clim_store.items()}
    np.savez_compressed(os.path.join(OUT, "miroc_es2l_clims.npz"), **save_dict)
    sz = os.path.getsize(os.path.join(OUT, "miroc_es2l_clims.npz"))
    print(f"Saved miroc_es2l_clims.npz ({sz/1e6:.2f} MB)", flush=True)


if __name__ == "__main__":
    main()
