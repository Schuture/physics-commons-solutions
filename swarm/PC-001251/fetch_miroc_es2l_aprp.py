#!/usr/bin/env python3
"""Fetch MIROC-ES2L (64x128) lgm, piControl, and abrupt-4xCO2 climatologies + global TS.

Usage:
    python3 fetch_miroc_es2l_aprp.py [OUT_DIR] [PANGEO_CATALOG_CSV]

Defaults:
    OUT_DIR            = ./data (relative to this script)
    PANGEO_CATALOG_CSV = local ./pangeo-cmip6.csv if present, otherwise streamed
                         directly from https://storage.googleapis.com/cmip6/pangeo-cmip6.csv

Produces all offline inputs required by `analyze_pc001251.py` and `make_figures.py`:
  - miroc_es2l_clims.npz        (12-month climatologies for lgm, piControl, abrupt-4xCO2)
  - miroc_es2l_extra_checks.npz (piControl clear-sky rsdscs/rsuscs + hfss/hfls annual series)
  - miroc_es2l_lgm_gm.csv       (100-yr annual global-mean time series)
  - miroc_es2l_pi_gm.csv        (500-yr annual global-mean time series)
  - miroc_es2l_4x_gm.csv        (150-yr annual global-mean time series)
"""
import argparse
import os
import sys
import time
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fetch_cmip6_ts as F

DEFAULT_OUT = os.path.join(SCRIPT_DIR, "data")


def resolve_catalog_source(out_dir=DEFAULT_OUT, cli_catalog=None):
    if cli_catalog:
        return cli_catalog
    env_cat = os.environ.get("PANGEO_CMIP6_CATALOG")
    if env_cat and os.path.isfile(env_cat):
        return env_cat
    for cand in (
        os.path.join(SCRIPT_DIR, "pangeo-cmip6.csv"),
        os.path.join(out_dir, "pangeo-cmip6.csv"),
    ):
        if os.path.isfile(cand):
            return cand
    return F.PANGEO_CMIP6_CSV_URL


def fetch_var_3d_chunks(gs_url, var):
    """Stream 3D monthly array and return `(arr, zattrs, time_attrs)`."""
    zm = F.get_zmeta(gs_url)
    meta = zm[f"{var}/.zarray"]
    fv = meta.get("fill_value", None)
    shape = meta["shape"]
    chunks = meta["chunks"]
    nt, nlat, nlon = shape
    assert chunks[1] == nlat and chunks[2] == nlon, f"Unexpected chunking {shape} {chunks}"
    sep = meta.get("dimension_separator", ".")
    nchunks = int(np.ceil(nt / chunks[0]))
    parts = []
    for ci in range(nchunks):
        t0 = ci * chunks[0]
        t1 = min(nt, t0 + chunks[0])
        c = F.read_chunk(gs_url, var, sep.join((str(ci), "0", "0")), meta)[: t1 - t0].astype(np.float64)
        if fv is not None and not (isinstance(fv, str) and fv == "NaN"):
            c[c == fv] = np.nan
        c[np.abs(c) > 1e15] = np.nan
        parts.append(c)
    arr = np.concatenate(parts, axis=0)
    return arr, zm[".zattrs"], zm.get("time/.zattrs", {})


def clim_12(sub):
    ny = sub.shape[0] // 12
    return np.nanmean(sub[: ny * 12].reshape(ny, 12, sub.shape[1], sub.shape[2]), axis=0)


def ann_gm(arr, w, cal=""):
    ny = arr.shape[0] // 12
    a = arr[: ny * 12].reshape(ny, 12, arr.shape[1], arr.shape[2])
    wsum = float(w.sum())
    if np.isnan(a).any():
        valid = ~np.isnan(a)
        mgm = (
            np.where(valid, a * w[None, None, :, :], 0.0).sum(axis=(2, 3))
            / np.where(valid, w[None, None, :, :], 0.0).sum(axis=(2, 3))
        )
    else:
        mgm = (a * w[None, None, :, :]).sum(axis=(2, 3)) / wsum
    return F.annual_mean(mgm.reshape(-1), cal)


def select_row(df_m, experiment_id, table_id, variable_id, preferred_version=None):
    """Select a unique MIROC-ES2L native-grid (`gn`) catalog row, preferring the pinned version."""
    sub = df_m[
        (df_m.experiment_id == experiment_id)
        & (df_m.table_id == table_id)
        & (df_m.variable_id == variable_id)
    ]
    if "grid_label" in sub.columns:
        gn = sub[sub.grid_label == "gn"]
        if len(gn) > 0:
            sub = gn
    if preferred_version is not None and "version" in sub.columns:
        pv = sub[sub.version.astype(str) == str(preferred_version)]
        if len(pv) > 0:
            sub = pv
    if len(sub) == 0:
        raise KeyError(f"Missing catalog entry: {experiment_id}/{table_id}/{variable_id}")
    return sub.iloc[0]


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Fetch MIROC-ES2L (lgm, piControl, abrupt-4xCO2) climatologies and annual series from Pangeo CMIP6 GCS."
    )
    parser.add_argument("out_dir", nargs="?", default=DEFAULT_OUT, help="Output data directory (default: ./data)")
    parser.add_argument("catalog", nargs="?", default=None, help="Optional local pangeo-cmip6.csv path (otherwise auto-detected or streamed)")
    args = parser.parse_args(argv)
    out_dir = args.out_dir
    os.makedirs(out_dir, exist_ok=True)

    cat_src = resolve_catalog_source(out_dir=out_dir, cli_catalog=args.catalog)
    print(f"Loading Pangeo CMIP6 catalog from: {cat_src}", flush=True)
    df_all = pd.read_csv(cat_src)
    m = "MIROC-ES2L"
    mem = "r1i1p1f2"
    df_m = df_all[(df_all.source_id == m) & (df_all.member_id == mem)].copy()

    # fx fields from piControl
    fx = {}
    for v in ["areacella", "sftlf", "orog"]:
        r = select_row(df_m, "piControl", "fx", v, preferred_version=20190823)
        zm = F.get_zmeta(r.zstore)
        fx[v] = F.fetch_var_nd(r.zstore, zm, v).astype(np.float64)
        if v == "areacella":
            fx["lat"] = F.fetch_var_nd(r.zstore, zm, "lat").astype(np.float64)
            fx["lon"] = F.fetch_var_nd(r.zstore, zm, "lon").astype(np.float64)
    w = fx["areacella"]
    print(
        f"Loaded fx: areacella sum={w.sum():.4e}, "
        f"sftlf range=[{np.nanmin(fx['sftlf']):.1f},{np.nanmax(fx['sftlf']):.1f}], shape={w.shape}",
        flush=True,
    )

    aprp_vars = ["tas", "ts", "rsdt", "rsut", "rsutcs", "rsds", "rsus", "rlut", "rlutcs", "rlds", "rlus", "clt"]
    clim_store = {"areacella": w, "sftlf": fx["sftlf"], "orog": fx["orog"], "lat": fx["lat"], "lon": fx["lon"]}

    # lgm: 100 yr (all, last 50 yr, last 30 yr)
    t0 = time.time()
    lgm_gm = {}
    for v in aprp_vars:
        r = select_row(df_m, "lgm", "Amon", v, preferred_version=20191002)
        arr, _za, ta = fetch_var_3d_chunks(r.zstore, v)
        clim_store[f"lgm_all_{v}"] = clim_12(arr)
        clim_store[f"lgm_last50_{v}"] = clim_12(arr[50 * 12 :])
        clim_store[f"lgm_last30_{v}"] = clim_12(arr[70 * 12 :])
        lgm_gm[v] = ann_gm(arr, w, ta.get("calendar", ""))
    pd.DataFrame({"year_idx": np.arange(1, len(lgm_gm["tas"]) + 1), **lgm_gm}).to_csv(
        os.path.join(out_dir, "miroc_es2l_lgm_gm.csv"), index=False, float_format="%.6f"
    )
    print(f"[OK] lgm ({len(lgm_gm['tas'])} yr, 12 vars) in {time.time()-t0:.1f}s", flush=True)

    # piControl: 500 yr (full global TS + last 200, last 100, first 100 yr 12-month clims)
    t0 = time.time()
    pi_gm = {}
    for v in aprp_vars:
        r = select_row(df_m, "piControl", "Amon", v, preferred_version=20190823)
        arr, _za, ta = fetch_var_3d_chunks(r.zstore, v)
        clim_store[f"pi_last200_{v}"] = clim_12(arr[300 * 12 :])
        clim_store[f"pi_last100_{v}"] = clim_12(arr[400 * 12 :])
        clim_store[f"pi_first100_{v}"] = clim_12(arr[: 100 * 12])
        pi_gm[v] = ann_gm(arr, w, ta.get("calendar", ""))
    pd.DataFrame({"year_idx": np.arange(1, len(pi_gm["tas"]) + 1), **pi_gm}).to_csv(
        os.path.join(out_dir, "miroc_es2l_pi_gm.csv"), index=False, float_format="%.6f"
    )
    print(f"[OK] piControl ({len(pi_gm['tas'])} yr, 12 vars) in {time.time()-t0:.1f}s", flush=True)

    # abrupt-4xCO2: 150 yr (global TS + last 30 / last 50 yr clims for APRP comparison)
    t0 = time.time()
    a4_gm = {}
    for v in aprp_vars:
        r = select_row(df_m, "abrupt-4xCO2", "Amon", v, preferred_version=20190823)
        arr, _za, ta = fetch_var_3d_chunks(r.zstore, v)
        clim_store[f"a4_last30_{v}"] = clim_12(arr[120 * 12 :])
        clim_store[f"a4_last50_{v}"] = clim_12(arr[100 * 12 :])
        a4_gm[v] = ann_gm(arr, w, ta.get("calendar", ""))
    pd.DataFrame({"year_idx": np.arange(1, len(a4_gm["tas"]) + 1), **a4_gm}).to_csv(
        os.path.join(out_dir, "miroc_es2l_4x_gm.csv"), index=False, float_format="%.6f"
    )
    print(f"[OK] abrupt-4xCO2 ({len(a4_gm['tas'])} yr, 12 vars) in {time.time()-t0:.1f}s", flush=True)

    # Save compressed float32 clim npz
    save_dict = {k: np.asarray(v, dtype=np.float32) for k, v in clim_store.items()}
    clims_path = os.path.join(out_dir, "miroc_es2l_clims.npz")
    np.savez_compressed(clims_path, **save_dict)
    sz = os.path.getsize(clims_path)
    print(f"[OK] Saved miroc_es2l_clims.npz ({sz / 1e6:.2f} MB)", flush=True)

    # Extra verification checks: piControl clear-sky surface SW (rsdscs, rsuscs) + turbulent fluxes (hfss, hfls)
    t0 = time.time()
    extra_store = {}
    for v in ["rsdscs", "rsuscs"]:
        r = select_row(df_m, "piControl", "Amon", v, preferred_version=20190823)
        arr, _za, _ta = fetch_var_3d_chunks(r.zstore, v)
        extra_store[f"pi_last200_{v}"] = clim_12(arr[300 * 12 :]).astype(np.float32)
    for v in ["hfss", "hfls"]:
        r_l = select_row(df_m, "lgm", "Amon", v, preferred_version=20191002)
        arr_l, _za, _ta = fetch_var_3d_chunks(r_l.zstore, v)
        extra_store[f"{v}_lgm_yr"] = ann_gm(arr_l, w, "equal")
        r_p = select_row(df_m, "piControl", "Amon", v, preferred_version=20190823)
        arr_p, _za, _ta = fetch_var_3d_chunks(r_p.zstore, v)
        extra_store[f"{v}_pi_yr"] = ann_gm(arr_p[300 * 12 :], w, "equal")
    extra_path = os.path.join(out_dir, "miroc_es2l_extra_checks.npz")
    np.savez_compressed(extra_path, **extra_store)
    sz_e = os.path.getsize(extra_path)
    print(f"[OK] Saved miroc_es2l_extra_checks.npz ({sz_e / 1e6:.2f} MB) in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
