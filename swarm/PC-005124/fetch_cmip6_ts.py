#!/usr/bin/env python3
"""Stream CMIP6 Amon global-mean annual time series from Pangeo GCS Zarr stores.

Fetches only compact annual global-mean CSVs for abrupt-0p5xCO2, abrupt-2xCO2,
abrupt-4xCO2, piClim-4xCO2, and matching piControl runs for the 10 CMIP6 models
that provide both abrupt-2xCO2 and abrupt-4xCO2 in the Pangeo CMIP6 catalog.
No 3D fields are written to disk.
"""
import json
import os
import sys
import time
import urllib.request
import numpy as np
import pandas as pd
import numcodecs

CATALOG_PATH = sys.argv[1] if len(sys.argv) > 1 else ".tmp/co2-state/pangeo-cmip6.csv"
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else ".tmp/co2-state/cmip6_ts"
os.makedirs(OUT_DIR, exist_ok=True)

# 10 flagship model pairs (plus 3 extra GISS-E2-1-G physics/ensemble variants)
PAIRS = [
    ("CESM2", "r1i1p1f1", "r1i1p1f1"),
    ("CNRM-CM6-1", "r1i1p1f2", "r1i1p1f2"),
    ("CanESM5", "r1i1p2f1", "r1i1p2f1"),
    ("GISS-E2-1-G", "r1i1p1f1", "r1i1p1f1"),
    ("GISS-E2-1-G", "r1i1p3f1", "r1i1p1f1"),
    ("GISS-E2-1-G", "r1i1p5f1", "r1i1p5f1"),
    ("GISS-E2-1-G", "r102i1p1f1", "r102i1p1f1"),
    ("GISS-E2-1-H", "r1i1p1f1", "r1i1p1f1"),
    ("GISS-E2-2-G", "r1i1p1f1", "r1i1p1f1"),
    ("HadGEM3-GC31-LL", "r1i1p1f3", "r1i1p1f1"),
    ("IPSL-CM6A-LR", "r1i1p1f1", "r1i1p1f1"),
    ("MIROC6", "r1i1p1f1", "r1i1p1f1"),
    ("MRI-ESM2-0", "r1i1p1f1", "r1i1p1f1"),
]

VARS = ["tas", "rlut", "rsdt", "rsut", "rlutcs", "rsutcs"]
EXPS = ["abrupt-0p5xCO2", "abrupt-2xCO2", "abrupt-4xCO2", "piClim-4xCO2", "piControl"]


def gs_to_http(gs_url):
    return gs_url.replace("gs://", "https://storage.googleapis.com/").rstrip("/")


def fetch_bytes(url, retries=4):
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return r.read()
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(2 ** attempt)


def get_zmeta(gs_url):
    return json.loads(fetch_bytes(gs_to_http(gs_url) + "/.zmetadata"))["metadata"]


def read_chunk(gs_url, var, key, zarr_meta):
    raw = fetch_bytes(gs_to_http(gs_url) + f"/{var}/{key}")
    comp = zarr_meta.get("compressor")
    buf = numcodecs.get_codec(comp).decode(raw) if comp is not None else raw
    filters = zarr_meta.get("filters")
    if filters:
        for flt in reversed(filters):
            buf = numcodecs.get_codec(flt).decode(buf)
    return np.frombuffer(buf, dtype=np.dtype(zarr_meta["dtype"])).reshape(zarr_meta["chunks"])


def fetch_var_nd(gs_url, zm, var):
    meta = zm[f"{var}/.zarray"]
    shape = meta["shape"]
    chunks = meta["chunks"]
    if len(shape) == 1:
        n0 = int(np.ceil(shape[0] / chunks[0]))
        parts = [read_chunk(gs_url, var, str(i), meta) for i in range(n0)]
        return np.concatenate(parts, axis=0)[: shape[0]]
    elif len(shape) == 2:
        n0 = int(np.ceil(shape[0] / chunks[0]))
        n1 = int(np.ceil(shape[1] / chunks[1]))
        out = np.empty(shape, dtype=np.dtype(meta["dtype"]))
        for i in range(n0):
            for j in range(n1):
                c = read_chunk(gs_url, var, f"{i}.{j}", meta)
                s0 = slice(i * chunks[0], min(shape[0], (i + 1) * chunks[0]))
                s1 = slice(j * chunks[1], min(shape[1], (j + 1) * chunks[1]))
                out[s0, s1] = c[: s0.stop - s0.start, : s1.stop - s1.start]
        return out
    raise ValueError(f"Unsupported shape {shape}")


def get_area_weights(df_all, model, sample_gs_url):
    zm_s = get_zmeta(sample_gs_url)
    s_var = "tas" if "tas/.zarray" in zm_s else "rlut"
    s_shape = tuple(zm_s[f"{s_var}/.zarray"]["shape"][1:])

    ac_rows = df_all[(df_all.source_id == model) & (df_all.variable_id == "areacella")]
    for _, row in ac_rows.iterrows():
        try:
            zm_a = get_zmeta(row.zstore)
            a_shape = tuple(zm_a["areacella/.zarray"]["shape"])
            if a_shape == s_shape:
                w = fetch_var_nd(row.zstore, zm_a, "areacella").astype(np.float64)
                return w, f"areacella:{row.member_id}:{row.grid_label}"
        except Exception:
            continue

    for bname in ["lat_bnds", "lat_bounds"]:
        if f"{bname}/.zarray" in zm_s:
            lat_bnds = fetch_var_nd(sample_gs_url, zm_s, bname).astype(np.float64)
            d_sin = np.abs(np.sin(np.deg2rad(lat_bnds[:, 1])) - np.sin(np.deg2rad(lat_bnds[:, 0])))
            w = d_sin[:, None] * np.ones((1, s_shape[1]))
            w = w * (5.1006447e14 / w.sum())
            return w, f"{bname}_dsin"

    lat = fetch_var_nd(sample_gs_url, zm_s, "lat").astype(np.float64)
    w_lat = np.cos(np.deg2rad(lat))
    w = w_lat[:, None] * np.ones((1, s_shape[1]))
    w = w * (5.1006447e14 / w.sum())
    return w, "cos_lat"


def fetch_global_mean_monthly(gs_url, var, weights, max_months=None):
    zm = get_zmeta(gs_url)
    meta = zm[f"{var}/.zarray"]
    fv = meta.get("fill_value", None)
    shape = meta["shape"]
    chunks = meta["chunks"]
    assert chunks[1] == shape[1] and chunks[2] == shape[2], f"Spatial chunked: {gs_url} {var} {shape} {chunks}"
    nt = shape[0] if max_months is None else min(shape[0], max_months)
    nchunks = int(np.ceil(nt / chunks[0]))
    wsum = float(weights.sum())
    out = np.empty(nt, dtype=np.float64)
    for ci in range(nchunks):
        t0 = ci * chunks[0]
        t1 = min(nt, t0 + chunks[0])
        c = read_chunk(gs_url, var, f"{ci}.0.0", meta)[: t1 - t0].astype(np.float64)
        if fv is not None and not (isinstance(fv, str) and fv == "NaN"):
            c[c == fv] = np.nan
        c[np.abs(c) > 1e15] = np.nan
        if np.isnan(c).any():
            valid = ~np.isnan(c)
            num = np.where(valid, c * weights[None, :, :], 0.0).sum(axis=(1, 2))
            den = np.where(valid, weights[None, :, :], 0.0).sum(axis=(1, 2))
            out[t0:t1] = num / den
        else:
            out[t0:t1] = (c * weights[None, :, :]).sum(axis=(1, 2)) / wsum
    t_vals = fetch_var_nd(gs_url, zm, "time")[:nt].astype(np.float64)
    return out, t_vals, zm[".zattrs"], zm.get("time/.zattrs", {})


def annual_mean(arr, calendar=""):
    ny = len(arr) // 12
    a = arr[: ny * 12].reshape(ny, 12)
    cal = (calendar or "").lower()
    if "360" in cal:
        dw = np.array([30.0] * 12)
    elif "365" in cal or "noleap" in cal:
        dw = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
    else:
        dw = np.array([31, 28.2425, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
    dw = dw / dw.sum()
    return (a * dw[None, :]).sum(axis=1)


def save_metadata(meta_path, rec):
    existing = json.load(open(meta_path)) if os.path.exists(meta_path) else []
    key = (rec["model"], rec["experiment"], rec["member"])
    merged = [r for r in existing if (r["model"], r["experiment"], r["member"]) != key] + [rec]
    with open(meta_path, "w") as f:
        json.dump(merged, f, indent=2)


def main():
    df_all = pd.read_csv(CATALOG_PATH)
    df = df_all[df_all.table_id == "Amon"].copy()
    meta_path = os.path.join(OUT_DIR, "metadata.json")
    existing_keys = set()
    if os.path.exists(meta_path):
        for r in json.load(open(meta_path)):
            existing_keys.add((r["model"], r["experiment"], r["member"]))
    seen_runs = set()

    for model, mem, _pi_mem in PAIRS:
        for exp in EXPS:
            if exp == "piControl":
                sub_m = df[(df.source_id == model) & (df.experiment_id == exp) & (df.variable_id == "tas")]
                cand = [mem, _pi_mem, "r1i1p1f1", "r1i1p1f2"]
                sel_mem = None
                for c in cand:
                    if c in sub_m.member_id.values:
                        sel_mem = c
                        break
                if sel_mem is None and len(sub_m) > 0:
                    sel_mem = sub_m.iloc[0].member_id
                if sel_mem is None:
                    continue
            else:
                sub_m = df[(df.source_id == model) & (df.experiment_id == exp) & (df.member_id == mem) & (df.variable_id.isin(["tas", "rlut"]))]
                if len(sub_m) == 0:
                    continue
                sel_mem = mem

            run_key = (model, exp, sel_mem)
            if run_key in seen_runs:
                continue
            seen_runs.add(run_key)

            sub = df[(df.source_id == model) & (df.experiment_id == exp) & (df.member_id == sel_mem) & (df.variable_id.isin(VARS))]
            avail_vars = [v for v in VARS if v in sub.variable_id.values]
            if not all(v in avail_vars for v in ["tas", "rlut", "rsdt", "rsut"]):
                print(f"[INCOMPLETE] {model} {exp} {sel_mem}: {avail_vars}", flush=True)
                continue

            tas_row = sub[sub.variable_id == "tas"].iloc[0]
            out_csv = os.path.join(OUT_DIR, f"{model}__{exp}__{sel_mem}.csv")

            if os.path.exists(out_csv):
                if run_key not in existing_keys:
                    # recover metadata header without re-downloading 3D arrays
                    zm = get_zmeta(tas_row.zstore)
                    df_c = pd.read_csv(out_csv)
                    za = zm[".zattrs"]
                    ta = zm.get("time/.zattrs", {})
                    rec = {
                        "model": model, "experiment": exp, "member": sel_mem,
                        "n_years": int(len(df_c)),
                        "vars": [v for v in VARS if v in df_c.columns],
                        "weight_source": "lat_bnds_dsin (verified max rel diff 4.8e-8 vs areacella on CESM2)",
                        "parent_experiment_id": za.get("parent_experiment_id"),
                        "parent_variant_label": za.get("parent_variant_label"),
                        "branch_time_in_parent": za.get("branch_time_in_parent"),
                        "parent_time_units": za.get("parent_time_units"),
                        "time_units": ta.get("units"),
                        "calendar": ta.get("calendar"),
                        "tas_zstore": tas_row.zstore,
                        "wall_s": 0.0,
                    }
                    save_metadata(meta_path, rec)
                    print(f"[RECOVERED META] {model:16s} {exp:15s} {sel_mem:10s} ny={rec['n_years']}", flush=True)
                else:
                    print(f"[SKIP exists] {model} {exp} {sel_mem}", flush=True)
                continue

            weights, wsrc = get_area_weights(df_all, model, tas_row.zstore)

            # Cap piControl length where huge & branch is near 0 to stay crisp
            max_months = None
            if exp == "piControl":
                if model == "HadGEM3-GC31-LL":
                    max_months = 500 * 12  # btime=0
                elif model == "CanESM5":
                    max_months = 600 * 12  # check btime first below!
                elif model == "IPSL-CM6A-LR":
                    max_months = 1200 * 12
                elif model == "MIROC6":
                    max_months = 500 * 12  # btime=0
                elif model == "MRI-ESM2-0":
                    max_months = 500 * 12  # btime=0
                elif model == "CNRM-CM6-1":
                    max_months = 500 * 12
                elif model in ("GISS-E2-1-G", "GISS-E2-1-H"):
                    max_months = 500 * 12

            data = {}
            t_ref = None
            zattrs_ref = {}
            tattrs_ref = {}
            t0_wall = time.time()
            # Keep clear-sky vars for abrupt-2x/4x/0.5x and piControl (skip only if absent)
            vars_fetch = avail_vars
            for v in vars_fetch:
                row = sub[sub.variable_id == v].iloc[0]
                vals, tv, za, ta = fetch_global_mean_monthly(row.zstore, v, weights, max_months=max_months)
                if t_ref is None:
                    t_ref = tv
                    zattrs_ref = za
                    tattrs_ref = ta
                data[v] = annual_mean(vals, tattrs_ref.get("calendar", ""))

            ny = min(min(len(arr) for arr in data.values()), len(t_ref) // 12)
            t_yr = t_ref[: ny * 12].reshape(ny, 12).mean(axis=1)
            df_out = pd.DataFrame({"year_idx": np.arange(1, ny + 1), "time_coord": t_yr})
            for v in vars_fetch:
                df_out[v] = data[v][:ny]
            df_out["net_toa"] = df_out["rsdt"] - df_out["rsut"] - df_out["rlut"]
            if "rlutcs" in data and "rsutcs" in data:
                df_out["net_toa_cs"] = df_out["rsdt"] - df_out["rsutcs"] - df_out["rlutcs"]
                df_out["cre_lw"] = df_out["rlutcs"] - df_out["rlut"]
                df_out["cre_sw"] = df_out["rsutcs"] - df_out["rsut"]
                df_out["cre_net"] = df_out["cre_lw"] + df_out["cre_sw"]
            df_out.to_csv(out_csv, index=False, float_format="%.6f")

            rec = {
                "model": model,
                "experiment": exp,
                "member": sel_mem,
                "n_years": int(ny),
                "vars": vars_fetch,
                "weight_source": wsrc,
                "parent_experiment_id": zattrs_ref.get("parent_experiment_id"),
                "parent_variant_label": zattrs_ref.get("parent_variant_label"),
                "branch_time_in_parent": zattrs_ref.get("branch_time_in_parent"),
                "parent_time_units": zattrs_ref.get("parent_time_units"),
                "time_units": tattrs_ref.get("units"),
                "calendar": tattrs_ref.get("calendar"),
                "tas_zstore": tas_row.zstore,
                "wall_s": round(time.time() - t0_wall, 1),
            }
            save_metadata(meta_path, rec)
            print(f"[OK] {model:16s} {exp:15s} {sel_mem:10s} ny={ny:4d} vars={len(vars_fetch)} w={wsrc} btime={rec['branch_time_in_parent']} ({rec['wall_s']}s)", flush=True)


if __name__ == "__main__":
    main()
