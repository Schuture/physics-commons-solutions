#!/usr/bin/env python3
"""
Lightweight single-process HTTPS Zarr v2 reader for Pangeo CMIP6 data on GCS.
Extracts:
  - Global area-weighted annual means of ts, tas, rsut, rlut, rsdt
  - Regridded 2.5x2.5 deg annual-mean ocean-masked ts (float32)
Saves compact per-model .npz files under --out-dir (default: raw_cache/cmip6/).
"""
import argparse
import os, sys, json, time, zlib
import numpy as np
import pandas as pd
import requests

# Reuse regridder helpers from extract_obs_gf
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extract_obs_gf import cell_area_frac, standardize_grid, conservative_regrid_2d

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TGT_LAT = np.linspace(-88.75, 88.75, 72)
TGT_LON = np.linspace(1.25, 358.75, 144)
OUT_DIR = os.path.join(BASE_DIR, "raw_cache", "cmip6")

SESSION = requests.Session()


def get_json(url, retries=3):
    for i in range(retries):
        try:
            r = SESSION.get(url, timeout=20)
            r.raise_for_status()
            return r.json()
        except Exception as e:
            if i == retries - 1:
                raise
            time.sleep(1.5 * (i + 1))


def get_bytes(url, retries=3):
    for i in range(retries):
        try:
            r = SESSION.get(url, timeout=60)
            if r.status_code == 404:
                return None
            r.raise_for_status()
            return r.content
        except Exception:
            if i == retries - 1:
                raise
            time.sleep(1.5 * (i + 1))


def decode_chunk(raw, za):
    comp = za.get("compressor")
    if comp is not None:
        try:
            import numcodecs
            codec = numcodecs.get_codec(comp)
            buf = codec.decode(raw)
        except ImportError:
            if comp.get("id") == "zlib":
                buf = zlib.decompress(raw)
            else:
                raise ImportError("numcodecs is required to decode non-zlib Zarr chunks (pip install numcodecs)")
    else:
        buf = raw
    arr = np.frombuffer(buf, dtype=za["dtype"])
    return arr


def read_zarr_array(base_url, meta, name, max_t=None, t_start=0):
    """Read a 1D, 2D, or 3D Zarr v2 array (time, lat, lon) over HTTPS."""
    za = meta[f"{name}/.zarray"]
    shape = za["shape"]
    chunks = za["chunks"]
    fill = za.get("fill_value", np.nan)
    if isinstance(fill, str) and fill == "NaN":
        fill = np.nan

    ndim = len(shape)
    if ndim == 1:
        nc = int(np.ceil(shape[0] / chunks[0]))
        parts = []
        for ic in range(nc):
            b = get_bytes(f"{base_url}{name}/{ic}")
            if b is None:
                c = np.full(chunks[0], fill, dtype=za["dtype"])
            else:
                c = decode_chunk(b, za).copy()
            parts.append(c)
        return np.concatenate(parts)[:shape[0]]

    if ndim == 2:
        ny, nx = shape
        cy, cx = chunks
        out = np.full((ny, nx), np.nan, dtype=np.float32)
        for iy in range(int(np.ceil(ny / cy))):
            for ix in range(int(np.ceil(nx / cx))):
                b = get_bytes(f"{base_url}{name}/{iy}.{ix}")
                if b is None:
                    continue
                c = decode_chunk(b, za).reshape(cy, cx)
                y0, x0 = iy * cy, ix * cx
                y1, x1 = min(ny, y0 + cy), min(nx, x0 + cx)
                out[y0:y1, x0:x1] = c[:y1 - y0, :x1 - x0]
        return out

    # 3D (time, lat, lon)
    nt, ny, nx = shape
    ct, cy, cx = chunks
    t0 = t_start
    t1 = nt if max_t is None else min(nt, t_start + max_t)
    out = np.full((t1 - t0, ny, nx), np.nan, dtype=np.float32)
    ic_lo = t0 // ct
    ic_hi = (t1 - 1) // ct
    ncy = int(np.ceil(ny / cy))
    ncx = int(np.ceil(nx / cx))
    for it in range(ic_lo, ic_hi + 1):
        gt0 = it * ct
        gt1 = min(nt, gt0 + ct)
        st0 = max(gt0, t0)
        st1 = min(gt1, t1)
        for iy in range(ncy):
            for ix in range(ncx):
                b = get_bytes(f"{base_url}{name}/{it}.{iy}.{ix}")
                if b is None:
                    continue
                c = decode_chunk(b, za).reshape(ct, cy, cx)
                y0, x0 = iy * cy, ix * cx
                y1, x1 = min(ny, y0 + cy), min(nx, x0 + cx)
                out[st0 - t0:st1 - t0, y0:y1, x0:x1] = c[st0 - gt0:st1 - gt0, :y1 - y0, :x1 - x0]
    return out


def fetch_var_annual(zstore, var, exp_name="", max_years=None, keep_2d=False, sftlf_mask=None):
    """Fetch a monthly Amon variable, return (years, global_mean, [optional regridded 2.5deg annual 3D])."""
    base = zstore.replace("gs://", "https://storage.googleapis.com/")
    if not base.endswith("/"):
        base += "/"
    meta = get_json(base + ".zmetadata")["metadata"]
    lat = read_zarr_array(base, meta, "lat").astype(float)
    lon = read_zarr_array(base, meta, "lon").astype(float)
    n_months = int(meta[f"{var}/.zarray"]["shape"][0])
    n_complete_yrs = n_months // 12
    assert n_complete_yrs > 0, f"Empty time array for {zstore} {var}"

    # Use canonical CMIP6 experiment start years to avoid Pangeo per-chunk time-unit serialization bugs
    if exp_name == "historical":
        assert n_complete_yrs == 165, f"Unexpected historical len {n_complete_yrs} for {zstore} {var}"
        yrs_clean = np.arange(1850, 2015)
        idx_yrs = np.arange(165)
    elif exp_name.startswith("ssp"):
        assert n_complete_yrs >= 86, f"Unexpected {exp_name} len {n_complete_yrs} for {zstore} {var}"
        yrs_clean = np.arange(2015, 2101)
        idx_yrs = np.arange(86)
    else:
        # piControl, abrupt-4xCO2: index cleanly from year 0
        use_y = n_complete_yrs if max_years is None else min(n_complete_yrs, max_years)
        yrs_clean = np.arange(0, use_y)
        idx_yrs = np.arange(use_y)

    t_start = 0
    t_len = int(len(idx_yrs) * 12)
    data = read_zarr_array(base, meta, var, max_t=t_len, t_start=t_start)
    # Mask CMIP6 fill value
    data[(np.abs(data) > 1e10) | ~np.isfinite(data)] = np.nan

    nyr = len(idx_yrs)
    ny, nx = data.shape[1], data.shape[2]
    ann = np.empty((nyr, ny, nx), dtype=np.float32)
    for k in range(nyr):
        with np.errstate(invalid="ignore"):
            ann[k] = np.nanmean(data[k * 12:(k + 1) * 12], axis=0)

    lat_s, lon_s, ann_s = standardize_grid(lat, lon, ann)
    w = cell_area_frac(lat_s, lon_s)
    valid = np.isfinite(ann_s)
    gm = np.nansum(ann_s * w[None, :, :], axis=(1, 2)) / np.sum(valid * w[None, :, :], axis=(1, 2))

    reg = None
    if keep_2d:
        if sftlf_mask is not None and sftlf_mask.shape == (ny, nx):
            ann_s = np.where(sftlf_mask[None, :, :], ann_s, np.nan)
        reg = conservative_regrid_2d(lat_s, lon_s, ann_s, TGT_LAT, TGT_LON, min_valid_frac=0.5).astype(np.float32)
    return yrs_clean, gm.astype(np.float32), reg


def fetch_sftlf(df, model):
    sub = df[(df["source_id"] == model) & (df["variable_id"] == "sftlf") & (df["table_id"] == "fx")]
    if len(sub) == 0:
        return None, None, None
    # Prefer piControl or historical
    sub = sub.sort_values("version", ascending=False)
    zstore = sub.iloc[0]["zstore"]
    base = zstore.replace("gs://", "https://storage.googleapis.com/")
    if not base.endswith("/"):
        base += "/"
    meta = get_json(base + ".zmetadata")["metadata"]
    lat = read_zarr_array(base, meta, "lat").astype(float)
    lon = read_zarr_array(base, meta, "lon").astype(float)
    sft = read_zarr_array(base, meta, "sftlf").astype(float)
    sft[np.abs(sft) > 1e5] = np.nan
    lat_s, lon_s, sft_s = standardize_grid(lat, lon, sft)
    # sftlf units: % (0-100) or fraction (0-1)
    ocean = (sft_s < 1.0) if np.nanmax(sft_s) > 1.5 else (sft_s < 0.01)
    return lat_s, lon_s, ocean


def pick_member(df, model, exp, vars_need, prefer=None):
    sub = df[(df["source_id"] == model) & (df["experiment_id"] == exp) & (df["table_id"] == "Amon") & (df["variable_id"].isin(vars_need))]
    sets = [set(sub[sub["variable_id"] == v]["member_id"]) for v in vars_need]
    common = set.intersection(*sets) if sets else set()
    if not common:
        return None
    if prefer and prefer in common:
        return prefer
    # Sort to prefer r1i1p1f1, then r1i1p1f2, r1i1p1f3, etc.
    def key(m):
        import re
        nums = [int(x) for x in re.findall(r"\d+", m)]
        return (nums[0], nums[1], nums[2], nums[3]) if len(nums) >= 4 else (999, 999, 999, 999)
    return sorted(common, key=key)[0]


def get_zstore(df, model, exp, member, var):
    sub = df[(df["source_id"] == model) & (df["experiment_id"] == exp) & (df["member_id"] == member) & (df["table_id"] == "Amon") & (df["variable_id"] == var)]
    sub = sub.sort_values("version", ascending=False)
    return sub.iloc[0]["zstore"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--catalog", default=os.path.join(BASE_DIR, "raw_cache", "pangeo-cmip6.csv"))
    ap.add_argument("--out-dir", default=OUT_DIR)
    ap.add_argument("models", nargs="*")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    df = pd.read_csv(args.catalog)
    models = args.models if args.models else [
        "CanESM5", "CNRM-CM6-1", "IPSL-CM6A-LR", "MIROC6", "MPI-ESM1-2-LR",
        "CESM2", "UKESM1-0-LL", "GISS-E2-1-G", "ACCESS-CM2", "GFDL-ESM4",
        "MRI-ESM2-0", "EC-Earth3", "INM-CM5-0", "CMCC-CM2-SR5",
    ]
    vars_need = ["ts", "tas", "rsut", "rlut", "rsdt"]

    for model in models:
        out_path = os.path.join(args.out_dir, f"{model}.npz")
        if os.path.exists(out_path):
            print(f"[SKIP] {model} already exists")
            continue
        t0 = time.time()
        print(f"\n=== Fetching {model} ===")
        try:
            _, _, ocean_mask = fetch_sftlf(df, model)
            if ocean_mask is None:
                print(f"  WARN: no sftlf for {model}")
            else:
                print(f"  sftlf ocean frac (unweighted cells): {ocean_mask.mean():.3f}")
        except Exception as e:
            print(f"  WARN: sftlf failed for {model}: {e}")
            ocean_mask = None

        store = {"tgt_lat": TGT_LAT, "tgt_lon": TGT_LON}
        # Pick consistent variant if possible
        m_ref = pick_member(df, model, "historical", vars_need)
        ok_model = True
        exps = [
            ("piControl", 300),
            ("abrupt-4xCO2", 150),
            ("historical", 165),
            ("ssp126", 86),
            ("ssp245", 86),
            ("ssp370", 86),
            ("ssp585", 86),
        ]
        for exp, max_y in exps:
            mem = pick_member(df, model, exp, vars_need, prefer=m_ref)
            if mem is None:
                print(f"  MISS {exp}")
                ok_model = False
                continue
            store[f"{exp}_member"] = mem
            for v in vars_need:
                zs = get_zstore(df, model, exp, mem, v)
                keep2d = (v == "ts")
                yrs, gm, reg = fetch_var_annual(
                    zs, v, exp_name=exp, max_years=max_y,
                    keep_2d=keep2d, sftlf_mask=ocean_mask,
                )
                assert len(gm) == len(yrs), f"Length mismatch {model} {exp} {v}"
                if v == "ts":
                    store[f"{exp}_years"] = yrs
                    store[f"{exp}_ts_2d"] = reg
                store[f"{exp}_{v}_gm"] = gm
            # Quick sanity: N = rsdt - rsut - rlut
            n_gm = store[f"{exp}_rsdt_gm"] - store[f"{exp}_rsut_gm"] - store[f"{exp}_rlut_gm"]
            t_gm = store[f"{exp}_tas_gm"]
            if exp.startswith("ssp") and "historical_tas_gm" in store:
                gap = abs(float(t_gm[0]) - float(store["historical_tas_gm"][-1]))
                if gap > 1.5:
                    print(f"  WARN continuity gap {model} {exp}: {gap:.2f} K (tas[0]={t_gm[0]:.2f} vs hist[-1]={store['historical_tas_gm'][-1]:.2f})")
            print(f"  {exp:13s} ({mem}): yrs={store[f'{exp}_years'][0]}-{store[f'{exp}_years'][-1]} (n={len(t_gm)}), tas[0]={t_gm[0]:.2f}, tas[-1]={t_gm[-1]:.2f}, N_mean={n_gm.mean():+.2f}")

        if ok_model:
            np.savez_compressed(out_path, **store)
            print(f"  SAVED {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB) in {time.time()-t0:.1f}s")
        else:
            print(f"  INCOMPLETE {model}, saving partial")
            np.savez_compressed(out_path, **store)


if __name__ == "__main__":
    main()
