#!/usr/bin/env python3
"""Rebuild data/damip_bundle.npz from pinned Pangeo CMIP6 GCS Zarr stores.

All Zarr store URLs and exact CMIP6 version numbers are pinned in
scripts/damip_manifest.json (sourced from gs://cmip6 / pangeo-cmip6.csv).

Usage:
  python3 scripts/build_damip_bundle.py [--out data/damip_bundle.npz] [--cache-dir /path/to/cache]
"""
import argparse
import json
import os
import tempfile
import time
import warnings
import gcsfs
import numpy as np
import xarray as xr

warnings.filterwarnings("ignore")

SCALE_2D = 200.0  # 0.005 K int16 quantization
LAT25 = np.linspace(-88.75, 88.75, 72)
LON25 = np.linspace(1.25, 358.75, 144)


def sorted_cell_bounds(lat):
    mids = 0.5 * (lat[:-1] + lat[1:])
    b = np.empty((len(lat), 2), dtype=float)
    b[0, 0] = -90.0
    b[1:, 0] = mids
    b[:-1, 1] = mids
    b[-1, 1] = 90.0
    return np.clip(b, -90.0, 90.0)


def cell_area_lat_weights(lat):
    lb = sorted_cell_bounds(np.asarray(lat, float))
    w = 0.5 * (np.sin(np.deg2rad(lb[:, 1])) - np.sin(np.deg2rad(lb[:, 0])))
    return w / np.sum(w)


def conservative_regrid_2d(src_lat, src_lon, src, tgt_lat, tgt_lon, min_valid_frac=0.5):
    sl = np.asarray(src_lat, float)
    so = np.asarray(src_lon, float)
    a = np.asarray(src, float)
    if sl[0] > sl[-1]:
        sl = sl[::-1]
        a = a[..., ::-1, :]
    so_w = np.mod(so, 360.0)
    ord_lon = np.argsort(so_w)
    so_w = so_w[ord_lon]
    a = a[..., :, ord_lon]

    sb = sorted_cell_bounds(sl)
    tb = sorted_cell_bounds(tgt_lat)
    ss, ts = np.sin(np.deg2rad(sb)), np.sin(np.deg2rad(tb))
    lo = np.maximum(ts[:, 0:1], ss[None, :, 0])
    hi = np.minimum(ts[:, 1:2], ss[None, :, 1])
    W_lat = np.maximum(0.0, hi - lo) / (ts[:, 1:2] - ts[:, 0:1])

    def lon_b(x):
        dl = np.median(np.diff(x))
        return np.column_stack([x - 0.5 * dl, x + 0.5 * dl])

    s_lb, t_lb = lon_b(so_w), lon_b(np.mod(tgt_lon, 360.0))
    W_lon = np.zeros((len(tgt_lon), len(so_w)), dtype=float)
    for sh in (-360.0, 0.0, 360.0):
        lo = np.maximum(t_lb[:, 0:1], (s_lb[:, 0] + sh)[None, :])
        hi = np.minimum(t_lb[:, 1:2], (s_lb[:, 1] + sh)[None, :])
        W_lon += np.maximum(0.0, hi - lo)
    W_lon /= (t_lb[:, 1:2] - t_lb[:, 0:1])

    ndim = a.ndim
    a3 = a[None] if ndim == 2 else a
    v = np.isfinite(a3).astype(float)
    z = np.where(np.isfinite(a3), a3, 0.0)
    num = np.einsum("ij,tjk,lk->til", W_lat, z, W_lon, optimize=True)
    den = np.einsum("ij,tjk,lk->til", W_lat, v, W_lon, optimize=True)
    out = np.where(den >= min_valid_frac, num / np.maximum(den, 1e-12), np.nan)
    return out[0] if ndim == 2 else out


def pack_i16(arr, scale=SCALE_2D):
    q = np.rint(arr * scale)
    q = np.clip(q, -32767, 32767)
    return np.where(np.isfinite(arr), q, -32768).astype(np.int16)


def open_zarr_retry(fs, zstore, retries=4):
    last_err = None
    for attempt in range(retries):
        try:
            return xr.open_zarr(fs.get_mapper(zstore), consolidated=True, use_cftime=True)
        except Exception as e:
            last_err = e
            time.sleep(2.0 * (attempt + 1))
    raise last_err


def gm_annual(fs, zstore, var, years_slice=None, n_yr=None):
    ds = open_zarr_retry(fs, zstore)
    da = ds[var]
    if years_slice is not None:
        da = da.sel(time=slice(str(years_slice[0]), str(years_slice[1])))
    elif n_yr is not None:
        da = da.isel(time=slice(0, n_yr * 12))
    lat = ds["lat"].values.astype(float)
    w_lat = cell_area_lat_weights(lat)
    arr = da.values.astype(np.float64)
    ny = arr.shape[0] // 12
    arr = arr[: ny * 12].reshape(ny, 12, arr.shape[1], arr.shape[2]).mean(axis=1)
    # Zonal mean then spherical-area-weighted meridional mean
    gm = np.sum(np.nanmean(arr, axis=2) * w_lat[None, :], axis=1)
    ds.close()
    return gm.astype(np.float32)


def ts_2d_annual(fs, zstore, years_slice=(1850, 2014)):
    ds = open_zarr_retry(fs, zstore)
    da = ds["ts"].sel(time=slice(str(years_slice[0]), str(years_slice[1])))
    lat = ds["lat"].values.astype(float)
    lon = ds["lon"].values.astype(float)
    arr = da.values.astype(np.float64)
    ny = arr.shape[0] // 12
    ann = arr[: ny * 12].reshape(ny, 12, arr.shape[1], arr.shape[2]).mean(axis=1)
    ds.close()
    return lat, lon, ann


def build_model(fs, model, spec):
    t0 = time.time()
    pfx = f"{model}__"
    out = {}

    # Load sftlf ocean mask if available
    sftlf = None
    if spec.get("sftlf") is not None:
        ds_lf = open_zarr_retry(fs, spec["sftlf"]["zstore"])
        sftlf = ds_lf["sftlf"].values.astype(np.float64)
        ds_lf.close()

    # DECK: piControl & abrupt-4xCO2
    for exp in ("piControl", "abrupt-4xCO2"):
        es = spec["deck"][exp]
        out[f"{pfx}{exp}_member"] = np.array(es["member"])
        for var in ("tas", "rsdt", "rsut", "rlut"):
            zstore, _ = es["zstores"][var]
            out[f"{pfx}{exp}_{var}_gm"] = gm_annual(fs, zstore, var, n_yr=es["n_yr"])

    # DAMIP: historical, hist-GHG, hist-aer, hist-nat
    for exp in ("historical", "hist-GHG", "hist-aer", "hist-nat"):
        es = spec["damip"][exp]
        mems = es["members"]
        if not mems:
            continue
        out[f"{pfx}{exp}_members"] = np.array(mems)
        out[f"{pfx}{exp}_n_2d"] = np.int32(es["n_2d"])
        for var in ("tas", "rsdt", "rsut", "rlut"):
            rows = [gm_annual(fs, es["zstores"][f"{mem}__{var}"][0], var, years_slice=(1850, 2014)) for mem in mems]
            out[f"{pfx}{exp}_{var}_gm"] = np.stack(rows, axis=0)
        # 2D surface temperature anomalies (first n_2d members)
        n2d = es["n_2d"]
        if n2d > 0:
            anoms = []
            lat_s = lon_s = None
            for mem in mems[:n2d]:
                lat_s, lon_s, ann = ts_2d_annual(fs, es["zstores"][f"{mem}__ts"][0], years_slice=(1850, 2014))
                anoms.append(ann - ann[:30].mean(axis=0, keepdims=True))
            em_anom = np.mean(anoms, axis=0)
            if sftlf is not None:
                em_anom = np.where(sftlf[None, :, :] < 1.0, em_anom, np.nan)
            rg = conservative_regrid_2d(lat_s, lon_s, em_anom, LAT25, LON25)
            out[f"{pfx}{exp}_ts_2d_em_anom_i16"] = pack_i16(rg)

    # RFMIP: piClim-*
    for rexp, es in spec["rfmip"].items():
        out[f"{pfx}{rexp}_member"] = np.array(es["member"])
        ys = (1850, 2014) if rexp == "piClim-histall" else None
        ny = es.get("n_yr") if rexp != "piClim-histall" else None
        rad_arrs = {}
        for var in ("rsdt", "rsut", "rlut"):
            zstore, _ = es["zstores"][var]
            rad_arrs[var] = gm_annual(fs, zstore, var, years_slice=ys, n_yr=ny)
        nmin = min(len(v) for v in rad_arrs.values())
        for var, arr in rad_arrs.items():
            out[f"{pfx}{rexp}_{var}_gm"] = arr[:nmin]

    print(f"  Built {model:16s} ({len(out)} arrays) in {time.time() - t0:.1f}s", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    base = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--manifest", default=os.path.join(base, "damip_manifest.json"))
    ap.add_argument("--out", default=os.path.join(base, "..", "data", "damip_bundle.npz"))
    ap.add_argument("--cache-dir", default=os.path.join(tempfile.gettempdir(), "pc014661_damip_cache"))
    args = ap.parse_args()

    with open(args.manifest) as f:
        manifest = json.load(f)

    models = list(manifest.keys())
    os.makedirs(args.cache_dir, exist_ok=True)
    fs = gcsfs.GCSFileSystem(token="anon")

    bundle = {
        "models": np.array(models),
        "tgt_lat": LAT25.astype(np.float32),
        "tgt_lon": LON25.astype(np.float32),
        "scale_2d": np.float64(SCALE_2D),
    }

    t_all = time.time()
    for m in models:
        cpath = os.path.join(args.cache_dir, f"{m}.npz")
        if os.path.isfile(cpath):
            print(f"  Loading cached {m} from {cpath}", flush=True)
            d = np.load(cpath, allow_pickle=True)
            for k in d.files:
                bundle[k] = d[k]
        else:
            md = build_model(fs, m, manifest[m])
            np.savez_compressed(cpath, **md)
            bundle.update(md)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    np.savez_compressed(args.out, **bundle)
    print(f"Wrote {args.out} ({os.path.getsize(args.out)/1e6:.2f} MB) in {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
