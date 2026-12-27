#!/usr/bin/env python3
"""Rebuild data/obs_sst_compact.npz from pinned public observational archives.

Sources (all public, pinned to years <= 2024):
  - NOAA ERSSTv5 (monthly, 2 deg, 1854-2024):
      ftp://ftp2.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc
  - JMA COBE-SST (v1, monthly, 1 deg, 1891-2022):
      ftp://ftp2.psl.noaa.gov/Datasets/COBE/sst.mon.mean.nc
  - JMA COBE-SST2 (monthly, 1 deg, 1850-2024):
      ftp://ftp2.psl.noaa.gov/Datasets/COBE2/sst.mon.mean.nc
  - Kaplan Extended SST V2 (monthly anomalies, 5 deg, 1856-2022):
      ftp://ftp2.psl.noaa.gov/Datasets/kaplan_sst/sst.mon.anom.nc
  - Met Office HadISST1 (monthly, 1 deg, 1870-2024):
      https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz
  - Met Office HadCRUT.5.2.0.0 analysis ensemble mean (monthly, 5 deg, 1850-2024):
      https://www.metoffice.gov.uk/hadobs/hadcrut5/data/HadCRUT.5.2.0.0/analysis/HadCRUT.5.2.0.0.analysis.anomalies.ensemble_mean.nc

Usage:
  python3 scripts/build_obs_sst_compact.py [--raw-dir /path/to/cache] [--out data/obs_sst_compact.npz]
"""
import argparse
import gzip
import os
import shutil
import tempfile
import urllib.request
import warnings
import numpy as np
import xarray as xr

warnings.filterwarnings("ignore", category=RuntimeWarning, message="Mean of empty slice")

SCALE_2D = 200.0  # 0.005 K int16 quantization
MAX_YEAR = 2024

SOURCES = {
    "ersst_v5": {
        "url": "ftp://ftp2.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc",
        "fname": "ersst_v5.nc",
        "var": "sst",
        "regrid_2p5": True,
        "base_years": (1900, 1929),
    },
    "cobe1": {
        "url": "ftp://ftp2.psl.noaa.gov/Datasets/COBE/sst.mon.mean.nc",
        "fname": "cobe1.nc",
        "var": "sst",
        "regrid_2p5": True,
        "base_years": (1900, 1929),
    },
    "cobe2": {
        "url": "ftp://ftp2.psl.noaa.gov/Datasets/COBE2/sst.mon.mean.nc",
        "fname": "cobe2.nc",
        "var": "sst",
        "regrid_2p5": True,
        "base_years": (1900, 1929),
        "save_1p25_diff": True,
    },
    "hadisst": {
        "url": "https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz",
        "fname": "HadISST_sst.nc",
        "gzipped": True,
        "var": "sst",
        "regrid_2p5": True,
        "base_years": (1900, 1929),
        "save_1p25_diff": True,
    },
    "kaplan": {
        "url": "ftp://ftp2.psl.noaa.gov/Datasets/kaplan_sst/sst.mon.anom.nc",
        "fname": "kaplan.nc",
        "var": "sst",
        "regrid_2p5": False,
        "base_years": (1900, 1929),
    },
    "hadcrut5": {
        "url": "https://www.metoffice.gov.uk/hadobs/hadcrut5/data/HadCRUT.5.2.0.0/analysis/HadCRUT.5.2.0.0.analysis.anomalies.ensemble_mean.nc",
        "fname": "hadcrut5_5.2.0.0.nc",
        "var": "tas_mean",
        "regrid_2p5": False,
        "base_years": None,  # already anomalies rel 1961-1990
    },
}


def sorted_cell_bounds(lat):
    mids = 0.5 * (lat[:-1] + lat[1:])
    b = np.empty((len(lat), 2), dtype=float)
    b[0, 0] = -90.0
    b[1:, 0] = mids
    b[:-1, 1] = mids
    b[-1, 1] = 90.0
    return np.clip(b, -90.0, 90.0)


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
    out = np.where(np.isfinite(arr), q, -32768).astype(np.int16)
    return out


def download_if_needed(spec, raw_dir):
    os.makedirs(raw_dir, exist_ok=True)
    dst = os.path.join(raw_dir, spec["fname"])
    if os.path.isfile(dst) and os.path.getsize(dst) > 10000:
        return dst
    url = spec["url"]
    if spec.get("gzipped"):
        gz_dst = dst + ".gz"
        print(f"Downloading {url} -> {gz_dst}", flush=True)
        urllib.request.urlretrieve(url, gz_dst)
        with gzip.open(gz_dst, "rb") as fin, open(dst, "wb") as fout:
            shutil.copyfileobj(fin, fout)
        os.remove(gz_dst)
    else:
        print(f"Downloading {url} -> {dst}", flush=True)
        urllib.request.urlretrieve(url, dst)
    return dst


def load_annual_field(path, varname, is_hadisst=False, max_year=MAX_YEAR):
    ds = xr.open_dataset(path)
    lat_name = [c for c in ds.coords if "lat" in c.lower()][0]
    lon_name = [c for c in ds.coords if "lon" in c.lower()][0]
    lat = ds[lat_name].values.astype(float)
    lon = ds[lon_name].values.astype(float)
    da = ds[varname]
    years_all = da["time"].dt.year.values
    arr_m = da.values.astype(np.float64)
    ds.close()

    if is_hadisst:
        # HadISST encodes sea-ice cells as -1000.0 C (and missing as NaN or <= -100)
        arr_m = np.where(arr_m < -100.0, np.nan, arr_m)
    else:
        arr_m = np.where(np.abs(arr_m) > 1e5, np.nan, arr_m)

    # Keep only complete 12-month calendar years <= max_year
    uniq_y, counts = np.unique(years_all, return_counts=True)
    valid_y = uniq_y[(counts == 12) & (uniq_y <= max_year)]
    ann = np.empty((len(valid_y), arr_m.shape[1], arr_m.shape[2]), dtype=np.float64)
    for i, y in enumerate(valid_y):
        sub = arr_m[years_all == y]
        with np.errstate(invalid="ignore"):
            ann[i] = np.nanmean(sub, axis=0)

    # Ensure ascending latitude and [0, 360) longitude for canonical storage
    if lat[0] > lat[-1]:
        lat = lat[::-1]
        ann = ann[:, ::-1, :]
    lon_w = np.mod(lon, 360.0)
    ord_lon = np.argsort(lon_w)
    lon_w = lon_w[ord_lon]
    ann = ann[:, :, ord_lon]
    return valid_y.astype(np.int32), lat, lon_w, ann


def main():
    ap = argparse.ArgumentParser()
    base = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--raw-dir", default=os.path.join(tempfile.gettempdir(), "pc014661_obs_raw"))
    ap.add_argument("--out", default=os.path.join(base, "..", "data", "obs_sst_compact.npz"))
    args = ap.parse_args()

    lat25 = np.linspace(-88.75, 88.75, 72)
    lon25 = np.linspace(1.25, 358.75, 144)
    lat125 = np.linspace(-89.375, 89.375, 144)
    lon125 = np.linspace(0.625, 359.375, 288)

    out = {"scale_2d": np.float64(SCALE_2D)}

    for name, spec in SOURCES.items():
        path = download_if_needed(spec, args.raw_dir)
        yrs, lat, lon, ann = load_annual_field(path, spec["var"], is_hadisst=(name == "hadisst"))
        print(f"Loaded {name:10s}: years {yrs[0]}-{yrs[-1]} ({len(yrs)} yr), native ({len(lat)}, {len(lon)})", flush=True)

        if spec["base_years"] is not None:
            b0, b1 = spec["base_years"]
            mb = (yrs >= b0) & (yrs <= b1)
            with np.errstate(invalid="ignore"):
                clim = np.nanmean(ann[mb], axis=0, keepdims=True)
            anom_nat = ann - clim
        else:
            anom_nat = ann

        if spec.get("save_1p25_diff"):
            m_late = (yrs >= 1980) & (yrs <= 2014)
            m_mid = (yrs >= 1950) & (yrs <= 1979)
            with np.errstate(invalid="ignore"):
                diff_nat = np.nanmean(anom_nat[m_late], axis=0) - np.nanmean(anom_nat[m_mid], axis=0)
            diff_125 = conservative_regrid_2d(lat, lon, diff_nat, lat125, lon125)
            out[f"{name}_1p25_e1980_2014_m_1950_1979"] = diff_125.astype(np.float32)
            out[f"{name}_1p25_lat"] = lat125.astype(np.float32)
            out[f"{name}_1p25_lon"] = lon125.astype(np.float32)

        if spec["regrid_2p5"]:
            anom_out = conservative_regrid_2d(lat, lon, anom_nat, lat25, lon25)
            lat_out, lon_out = lat25, lon25
        else:
            anom_out = anom_nat
            lat_out, lon_out = lat, lon

        out[f"{name}_years"] = yrs
        out[f"{name}_lat"] = lat_out.astype(np.float32)
        out[f"{name}_lon"] = lon_out.astype(np.float32)
        out[f"{name}_anom_i16"] = pack_i16(anom_out)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    np.savez_compressed(args.out, **out)
    print(f"Wrote {args.out} ({os.path.getsize(args.out)/1e6:.2f} MB)", flush=True)


if __name__ == "__main__":
    main()
