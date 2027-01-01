#!/usr/bin/env python3
"""Download NOAA PSL ICOADS 2-degree Enhanced monthly ship-based cloud cover
(cldc.mean.nc and cldc.nobs.nc, 1982-01 to 2024-12) and bin onto the
Scott/Myers 5x5 deg grid (|lat| <= 65 retained), writing directly to
data/icoads_cld_5deg.npz.
"""
import os, subprocess, datetime, tempfile, shutil, time
import numpy as np
from scipy.io import netcdf_file

_HERE = os.path.dirname(os.path.abspath(__file__))
_SUB = os.path.dirname(os.path.dirname(_HERE))
OUT_DIR = os.path.join(_SUB, "data")
os.makedirs(OUT_DIR, exist_ok=True)
RAW_DIR = tempfile.mkdtemp(prefix="pc010528_icoads_")

TARGET_LAT = np.arange(-87.5, 90.0, 5.0)
TARGET_LON = np.arange(-177.5, 180.0, 5.0)
KEEP_LAT = np.abs(TARGET_LAT) <= 65.0
START_YM = (1982, 1)
END_YM = (2024, 12)
N_MON = (END_YM[0] - START_YM[0]) * 12 + (END_YM[1] - START_YM[1]) + 1
YEARS = np.array([START_YM[0] + m // 12 for m in range(N_MON)], dtype=np.int32)
MONTHS = np.array([1 + m % 12 for m in range(N_MON)], dtype=np.int32)

MIRRORS = [
    "ftp://ftp2.psl.noaa.gov/Datasets/icoads/2degree/enh",
    "https://downloads.psl.noaa.gov/Datasets/icoads/2degree/enh",
]


def download(fname, dest):
    for base in MIRRORS:
        url = f"{base}/{fname}"
        print(f"Downloading {url}", flush=True)
        for attempt in range(3):
            r = subprocess.run(["curl", "-sfL", "--max-time", "120", "-o", dest, url])
            if r.returncode == 0 and os.path.exists(dest) and os.path.getsize(dest) > 100000:
                return dest
            if os.path.exists(dest):
                os.remove(dest)
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {fname}")


def read_nc3(path, var):
    with netcdf_file(path, "r", mmap=False) as f:
        lat = np.array(f.variables["lat"].data, dtype=np.float64)
        lon = np.array(f.variables["lon"].data, dtype=np.float64)
        t = np.array(f.variables["time"].data, dtype=np.float64)
        v = f.variables[var]
        attrs = dict(v._attributes)
        arr = np.array(v.data, dtype=np.float64)
        for mk in ("_FillValue", "missing_value"):
            if mk in attrs:
                mv = float(np.atleast_1d(attrs[mk])[0])
                arr = np.where(arr == mv, np.nan, arr)
        sf = float(np.atleast_1d(attrs.get("scale_factor", 1.0))[0])
        ao = float(np.atleast_1d(attrs.get("add_offset", 0.0))[0])
        arr = arr * sf + ao
    base = datetime.datetime(1800, 1, 1)
    ym = [( (base + datetime.timedelta(days=float(val))).year,
            (base + datetime.timedelta(days=float(val))).month ) for val in t]
    if lat[0] > lat[-1]:
        lat = lat[::-1]
        arr = arr[:, ::-1, :]
    lon = ((lon + 180.0) % 360.0) - 180.0
    order = np.argsort(lon)
    lon = lon[order]
    arr = arr[:, :, order]
    return arr, lat, lon, ym


def subset_time(arr, ym):
    out = np.full((N_MON, arr.shape[1], arr.shape[2]), np.nan, dtype=np.float64)
    idx = {k: i for i, k in enumerate(ym)}
    for m in range(N_MON):
        k = (int(YEARS[m]), int(MONTHS[m]))
        if k in idx:
            out[m] = arr[idx[k]]
    return out


def bin_5deg(cldc, nobs, lat, lon):
    """Observation-count- and cos(lat)-weighted binning to 5x5 deg."""
    out_c = np.full((cldc.shape[0], 36, 72), np.nan, dtype=np.float32)
    out_n = np.zeros((cldc.shape[0], 36, 72), dtype=np.float32)
    wlat = np.cos(np.deg2rad(lat))
    for i, lc in enumerate(TARGET_LAT):
        if not KEEP_LAT[i]:
            continue
        lm = (lat >= lc - 2.5) & (lat < lc + 2.5)
        if not np.any(lm):
            continue
        wl = wlat[lm]
        for j, oc in enumerate(TARGET_LON):
            om = (lon >= oc - 2.5) & (lon < oc + 2.5)
            if not np.any(om):
                continue
            sub_c = cldc[:, lm, :][:, :, om]
            sub_n = nobs[:, lm, :][:, :, om]
            valid = np.isfinite(sub_c) & np.isfinite(sub_n) & (sub_n > 0) & (sub_c >= 0) & (sub_c <= 8.0)
            w = np.where(valid, wl[None, :, None] * np.where(valid, sub_n, 0.0), 0.0)
            ws = w.sum(axis=(1, 2))
            cs = np.where(valid, sub_c * w, 0.0).sum(axis=(1, 2))
            ns = np.where(valid, sub_n, 0.0).sum(axis=(1, 2))
            # Convert oktas (0..8) to percent (0..100)
            out_c[:, i, j] = np.where(ws > 0, (cs / np.where(ws > 0, ws, 1.0)) * 12.5, np.nan).astype(np.float32)
            out_n[:, i, j] = ns.astype(np.float32)
    return out_c, out_n


def main():
    try:
        p_c = download("cldc.mean.nc", os.path.join(RAW_DIR, "cldc.mean.nc"))
        p_n = download("cldc.nobs.nc", os.path.join(RAW_DIR, "cldc.nobs.nc"))
        cldc, lat, lon, ym = read_nc3(p_c, "cldc")
        nobs, _, _, ym_n = read_nc3(p_n, "cldc")
        cldc = subset_time(cldc, ym)
        nobs = subset_time(nobs, ym_n)
        cf5, n5 = bin_5deg(cldc, nobs, lat, lon)
        out_path = os.path.join(OUT_DIR, "icoads_cld_5deg.npz")
        np.savez_compressed(
            out_path,
            years=YEARS, months=MONTHS,
            lat=TARGET_LAT, lon=TARGET_LON,
            cldc_pct=cf5, nobs=n5,
        )
        print(f"Saved {out_path} ({os.path.getsize(out_path)/1e6:.2f} MB)", flush=True)
    finally:
        shutil.rmtree(RAW_DIR, ignore_errors=True)


if __name__ == "__main__":
    main()
