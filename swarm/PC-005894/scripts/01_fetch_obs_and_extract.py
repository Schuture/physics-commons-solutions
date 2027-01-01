#!/usr/bin/env python3
"""
Step 1 for PC-005894: Download and extract observational SST indices & tropical Pacific fields
from four independent instrumental SST products:
  1. NOAA ERSSTv5 (1854-2026)
  2. UK Met Office HadISST1 (1870-2026)
  3. JMA COBE-SST2 (1850-2026)
  4. Kaplan Extended SST v2 (1856-2026)

Crops immediately to compact monthly indices + regridded 2x2 deg tropical Pacific SST
(20S-20N, 120E-80W) and deletes raw global NetCDF files from .tmp/PC-005894/raw/.
"""
import os, gzip, shutil, time, json, warnings
import numpy as np
import pandas as pd
import requests
import h5py
from scipy.io import netcdf_file
from scipy.interpolate import RegularGridInterpolator

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA_DIR = os.path.join(ROOT, "data")
TMP_BASE = os.environ.get("TMPDIR", os.path.join(ROOT, "..", ".tmp"))
RAW_DIR = os.path.abspath(os.path.join(TMP_BASE, "PC-005894", "raw"))
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(RAW_DIR, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; research-pc005894/1.0)"}

OBS_SOURCES = {
    "ERSSTv5": {
        "url": "https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc",
        "filename": "ersstv5.nc",
        "gzip": False,
    },
    "HadISST1": {
        "url": "https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz",
        "filename": "hadisst1.nc.gz",
        "gzip": True,
    },
    "COBE2": {
        "url": "https://downloads.psl.noaa.gov/Datasets/COBE2/sst.mon.mean.nc",
        "filename": "cobe2.nc",
        "gzip": False,
    },
    "KaplanV2": {
        "url": "https://downloads.psl.noaa.gov/Datasets/kaplan_sst/sst.mon.anom.nc",
        "filename": "kaplan_v2.nc",
        "gzip": False,
    },
}


def download_file(url, dest):
    t0 = time.time()
    with requests.get(url, headers=HEADERS, stream=True, timeout=60) as r:
        r.raise_for_status()
        with open(dest, "wb") as f:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    f.write(chunk)
    dt = time.time() - t0
    mb = os.path.getsize(dest) / 1e6
    print(f"  Downloaded {os.path.basename(dest)}: {mb:.1f} MB in {dt:.1f}s ({mb/max(dt,1e-3):.1f} MB/s)", flush=True)


def parse_time_units(time_vals, units_str):
    """Parse 'days since YYYY-MM-DD...' or 'months since...' into (year, month) arrays."""
    u = units_str.decode() if isinstance(units_str, bytes) else str(units_str)
    u_low = u.lower().strip()
    import datetime
    parts = u_low.split("since")
    step = parts[0].strip()
    ref_str = parts[1].strip().split()[0]
    ref_parts = [int(x) for x in ref_str.split("-")]
    ref_dt = datetime.datetime(ref_parts[0], ref_parts[1], ref_parts[2])
    years, months = [], []
    if "day" in step:
        for v in time_vals:
            dt = ref_dt + datetime.timedelta(days=float(v))
            years.append(dt.year)
            months.append(dt.month)
    elif "month" in step:
        for v in time_vals:
            m_tot = (ref_dt.year * 12 + (ref_dt.month - 1)) + int(round(float(v)))
            years.append(m_tot // 12)
            months.append((m_tot % 12) + 1)
    elif "hour" in step:
        for v in time_vals:
            dt = ref_dt + datetime.timedelta(hours=float(v))
            years.append(dt.year)
            months.append(dt.month)
    else:
        raise ValueError(f"Unsupported time units: {u}")
    return np.array(years, dtype=int), np.array(months, dtype=int)


def read_nc_sst(path, name):
    """Read (sst, lat, lon, years, months) from NetCDF3 or NetCDF4/HDF5."""
    try:
        with h5py.File(path, "r") as hf:
            keys = list(hf.keys())
            var = "sst" if "sst" in keys else [k for k in keys if hf[k].ndim == 3][0]
            lat_k = "lat" if "lat" in keys else "latitude"
            lon_k = "lon" if "lon" in keys else "longitude"
            time_k = "time"
            lat = np.array(hf[lat_k][:], dtype=np.float64)
            lon = np.array(hf[lon_k][:], dtype=np.float64)
            tvals = np.array(hf[time_k][:], dtype=np.float64)
            units = hf[time_k].attrs.get("units", "days since 1800-01-01")
            ds = hf[var]
            raw = np.array(ds[:], dtype=np.float64)
            fill = ds.attrs.get("_FillValue", ds.attrs.get("missing_value", None))
            scale = ds.attrs.get("scale_factor", 1.0)
            offset = ds.attrs.get("add_offset", 0.0)
            if isinstance(fill, np.ndarray): fill = fill.flat[0]
            if isinstance(scale, np.ndarray): scale = scale.flat[0]
            if isinstance(offset, np.ndarray): offset = offset.flat[0]
            if fill is not None:
                raw[np.isclose(raw, float(fill))] = np.nan
            sst = raw * float(scale) + float(offset)
    except Exception:
        with netcdf_file(path, "r", mmap=False) as nf:
            keys = list(nf.variables.keys())
            var = "sst" if "sst" in keys else [k for k in keys if nf.variables[k].ndim == 3][0]
            lat_k = "lat" if "lat" in keys else "latitude"
            lon_k = "lon" if "lon" in keys else "longitude"
            time_k = "time"
            lat = np.array(nf.variables[lat_k].data, dtype=np.float64)
            lon = np.array(nf.variables[lon_k].data, dtype=np.float64)
            tvals = np.array(nf.variables[time_k].data, dtype=np.float64)
            units = getattr(nf.variables[time_k], "units", "days since 1800-01-01")
            vobj = nf.variables[var]
            raw = np.array(vobj.data, dtype=np.float64)
            fill = getattr(vobj, "_FillValue", getattr(vobj, "missing_value", None))
            scale = getattr(vobj, "scale_factor", 1.0)
            offset = getattr(vobj, "add_offset", 0.0)
            if fill is not None:
                raw[np.isclose(raw, float(fill))] = np.nan
            sst = raw * float(scale) + float(offset)

    # Mask extreme/invalid values (e.g. HadISST sea-ice code -1000 or Kelvin > 200)
    sst[(sst < -100.0) | (sst > 400.0)] = np.nan
    if name == "HadISST1":
        # HadISST marks sea-ice as -1000 (already masked) and -1.8 C; mask ice-covered cells if < -1.79? Keep -1.8 C ocean, -1000 already NaN.
        pass
    if np.nanmean(sst) > 200.0:
        sst = sst - 273.15

    # Normalize longitude to [0, 360) and sort ascending
    lon360 = np.mod(lon, 360.0)
    lon_idx = np.argsort(lon360)
    lon360 = lon360[lon_idx]
    sst = sst[:, :, lon_idx]

    # Sort latitude ascending
    if lat[0] > lat[-1]:
        lat = lat[::-1]
        sst = sst[:, ::-1, :]

    years, months = parse_time_units(tvals, units)
    return sst, lat, lon360, years, months


def area_weighted_box(sst, lat, lon, lat_min, lat_max, lon_min, lon_max):
    """Area-weighted spatial average (cos(lat)) over [lat_min, lat_max] x [lon_min, lon_max] (lon in 0..360)."""
    j = np.where((lat >= lat_min) & (lat <= lat_max))[0]
    if lon_min <= lon_max:
        i = np.where((lon >= lon_min) & (lon <= lon_max))[0]
    else:
        i = np.where((lon >= lon_min) | (lon <= lon_max))[0]
    sub = sst[:, j, :][:, :, i]
    w_lat = np.cos(np.deg2rad(lat[j]))[:, None]
    valid = np.isfinite(sub)
    w = np.broadcast_to(w_lat[None, :, :], sub.shape) * valid
    num = np.nansum(np.where(valid, sub, 0.0) * w, axis=(1, 2))
    den = np.sum(w, axis=(1, 2))
    out = np.where(den > 0, num / den, np.nan)
    return out


def regrid_trop_pac(sst, lat, lon):
    """Bilinearly interpolate monthly SST to standard 2x2 deg equatorial Pacific grid (20S-20N, 120E-280E)."""
    t_lat = np.arange(-20.0, 20.1, 2.0)
    t_lon = np.arange(120.0, 280.1, 2.0)
    # Subset source slightly wider
    j = np.where((lat >= -26.0) & (lat <= 26.0))[0]
    i = np.where((lon >= 114.0) & (lon <= 286.0))[0]
    slat, slon = lat[j], lon[i]
    sub = sst[:, j, :][:, :, i]
    T = sub.shape[0]
    out = np.full((T, len(t_lat), len(t_lon)), np.nan, dtype=np.float32)
    # Vectorized nearest/bilinear via RegularGridInterpolator on valid mask
    # Use simple separable 1D linear weights for speed and NaN handling
    # Actually map NaN-safe bilinear weights once:
    j0 = np.clip(np.searchsorted(slat, t_lat) - 1, 0, len(slat) - 2)
    j1 = j0 + 1
    wy = np.clip((t_lat - slat[j0]) / np.maximum(slat[j1] - slat[j0], 1e-12), 0.0, 1.0)
    i0 = np.clip(np.searchsorted(slon, t_lon) - 1, 0, len(slon) - 2)
    i1 = i0 + 1
    wx = np.clip((t_lon - slon[i0]) / np.maximum(slon[i1] - slon[i0], 1e-12), 0.0, 1.0)

    c00 = sub[:, j0, :][:, :, i0]
    c01 = sub[:, j0, :][:, :, i1]
    c10 = sub[:, j1, :][:, :, i0]
    c11 = sub[:, j1, :][:, :, i1]
    w00 = (1.0 - wy)[None, :, None] * (1.0 - wx)[None, None, :]
    w01 = (1.0 - wy)[None, :, None] * wx[None, None, :]
    w10 = wy[None, :, None] * (1.0 - wx)[None, None, :]
    w11 = wy[None, :, None] * wx[None, None, :]

    num = np.zeros((T, len(t_lat), len(t_lon)), dtype=np.float64)
    den = np.zeros((T, len(t_lat), len(t_lon)), dtype=np.float64)
    for c, w in [(c00, w00), (c01, w01), (c10, w10), (c11, w11)]:
        ok = np.isfinite(c)
        num += np.where(ok, c, 0.0) * (w * ok)
        den += w * ok
    out = np.where(den > 0.25, num / den, np.nan).astype(np.float32)
    return out, t_lat, t_lon


def main():
    rows = []
    npz_dict = {}
    meta = {}

    for name, cfg in OBS_SOURCES.items():
        print(f"\n=== Processing {name} ===", flush=True)
        raw_path = os.path.join(RAW_DIR, cfg["filename"])
        download_file(cfg["url"], raw_path)
        nc_path = raw_path
        if cfg["gzip"]:
            nc_path = raw_path[:-3]
            with gzip.open(raw_path, "rb") as f_in, open(nc_path, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
            os.remove(raw_path)

        sst, lat, lon, years, months = read_nc_sst(nc_path, name)
        print(f"  Shape={sst.shape}, years={years[0]}-{years[-1]}, lat=[{lat[0]:.1f},{lat[-1]:.1f}], lon=[{lon[0]:.1f},{lon[-1]:.1f}]", flush=True)

        # Standard ENSO & background boxes (all longitudes in 0..360)
        nino12 = area_weighted_box(sst, lat, lon, -10, 0, 270, 280)
        nino3 = area_weighted_box(sst, lat, lon, -5, 5, 210, 270)      # 150W-90W
        nino4 = area_weighted_box(sst, lat, lon, -5, 5, 160, 210)      # 160E-150W
        nino34 = area_weighted_box(sst, lat, lon, -5, 5, 190, 240)     # 170W-120W
        # EMI boxes (Ashok et al. 2007)
        emi_a = area_weighted_box(sst, lat, lon, -10, 10, 165, 220)    # 165E-140W
        emi_b = area_weighted_box(sst, lat, lon, -15, 5, 250, 290)     # 110W-70W
        emi_c = area_weighted_box(sst, lat, lon, -10, 20, 125, 145)    # 125E-145E
        # Tropical-mean & global-mean SST
        trop_sst = area_weighted_box(sst, lat, lon, -20, 20, 0, 360)
        gmsst = area_weighted_box(sst, lat, lon, -60, 60, 0, 360)
        # Zonal SST gradient boxes:
        #   Standard West-minus-East: WP (5S-5N, 120E-170E) minus EP (5S-5N, 170W-80W)
        #   Gan et al. (2023) text: WP_gan (5S-5N, 135E-165E) minus CP_gan1 (5S-5N, 185E-215E = 175W-145W)
        #   Gan et al. (2023) Fig. 4a: WP_gan minus CP_gan2 (5S-5N, 195E-215E = 165W-145W)
        wp_std = area_weighted_box(sst, lat, lon, -5, 5, 120, 170)
        ep_std = area_weighted_box(sst, lat, lon, -5, 5, 190, 280)
        wp_gan = area_weighted_box(sst, lat, lon, -5, 5, 135, 165)
        cp_gan1 = area_weighted_box(sst, lat, lon, -5, 5, 185, 215)    # 175W-145W
        cp_gan2 = area_weighted_box(sst, lat, lon, -5, 5, 195, 215)    # 165W-145W
        # AMV (North Atlantic 0-60N, 80W-0 = 280..360) and IPO Tripole (Henley et al. 2015)
        natl = area_weighted_box(sst, lat, lon, 0, 60, 280, 360)
        ipo_r1 = area_weighted_box(sst, lat, lon, 25, 45, 140, 215)    # 140E-145W
        ipo_r2 = area_weighted_box(sst, lat, lon, -10, 10, 170, 270)   # 170E-90W
        ipo_r3 = area_weighted_box(sst, lat, lon, -50, -15, 150, 200)  # 150E-160W
        tpi_ipo = ipo_r2 - 0.5 * (ipo_r1 + ipo_r3)

        df = pd.DataFrame({
            "dataset": name,
            "year": years,
            "month": months,
            "nino12": nino12,
            "nino3": nino3,
            "nino4": nino4,
            "nino34": nino34,
            "emi_a": emi_a,
            "emi_b": emi_b,
            "emi_c": emi_c,
            "trop_sst": trop_sst,
            "gmsst": gmsst,
            "wp_std": wp_std,
            "ep_std": ep_std,
            "wp_gan": wp_gan,
            "cp_gan1": cp_gan1,
            "cp_gan2": cp_gan2,
            "natl_sst": natl,
            "tpi_ipo": tpi_ipo,
        })
        rows.append(df)

        # Regrid tropical Pacific 20S-20N, 120E-280E for EOF/E-C index reproducibility
        tp, t_lat, t_lon = regrid_trop_pac(sst, lat, lon)
        npz_dict[f"{name}_sst"] = tp
        npz_dict[f"{name}_year"] = years.astype(np.int32)
        npz_dict[f"{name}_month"] = months.astype(np.int32)
        npz_dict["lat"] = t_lat.astype(np.float32)
        npz_dict["lon"] = t_lon.astype(np.float32)

        meta[name] = {
            "url": cfg["url"],
            "n_months": int(len(years)),
            "start": f"{years[0]:04d}-{months[0]:02d}",
            "end": f"{years[-1]:04d}-{months[-1]:02d}",
            "native_grid": [int(len(lat)), int(len(lon))],
        }

        # Delete raw global file immediately!
        if os.path.exists(nc_path):
            os.remove(nc_path)
        print(f"  Extracted & deleted raw file for {name}.", flush=True)

    full_df = pd.concat(rows, ignore_index=True)
    csv_out = os.path.join(DATA_DIR, "obs_monthly_indices.csv")
    full_df.to_csv(csv_out, index=False, float_format="%.5f")
    npz_out = os.path.join(DATA_DIR, "obs_trop_pac_sst.npz")
    np.savez_compressed(npz_out, **npz_dict)
    meta_out = os.path.join(DATA_DIR, "obs_manifest.json")
    with open(meta_out, "w") as f:
        json.dump(meta, f, indent=2)
    print(f"\nSaved {csv_out} ({os.path.getsize(csv_out)/1e6:.2f} MB) and {npz_out} ({os.path.getsize(npz_out)/1e6:.2f} MB)")


if __name__ == "__main__":
    main()
