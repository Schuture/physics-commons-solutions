#!/usr/bin/env python3
"""
Download public observed SST reconstructions (NOAA PSL & Met Office) and HadCRUT5 GMST,
and rebuild the offline data files required by reproduce_pc003878.py:
  - data/obs_sst_compact.npz       (ERSSTv5, HadISST1, COBE-SST2, COBE-SST1,
                                    merged HadISST1+OISSTv2, Kaplan 5 deg)
  - data/obs_1p25_1980_2025.npz    (1.25 deg COBE-SST2 & HadISST1, 1980-2025)
  - data/grid_conv_exact_from_1p25.json (10/5/2.5/1.25 deg grid convergence table)
  - data/obs_gmst_annual.csv       (HadCRUT5.1.0.0, HadCRUT5.0.2.0, GISTEMP v4,
                                    NOAAGlobalTemp v6, and CRUTEM5.1.0.0 land annual series)

Self-contained: no external helper modules required beyond standard scientific Python
(numpy, scipy, h5py, pandas, requests).

Usage:
  python3 scripts/download_and_build_obs.py [--raw-dir /path/to/cache] [--data-dir data] [--max-year 2025]
"""
import argparse
import gzip
import json
import os
import re
import shutil
import time
from datetime import datetime, timedelta

import h5py
import numpy as np
import pandas as pd
import requests
from scipy.io import netcdf_file

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

PUBLIC_URLS = {
    "ersst_v5.nc": "https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc",
    "cobe2.nc": "https://downloads.psl.noaa.gov/Datasets/COBE2/sst.mon.mean.nc",
    "cobe1.nc": "https://downloads.psl.noaa.gov/Datasets/COBE/sst.mon.mean.nc",
    "kaplan.nc": "https://downloads.psl.noaa.gov/Datasets/kaplan_sst/sst.mon.anom.nc",
    "oisst_v2.nc": "https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2/sst.mnmean.nc",
    "oisst_lsmask.nc": "https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2/lsmask.nc",
    "hadisst.nc.gz": "https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz",
    "hadcrut5_annual.csv": (
        "https://www.metoffice.gov.uk/hadobs/hadcrut5/data/HadCRUT.5.1.0.0/analysis/"
        "diagnostics/HadCRUT.5.1.0.0.analysis.summary_series.global.annual.csv"
    ),
    "hadcrut5_5020_annual.csv": (
        "https://www.metoffice.gov.uk/hadobs/hadcrut5/data/HadCRUT.5.0.2.0/analysis/"
        "diagnostics/HadCRUT.5.0.2.0.analysis.summary_series.global.annual.csv"
    ),
    "gistemp_glb.csv": "https://data.giss.nasa.gov/gistemp/tabledata_v4/GLB.Ts+dSST.csv",
    "crutem5_annual.csv": (
        "https://www.metoffice.gov.uk/hadobs/crutem5/data/CRUTEM.5.1.0.0/diagnostics/"
        "CRUTEM.5.1.0.0.summary_series.global.annual.csv"
    ),
}

NOAA_GLOBALTEMP_BASE = "https://www.ncei.noaa.gov/data/noaa-global-surface-temperature/v6/access/timeseries/"
NOAA_GLOBALTEMP_DEFAULT = "aravg.ann.land_ocean.90S.90N.v6.0.0.202512.asc"


def make_grid(ddeg):
    nlat = int(round(180.0 / ddeg))
    nlon = int(round(360.0 / ddeg))
    lat = np.linspace(-90.0 + 0.5 * ddeg, 90.0 - 0.5 * ddeg, nlat)
    lon = np.linspace(0.5 * ddeg, 360.0 - 0.5 * ddeg, nlon)
    return lat, lon


def sorted_cell_bounds(lat):
    assert np.all(np.diff(lat) > 0), "lat must be ascending"
    mids = 0.5 * (lat[:-1] + lat[1:])
    bnds = np.empty((len(lat), 2), dtype=float)
    bnds[0, 0] = -90.0
    bnds[1:, 0] = mids
    bnds[:-1, 1] = mids
    bnds[-1, 1] = 90.0
    return np.clip(bnds, -90.0, 90.0)


def cell_area_frac(lat, lon):
    lb = sorted_cell_bounds(lat)
    w_lat = 0.5 * (np.sin(np.deg2rad(lb[:, 1])) - np.sin(np.deg2rad(lb[:, 0])))
    w = np.broadcast_to(w_lat[:, None], (len(lat), len(lon))) / float(len(lon))
    assert abs(w.sum() - 1.0) < 1e-12, f"Area sum={w.sum()}"
    return w


def standardize_grid(lat, lon, arr):
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    arr = np.asarray(arr, dtype=float)
    if lat[0] > lat[-1]:
        lat = lat[::-1]
        arr = arr[..., ::-1, :]
    lon_w = np.mod(lon, 360.0)
    order = np.argsort(lon_w)
    lon = lon_w[order]
    arr = arr[..., :, order]
    return lat, lon, arr


def conservative_regrid(src_lat, src_lon, src, tgt_lat, tgt_lon, min_valid_frac=0.5):
    src_b = sorted_cell_bounds(src_lat)
    tgt_b = sorted_cell_bounds(tgt_lat)
    s_sin = np.sin(np.deg2rad(src_b))
    t_sin = np.sin(np.deg2rad(tgt_b))
    lo = np.maximum(t_sin[:, 0:1], s_sin[None, :, 0])
    hi = np.minimum(t_sin[:, 1:2], s_sin[None, :, 1])
    W_lat = np.maximum(0.0, hi - lo) / (t_sin[:, 1:2] - t_sin[:, 0:1])

    def lbn(lon):
        dl = np.median(np.diff(lon))
        return np.column_stack([lon - 0.5 * dl, lon + 0.5 * dl])

    sl, tl = lbn(src_lon), lbn(tgt_lon)
    W_lon = np.zeros((len(tgt_lon), len(src_lon)), dtype=float)
    for sh in (-360.0, 0.0, 360.0):
        W_lon += np.maximum(
            0.0,
            np.minimum(tl[:, 1:2], (sl[:, 1] + sh)[None, :])
            - np.maximum(tl[:, 0:1], (sl[:, 0] + sh)[None, :]),
        )
    W_lon /= (tl[:, 1:2] - tl[:, 0:1])

    ndim = src.ndim
    s3 = src[None] if ndim == 2 else src
    v = np.isfinite(s3).astype(float)
    val = np.where(np.isfinite(s3), s3, 0.0)
    num = np.einsum("ij,tjk,lk->til", W_lat, val, W_lon, optimize=True)
    den = np.einsum("ij,tjk,lk->til", W_lat, v, W_lon, optimize=True)
    out = np.where(den >= min_valid_frac, num / np.maximum(den, 1e-12), np.nan)
    return out[0] if ndim == 2 else out


def gf_series(anom_3d, G, w, lat, lat_lim=60.0, extra_mask=None):
    mask = np.isfinite(G) & np.all(np.isfinite(anom_3d), axis=0) & (np.abs(lat)[:, None] <= lat_lim)
    if extra_mask is not None:
        mask &= extra_mask
    wm = np.where(mask, w, 0.0)
    W = wm.sum()
    Gm = np.where(mask, G, 0.0)
    am = np.where(mask[None], anom_3d, 0.0)
    return (
        np.sum(am * wm[None], axis=(1, 2)) / W,
        np.sum(am * (Gm * wm)[None], axis=(1, 2)) / W,
        mask,
        W,
    )


def parse_time(vals, units_bytes):
    u = units_bytes.decode() if isinstance(units_bytes, bytes) else str(units_bytes)
    parts = u.split("since")[1].strip().split()[0].split("-")
    base = datetime(int(parts[0]), int(parts[1]), int(parts[2]))
    yrs = np.array([(base + timedelta(days=float(v))).year for v in vals], dtype=int)
    mos = np.array([(base + timedelta(days=float(v))).month for v in vals], dtype=int)
    return yrs, mos


def annual_mean_complete(data, yrs, mos, min_months=12):
    uy = np.unique(yrs)
    keep_y, arrs = [], []
    for y in uy:
        idx = np.where(yrs == y)[0]
        if len(idx) >= min_months:
            sub = data[idx]
            with np.errstate(invalid="ignore"):
                am = np.nanmean(sub, axis=0)
            cnt = np.sum(np.isfinite(sub), axis=0)
            am[cnt < min(10, min_months)] = np.nan
            keep_y.append(y)
            arrs.append(am.astype(np.float32))
    return np.array(keep_y, dtype=int), np.stack(arrs, axis=0)


def download_file(url, dest, retries=3):
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        print(f"  [cached] {dest} ({os.path.getsize(dest)/1e6:.2f} MB)")
        return
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    for attempt in range(retries):
        try:
            print(f"  [downloading] {url} -> {dest}")
            with requests.get(url, stream=True, timeout=180) as r:
                r.raise_for_status()
                tmp = dest + ".part"
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1 << 20):
                        if chunk:
                            f.write(chunk)
                os.replace(tmp, dest)
            print(f"  [saved] {dest} ({os.path.getsize(dest)/1e6:.2f} MB)")
            return
        except Exception as e:
            if attempt == retries - 1:
                raise
            print(f"  [retry {attempt+1}] {e}")
            time.sleep(2 * (attempt + 1))


def read_nc_field(path, var_name, lat_name, lon_name, unpack=False):
    """Read NetCDF3 or HDF5/NetCDF4 monthly 3D field, optionally applying scale_factor/add_offset."""
    try:
        with h5py.File(path, "r") as f:
            t = f["time"][:]
            tu = f["time"].attrs["units"]
            lat = f[lat_name][:]
            lon = f[lon_name][:]
            ds = f[var_name]
            data = np.array(ds[:], dtype=np.float32)
            if unpack:
                mv = ds.attrs.get("missing_value", None)
                fv = ds.attrs.get("_FillValue", None)
                sf = float(ds.attrs.get("scale_factor", 1.0))
                ao = float(ds.attrs.get("add_offset", 0.0))
                if mv is not None:
                    data[data == float(np.asarray(mv).flat[0])] = np.nan
                if fv is not None:
                    data[data == float(np.asarray(fv).flat[0])] = np.nan
                data = data * sf + ao
    except Exception:
        with netcdf_file(path, "r", mmap=False) as f:
            t = f.variables["time"].data.copy()
            tu = f.variables["time"]._attributes["units"]
            lat = f.variables[lat_name].data.copy()
            lon = f.variables[lon_name].data.copy()
            v = f.variables[var_name]
            data = np.array(v.data.copy(), dtype=np.float32)
            if unpack:
                mv = v._attributes.get("missing_value", None)
                fv = v._attributes.get("_FillValue", None)
                sf = float(v._attributes.get("scale_factor", 1.0))
                ao = float(v._attributes.get("add_offset", 0.0))
                if mv is not None:
                    data[data == float(np.asarray(mv).flat[0])] = np.nan
                if fv is not None:
                    data[data == float(np.asarray(fv).flat[0])] = np.nan
                data = data * sf + ao
    yrs, mos = parse_time(t, tu)
    data[(np.abs(data) > 500.0) | (data < -50.0) | ~np.isfinite(data)] = np.nan
    lat, lon, data = standardize_grid(lat, lon, data)
    return lat, lon, yrs, mos, data


def download_noaa_globaltemp(dest):
    """Download NOAAGlobalTemp v6 global annual timeseries, discovering latest YYYYMM if default moves."""
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        print(f"  [cached] {dest} ({os.path.getsize(dest)/1e6:.2f} MB)")
        return
    try:
        download_file(NOAA_GLOBALTEMP_BASE + NOAA_GLOBALTEMP_DEFAULT, dest, retries=2)
        return
    except Exception:
        r = requests.get(NOAA_GLOBALTEMP_BASE, timeout=30)
        r.raise_for_status()
        matches = sorted(set(re.findall(r"aravg\.ann\.land_ocean\.90S\.90N\.v6\.0\.0\.[0-9]+\.asc", r.text)))
        if not matches:
            raise RuntimeError("Could not locate NOAAGlobalTemp v6 annual file in directory listing")
        download_file(NOAA_GLOBALTEMP_BASE + matches[-1], dest, retries=3)


def build_gmst_table(raw_dir, data_dir, max_year=2025):
    print("\n=== 4. Writing observed GMST & land-temperature annual table ===")
    hc_path = os.path.join(data_dir, "obs_gmst_annual.csv")
    prev_df = pd.read_csv(hc_path) if os.path.exists(hc_path) else None

    for fn in ("hadcrut5_annual.csv", "hadcrut5_5020_annual.csv"):
        download_file(PUBLIC_URLS[fn], os.path.join(raw_dir, fn))

    def _try_fetch(fn, fetcher):
        try:
            fetcher()
            return True
        except Exception as exc:
            print(f"  [warn] optional download failed for {fn}: {exc}")
            return False

    giss_path = os.path.join(raw_dir, "gistemp_glb.csv")
    crut_path = os.path.join(raw_dir, "crutem5_annual.csv")
    noaa_path = os.path.join(raw_dir, "noaa_globaltemp_v6.asc")
    ok_giss = _try_fetch("gistemp_glb.csv", lambda: download_file(PUBLIC_URLS["gistemp_glb.csv"], giss_path))
    ok_crut = _try_fetch("crutem5_annual.csv", lambda: download_file(PUBLIC_URLS["crutem5_annual.csv"], crut_path))
    ok_noaa = _try_fetch("noaa_globaltemp_v6.asc", lambda: download_noaa_globaltemp(noaa_path))

    df51 = pd.read_csv(os.path.join(raw_dir, "hadcrut5_annual.csv"))
    df51 = df51[df51["Time"] <= max_year].copy()
    df50 = pd.read_csv(os.path.join(raw_dir, "hadcrut5_5020_annual.csv"))
    df50 = df50[df50["Time"] <= max_year].copy()

    def _fallback_col(col):
        if prev_df is not None and col in prev_df.columns:
            return prev_df[["year", col]].copy()
        return pd.DataFrame({"year": df51["Time"].astype(int).values, col: np.nan})

    if ok_giss and os.path.exists(giss_path):
        dfg = pd.read_csv(giss_path, skiprows=1, na_values="***")
        dfg["Year"] = pd.to_numeric(dfg["Year"], errors="coerce")
        dfg = dfg[dfg["Year"].notna() & (dfg["Year"] <= max_year)].copy()
        dfg_m = pd.DataFrame({
            "year": dfg["Year"].astype(int).values,
            "gistemp_v4_gmst": pd.to_numeric(dfg["J-D"], errors="coerce").values,
        })
    else:
        dfg_m = _fallback_col("gistemp_v4_gmst")

    if ok_noaa and os.path.exists(noaa_path):
        noaa_rows = []
        with open(noaa_path) as f:
            for ln in f:
                p = ln.split()
                if len(p) >= 2 and p[0].isdigit() and int(p[0]) <= max_year:
                    noaa_rows.append((int(p[0]), float(p[1])))
        dfn = pd.DataFrame(noaa_rows, columns=["year", "noaa_globaltemp_v6_gmst"])
    else:
        dfn = _fallback_col("noaa_globaltemp_v6_gmst")

    if ok_crut and os.path.exists(crut_path):
        dfc = pd.read_csv(crut_path)
        dfc = dfc[dfc["Time"] <= max_year].copy()
        dfc_m = pd.DataFrame({
            "year": dfc["Time"].astype(int).values,
            "crutem5_5100_land": pd.to_numeric(dfc["Anomaly (deg C)"], errors="coerce").values,
        })
    else:
        dfc_m = _fallback_col("crutem5_5100_land")

    merged_hc = pd.DataFrame({
        "year": df51["Time"].astype(int).values,
        "hadcrut5_5100_gmst": df51["Anomaly (deg C)"].astype(float).values,
        "hadcrut5_5100_lo": df51["Lower confidence limit (2.5%)"].astype(float).values,
        "hadcrut5_5100_hi": df51["Upper confidence limit (97.5%)"].astype(float).values,
    }).merge(
        pd.DataFrame({
            "year": df50["Time"].astype(int).values,
            "hadcrut5_5020_gmst": df50["Anomaly (deg C)"].astype(float).values,
        }),
        on="year",
        how="left",
    ).merge(dfg_m, on="year", how="left").merge(dfn, on="year", how="left").merge(dfc_m, on="year", how="left")
    merged_hc.to_csv(hc_path, index=False)
    print(f"Saved {hc_path} ({len(merged_hc)} rows, {merged_hc['year'].min()}-{merged_hc['year'].max()})")


def build_all(raw_dir, data_dir, max_year=2025, gmst_only=False):
    os.makedirs(raw_dir, exist_ok=True)
    os.makedirs(data_dir, exist_ok=True)

    if gmst_only:
        build_gmst_table(raw_dir, data_dir, max_year=max_year)
        return

    print("=== 1. Downloading public observed SST & GMST source files ===")
    for fn, url in PUBLIC_URLS.items():
        download_file(url, os.path.join(raw_dir, fn))
    download_noaa_globaltemp(os.path.join(raw_dir, "noaa_globaltemp_v6.asc"))

    hadisst_nc = os.path.join(raw_dir, "hadisst.nc")
    if not os.path.exists(hadisst_nc):
        print("  [decompressing] hadisst.nc.gz -> hadisst.nc")
        with gzip.open(os.path.join(raw_dir, "hadisst.nc.gz"), "rb") as fin, open(hadisst_nc, "wb") as fout:
            shutil.copyfileobj(fin, fout)

    print("\n=== 2. Extracting & regridding observed SST datasets ===")
    tgt_lat_2p5, tgt_lon_2p5 = make_grid(2.5)
    tgt_lat_1p25, tgt_lon_1p25 = make_grid(1.25)

    obs_2p5 = {}
    obs_1p25_full = {}
    specs = [
        ("ersst_v5", "ersst_v5.nc", "sst", "lat", "lon", False),
        ("hadisst", "hadisst.nc", "sst", "latitude", "longitude", False),
        ("cobe2", "cobe2.nc", "sst", "lat", "lon", False),
        ("cobe1", "cobe1.nc", "sst", "lat", "lon", False),
    ]
    for name, fn, vn, lan, lonn, unpack in specs:
        lat, lon, yrs, mos, data = read_nc_field(os.path.join(raw_dir, fn), vn, lan, lonn, unpack=unpack)
        uy, ann = annual_mean_complete(data, yrs, mos, min_months=12)
        sel = uy <= max_year
        uy, ann = uy[sel], ann[sel]
        reg25 = conservative_regrid(lat, lon, ann, tgt_lat_2p5, tgt_lon_2p5, min_valid_frac=0.5).astype(np.float32)
        obs_2p5[name] = (uy, reg25)
        print(f"  {name:10s}: {uy[0]}-{uy[-1]} (n={len(uy)}), 2.5 deg shape={reg25.shape}")
        if name in ("cobe2", "hadisst"):
            sel_hi = (uy >= 1871) & (uy <= max_year)
            reg125 = conservative_regrid(lat, lon, ann[sel_hi], tgt_lat_1p25, tgt_lon_1p25, min_valid_frac=0.5).astype(np.float32)
            obs_1p25_full[name] = (uy[sel_hi], reg125)
            print(f"    -> 1.25 deg {uy[sel_hi][0]}-{uy[sel_hi][-1]} shape={reg125.shape}")

    # Kaplan 5 deg (native grid)
    klat, klon, kyrs, kmos, kdata = read_nc_field(os.path.join(raw_dir, "kaplan.nc"), "sst", "lat", "lon", unpack=False)
    kuy, kann = annual_mean_complete(kdata, kyrs, kmos, min_months=12)
    ksel = kuy <= max_year
    kuy, kann = kuy[ksel], kann[ksel].astype(np.float32)
    print(f"  {'kaplan':10s}: {kuy[0]}-{kuy[-1]} (n={len(kuy)}), native shape={kann.shape}")

    # OISSTv2 (packed int16 + lsmask.nc ocean mask) & merged HadISST1+OISSTv2 (1870-2022)
    with netcdf_file(os.path.join(raw_dir, "oisst_lsmask.nc"), "r", mmap=False) as f:
        mlat = f.variables["lat"].data.copy()
        mlon = f.variables["lon"].data.copy()
        mraw = f.variables["mask"].data.copy().squeeze()
    mlat, mlon, mask_ocean = standardize_grid(mlat, mlon, mraw)
    olat, olon, oyrs, omos, odata = read_nc_field(os.path.join(raw_dir, "oisst_v2.nc"), "sst", "lat", "lon", unpack=True)
    odata = np.where(mask_ocean[None] == 1, odata, np.nan)
    ouy, oann = annual_mean_complete(odata, oyrs, omos, min_months=12)
    oreg25 = conservative_regrid(olat, olon, oann, tgt_lat_2p5, tgt_lon_2p5, min_valid_frac=0.5).astype(np.float32)

    hy, ha = obs_2p5["hadisst"]
    h_clim = np.nanmean(ha[(hy >= 1982) & (hy <= 2011)], axis=0)
    o_clim = np.nanmean(oreg25[(ouy >= 1982) & (ouy <= 2011)], axis=0)
    pre_sel = (hy >= 1870) & (hy <= 1981)
    post_sel = (ouy >= 1982) & (ouy <= 2022)
    merged_years = np.concatenate([hy[pre_sel], ouy[post_sel]])
    merged_ann = np.concatenate([ha[pre_sel] - h_clim[None] + o_clim[None], oreg25[post_sel]], axis=0).astype(np.float32)
    print(f"  {'merged':10s}: {merged_years[0]}-{merged_years[-1]} (n={len(merged_years)}), shape={merged_ann.shape}")

    obs_path = os.path.join(data_dir, "obs_sst_compact.npz")
    np.savez_compressed(
        obs_path,
        tgt_lat_2p5=tgt_lat_2p5,
        tgt_lon_2p5=tgt_lon_2p5,
        ersst_v5_years=obs_2p5["ersst_v5"][0],
        ersst_v5_ann=obs_2p5["ersst_v5"][1],
        hadisst_years=obs_2p5["hadisst"][0],
        hadisst_ann=obs_2p5["hadisst"][1],
        cobe2_years=obs_2p5["cobe2"][0],
        cobe2_ann=obs_2p5["cobe2"][1],
        cobe1_years=obs_2p5["cobe1"][0],
        cobe1_ann=obs_2p5["cobe1"][1],
        kaplan_lat=klat,
        kaplan_lon=klon,
        kaplan_years=kuy,
        kaplan_ann=kann,
        merged_years=merged_years,
        merged_ann=merged_ann,
    )
    print(f"\nSaved {obs_path} ({os.path.getsize(obs_path)/1e6:.2f} MB)")

    # Save 1.25 deg 1980-2025 compact bundle
    maps_1p25 = {}
    for ds_n in ("cobe2", "hadisst"):
        y_hi, d_hi = obs_1p25_full[ds_n]
        sel = (y_hi >= 1980) & (y_hi <= max_year)
        maps_1p25[f"{ds_n}_lat"] = tgt_lat_1p25
        maps_1p25[f"{ds_n}_lon"] = tgt_lon_1p25
        maps_1p25[f"{ds_n}_1980_2025_ann"] = d_hi[sel].astype(np.float32)
    hi_path = os.path.join(data_dir, "obs_1p25_1980_2025.npz")
    np.savez_compressed(hi_path, **maps_1p25)
    print(f"Saved {hi_path} ({os.path.getsize(hi_path)/1e6:.2f} MB)")

    # Rebuild exact 10/5/2.5/1.25 deg grid convergence table if gf_native.npz is present
    gf_path = os.path.join(data_dir, "gf_native.npz")
    if os.path.exists(gf_path):
        print("\n=== 3. Recomputing exact 10/5/2.5/1.25 deg grid convergence JSON ===")
        gf = np.load(gf_path)
        gfmip_sym = ["cam5", "canesm5", "echam6", "gfdlam4", "hadcm3"]
        grid_conv_exact = {}
        for ds_n in ("cobe2", "hadisst"):
            src_y, src_d = obs_1p25_full[ds_n]
            grid_conv_exact[ds_n] = {}
            for ddeg in (10.0, 5.0, 2.5, 1.25):
                gl, gn = make_grid(ddeg)
                gw = cell_area_frac(gl, gn)
                s_r = conservative_regrid(tgt_lat_1p25, tgt_lon_1p25, src_d, gl, gn, min_valid_frac=0.5) if ddeg > 1.25 else src_d
                res = {}
                for ptag, y0, y1 in (("1871_2025", 1871, 2025), ("1980_2025", 1980, 2025)):
                    sel = (src_y >= y0) & (src_y <= y1)
                    anom = s_r[sel] - np.nanmean(s_r[sel], axis=0, keepdims=True)
                    vs = []
                    for g in gfmip_sym:
                        G_r = conservative_regrid(gf[f"{g}_both_lat"], gf[f"{g}_both_lon"], gf[f"{g}_both_G"], gl, gn, min_valid_frac=0.25)
                        mk = np.isfinite(G_r) & (np.abs(gl)[:, None] <= 60.0)
                        wm = np.where(mk, gw, 0.0)
                        lu = float(np.sum(np.where(mk, G_r, 0.0) * wm) / wm.sum())
                        T_t, N_t, _, _ = gf_series(anom, G_r, gw, gl, lat_lim=60.0)
                        lh = float(np.cov(N_t, T_t, ddof=1)[0, 1] / np.var(T_t, ddof=1))
                        vs.append(lu - lh)
                    res[ptag] = float(np.mean(vs))
                grid_conv_exact[ds_n][f"{ddeg}deg"] = res
        gconv_path = os.path.join(data_dir, "grid_conv_exact_from_1p25.json")
        with open(gconv_path, "w") as f:
            json.dump(grid_conv_exact, f, indent=2)
        print(f"Saved {gconv_path}")

    build_gmst_table(raw_dir, data_dir, max_year=max_year)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw-dir", default=os.path.join(BASE_DIR, ".raw_obs_cache"),
                    help="Cache directory for downloaded raw NetCDF/CSV source files")
    ap.add_argument("--data-dir", default=os.path.join(BASE_DIR, "data"),
                    help="Output directory for compact data files")
    ap.add_argument("--max-year", type=int, default=2025,
                    help="Final complete calendar year to retain (default: 2025)")
    ap.add_argument("--gmst-only", action="store_true",
                    help="Only download and rebuild data/obs_gmst_annual.csv")
    args = ap.parse_args()
    build_all(args.raw_dir, args.data_dir, max_year=args.max_year, gmst_only=args.gmst_only)


if __name__ == "__main__":
    main()
