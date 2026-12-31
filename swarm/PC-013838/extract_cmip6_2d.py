#!/usr/bin/env python3
"""
Extract CMIP6 2D surface, radiative, atmospheric, sea-ice, mixed-layer depth,
and 2x2-degree regridded T* warming-pattern fields from the Pangeo CMIP6
Google Cloud Storage Zarr catalog, producing:
  - data/cmip6_2d_summary.csv
  - data/cmip6_Tstar_2deg.npz

Follows Ma et al. (2026):
  T*(lon, lat) = [dSST(lon, lat) - dSST_trop40] / dTas_glob
where changes are abrupt-4xCO2 years 131-140 minus years 1-10 (plus sensitivity
windows 101-120, 141-150, 121-150, and piControl 50-yr baseline), and regrids
native ocean T* onto a common 2x2-degree grid (-89..89N, -179..179E) via a 3D
unit-sphere cKDTree nearest-neighbor lookup (2.2 deg chord cap).

Usage:
  python3 extract_cmip6_2d.py --out-dir data
  python3 extract_cmip6_2d.py --out-dir data --tstar-npz-only
  python3 extract_cmip6_2d.py --out-dir test_2d --models ACCESS-CM2,GFDL-CM4
"""
import argparse
import os
import time
import warnings
warnings.filterwarnings("ignore")

from concurrent.futures import ThreadPoolExecutor, as_completed
import gcsfs
import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter
from scipy.spatial import cKDTree
import xarray as xr

PANGEO_CATALOG_URL = "https://storage.googleapis.com/cmip6/pangeo-cmip6.csv"

LAT2_1D = np.arange(-89.0, 90.0, 2.0, dtype=np.float32)
LON2_1D = np.arange(-179.0, 180.0, 2.0, dtype=np.float32)
LON2, LAT2 = np.meshgrid(LON2_1D.astype(np.float64), LAT2_1D.astype(np.float64))
_LA2 = np.deg2rad(LAT2.ravel())
_LO2 = np.deg2rad(LON2.ravel())
Q3 = np.column_stack([np.cos(_LA2) * np.cos(_LO2), np.cos(_LA2) * np.sin(_LO2), np.sin(_LA2)])
MAX_CHORD = 2.0 * np.sin(np.deg2rad(2.2) / 2.0)

BOXES = {
    "SPG_std":    (45.0, 62.0, -50.0, -15.0),
    "NAWH_box":   (48.0, 60.0, -45.0, -20.0),
    "SPG_broad":  (45.0, 65.0, -60.0,  -5.0),
    "SPG_west":   (48.0, 62.0, -55.0, -30.0),
    "SPG_east":   (50.0, 62.0, -30.0, -10.0),
    "Lab_Sea":    (53.0, 64.0, -60.0, -42.0),
    "Irm_Sea":    (56.0, 65.0, -42.0, -25.0),
    "NA_subtrop": (20.0, 40.0, -70.0, -15.0),
    "NA_full":    (20.0, 65.0, -70.0,   0.0),
    "EEP":        (-5.0,  5.0, -150.0, -90.0),
    "WP":         (-5.0,  5.0,  120.0, 160.0),
    "SO":         (-65.0, -45.0, -180.0, 180.0),
}

# Exact (model, a4_member, a4_tos_grid, has_areacello, a4_tas_member) manifest for the 46 models
MODEL_MANIFEST = [
    ("ACCESS-CM2", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("ACCESS-ESM1-5", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("BCC-CSM2-MR", "r1i1p1f1", "gn", 0, "r1i1p1f1"),
    ("BCC-ESM1", "r1i1p1f1", "gn", 0, "r1i1p1f1"),
    ("CAMS-CSM1-0", "r1i1p1f1", "gn", 0, "r1i1p1f1"),
    ("CAS-ESM2-0", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("CESM2", "r1i1p1f1", "gr", 1, "r1i1p1f1"),
    ("CESM2-FV2", "r1i1p1f1", "gr", 1, "r1i1p1f1"),
    ("CESM2-WACCM", "r1i1p1f1", "gr", 1, "r1i1p1f1"),
    ("CESM2-WACCM-FV2", "r1i1p1f1", "gr", 1, "r1i1p1f1"),
    ("CIESM", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("CMCC-CM2-SR5", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("CMCC-ESM2", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("CNRM-CM6-1", "r1i1p1f2", "gn", 1, "r1i1p1f2"),
    ("CNRM-ESM2-1", "r1i1p1f2", "gn", 1, "r1i1p1f2"),
    ("CanESM5", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("E3SM-1-0", "r1i1p1f1", "gr", 1, "r1i1p1f1"),
    ("EC-Earth3", "r8i1p1f1", "gn", 1, "r8i1p1f1"),
    ("EC-Earth3-AerChem", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("EC-Earth3-Veg", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("FGOALS-f3-L", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("FIO-ESM-2-0", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("GFDL-CM4", "r1i1p1f1", "gr", 1, "r1i1p1f1"),
    ("GFDL-ESM4", "r1i1p1f1", "gr", 1, "r1i1p1f1"),
    ("GISS-E2-1-G", "r1i1p1f1", "gn", 0, "r1i1p1f1"),
    ("GISS-E2-1-H", "r1i1p1f1", "gn", 0, "r1i1p1f1"),
    ("GISS-E2-2-G", "r1i1p1f1", "gn", 0, "r1i1p1f1"),
    ("HadGEM3-GC31-LL", "r1i1p1f3", "gn", 1, "r1i1p1f3"),
    ("INM-CM4-8", "r1i1p1f1", "gr1", 1, "r1i1p1f1"),
    ("INM-CM5-0", "r1i1p1f1", "gr1", 1, "r1i1p1f1"),
    ("IPSL-CM5A2-INCA", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("IPSL-CM6A-LR", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("IPSL-CM6A-LR-INCA", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("KACE-1-0-G", "r1i1p1f1", "gr", 0, "r1i1p1f1"),
    ("KIOST-ESM", "r1i1p1f1", "gr1", 1, "r1i1p1f1"),
    ("MCM-UA-1-0", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("MIROC-ES2L", "r1i1p1f2", "gr1", 0, "r1i1p1f2"),
    ("MIROC6", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("MPI-ESM-1-2-HAM", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("MPI-ESM1-2-LR", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("MRI-ESM2-0", "r1i1p1f1", "gr", 0, "r1i1p1f1"),
    ("NESM3", "r1i1p1f1", "gn", 0, "r1i1p1f1"),
    ("NorESM2-LM", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("NorESM2-MM", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("SAM0-UNICON", "r1i1p1f1", "gn", 1, "r1i1p1f1"),
    ("UKESM1-0-LL", "r1i1p1f2", "gn", 1, "r1i1p1f2"),
]


def eos80_rho0(T, S):
    rw = (999.842594 + 6.793952e-2 * T - 9.095290e-3 * T**2 + 1.001685e-4 * T**3
          - 1.120083e-6 * T**4 + 6.536332e-9 * T**5)
    A = 8.24493e-1 - 4.0899e-3 * T + 7.6438e-5 * T**2 - 8.2467e-7 * T**3 + 5.3875e-9 * T**4
    B = -5.72466e-3 + 1.0227e-4 * T - 1.6546e-6 * T**2
    C = 4.8314e-4
    return rw + A * S + B * (S**1.5) + C * (S**2)


def open_zarr(fs, url):
    return xr.open_zarr(
        fs.get_mapper(url),
        consolidated=True,
        decode_times=xr.coders.CFDatetimeCoder(use_cftime=True),
    )


def get_latlon(ds, da=None):
    """Extract 2D (lat, lon in [-180, 180]).
    For regridded datasets (grid_label starting with 'gr', e.g. KACE-1-0-G),
    prefer 1D dim coordinates on da to avoid corrupted auxiliary 2D coords;
    for native curvilinear/tripolar grids ('gn', e.g. BCC-CSM2-MR/BCC-ESM1),
    prefer 2D latitude/longitude coordinates.
    """
    lat = lon = None
    gl = str(ds.attrs.get("grid_label", "")).lower()
    if da is not None and gl.startswith("gr"):
        if "lat" in da.dims and "lat" in ds.coords and ds["lat"].ndim == 1:
            lat = ds["lat"].values
        if "lon" in da.dims and "lon" in ds.coords and ds["lon"].ndim == 1:
            lon = ds["lon"].values
    if lat is None:
        for k in ("latitude", "lat", "nav_lat"):
            if k in ds.coords or k in ds:
                lat = ds[k].values
                break
    if lon is None:
        for k in ("longitude", "lon", "nav_lon"):
            if k in ds.coords or k in ds:
                lon = ds[k].values
                break
    if lat.ndim == 1 and lon.ndim == 1:
        lon, lat = np.meshgrid(lon, lat)
    lon = ((lon + 180.0) % 360.0) - 180.0
    return lat.astype(np.float64), lon.astype(np.float64)


def box_mask(lat, lon, name):
    la0, la1, lo0, lo1 = BOXES[name]
    m = (lat >= la0) & (lat <= la1) & (lon >= lo0) & (lon <= lo1)
    if name == "NA_full":
        m = m & ~((lat > 52.0) & (lon < -62.0)) & ~((lat < 46.0) & (lon > -5.0))
    return m


def area_mean(field, w, mask=None):
    ok = np.isfinite(field) & np.isfinite(w) & (w > 0)
    if mask is not None:
        ok = ok & mask
    if not np.any(ok):
        return np.nan
    return float(np.sum(field[ok] * w[ok]) / np.sum(w[ok]))


def regrid_2deg(field, lat, lon):
    ok = np.isfinite(field) & np.isfinite(lat) & np.isfinite(lon)
    if ok.sum() < 10:
        return np.full(LAT2.shape, np.nan, dtype=np.float32)
    la = np.deg2rad(lat[ok])
    lo = np.deg2rad(lon[ok])
    pts = np.column_stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    dist, idx = cKDTree(pts).query(Q3, k=1)
    vals = np.where(dist <= MAX_CHORD, field[ok][idx], np.nan)
    return vals.reshape(LAT2.shape).astype(np.float32)


def global_atm_mean(da, sl):
    arr = da.isel(time=sl).mean("time").values.astype(np.float64)
    lat_k = "lat" if "lat" in da.coords else "latitude"
    lat = da[lat_k].values.astype(np.float64)
    w = np.maximum(np.cos(np.deg2rad(lat)), 0.0)[:, None] * np.ones_like(arr)
    ok = np.isfinite(arr)
    return float(np.sum(arr[ok] * w[ok]) / np.sum(w[ok]))


def atm_box_mean(arr, ds, bname):
    lat, lon = get_latlon(ds)
    w = np.maximum(np.cos(np.deg2rad(lat)), 0.0)
    return area_mean(arr, w, box_mask(lat, lon, bname))


def pick_row(cat, model, exp, var, table, pref_member=None, grid_label=None):
    q = cat[(cat.source_id == model) & (cat.experiment_id == exp) & (cat.variable_id == var) & (cat.table_id == table)]
    if grid_label is not None:
        q = q[q.grid_label == grid_label]
    if len(q) == 0:
        return None
    if pref_member is not None:
        qm = q[q.member_id == pref_member]
        if len(qm):
            return qm.iloc[0]
    for pref in ("r1i1p1f1", "r1i1p1f2", "r1i1p1f3"):
        qm = q[q.member_id == pref]
        if len(qm):
            return qm.iloc[0]
    return q.sort_values("member_id").iloc[0]


def get_ocean_weights(fs, cat, model, grid_label, lat, tos_shape, use_areacello=True):
    if use_areacello:
        for exp_pref in ("historical", "abrupt-4xCO2", "piControl", None):
            q = cat[(cat.source_id == model) & (cat.variable_id == "areacello") & (cat.grid_label == grid_label)]
            if exp_pref is not None:
                q = q[q.experiment_id == exp_pref]
            if len(q):
                try:
                    w = open_zarr(fs, q.iloc[0].zstore)["areacello"].values.astype(np.float64)
                    if w.shape == tos_shape and np.nansum(w) > 0:
                        return np.where(np.isfinite(w) & (w > 0) & (w < 1e15), w, 0.0)
                except Exception:
                    pass
    return np.maximum(np.cos(np.deg2rad(lat)), 0.0)


def extract_model(idx, spec, cat, tstar_npz_only=False):
    t0 = time.time()
    m, mem, gr, has_area, tmem = spec
    fs = gcsfs.GCSFileSystem(token="anon")

    r_tos = pick_row(cat, m, "abrupt-4xCO2", "tos", "Omon", mem, gr)
    r_tas = pick_row(cat, m, "abrupt-4xCO2", "tas", "Amon", tmem)
    ds_tos = open_zarr(fs, r_tos.zstore)
    ds_tas = open_zarr(fs, r_tas.zstore)

    tos = ds_tos["tos"]
    tas = ds_tas["tas"]
    nt = int(tos.sizes["time"])
    nt_tas = int(tas.sizes["time"])

    tos_y1 = tos.isel(time=slice(0, 120)).mean("time").values.astype(np.float64)
    tos_y101 = tos.isel(time=slice(1200, 1440)).mean("time").values.astype(np.float64)
    tos_y131 = tos.isel(time=slice(1560, 1680)).mean("time").values.astype(np.float64)
    tos_y141 = tos.isel(time=slice(1680, min(1800, nt))).mean("time").values.astype(np.float64)
    tos_y121 = tos.isel(time=slice(1440, min(1800, nt))).mean("time").values.astype(np.float64)
    if np.nanmean(tos_y1) > 200.0:
        tos_y1 -= 273.15; tos_y101 -= 273.15; tos_y131 -= 273.15; tos_y141 -= 273.15; tos_y121 -= 273.15

    lat, lon = get_latlon(ds_tos, tos)
    w = get_ocean_weights(fs, cat, m, gr, lat, tos_y1.shape, use_areacello=bool(has_area))
    trop40 = (lat >= -40.0) & (lat <= 40.0)
    trop30 = (lat >= -30.0) & (lat <= 30.0)

    dtas_y1 = global_atm_mean(tas, slice(0, 120))
    dtas_131 = global_atm_mean(tas, slice(1560, 1680)) - dtas_y1
    dtas_101 = global_atm_mean(tas, slice(1200, 1440)) - dtas_y1
    dtas_141 = global_atm_mean(tas, slice(1680, min(1800, nt_tas))) - dtas_y1
    dtas_121 = global_atm_mean(tas, slice(1440, min(1800, nt_tas))) - dtas_y1

    dsst_131 = tos_y131 - tos_y1
    dsst_101 = tos_y101 - tos_y1
    dsst_141 = tos_y141 - tos_y1
    dsst_121 = tos_y121 - tos_y1

    dsst_glob_131 = area_mean(dsst_131, w)
    trop40_131 = area_mean(dsst_131, w, trop40)
    trop30_131 = area_mean(dsst_131, w, trop30)
    trop40_101 = area_mean(dsst_101, w, trop40)
    trop40_141 = area_mean(dsst_141, w, trop40)
    trop40_121 = area_mean(dsst_121, w, trop40)

    tstar_131_nat = (dsst_131 - trop40_131) / dtas_131
    tstar_121_nat = (dsst_121 - trop40_121) / dtas_121
    t2_131 = regrid_2deg(tstar_131_nat, lat, lon)
    t2_121 = regrid_2deg(tstar_121_nat, lat, lon)

    # piControl 50-yr (first 600 months) baseline
    t2_pi = np.full(LAT2.shape, np.nan, dtype=np.float32)
    dtas_vs_pi = np.nan
    tstar_pi_nat = None
    r_pitos = pick_row(cat, m, "piControl", "tos", "Omon", mem, gr)
    r_pitas = pick_row(cat, m, "piControl", "tas", "Amon", tmem)
    if r_pitos is not None and r_pitas is not None:
        try:
            ds_pitos = open_zarr(fs, r_pitos.zstore)
            ds_pitas = open_zarr(fs, r_pitas.zstore)
            ptos = ds_pitos["tos"].isel(time=slice(0, min(600, ds_pitos.sizes["time"]))).mean("time").values.astype(np.float64)
            if np.nanmean(ptos) > 200.0:
                ptos -= 273.15
            ptas = global_atm_mean(ds_pitas["tas"], slice(0, min(600, ds_pitas.sizes["time"])))
            if ptos.shape == tos_y131.shape:
                dtas_vs_pi = global_atm_mean(tas, slice(1560, 1680)) - ptas
                dsst_pi = tos_y131 - ptos
                trop40_pi = area_mean(dsst_pi, w, trop40)
                tstar_pi_nat = (dsst_pi - trop40_pi) / dtas_vs_pi
                t2_pi = regrid_2deg(tstar_pi_nat, lat, lon)
        except Exception:
            pass

    if tstar_npz_only:
        return idx, m, None, t2_131, t2_pi, t2_121

    rec = {
        "model": m, "a4_member": mem, "a4_tos_grid": gr, "a4_tos_nt": nt,
        "has_areacello": int(has_area), "a4_tas_member": tmem,
        "dtas_131": dtas_131, "dtas_101": dtas_101, "dtas_141": dtas_141, "dtas_121_150": dtas_121,
        "dsst_glob_131": dsst_glob_131, "dsst_trop40_131": trop40_131, "dsst_trop30_131": trop30_131,
        "dtas_vs_pi": dtas_vs_pi,
    }
    for bname in BOXES:
        mb = box_mask(lat, lon, bname)
        rec[f"Tstar_{bname}"] = area_mean(tstar_131_nat, w, mb)
        rec[f"dSST_{bname}"] = area_mean(dsst_131, w, mb)

    rec["Tstar_NA_dipole"] = rec["Tstar_SPG_std"] - rec["Tstar_NA_subtrop"]
    m_spg = box_mask(lat, lon, "SPG_std")
    rec["Tstar_SPG_std_t30"] = area_mean((dsst_131 - trop30_131) / dtas_131, w, m_spg)
    rec["Tstar_SPG_std_gsst"] = area_mean((dsst_131 - trop40_131) / dsst_glob_131, w, m_spg)
    rec["Tstar_SPG_std_101"] = area_mean((dsst_101 - trop40_101) / dtas_101, w, m_spg)
    rec["Tstar_SPG_std_141"] = area_mean((dsst_141 - trop40_141) / dtas_141, w, m_spg)
    rec["Tstar_SPG_std_121_150"] = area_mean(tstar_121_nat, w, m_spg)
    rec["Tstar_SPG_broad_121_150"] = area_mean(tstar_121_nat, w, box_mask(lat, lon, "SPG_broad"))
    rec["Tstar_NAWH_box_121_150"] = area_mean(tstar_121_nat, w, box_mask(lat, lon, "NAWH_box"))
    if tstar_pi_nat is not None:
        rec["Tstar_SPG_std_pi"] = area_mean(tstar_pi_nat, w, m_spg)
        rec["Tstar_SPG_broad_pi"] = area_mean(tstar_pi_nat, w, box_mask(lat, lon, "SPG_broad"))
    else:
        rec["Tstar_SPG_std_pi"] = np.nan
        rec["Tstar_SPG_broad_pi"] = np.nan

    # Spatial extent fractions & min 3x3 hole on 2deg grid
    m_na = box_mask(lat, lon, "NA_full")
    m_spgb = box_mask(lat, lon, "SPG_broad")
    rec["NA_frac_Tstar_lt0"] = area_mean((tstar_131_nat < 0.0).astype(float), w, m_na & np.isfinite(tstar_131_nat))
    rec["NA_frac_dSST_lt0"] = area_mean((dsst_131 < 0.0).astype(float), w, m_na & np.isfinite(dsst_131))
    rec["SPG_frac_dSST_lt0"] = area_mean((dsst_131 < 0.0).astype(float), w, m_spgb & np.isfinite(dsst_131))

    na2 = box_mask(LAT2, LON2, "NA_full")
    f2 = np.where(np.isfinite(t2_131), t2_131, 0.0)
    c2 = np.isfinite(t2_131).astype(float)
    num3 = uniform_filter(f2, size=3, mode="nearest") * 9.0
    den3 = uniform_filter(c2, size=3, mode="nearest") * 9.0
    sm3 = np.where(den3 >= 6.0, num3 / np.maximum(den3, 1.0), np.nan)
    rec["Tstar_NA_min3x3"] = float(np.nanmin(np.where(na2, sm3, np.nan)))

    # Global net feedback lambda_net = dN / dTas (yrs 131-140 minus yrs 1-10)
    rec["lambda_net"] = np.nan
    r_rlut = pick_row(cat, m, "abrupt-4xCO2", "rlut", "Amon", tmem)
    r_rsdt = pick_row(cat, m, "abrupt-4xCO2", "rsdt", "Amon", tmem)
    r_rsut = pick_row(cat, m, "abrupt-4xCO2", "rsut", "Amon", tmem)
    if r_rlut is not None and r_rsdt is not None and r_rsut is not None:
        try:
            ds_rl = open_zarr(fs, r_rlut.zstore); ds_rd = open_zarr(fs, r_rsdt.zstore); ds_ru = open_zarr(fs, r_rsut.zstore)
            N_y1 = (global_atm_mean(ds_rd["rsdt"], slice(0, 120))
                    - global_atm_mean(ds_ru["rsut"], slice(0, 120))
                    - global_atm_mean(ds_rl["rlut"], slice(0, 120)))
            N_y131 = (global_atm_mean(ds_rd["rsdt"], slice(1560, 1680))
                      - global_atm_mean(ds_ru["rsut"], slice(1560, 1680))
                      - global_atm_mean(ds_rl["rlut"], slice(1560, 1680)))
            rec["lambda_net"] = float((N_y131 - N_y1) / dtas_131)
        except Exception:
            pass

    # Cloud cover response dclt_trop, dclt_SPG (%/K)
    rec["dclt_trop"] = np.nan; rec["dclt_SPG"] = np.nan
    r_clt = pick_row(cat, m, "abrupt-4xCO2", "clt", "Amon", tmem)
    if r_clt is not None:
        try:
            ds_c = open_zarr(fs, r_clt.zstore)
            dc = (ds_c["clt"].isel(time=slice(1560, 1680)).mean("time").values.astype(float)
                  - ds_c["clt"].isel(time=slice(0, 120)).mean("time").values.astype(float)) / dtas_131
            la_c, lo_c = get_latlon(ds_c)
            wc = np.maximum(np.cos(np.deg2rad(la_c)), 0.0)
            rec["dclt_trop"] = area_mean(dc, wc, np.abs(la_c) <= 40.0)
            rec["dclt_SPG"] = area_mean(dc, wc, box_mask(la_c, lo_c, "SPG_std"))
        except Exception:
            pass

    # Historical SST (last 30 yrs = 1985-2014 = slice(-360, None))
    r_htos = pick_row(cat, m, "historical", "tos", "Omon", mem, gr)
    if r_htos is not None:
        try:
            ds_h = open_zarr(fs, r_htos.zstore)
            ht = ds_h["tos"].isel(time=slice(-360, None))
            h_ann = ht.mean("time").values.astype(float)
            mos = np.arange(ht.sizes["time"]) % 12 + 1
            h_djfm = ht.isel(time=np.isin(mos, [12, 1, 2, 3])).mean("time").values.astype(float)
            if np.nanmean(h_ann) > 200.0:
                h_ann -= 273.15; h_djfm -= 273.15
            lah, loh = get_latlon(ds_h, ht)
            wh = w if h_ann.shape == w.shape else np.maximum(np.cos(np.deg2rad(lah)), 0.0)
            for bname in ("SPG_std", "SPG_broad", "SPG_west", "SPG_east", "Lab_Sea", "Irm_Sea", "NA_subtrop", "NA_full"):
                mb = box_mask(lah, loh, bname)
                rec[f"hist_sst_{bname}"] = area_mean(h_ann, wh, mb)
                rec[f"hist_sst_djfm_{bname}"] = area_mean(h_djfm, wh, mb)
            rec["hist_sst_glob"] = area_mean(h_ann, wh)
            rec["hist_sst_trop40"] = area_mean(h_ann, wh, np.abs(lah) <= 40.0)
            rec["hist_sst_NA_dipole"] = rec["hist_sst_SPG_std"] - rec["hist_sst_NA_subtrop"]

            # Historical SSS & surface density rho0 (pair matched tos/sos members when available)
            r_hsos = pick_row(cat, m, "historical", "sos", "Omon", r_htos.member_id, gr)
            if r_hsos is not None:
                ds_hs = open_zarr(fs, r_hsos.zstore)
                hs = ds_hs["sos"].isel(time=slice(-360, None))
                s_ann = hs.mean("time").values.astype(float)
                s_djfm = hs.isel(time=np.isin(mos[:hs.sizes["time"]], [12, 1, 2, 3])).mean("time").values.astype(float)
                t_rho_ann, t_rho_djfm = h_ann, h_djfm
                if r_hsos.member_id != r_htos.member_id:
                    r_htm = pick_row(cat, m, "historical", "tos", "Omon", r_hsos.member_id, gr)
                    if r_htm is not None and r_htm.member_id == r_hsos.member_id:
                        htm = open_zarr(fs, r_htm.zstore)["tos"].isel(time=slice(-360, None))
                        t_rho_ann = htm.mean("time").values.astype(float)
                        t_rho_djfm = htm.isel(time=np.isin(mos[:htm.sizes["time"]], [12, 1, 2, 3])).mean("time").values.astype(float)
                        if np.nanmean(t_rho_ann) > 200.0:
                            t_rho_ann -= 273.15; t_rho_djfm -= 273.15
                if s_ann.shape == t_rho_ann.shape:
                    r_ann = eos80_rho0(t_rho_ann, s_ann)
                    r_djfm = eos80_rho0(t_rho_djfm, s_djfm)
                    for bname in ("SPG_std", "SPG_broad", "SPG_west", "SPG_east", "Lab_Sea", "Irm_Sea", "NA_subtrop"):
                        mb = box_mask(lah, loh, bname)
                        rec[f"hist_sss_{bname}"] = area_mean(s_ann, wh, mb)
                        rec[f"hist_rho_{bname}"] = area_mean(r_ann, wh, mb)
                        rec[f"hist_rho_djfm_{bname}"] = area_mean(r_djfm, wh, mb)
        except Exception:
            pass

    # abrupt-4xCO2 sos response (a4_y1_rho_SPG, dSSS_SPG, drho_SPG)
    r_a4sos = pick_row(cat, m, "abrupt-4xCO2", "sos", "Omon", mem, gr)
    if r_a4sos is not None:
        try:
            ds_s4 = open_zarr(fs, r_a4sos.zstore)
            s1 = ds_s4["sos"].isel(time=slice(0, 120)).mean("time").values.astype(float)
            s131 = ds_s4["sos"].isel(time=slice(1560, 1680)).mean("time").values.astype(float)
            if s1.shape == tos_y1.shape:
                rho1 = eos80_rho0(tos_y1, s1)
                rho131 = eos80_rho0(tos_y131, s131)
                rec["a4_y1_rho_SPG"] = area_mean(rho1, w, m_spg)
                rec["dSSS_SPG"] = area_mean(s131 - s1, w, m_spg)
                rec["drho_SPG"] = area_mean(rho131 - rho1, w, m_spg)
                rec["dSSS_SPG_perK"] = rec["dSSS_SPG"] / dtas_131
                rec["drho_SPG_perK"] = rec["drho_SPG"] / dtas_131
        except Exception:
            pass

    # Historical precipitation -> ITCZ & PAI + abrupt-4xCO2 dpr_SPG_perK (mm/day)
    r_hpr = pick_row(cat, m, "historical", "pr", "Amon", tmem)
    if r_hpr is not None:
        try:
            ds_p = open_zarr(fs, r_hpr.zstore)
            hp = ds_p["pr"].isel(time=slice(-360, None)) * 86400.0
            pm = hp.mean("time").values.astype(float)
            mos = np.arange(hp.sizes["time"]) % 12 + 1
            p_jja = hp.isel(time=np.isin(mos, [6, 7, 8])).mean("time").values.astype(float)
            p_djf = hp.isel(time=np.isin(mos, [12, 1, 2])).mean("time").values.astype(float)
            lap, lop = get_latlon(ds_p)
            lop360 = lop % 360.0
            wp = np.maximum(np.cos(np.deg2rad(lap)), 0.0)

            def itcz_pai(f, mm):
                ok = mm & np.isfinite(f) & (f >= 0)
                itcz = float(np.sum(f[ok] * lap[ok] * wp[ok]) / np.sum(f[ok] * wp[ok]))
                mN = ok & (lap > 0); mS = ok & (lap < 0)
                pN = np.sum(f[mN] * wp[mN]) / np.sum(wp[mN])
                pS = np.sum(f[mS] * wp[mS]) / np.sum(wp[mS])
                pT = np.sum(f[ok] * wp[ok]) / np.sum(wp[ok])
                return itcz, float((pN - pS) / pT)

            mg = np.abs(lap) <= 20.0
            ma = mg & (lop >= -60.0) & (lop <= 10.0)
            mp = mg & (lop360 >= 140.0) & (lop360 <= 270.0)
            rec["itcz_glob_ann"], rec["pai_glob_ann"] = itcz_pai(pm, mg)
            rec["itcz_atl_ann"], rec["pai_atl_ann"] = itcz_pai(pm, ma)
            rec["itcz_atl_jja"], rec["pai_atl_jja"] = itcz_pai(p_jja, ma)
            rec["itcz_atl_djf"], _ = itcz_pai(p_djf, ma)
            rec["itcz_pac_ann"], rec["pai_pac_ann"] = itcz_pai(pm, mp)
            rec["hist_pr_SPG"] = area_mean(pm, wp, box_mask(lap, lop, "SPG_std"))
            rec["hist_pr_NA_subtrop"] = area_mean(pm, wp, (lap >= 15.0) & (lap <= 35.0) & (lop >= -70.0) & (lop <= -15.0))
        except Exception:
            pass

    r_a4pr = pick_row(cat, m, "abrupt-4xCO2", "pr", "Amon", tmem)
    if r_a4pr is not None:
        try:
            ds_p4 = open_zarr(fs, r_a4pr.zstore)
            dp = (ds_p4["pr"].isel(time=slice(1560, 1680)).mean("time").values.astype(float)
                  - ds_p4["pr"].isel(time=slice(0, 120)).mean("time").values.astype(float)) * 86400.0 / dtas_131
            rec["dpr_SPG_perK"] = atm_box_mean(dp, ds_p4, "SPG_std")
        except Exception:
            pass

    # Historical MLD (mlotst), Sea Ice (siconc), Wind Stress (tauu)
    r_mld = pick_row(cat, m, "historical", "mlotst", "Omon", mem, gr)
    if r_mld is not None:
        try:
            ds_m = open_zarr(fs, r_mld.zstore)
            ml = ds_m["mlotst"].isel(time=slice(-360, None))
            mos = np.arange(ml.sizes["time"]) % 12 + 1
            ml_jfm = ml.isel(time=np.isin(mos, [1, 2, 3])).mean("time").values.astype(float)
            ml_ann = ml.mean("time").values.astype(float)
            lam, lom = get_latlon(ds_m, ml)
            wm = w if ml_jfm.shape == w.shape else np.maximum(np.cos(np.deg2rad(lam)), 0.0)
            rec["hist_mld_jfm_SPG_std"] = area_mean(ml_jfm, wm, box_mask(lam, lom, "SPG_std"))
            rec["hist_mld_jfm_SPG_broad"] = area_mean(ml_jfm, wm, box_mask(lam, lom, "SPG_broad"))
            rec["hist_mld_jfm_Lab_Sea"] = area_mean(ml_jfm, wm, box_mask(lam, lom, "Lab_Sea"))
            rec["hist_mld_jfm_Irm_Sea"] = area_mean(ml_jfm, wm, box_mask(lam, lom, "Irm_Sea"))
            rec["hist_mld_ann_SPG"] = area_mean(ml_ann, wm, box_mask(lam, lom, "SPG_std"))
            mb_spg = box_mask(lam, lom, "SPG_broad") & np.isfinite(ml_jfm)
            rec["hist_mld_jfm_max_SPG"] = float(np.nanmax(ml_jfm[mb_spg])) if np.any(mb_spg) else np.nan
        except Exception:
            pass

    r_sic = pick_row(cat, m, "historical", "siconc", "SImon", mem)
    if r_sic is not None:
        try:
            ds_si = open_zarr(fs, r_sic.zstore)
            si = ds_si["siconc"].isel(time=slice(-360, None))
            mos = np.arange(si.sizes["time"]) % 12 + 1
            si_ann = si.mean("time").values.astype(float)
            si_mar = si.isel(time=(mos == 3)).mean("time").values.astype(float)
            if np.nanmax(si_mar) <= 1.5:
                si_ann *= 100.0; si_mar *= 100.0
            lasi, losi = get_latlon(ds_si, si)
            wsi = w if si_ann.shape == w.shape else np.maximum(np.cos(np.deg2rad(lasi)), 0.0)
            rec["hist_sic_SPG_ann"] = area_mean(si_ann, wsi, box_mask(lasi, losi, "SPG_broad"))
            rec["hist_sic_SPG_mar"] = area_mean(si_mar, wsi, box_mask(lasi, losi, "SPG_broad"))
            rec["hist_sic_GIN_mar"] = area_mean(si_mar, wsi, (lasi >= 62.0) & (lasi <= 80.0) & (losi >= -30.0) & (losi <= 20.0))
        except Exception:
            pass

    r_tau = pick_row(cat, m, "historical", "tauu", "Amon", tmem)
    if r_tau is not None:
        try:
            ds_tu = open_zarr(fs, r_tau.zstore)
            tu = ds_tu["tauu"].isel(time=slice(-360, None)).mean("time").values.astype(float)
            latu, lotu = get_latlon(ds_tu)
            wtu = np.maximum(np.cos(np.deg2rad(latu)), 0.0)
            rec["hist_tauu_NA_west"] = area_mean(tu, wtu, (latu >= 40.0) & (latu <= 60.0) & (lotu >= -60.0) & (lotu <= -10.0))
        except Exception:
            pass

    rec["elapsed_s"] = round(time.time() - t0, 2)
    return idx, m, rec, t2_131, t2_pi, t2_121


def main():
    ap = argparse.ArgumentParser(description="Extract CMIP6 2D summary CSV and 2x2-deg T* NPZ from Pangeo GCS.")
    ap.add_argument("--out-dir", default="data", help="Output directory")
    ap.add_argument("--catalog", default=None, help="Optional local path to pangeo-cmip6.csv")
    ap.add_argument("--models", default=None, help="Optional comma-separated subset of models")
    ap.add_argument("--tstar-npz-only", action="store_true", help="Only build cmip6_Tstar_2deg.npz")
    ap.add_argument("--workers", type=int, default=2, help="Parallel I/O threads (default 2)")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    cat = pd.read_csv(args.catalog if args.catalog else PANGEO_CATALOG_URL)
    manifest = MODEL_MANIFEST
    if args.models:
        wanted = set(x.strip() for x in args.models.split(","))
        manifest = [sp for sp in MODEL_MANIFEST if sp[0] in wanted]

    n = len(manifest)
    models = [sp[0] for sp in manifest]
    T131 = np.full((n, 90, 180), np.nan, dtype=np.float32)
    Tpi = np.full((n, 90, 180), np.nan, dtype=np.float32)
    T121 = np.full((n, 90, 180), np.nan, dtype=np.float32)
    recs = [None] * n

    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(extract_model, i, manifest[i], cat, args.tstar_npz_only) for i in range(n)]
        for fut in as_completed(futs):
            idx, m, rec, a131, api, a121 = fut.result()
            T131[idx] = a131; Tpi[idx] = api; T121[idx] = a121; recs[idx] = rec
            print(f"[{idx+1:2d}/{n}] {m:20s} done", flush=True)

    npz_path = os.path.join(args.out_dir, "cmip6_Tstar_2deg.npz")
    np.savez_compressed(
        npz_path,
        models=np.array(models, dtype=object),
        lat=LAT2_1D, lon=LON2_1D,
        Tstar_131=T131, Tstar_pi=Tpi, Tstar_121_150=T121,
    )
    print(f"Wrote {npz_path} ({os.path.getsize(npz_path)/1e6:.2f} MB)")

    if not args.tstar_npz_only:
        csv_path = os.path.join(args.out_dir, "cmip6_2d_summary.csv")
        pd.DataFrame(recs).to_csv(csv_path, index=False)
        print(f"Wrote {csv_path} ({len(recs)} models) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
