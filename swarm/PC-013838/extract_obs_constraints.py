#!/usr/bin/env python3
"""
Extract observational constraint benchmarks (obs_constraints.json) for PC-013838
from NOAA WOA23 (annual + Jan-Mar T/S), NOAA ERSSTv5 (1985-2014), GPCP v2.3
monthly precipitation (1985-2014), and Met Office HadISST sea-ice concentration
(1985-2014).

Usage:
  python3 extract_obs_constraints.py --out data/obs_constraints.json --cache-dir obs_cache
"""
import argparse
import gzip
import json
import os
import shutil
import urllib.request
import warnings
warnings.filterwarnings("ignore")

import cftime
import numpy as np
import xarray as xr

URLS = {
    "woa23_t00.nc": "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/temperature/netcdf/decav/1.00/woa23_decav_t00_01.nc",
    "woa23_s00.nc": "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/salinity/netcdf/decav/1.00/woa23_decav_s00_01.nc",
    "woa23_t01.nc": "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/temperature/netcdf/decav/1.00/woa23_decav_t01_01.nc",
    "woa23_t02.nc": "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/temperature/netcdf/decav/1.00/woa23_decav_t02_01.nc",
    "woa23_t03.nc": "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/temperature/netcdf/decav/1.00/woa23_decav_t03_01.nc",
    "woa23_s01.nc": "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/salinity/netcdf/decav/1.00/woa23_decav_s01_01.nc",
    "woa23_s02.nc": "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/salinity/netcdf/decav/1.00/woa23_decav_s02_01.nc",
    "woa23_s03.nc": "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/salinity/netcdf/decav/1.00/woa23_decav_s03_01.nc",
    "ersst.nc": "https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc",
    "gpcp.nc": "https://downloads.psl.noaa.gov/Datasets/gpcp/precip.mon.mean.nc",
    "HadISST_ice.nc.gz": "https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_ice.nc.gz",
}

BOXES = {
    "SPG_std":    (45.0, 62.0, -50.0, -15.0),
    "NAWH_box":   (48.0, 60.0, -45.0, -20.0),
    "WHSST_fan":  (45.0, 60.0, -50.0, -20.0),
    "SPG_broad":  (45.0, 65.0, -60.0,  -5.0),
    "SPG_west":   (48.0, 62.0, -55.0, -30.0),
    "SPG_east":   (50.0, 62.0, -30.0, -10.0),
    "Lab_Sea":    (53.0, 64.0, -60.0, -42.0),
    "Irm_Sea":    (56.0, 65.0, -42.0, -25.0),
    "NA_subtrop": (20.0, 40.0, -70.0, -15.0),
    "NA_full":    (20.0, 65.0, -70.0,   0.0),
}

STRAT_LAYERS = {
    "strat_0_200":   ((0.0,  50.0), (170.0, 230.0)),
    "strat_0_500":   ((0.0,  50.0), (450.0, 550.0)),
    "strat_0_1000":  ((0.0,  50.0), (900.0, 1100.0)),
    "strat_50_1000": ((0.0, 100.0), (900.0, 1100.0)),
}


def eos80_rho0(T, S):
    """UNESCO EOS-80 potential density at surface reference pressure P=0 [kg m^-3]."""
    rw = (999.842594 + 6.793952e-2 * T - 9.095290e-3 * T**2 + 1.001685e-4 * T**3
          - 1.120083e-6 * T**4 + 6.536332e-9 * T**5)
    A = 8.24493e-1 - 4.0899e-3 * T + 7.6438e-5 * T**2 - 8.2467e-7 * T**3 + 5.3875e-9 * T**4
    B = -5.72466e-3 + 1.0227e-4 * T - 1.6546e-6 * T**2
    C = 4.8314e-4
    return rw + A * S + B * (S**1.5) + C * (S**2)


def strat_metrics(T1, S1, T2, S2):
    """Compute total, thermal, and haline density differences and haline fraction."""
    dT = float(T2 - T1)
    dS = float(S2 - S1)
    drho = float(eos80_rho0(T2, S2) - eos80_rho0(T1, S1))
    Tm = 0.5 * (T1 + T2)
    Sm = 0.5 * (S1 + S2)
    eps = 1e-4
    drho_T = float(((eos80_rho0(Tm + eps, Sm) - eos80_rho0(Tm - eps, Sm)) / (2.0 * eps)) * dT)
    drho_S = float(((eos80_rho0(Tm, Sm + eps) - eos80_rho0(Tm, Sm - eps)) / (2.0 * eps)) * dS)
    denom = abs(drho_T) + abs(drho_S)
    R_hal = float(drho_S / denom) if denom > 0 else np.nan
    S_minus_T_idx = float(np.clip((drho_S - drho_T) / denom, -1.0, 1.0)) if denom > 0 else np.nan
    return {
        "drho": drho,
        "drho_T": drho_T,
        "drho_S": drho_S,
        "R_hal": R_hal,
        "S_minus_T_idx": S_minus_T_idx,
        "dT": dT,
        "dS": dS,
    }


def box_mask(LAT, LON, name):
    la0, la1, lo0, lo1 = BOXES[name]
    m = (LAT >= la0) & (LAT <= la1) & (LON >= lo0) & (LON <= lo1)
    if name == "NA_full":
        m = m & ~((LAT > 52.0) & (LON < -62.0)) & ~((LAT < 46.0) & (LON > -5.0))
    return m


def area_mean(arr, w, mask):
    ok = mask & np.isfinite(arr)
    if not np.any(ok):
        return np.nan
    return float(np.sum(arr[ok] * w[ok]) / np.sum(w[ok]))


def ensure_file(cache_dir, fname):
    os.makedirs(cache_dir, exist_ok=True)
    path = os.path.join(cache_dir, fname)
    if not os.path.isfile(path):
        print(f"Downloading {fname} from {URLS[fname]} ...", flush=True)
        urllib.request.urlretrieve(URLS[fname], path)
    return path


def extract_woa23_annual(cache_dir):
    dt = xr.open_dataset(ensure_file(cache_dir, "woa23_t00.nc"), decode_times=False)
    ds = xr.open_dataset(ensure_file(cache_dir, "woa23_s00.nc"), decode_times=False)
    lat = dt["lat"].values.astype(np.float64)
    lon = dt["lon"].values.astype(np.float64)
    dep = dt["depth"].values.astype(np.float64)
    LON, LAT = np.meshgrid(lon, lat)
    w = np.maximum(np.cos(np.deg2rad(LAT)), 0.0)

    T = dt["t_an"].isel(time=0).values.astype(np.float64)
    S = ds["s_an"].isel(time=0).values.astype(np.float64)
    T_sd = dt["t_sd"].isel(time=0).values.astype(np.float64)
    S_sd = ds["s_sd"].isel(time=0).values.astype(np.float64)
    T_se = dt["t_se"].isel(time=0).values.astype(np.float64)
    S_se = ds["s_se"].isel(time=0).values.astype(np.float64)

    rho0 = eos80_rho0(T[0], S[0])
    eps = 1e-4
    dr_dT = (eos80_rho0(T[0] + eps, S[0]) - eos80_rho0(T[0] - eps, S[0])) / (2.0 * eps)
    dr_dS = (eos80_rho0(T[0], S[0] + eps) - eos80_rho0(T[0], S[0] - eps)) / (2.0 * eps)
    rho0_sd = np.sqrt((dr_dT * T_sd[0])**2 + (dr_dS * S_sd[0])**2)
    rho0_se = np.sqrt((dr_dT * T_se[0])**2 + (dr_dS * S_se[0])**2)

    out = {"depths_sampled_m": [float(z) for z in dep if z <= 1050.0]}
    for bname in BOXES:
        m = box_mask(LAT, LON, bname)
        entry = {
            "sst": area_mean(T[0], w, m),
            "sss": area_mean(S[0], w, m),
            "rho0": area_mean(rho0, w, m),
            "sst_sd_pt": area_mean(T_sd[0], w, m),
            "sss_sd_pt": area_mean(S_sd[0], w, m),
            "rho0_sd_pt": area_mean(rho0_sd, w, m),
            "sst_se_pt": area_mean(T_se[0], w, m),
            "sss_se_pt": area_mean(S_se[0], w, m),
            "rho0_se_pt": area_mean(rho0_se, w, m),
        }
        for sname, ((a1, b1), (a2, b2)) in STRAT_LAYERS.items():
            i1 = (dep >= a1) & (dep <= b1)
            i2 = (dep >= a2) & (dep <= b2)
            T1 = area_mean(np.nanmean(T[i1], axis=0), w, m)
            S1 = area_mean(np.nanmean(S[i1], axis=0), w, m)
            T2 = area_mean(np.nanmean(T[i2], axis=0), w, m)
            S2 = area_mean(np.nanmean(S[i2], axis=0), w, m)
            entry[sname] = strat_metrics(T1, S1, T2, S2)
        out[bname] = entry

    out["glob_sst"] = area_mean(T[0], w, np.ones_like(LAT, dtype=bool))
    out["trop40_sst"] = area_mean(T[0], w, np.abs(LAT) <= 40.0)
    return out


def extract_woa23_jfm(cache_dir):
    Ts, Ss = [], []
    dep = lat = lon = None
    for mo in ("01", "02", "03"):
        dt = xr.open_dataset(ensure_file(cache_dir, f"woa23_t{mo}.nc"), decode_times=False)
        ds = xr.open_dataset(ensure_file(cache_dir, f"woa23_s{mo}.nc"), decode_times=False)
        if dep is None:
            lat = dt["lat"].values.astype(np.float64)
            lon = dt["lon"].values.astype(np.float64)
            dep = dt["depth"].values.astype(np.float64)
        Ts.append(dt["t_an"].isel(time=0).values.astype(np.float64))
        Ss.append(ds["s_an"].isel(time=0).values.astype(np.float64))
    T = np.nanmean(np.stack(Ts, axis=0), axis=0)
    S = np.nanmean(np.stack(Ss, axis=0), axis=0)
    LON, LAT = np.meshgrid(lon, lat)
    w = np.maximum(np.cos(np.deg2rad(LAT)), 0.0)
    rho0 = eos80_rho0(T[0], S[0])

    out = {}
    for bname in BOXES:
        m = box_mask(LAT, LON, bname)
        entry = {
            "sst": area_mean(T[0], w, m),
            "sss": area_mean(S[0], w, m),
            "rho0": area_mean(rho0, w, m),
        }
        for sname, ((a1, b1), (a2, b2)) in STRAT_LAYERS.items():
            i1 = (dep >= a1) & (dep <= b1)
            i2 = (dep >= a2) & (dep <= b2)
            T1 = area_mean(np.nanmean(T[i1], axis=0), w, m)
            S1 = area_mean(np.nanmean(S[i1], axis=0), w, m)
            T2 = area_mean(np.nanmean(T[i2], axis=0), w, m)
            S2 = area_mean(np.nanmean(S[i2], axis=0), w, m)
            entry[sname] = strat_metrics(T1, S1, T2, S2)
        out[bname] = entry
    return out


def extract_ersstv5(cache_dir):
    ds = xr.open_dataset(ensure_file(cache_dir, "ersst.nc"), decode_times=False)
    units = ds["time"].attrs["units"]
    dates = cftime.num2date(ds["time"].values, units, calendar="standard")
    yrs = np.array([d.year for d in dates])
    mos = np.array([d.month for d in dates])
    lat = ds["lat"].values.astype(np.float64)
    lon = ((ds["lon"].values.astype(np.float64) + 180.0) % 360.0) - 180.0
    LON, LAT = np.meshgrid(lon, lat)
    w = np.maximum(np.cos(np.deg2rad(LAT)), 0.0)

    sel85 = (yrs >= 1985) & (yrs <= 2014)
    sel50 = (yrs >= 1950) & (yrs <= 2014)
    sst_85 = ds["sst"].values[sel85].astype(np.float64)
    sst_50 = ds["sst"].values[sel50].astype(np.float64)
    mos_85 = mos[sel85]
    yrs_85 = yrs[sel85]
    djfm_85 = np.isin(mos_85, [12, 1, 2, 3])

    mn_85 = np.nanmean(sst_85, axis=0)
    mn_djfm = np.nanmean(sst_85[djfm_85], axis=0)
    mn_50 = np.nanmean(sst_50, axis=0)

    out = {
        "time_units": units,
        "period": "1985-2014",
        "glob": area_mean(mn_85, w, np.ones_like(LAT, dtype=bool)),
        "trop40": area_mean(mn_85, w, np.abs(LAT) <= 40.0),
    }
    for bname in BOXES:
        m = box_mask(LAT, LON, bname)
        ann_ts = []
        for y in range(1985, 2015):
            ann_ts.append(area_mean(np.nanmean(sst_85[yrs_85 == y], axis=0), w, m))
        out[bname] = {
            "sst": area_mean(mn_85, w, m),
            "sst_djfm": area_mean(mn_djfm, w, m),
            "sst_interann_sd": float(np.std(ann_ts, ddof=1)),
            "sst_1950_2014": area_mean(mn_50, w, m),
        }
    out["NA_dipole"] = float(out["SPG_std"]["sst"] - out["NA_subtrop"]["sst"])
    return out


def extract_gpcp(cache_dir):
    ds = xr.open_dataset(ensure_file(cache_dir, "gpcp.nc"), decode_times=False)
    units = ds["time"].attrs["units"]
    dates = cftime.num2date(ds["time"].values, units, calendar="standard")
    yrs = np.array([d.year for d in dates])
    mos = np.array([d.month for d in dates])
    sel = (yrs >= 1985) & (yrs <= 2014)
    pr = ds["precip"].values[sel].astype(np.float64)
    yrs_s = yrs[sel]
    mos_s = mos[sel]
    lat = ds["lat"].values.astype(np.float64)
    lon360 = ds["lon"].values.astype(np.float64)
    lon180 = ((lon360 + 180.0) % 360.0) - 180.0
    LON, LAT = np.meshgrid(lon180, lat)
    LON360, _ = np.meshgrid(lon360, lat)
    w = np.maximum(np.cos(np.deg2rad(LAT)), 0.0)

    def itcz_and_pai(field, m):
        ok = m & np.isfinite(field) & (field >= 0)
        itcz = float(np.sum(field[ok] * LAT[ok] * w[ok]) / np.sum(field[ok] * w[ok]))
        mN = ok & (LAT > 0.0)
        mS = ok & (LAT < 0.0)
        pN = float(np.sum(field[mN] * w[mN]) / np.sum(w[mN]))
        pS = float(np.sum(field[mS] * w[mS]) / np.sum(w[mS]))
        pT = float(np.sum(field[ok] * w[ok]) / np.sum(w[ok]))
        return itcz, float((pN - pS) / pT)

    m_glob = np.abs(LAT) <= 20.0
    m_atl = (np.abs(LAT) <= 20.0) & (LON >= -60.0) & (LON <= 10.0)
    m_pac = (np.abs(LAT) <= 20.0) & (LON360 >= 140.0) & (LON360 <= 270.0)

    pm_ann = np.nanmean(pr, axis=0)
    pm_jja = np.nanmean(pr[np.isin(mos_s, [6, 7, 8])], axis=0)
    pm_djf = np.nanmean(pr[np.isin(mos_s, [12, 1, 2])], axis=0)

    itcz_g, pai_g = itcz_and_pai(pm_ann, m_glob)
    itcz_a, pai_a = itcz_and_pai(pm_ann, m_atl)
    itcz_aj, pai_aj = itcz_and_pai(pm_jja, m_atl)
    itcz_ad, _ = itcz_and_pai(pm_djf, m_atl)
    itcz_p, pai_p = itcz_and_pai(pm_ann, m_pac)

    ig_ts, ia_ts, pg_ts, pa_ts = [], [], [], []
    for y in range(1985, 2015):
        py = np.nanmean(pr[yrs_s == y], axis=0)
        a1, b1 = itcz_and_pai(py, m_glob)
        a2, b2 = itcz_and_pai(py, m_atl)
        ig_ts.append(a1); pg_ts.append(b1); ia_ts.append(a2); pa_ts.append(b2)

    return {
        "time_units": units,
        "period": "1985-2014",
        "itcz_glob_ann": itcz_g,
        "itcz_glob_ann_sd": float(np.std(ig_ts, ddof=1)),
        "itcz_atl_ann": itcz_a,
        "itcz_atl_ann_sd": float(np.std(ia_ts, ddof=1)),
        "itcz_atl_jja": itcz_aj,
        "itcz_atl_djf": itcz_ad,
        "itcz_pac_ann": itcz_p,
        "pai_glob_ann": pai_g,
        "pai_glob_ann_sd": float(np.std(pg_ts, ddof=1)),
        "pai_atl_ann": pai_a,
        "pai_atl_ann_sd": float(np.std(pa_ts, ddof=1)),
        "pai_atl_jja": pai_aj,
        "pai_pac_ann": pai_p,
        "pr_SPG": area_mean(pm_ann, w, box_mask(LAT, LON, "SPG_std")),
        "pr_NA_subtrop": area_mean(pm_ann, w, (LAT >= 15.0) & (LAT <= 35.0) & (LON >= -70.0) & (LON <= -15.0)),
    }


def extract_hadisst_ice(cache_dir):
    gz_path = ensure_file(cache_dir, "HadISST_ice.nc.gz")
    nc_path = os.path.join(cache_dir, "HadISST_ice.nc")
    if not os.path.isfile(nc_path):
        with gzip.open(gz_path, "rb") as fi, open(nc_path, "wb") as fo:
            shutil.copyfileobj(fi, fo)
    ds = xr.open_dataset(nc_path, decode_times=False)
    dates = cftime.num2date(ds["time"].values, ds["time"].attrs["units"], calendar="standard")
    yrs = np.array([d.year for d in dates])
    mos = np.array([d.month for d in dates])
    sel = (yrs >= 1985) & (yrs <= 2014)
    sic = ds["sic"].values[sel].astype(np.float64) * 100.0
    sic = np.where((sic < 0.0) | (sic > 100.1), np.nan, sic)
    yrs_s = yrs[sel]
    mos_s = mos[sel]
    lat = ds["latitude"].values.astype(np.float64)
    lon = ds["longitude"].values.astype(np.float64)
    LON, LAT = np.meshgrid(lon, lat)
    w = np.maximum(np.cos(np.deg2rad(LAT)), 0.0)

    ice_boxes = {
        "SPG_broad": (LAT >= 45.0) & (LAT <= 65.0) & (LON >= -60.0) & (LON <= -5.0),
        "SPG_std":   (LAT >= 45.0) & (LAT <= 62.0) & (LON >= -50.0) & (LON <= -15.0),
        "GIN":       (LAT >= 62.0) & (LAT <= 80.0) & (LON >= -30.0) & (LON <= 20.0),
    }
    out = {"period": "1985-2014", "n_months": int(sel.sum())}
    for bname, m in ice_boxes.items():
        ann_ts = [area_mean(np.nanmean(sic[yrs_s == y], axis=0), w, m) for y in range(1985, 2015)]
        mar_ts = [area_mean(sic[(yrs_s == y) & (mos_s == 3)][0], w, m) for y in range(1985, 2015)]
        out[bname] = {
            "sic_ann": area_mean(np.nanmean(sic, axis=0), w, m),
            "sic_ann_sd": float(np.std(ann_ts, ddof=1)),
            "sic_mar": area_mean(np.nanmean(sic[mos_s == 3], axis=0), w, m),
            "sic_mar_sd": float(np.std(mar_ts, ddof=1)),
        }
    return out


def main():
    ap = argparse.ArgumentParser(description="Extract obs_constraints.json from WOA23, ERSSTv5, GPCP, HadISST.")
    ap.add_argument("--out", default="data/obs_constraints.json", help="Output JSON path")
    ap.add_argument("--cache-dir", default="obs_cache", help="Directory to cache downloaded raw NetCDF files")
    args = ap.parse_args()

    res = {
        "woa23": extract_woa23_annual(args.cache_dir),
        "ersstv5": extract_ersstv5(args.cache_dir),
        "gpcp": extract_gpcp(args.cache_dir),
        "woa23_jfm": extract_woa23_jfm(args.cache_dir),
        "hadisst_ice": extract_hadisst_ice(args.cache_dir),
    }
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
