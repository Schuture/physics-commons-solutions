#!/usr/bin/env python3
"""
Extract CMIP6 historical North Atlantic subsurface temperature/salinity
stratification metrics (cmip6_subsurf_summary.csv) and temporal-window
convergence diagnostics (subsurf_convergence.json) from the Pangeo CMIP6
Google Cloud Storage Zarr archive.

For each model, extracts the final 36 months (or 12 months when large native
chunking/time constraints apply, matching sub_nmo in cmip6_subsurf_summary.csv)
of historical Omon thetao and so on depth levels <= 1150 m, computes area-
weighted box means in upper/lower depth layers:
  - 0_200:   [0, 50] m vs [175, 225] m
  - 0_500:   [0, 50] m vs [450, 550] m
  - 0_1000:  [0, 50] m vs [900, 1100] m
  - 50_1000: [0, 100] m vs [900, 1100] m
and evaluates UNESCO EOS-80 potential-density differences (drho, linearized
drho_T and drho_S around layer-mean (T, S)), haline fraction
R_hal = drho_S / (|drho_T| + |drho_S|), and S_minus_T_idx = clip((drho_S - drho_T)/(|drho_T| + |drho_S|), -1, 1).

Usage:
  python3 extract_cmip6_subsurface.py --out-dir data
  python3 extract_cmip6_subsurface.py --out-dir sub_test --models CESM2,GFDL-CM4 --skip-convergence
"""
import argparse
import json
import os
import time
import warnings
warnings.filterwarnings("ignore")

import gcsfs
import numpy as np
import pandas as pd
import xarray as xr

PANGEO_CATALOG_URL = "https://storage.googleapis.com/cmip6/pangeo-cmip6.csv"

SUBSURF_BOXES = {
    "SPG_std":   (45.0, 62.0, -50.0, -15.0),
    "SPG_broad": (45.0, 65.0, -60.0,  -5.0),
    "SPG_west":  (48.0, 62.0, -55.0, -30.0),
    "Lab_Sea":   (53.0, 64.0, -60.0, -42.0),
    "Irm_Sea":   (56.0, 65.0, -42.0, -25.0),
}

STRAT_LAYERS = {
    "0_200":   ((0.0,  50.0), (175.0, 225.0)),
    "0_500":   ((0.0,  50.0), (450.0, 550.0)),
    "0_1000":  ((0.0,  50.0), (900.0, 1100.0)),
    "50_1000": ((0.0, 100.0), (900.0, 1100.0)),
}

# Exact (model, member_id, grid_label, nmo) manifest for the 42 extracted CMIP6 models
MODEL_MANIFEST = [
    ("ACCESS-CM2", "r1i1p1f1", "gn", 36),
    ("ACCESS-ESM1-5", "r1i1p1f1", "gn", 36),
    ("BCC-CSM2-MR", "r1i1p1f1", "gn", 36),
    ("BCC-ESM1", "r1i1p1f1", "gn", 36),
    ("CAMS-CSM1-0", "r1i1p1f1", "gn", 36),
    ("CESM2", "r1i1p1f1", "gr", 36),
    ("CESM2-FV2", "r1i1p1f1", "gr", 36),
    ("CESM2-WACCM", "r1i1p1f1", "gr", 36),
    ("CESM2-WACCM-FV2", "r1i1p1f1", "gr", 36),
    ("CIESM", "r1i1p1f1", "gn", 36),
    ("CMCC-CM2-SR5", "r1i1p1f1", "gn", 36),
    ("CMCC-ESM2", "r1i1p1f1", "gn", 36),
    ("CNRM-CM6-1", "r1i1p1f2", "gn", 36),
    ("CNRM-ESM2-1", "r1i1p1f2", "gn", 36),
    ("CanESM5", "r1i1p1f1", "gn", 36),
    ("E3SM-1-0", "r1i1p1f1", "gr", 12),
    ("EC-Earth3", "r1i1p1f1", "gn", 36),
    ("EC-Earth3-AerChem", "r1i1p1f1", "gn", 36),
    ("EC-Earth3-Veg", "r12i1p1f1", "gr", 36),
    ("FGOALS-f3-L", "r1i1p1f1", "gn", 36),
    ("FIO-ESM-2-0", "r1i1p1f1", "gn", 36),
    ("GFDL-CM4", "r1i1p1f1", "gr", 36),
    ("GFDL-ESM4", "r1i1p1f1", "gr", 36),
    ("GISS-E2-1-G", "r1i1p1f1", "gn", 36),
    ("GISS-E2-1-H", "r1i1p1f1", "gr", 36),
    ("HadGEM3-GC31-LL", "r1i1p1f3", "gn", 36),
    ("INM-CM4-8", "r1i1p1f1", "gr1", 36),
    ("INM-CM5-0", "r1i1p1f1", "gr1", 36),
    ("IPSL-CM5A2-INCA", "r1i1p1f1", "gn", 36),
    ("IPSL-CM6A-LR", "r1i1p1f1", "gn", 36),
    ("IPSL-CM6A-LR-INCA", "r1i1p1f1", "gn", 36),
    ("MCM-UA-1-0", "r1i1p1f1", "gn", 12),
    ("MIROC-ES2L", "r1i1p1f2", "gr1", 36),
    ("MIROC6", "r1i1p1f1", "gn", 36),
    ("MPI-ESM-1-2-HAM", "r1i1p1f1", "gn", 36),
    ("MPI-ESM1-2-LR", "r1i1p1f1", "gn", 36),
    ("MRI-ESM2-0", "r1i1p1f1", "gr", 36),
    ("NESM3", "r1i1p1f1", "gn", 12),
    ("NorESM2-LM", "r1i1p1f1", "gr", 36),
    ("NorESM2-MM", "r1i1p1f1", "gr", 36),
    ("SAM0-UNICON", "r1i1p1f1", "gn", 12),
    ("UKESM1-0-LL", "r1i1p1f2", "gn", 12),
]

CONVERGENCE_SPECS = {
    "CESM2":         ("r1i1p1f1", "gr", [12, 36, 60, 120, 180]),
    "MPI-ESM1-2-LR": ("r1i1p1f1", "gn", [12, 36, 60, 120, 360]),
    "GFDL-CM4":      ("r1i1p1f1", "gr", [12, 36, 60, 120, 360]),
    "GISS-E2-1-G":   ("r1i1p1f1", "gn", [12, 36, 60, 120, 360]),
}


def eos80_rho0(T, S):
    """UNESCO EOS-80 potential density at P=0 [kg m^-3]."""
    rw = (999.842594 + 6.793952e-2 * T - 9.095290e-3 * T**2 + 1.001685e-4 * T**3
          - 1.120083e-6 * T**4 + 6.536332e-9 * T**5)
    A = 8.24493e-1 - 4.0899e-3 * T + 7.6438e-5 * T**2 - 8.2467e-7 * T**3 + 5.3875e-9 * T**4
    B = -5.72466e-3 + 1.0227e-4 * T - 1.6546e-6 * T**2
    C = 4.8314e-4
    return rw + A * S + B * (S**1.5) + C * (S**2)


def strat_metrics(T1, S1, T2, S2):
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


def open_zarr(fs, url):
    return xr.open_zarr(
        fs.get_mapper(url),
        consolidated=True,
        decode_times=xr.coders.CFDatetimeCoder(use_cftime=True),
    )


def get_latlon(ds):
    lat = lon = None
    for k in ("latitude", "lat", "nav_lat"):
        if k in ds.coords or k in ds:
            lat = ds[k].values
            break
    for k in ("longitude", "lon", "nav_lon"):
        if k in ds.coords or k in ds:
            lon = ds[k].values
            break
    if lat.ndim == 1 and lon.ndim == 1:
        lon, lat = np.meshgrid(lon, lat)
    lon = ((lon + 180.0) % 360.0) - 180.0
    return lat.astype(np.float64), lon.astype(np.float64)


def get_depth_coord(ds):
    for k in ("lev", "olevel", "deptht", "depth", "z_t"):
        if k in ds.coords or k in ds.dims:
            dep = ds[k].values.astype(np.float64)
            if dep.max() > 20000.0:  # cm -> m
                dep = dep / 100.0
            return k, dep
    raise KeyError(f"No vertical coordinate found in {list(ds.coords)}")


def extract_model_subsurface(fs, cat, model, member, grid_label, nmo):
    t0 = time.time()
    qt = cat[(cat.source_id == model) & (cat.experiment_id == "historical")
             & (cat.variable_id == "thetao") & (cat.table_id == "Omon")
             & (cat.member_id == member) & (cat.grid_label == grid_label)]
    qs = cat[(cat.source_id == model) & (cat.experiment_id == "historical")
             & (cat.variable_id == "so") & (cat.table_id == "Omon")
             & (cat.member_id == member) & (cat.grid_label == grid_label)]
    if len(qt) == 0 or len(qs) == 0:
        raise RuntimeError(f"Missing historical thetao/so for {model} {member} {grid_label}")

    dt = open_zarr(fs, qt.iloc[0].zstore)
    ds_s = open_zarr(fs, qs.iloc[0].zstore)
    lev_k, dep = get_depth_coord(dt)
    isel_z = np.where(dep <= 1150.0)[0]
    dep_s = dep[isel_z]

    T_raw = dt["thetao"].isel(time=slice(-nmo, None), **{lev_k: isel_z}).values.astype(np.float64)
    S_raw = ds_s["so"].isel(time=slice(-nmo, None), **{lev_k: isel_z}).values.astype(np.float64)
    # Filter non-finite / huge fill values (e.g. FGOALS-f3-L 1e35) BEFORE time averaging
    T_raw = np.where(np.isfinite(T_raw) & (np.abs(T_raw) < 1e6), T_raw, np.nan)
    S_raw = np.where(np.isfinite(S_raw) & (S_raw > 0.5) & (S_raw < 50.0), S_raw, np.nan)
    T = np.nanmean(T_raw, axis=0)
    S = np.nanmean(S_raw, axis=0)
    if np.nanmean(T[0]) > 200.0:
        T = T - 273.15
    # Mask any residual unphysical values
    bad = (~np.isfinite(S)) | (S <= 0.5) | (S > 50.0) | (~np.isfinite(T)) | (T < -5.0) | (T > 45.0)
    T = np.where(bad, np.nan, T)
    S = np.where(bad, np.nan, S)

    lat, lon = get_latlon(dt)
    w = np.maximum(np.cos(np.deg2rad(lat)), 0.0)

    def am(arr, mask):
        ok = mask & np.isfinite(arr)
        if not np.any(ok):
            return np.nan
        return float(np.sum(arr[ok] * w[ok]) / np.sum(w[ok]))

    rec = {"model": model, "sub_member": member, "sub_grid": grid_label, "sub_nmo": int(nmo)}
    for bname, (la0, la1, lo0, lo1) in SUBSURF_BOXES.items():
        mb = (lat >= la0) & (lat <= la1) & (lon >= lo0) & (lon <= lo1)
        for sname, ((a1, b1), (a2, b2)) in STRAT_LAYERS.items():
            i1 = (dep_s >= a1) & (dep_s <= b1)
            if not np.any(i1):
                i1 = np.zeros(len(dep_s), dtype=bool)
                i1[int(np.argmin(np.abs(dep_s - 0.5 * (a1 + b1))))] = True
            i2 = (dep_s >= a2) & (dep_s <= b2)
            if not np.any(i2):
                i2 = np.zeros(len(dep_s), dtype=bool)
                i2[int(np.argmin(np.abs(dep_s - 0.5 * (a2 + b2))))] = True
            T1 = am(np.nanmean(T[i1], axis=0), mb)
            S1 = am(np.nanmean(S[i1], axis=0), mb)
            T2 = am(np.nanmean(T[i2], axis=0), mb)
            S2 = am(np.nanmean(S[i2], axis=0), mb)
            sm = strat_metrics(T1, S1, T2, S2)
            for mk, mv in sm.items():
                rec[f"sub_{bname}_{sname}_{mk}"] = mv
    rec["elapsed_s"] = round(time.time() - t0, 1)
    return rec


def extract_convergence(fs, cat):
    conv = {}
    for model, (member, grid_label, windows) in CONVERGENCE_SPECS.items():
        qt = cat[(cat.source_id == model) & (cat.experiment_id == "historical")
                 & (cat.variable_id == "thetao") & (cat.table_id == "Omon")
                 & (cat.member_id == member) & (cat.grid_label == grid_label)].iloc[0]
        qs = cat[(cat.source_id == model) & (cat.experiment_id == "historical")
                 & (cat.variable_id == "so") & (cat.table_id == "Omon")
                 & (cat.member_id == member) & (cat.grid_label == grid_label)].iloc[0]
        dt = open_zarr(fs, qt.zstore)
        ds_s = open_zarr(fs, qs.zstore)
        lev_k, dep = get_depth_coord(dt)
        isel_z = np.where(dep <= 600.0)[0]
        dep_s = dep[isel_z]
        lat, lon = get_latlon(dt)
        w = np.maximum(np.cos(np.deg2rad(lat)), 0.0)
        mb = (lat >= 45.0) & (lat <= 62.0) & (lon >= -50.0) & (lon <= -15.0)
        i1 = (dep_s >= 0.0) & (dep_s <= 50.0)
        i2 = (dep_s >= 450.0) & (dep_s <= 550.0)

        def am(arr):
            ok = mb & np.isfinite(arr)
            return float(np.sum(arr[ok] * w[ok]) / np.sum(w[ok]))

        rows = []
        for nmo in windows:
            T = dt["thetao"].isel(time=slice(-nmo, None), **{lev_k: isel_z}).mean("time").values.astype(np.float64)
            S = ds_s["so"].isel(time=slice(-nmo, None), **{lev_k: isel_z}).mean("time").values.astype(np.float64)
            if np.nanmean(T[0]) > 200.0:
                T = T - 273.15
            T1 = am(np.nanmean(T[i1], axis=0))
            S1 = am(np.nanmean(S[i1], axis=0))
            T2 = am(np.nanmean(T[i2], axis=0))
            S2 = am(np.nanmean(S[i2], axis=0))
            sm = strat_metrics(T1, S1, T2, S2)
            rows.append({
                "nmo": int(nmo),
                "drho": round(sm["drho"], 4),
                "drho_T": round(sm["drho_T"], 4),
                "drho_S": round(sm["drho_S"], 4),
                "R_hal": round(sm["R_hal"], 4),
                "dS": round(sm["dS"], 4),
            })
        conv[model] = rows
        print(f"Convergence {model}: {len(rows)} windows done", flush=True)
    return conv


def main():
    ap = argparse.ArgumentParser(description="Extract CMIP6 historical subsurface stratification from Pangeo GCS.")
    ap.add_argument("--out-dir", default="data", help="Output directory for CSV and convergence JSON")
    ap.add_argument("--catalog", default=None, help="Optional local path to pangeo-cmip6.csv")
    ap.add_argument("--models", default=None, help="Optional comma-separated subset of models to extract")
    ap.add_argument("--skip-convergence", action="store_true", help="Skip 4-model temporal convergence extraction")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    cat = pd.read_csv(args.catalog if args.catalog else PANGEO_CATALOG_URL)
    fs = gcsfs.GCSFileSystem(token="anon")

    manifest = MODEL_MANIFEST
    if args.models:
        wanted = set(x.strip() for x in args.models.split(","))
        manifest = [row for row in MODEL_MANIFEST if row[0] in wanted]

    records = []
    for i, (m, mem, gr, nmo) in enumerate(manifest, 1):
        rec = extract_model_subsurface(fs, cat, m, mem, gr, nmo)
        records.append(rec)
        print(f"[{i:2d}/{len(manifest)}] {m:20s} nmo={nmo:2d} SPG_std 0-500 drho={rec['sub_SPG_std_0_500_drho']:.4f} R_hal={rec['sub_SPG_std_0_500_R_hal']:.4f} ({rec['elapsed_s']}s)", flush=True)

    df_out = pd.DataFrame(records)
    csv_path = os.path.join(args.out_dir, "cmip6_subsurf_summary.csv")
    df_out.to_csv(csv_path, index=False)
    print(f"Wrote {csv_path} ({len(df_out)} models)")

    if not args.skip_convergence:
        conv = extract_convergence(fs, cat)
        conv_path = os.path.join(args.out_dir, "subsurf_convergence.json")
        with open(conv_path, "w") as f:
            json.dump(conv, f, indent=2)
        print(f"Wrote {conv_path}")


if __name__ == "__main__":
    main()
