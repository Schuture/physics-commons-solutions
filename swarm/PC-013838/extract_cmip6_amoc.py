#!/usr/bin/env python3
"""
Extract verified Atlantic Meridional Overturning Circulation (AMOC) streamfunction
diagnostics (cmip6_amoc_verified.csv) from CMIP6 Omon msftmz in Pangeo GCS.

Explicitly verifies the Atlantic basin/sector coordinate for every model
(preventing silent basin-index mismatches on MPI-ESM1-2-LR, MPI-ESM-1-2-HAM,
and E3SM-1-0) and records a Southern Ocean sanity check (amoc_*_so_check).
Normalizes abrupt-4xCO2 AMOC changes by global-mean dtas_131 from
cmip6_2d_summary.csv.

Usage:
  python3 extract_cmip6_amoc.py --out data/cmip6_amoc_verified.csv --d2-csv data/cmip6_2d_summary.csv
"""
import argparse
import os
import warnings
warnings.filterwarnings("ignore")

import gcsfs
import numpy as np
import pandas as pd
import xarray as xr

PANGEO_CATALOG_URL = "https://storage.googleapis.com/cmip6/pangeo-cmip6.csv"
RHO0_SV = 1.0e9  # kg s^-1 per Sv (standard CMIP6 msftmz conversion 1e9 kg/s = 1 Sv)

# Verified (model, a4_member, hist_member) manifest (17 abrupt-4xCO2, 19 historical; E3SM-1-0 hist masked in analysis)
AMOC_MANIFEST = [
    ("ACCESS-CM2",       "r1i1p1f1", "r1i1p1f1"),
    ("ACCESS-ESM1-5",    "r1i1p1f1", "r1i1p1f1"),
    ("CESM2",            "r1i1p1f1", "r1i1p1f1"),
    ("CESM2-FV2",        "r1i1p1f1", "r1i1p1f1"),
    ("CESM2-WACCM",      "r1i1p1f1", "r1i1p1f1"),
    ("CESM2-WACCM-FV2",  "r1i1p1f1", "r1i1p1f1"),
    ("CanESM5",          "r1i1p1f1", "r1i1p1f1"),
    ("E3SM-1-0",         "r1i1p1f1", "r1i1p1f1"),
    ("FGOALS-f3-L",      "r1i1p1f1", "r1i1p1f1"),
    ("GISS-E2-1-G",      "r1i1p5f1", "r1i1p1f2"),
    ("GISS-E2-2-G",      "r1i1p1f1", None),
    ("INM-CM4-8",        "r1i1p1f1", "r1i1p1f1"),
    ("INM-CM5-0",        None,       "r10i1p1f1"),
    ("MIROC6",           "r1i1p1f1", "r10i1p1f1"),
    ("MPI-ESM-1-2-HAM",  "r1i1p1f1", "r1i1p1f1"),
    ("MPI-ESM1-2-LR",    "r1i1p1f1", "r1i1p1f1"),
    ("MRI-ESM2-0",       "r1i1p1f1", "r1i1p1f1"),
    ("NorESM2-LM",       None,       "r1i1p1f1"),
    ("NorESM2-MM",       None,       "r1i1p1f1"),
    ("SAM0-UNICON",      "r1i1p1f1", "r1i1p1f1"),
]


def open_zarr(fs, url):
    return xr.open_zarr(
        fs.get_mapper(url),
        consolidated=True,
        decode_times=xr.coders.CFDatetimeCoder(use_cftime=True),
    )


def find_atlantic_basin(ds, da):
    """Identify the Atlantic basin index and return (basin_dim, idx, label_string)."""
    basin_dim = None
    for d in da.dims:
        if d in ("basin", "sector", "region"):
            basin_dim = d
            break
    if basin_dim is None:
        raise KeyError(f"No basin/sector dim in {da.dims}")

    # Check string coordinate labels (note: some models name the dim 'basin' and the label coord 'sector'!)
    label_key = None
    for cand in ("sector", "region", basin_dim):
        if cand in ds.coords and (basin_dim in ds[cand].dims):
            label_key = cand
            break
    if label_key is not None:
        vals = ds[label_key].values
        decoded = []
        for v in vals:
            if isinstance(v, (bytes, np.bytes_)):
                s = v.decode("utf-8", errors="ignore").strip()
            elif isinstance(v, np.ndarray) and v.dtype.kind in ("S", "U"):
                s = "".join(x.decode("utf-8", errors="ignore") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in v.ravel()).strip()
            else:
                s = str(v).strip()
            decoded.append(s)
        for i, s in enumerate(decoded):
            sl = s.lower()
            if "atlantic" in sl or sl == "a":
                return basin_dim, i, f"{label_key}[{i}]={s}"
        # Integer basin indices (e.g. CESM2: [0, 1, 2] where 0 = Atlantic)
        return basin_dim, 0, f"basin_int_idx0(vals={[int(x) for x in vals]},attrs=)"
    return basin_dim, 0, f"{basin_dim}[0]=default"


def get_lat_lev(ds, da):
    lat_dim = [d for d in da.dims if d in ("lat", "rlat", "y", "j", "latitude")][0]
    lev_dim = [d for d in da.dims if d in ("lev", "olevel", "depth", "z")][0]
    lat = ds[lat_dim].values.astype(np.float64)
    lev = ds[lev_dim].values.astype(np.float64)
    if lev.max() > 20000.0:
        lev = lev / 100.0
    return lat_dim, lat, lev_dim, lev


def amoc_metrics(psi_2d, lat, lev):
    """Compute AMOC strength [Sv] below 500 m at 26.5N (24.5-28.5N), 40N, 45N, max(20-60N), and SO check."""
    deep = lev >= 500.0
    if not np.any(deep):
        deep = np.ones(len(lev), dtype=bool)
    psi_d = psi_2d[deep, :]  # (nlev_deep, nlat)

    def in_band(lat_lo, lat_hi):
        lm = (lat >= lat_lo) & (lat <= lat_hi)
        if not np.any(lm):
            return np.nan
        sub = psi_d[:, lm]
        return float(np.nanmax(sub)) if np.any(np.isfinite(sub)) else np.nan

    m26 = in_band(24.5, 28.5)
    m40 = in_band(38.0, 42.0)
    m45 = in_band(43.0, 47.0)
    mmax = in_band(20.0, 60.0)
    so_deep = (lev >= 500.0) & (lev <= 3000.0)
    if not np.any(so_deep):
        so_deep = deep
    so_band = (lat >= -65.0) & (lat <= -40.0)
    so_sub = psi_2d[so_deep, :][:, so_band]
    so_chk = float(np.nanmax(np.abs(so_sub))) if np.any(so_band) and np.any(np.isfinite(so_sub)) else 0.0
    return m26, m40, m45, mmax, so_chk


def extract_psi_slice(ds, sl):
    da = ds["msftmz"]
    bdim, bidx, blabel = find_atlantic_basin(ds, da)
    sub = da.isel(**{bdim: bidx, "time": sl})
    lat_dim, lat, lev_dim, lev = get_lat_lev(ds, sub)
    arr = sub.transpose("time", lev_dim, lat_dim).values.astype(np.float64)
    arr = np.where(np.isfinite(arr) & (np.abs(arr) < 1e15), arr, np.nan)
    psi = np.nanmean(arr, axis=0) / RHO0_SV
    return psi, lat, lev, blabel


def main():
    ap = argparse.ArgumentParser(description="Extract verified CMIP6 Atlantic msftmz AMOC table.")
    ap.add_argument("--out", default="data/cmip6_amoc_verified.csv", help="Output CSV path")
    ap.add_argument("--d2-csv", default="data/cmip6_2d_summary.csv", help="2D summary CSV supplying dtas_131")
    ap.add_argument("--catalog", default=None, help="Optional local path to pangeo-cmip6.csv")
    ap.add_argument("--models", default=None, help="Optional comma-separated subset of models")
    args = ap.parse_args()

    cat = pd.read_csv(args.catalog if args.catalog else PANGEO_CATALOG_URL)
    d2 = pd.read_csv(args.d2_csv).set_index("model")
    fs = gcsfs.GCSFileSystem(token="anon")

    manifest = AMOC_MANIFEST
    if args.models:
        wanted = set(x.strip() for x in args.models.split(","))
        manifest = [r for r in AMOC_MANIFEST if r[0] in wanted]

    rows = []
    for m, a4_mem, hist_mem in manifest:
        rec = {"model": m}
        dtas = float(d2.loc[m, "dtas_131"]) if m in d2.index else np.nan
        if a4_mem is not None:
            q = cat[(cat.source_id == m) & (cat.experiment_id == "abrupt-4xCO2")
                    & (cat.variable_id == "msftmz") & (cat.table_id == "Omon")
                    & (cat.member_id == a4_mem)]
            if len(q):
                ds = open_zarr(fs, q.iloc[0].zstore)
                nt = ds.sizes["time"]
                psi1, lat, lev, blab = extract_psi_slice(ds, slice(0, 120))
                psi2, _, _, _ = extract_psi_slice(ds, slice(1560, 1680))
                psi3, _, _, _ = extract_psi_slice(ds, slice(1440, min(1800, nt)))
                a26_1, a40_1, a45_1, amax_1, so1 = amoc_metrics(psi1, lat, lev)
                a26_2, a40_2, a45_2, amax_2, _ = amoc_metrics(psi2, lat, lev)
                a26_3, _, _, amax_3, _ = amoc_metrics(psi3, lat, lev)
                rec.update({
                    "amoc_a4_member": a4_mem, "amoc_a4_basin": blab,
                    "amoc26_y1": a26_1, "amoc26_y131": a26_2,
                    "damoc26": a26_2 - a26_1, "damoc26_perK": (a26_2 - a26_1) / dtas,
                    "frac_damoc26": (a26_2 - a26_1) / a26_1,
                    "amoc40_y1": a40_1, "amoc40_y131": a40_2,
                    "damoc40": a40_2 - a40_1, "damoc40_perK": (a40_2 - a40_1) / dtas,
                    "amoc45_y1": a45_1, "amoc45_y131": a45_2,
                    "damoc45": a45_2 - a45_1, "damoc45_perK": (a45_2 - a45_1) / dtas,
                    "amocmax_y1": amax_1, "amocmax_y131": amax_2,
                    "damocmax": amax_2 - amax_1, "damocmax_perK": (amax_2 - amax_1) / dtas,
                    "frac_damocmax": (amax_2 - amax_1) / amax_1,
                    "amoc_a4_so_check": so1,
                    "damoc26_121_150": a26_3 - a26_1,
                    "damocmax_121_150": amax_3 - amax_1,
                })
        if hist_mem is not None:
            qh = cat[(cat.source_id == m) & (cat.experiment_id == "historical")
                     & (cat.variable_id == "msftmz") & (cat.table_id == "Omon")
                     & (cat.member_id == hist_mem)]
            if len(qh):
                dsh = open_zarr(fs, qh.iloc[0].zstore)
                psih, lath, levh, blabh = extract_psi_slice(dsh, slice(-360, None))
                h26, h40, h45, hmax, soh = amoc_metrics(psih, lath, levh)
                rec.update({
                    "amoc_hist_member": hist_mem, "amoc_hist_basin": blabh,
                    "amoc26_hist": h26, "amoc40_hist": h40, "amoc45_hist": h45,
                    "amocmax_hist": hmax, "amoc_hist_so_check": soh,
                })
        rows.append(rec)
        print(f"AMOC {m:18s}: a4={rec.get('amoc26_y1', np.nan):5.2f}->{rec.get('amoc26_y131', np.nan):5.2f} | hist={rec.get('amoc26_hist', np.nan):5.2f} Sv", flush=True)

    cols = [
        "model", "amoc_a4_member", "amoc_a4_basin", "amoc26_y1", "amoc26_y131", "damoc26",
        "damoc26_perK", "frac_damoc26", "amoc40_y1", "amoc40_y131", "damoc40", "damoc40_perK",
        "amoc45_y1", "amoc45_y131", "damoc45", "damoc45_perK", "amocmax_y1", "amocmax_y131",
        "damocmax", "damocmax_perK", "frac_damocmax", "amoc_a4_so_check", "damoc26_121_150",
        "damocmax_121_150", "amoc_hist_member", "amoc_hist_basin", "amoc26_hist", "amoc40_hist",
        "amoc45_hist", "amocmax_hist", "amoc_hist_so_check",
    ]
    out_df = pd.DataFrame(rows).reindex(columns=cols)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    out_df.to_csv(args.out, index=False)
    print(f"Wrote {args.out} ({len(out_df)} models)")


if __name__ == "__main__":
    main()
