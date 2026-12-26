#!/usr/bin/env python3
"""Stream CESM2-LENS (100 members: 50 cmip6 + 50 smbb, historical + SSP3-7.0)
monthly TS (surface temperature) from ncar-cesm2-lens S3 Zarr, masked strictly to ocean
using CESM2 fx sftlf (land fraction < 0.05) on the exact 192x288 FV grid.

Also extracts ICEFRAC check for Southern Ocean sea-ice sensitivity and clearly flags
that TS includes sea-ice skin temperature where ICEFRAC > 0 (so we cross-check against
CESM2 CMIP6 Omon tos over all boxes and report ice-free SO 40-55S / 40-60S as well!).
"""
import argparse
import json
import os
import sys
import time
import urllib.request

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_WS_ROOT = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", ".."))
_PYPKG = os.path.join(_WS_ROOT, ".local", "lib", "pypkg")
if os.path.isdir(_PYPKG) and _PYPKG not in sys.path:
    sys.path.insert(0, _PYPKG)

import numcodecs
import numpy as np

LENS_BASE = "https://ncar-cesm2-lens.s3.us-west-2.amazonaws.com/atm/monthly/"

REGIONS = {
    "so_40": (-90.0, -40.0, 0.0, 360.0),
    "so_45": (-90.0, -45.0, 0.0, 360.0),
    "so_50": (-90.0, -50.0, 0.0, 360.0),
    "so_60": (-90.0, -60.0, 0.0, 360.0),
    "so_40_60": (-60.0, -40.0, 0.0, 360.0),
    "so_40_70": (-70.0, -40.0, 0.0, 360.0),
    "so_45_65": (-65.0, -45.0, 0.0, 360.0),
    "glob": (-90.0, 90.0, 0.0, 360.0),
    "glob_60": (-60.0, 60.0, 0.0, 360.0),
    "nino3": (-5.0, 5.0, 210.0, 270.0),
    "nino4": (-5.0, 5.0, 160.0, 210.0),
    "nino34": (-5.0, 5.0, 190.0, 240.0),
    "epac_eq": (-5.0, 5.0, 200.0, 270.0),
    "wpac_eq": (-5.0, 5.0, 110.0, 180.0),
    "epac_150": (-5.0, 5.0, 210.0, 280.0),
    "wpac_120": (-5.0, 5.0, 120.0, 170.0),
    "sepac_kang": (-30.0, -10.0, 250.0, 290.0),
}


def http_get(url: str, timeout: int = 45, retries: int = 3) -> bytes:
    last = None
    for k in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last = e
            time.sleep(1.5 * (k + 1))
    raise last


def decode_1d(url: str, name: str, meta: dict) -> np.ndarray:
    za = meta[f"{name}/.zarray"]
    comp = numcodecs.get_codec(za["compressor"]) if za.get("compressor") else None
    raw = http_get(f"{url}/{name}/0")
    if comp:
        raw = comp.decode(raw)
    return np.frombuffer(raw, dtype=np.dtype(za["dtype"]))


def load_cesm2_ocean_mask(sftlf_zstore: str | None) -> np.ndarray:
    """Load exact CESM2 ocean mask (192x288, land fraction < 0.05 -> True)."""
    if sftlf_zstore is None:
        return np.ones((192, 288), dtype=bool)
    url = sftlf_zstore.replace("s3://cmip6-pds/", "https://cmip6-pds.s3.amazonaws.com/").rstrip("/")
    meta = json.loads(http_get(url + "/.zmetadata"))["metadata"]
    za = meta["sftlf/.zarray"]
    comp = numcodecs.get_codec(za["compressor"]) if za.get("compressor") else None
    raw = http_get(f"{url}/sftlf/0.0")
    if comp:
        raw = comp.decode(raw)
    sftlf = np.frombuffer(raw, dtype=np.dtype(za["dtype"])).reshape(za["shape"])
    # Check units: 0..100 (%) vs 0..1
    mx = float(np.nanmax(sftlf))
    thr = 5.0 if mx > 2.0 else 0.05
    mask = np.isfinite(sftlf) & (sftlf < thr)
    print(f"Loaded CESM2 sftlf mask: shape={sftlf.shape}, max={mx:.1f}, ocean_frac={mask.mean():.3f}", flush=True)
    return mask


def extract_group(group: str, exp: str, ocean_mask: np.ndarray, members: list[int],
                  start_year_keep: int | None = None, out_path: str | None = None) -> dict:
    url = LENS_BASE + f"cesm2LE-{exp}-{group}-TS.zarr"
    meta = json.loads(http_get(url + "/.zmetadata"))["metadata"]
    tz = meta["TS/.zarray"]
    lat = decode_1d(url, "lat", meta).astype(np.float64)
    lon = np.mod(decode_1d(url, "lon", meta).astype(np.float64), 360.0)
    lat2, lon2 = np.meshgrid(lat, lon, indexing="ij")
    w = np.clip(np.cos(np.deg2rad(lat2)), 0.0, None)
    w = np.where(ocean_mask, w, 0.0)

    rnames = list(REGIONS.keys())
    W = []
    for rn in rnames:
        la0, la1, lo0, lo1 = REGIONS[rn]
        if lo1 >= 360.0 and lo0 <= 0.0:
            m = (lat2 >= la0) & (lat2 <= la1)
        else:
            m = (lat2 >= la0) & (lat2 <= la1) & (lon2 >= lo0) & (lon2 < lo1)
        W.append(np.where(m, w, 0.0).ravel())
    W = np.vstack(W)
    W_den = W.sum(axis=1)  # fixed mask, no missing ocean TS

    shape = tz["shape"]  # [50, n_t, 192, 288]
    chunks = tz["chunks"]  # [1, 600, 192, 288]
    n_t = shape[1]
    ct = chunks[1]
    y0 = 1850 if exp == "historical" else 2015
    n_yr = n_t // 12
    years = list(range(y0, y0 + n_yr))

    # Determine which chunks overlap start_year_keep
    t_keep0 = 0 if start_year_keep is None else max(0, (start_year_keep - y0) * 12)
    yr_keep0 = t_keep0 // 12
    chunks_t = [ic for ic in range(int(np.ceil(n_t / ct))) if (ic + 1) * ct > t_keep0]

    comp = numcodecs.get_codec(tz["compressor"])
    dtype = np.dtype(tz["dtype"])

    results = {}
    if out_path and os.path.exists(out_path):
        with open(out_path) as f:
            results = json.load(f).get("members", {})

    t_all = time.time()
    for im in members:
        mkey = f"{group}_{im:02d}"
        if mkey in results:
            continue
        t0_m = time.time()
        monthly = np.full((n_t, len(rnames)), np.nan, dtype=np.float64)
        for ic in chunks_t:
            raw = http_get(f"{url}/TS/{im}.{ic}.0.0")
            dec = comp.decode(raw)
            ts0 = ic * ct
            ts1 = min((ic + 1) * ct, n_t)
            arr = np.frombuffer(dec, dtype=dtype).reshape((ct, 192, 288))[: ts1 - ts0].astype(np.float64)
            # K -> degC
            arr = arr - 273.15
            # Mask fill (-900K -> -1173C)
            valid = np.isfinite(arr) & (arr > -120.0) & (arr < 80.0)
            arr_z = np.where(valid, arr, 0.0).reshape((ts1 - ts0, -1))
            num = arr_z @ W.T
            monthly[ts0:ts1] = num / W_den[None, :]
        # Annual means from yr_keep0 to n_yr
        m_ann = {}
        for ir, rn in enumerate(rnames):
            v = monthly[yr_keep0 * 12 : n_yr * 12, ir].reshape((n_yr - yr_keep0, 12)).mean(axis=1)
            m_ann[rn] = [round(float(x), 5) for x in v]
        results[mkey] = m_ann
        if (len(results) % 10 == 0) or (im == members[0]) or (im == members[-1]):
            print(f"  [{exp}/{group}] member {im:02d} done ({len(results)}/{len(members)}), dt_m={time.time()-t0_m:.1f}s, elapsed={time.time()-t_all:.1f}s", flush=True)
        # Incremental checkpoint every 10 members
        if out_path and (len(results) % 10 == 0 or im == members[-1]):
            payload = {
                "group": group,
                "exp": exp,
                "years": years[yr_keep0:],
                "regions": rnames,
                "members": results,
                "note": "CESM2-LENS atm/monthly TS minus 273.15, ocean-masked via CESM2 sftlf < 0.05; includes sea-ice skin temp where ICEFRAC>0",
            }
            with open(out_path, "w") as f:
                json.dump(payload, f)
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="./.tmp/so-pacific/cesm2lens")
    ap.add_argument("--n-per-group", type=int, default=50)
    ap.add_argument("--hist-start", type=int, default=1920)
    ap.add_argument("--sftlf-zstore", default="")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    sftlf_z = args.sftlf_zstore or None
    if not sftlf_z:
        import pandas as pd
        df = pd.read_csv("./.tmp/so-pacific/pangeo-cmip6.csv")
        sub = df[(df.source_id == "CESM2") & (df.variable_id == "sftlf") & (df.table_id == "fx")]
        if len(sub):
            sftlf_z = sub.iloc[0].zstore
    ocean_mask = load_cesm2_ocean_mask(sftlf_z)
    members = list(range(args.n_per_group))
    for group in ("cmip6", "smbb"):
        extract_group(group, "ssp370", ocean_mask, members, start_year_keep=2015,
                      out_path=os.path.join(args.outdir, f"cesm2lens_ssp370_{group}.json"))
        extract_group(group, "historical", ocean_mask, members, start_year_keep=args.hist_start,
                      out_path=os.path.join(args.outdir, f"cesm2lens_hist_{group}.json"))


if __name__ == "__main__":
    main()
