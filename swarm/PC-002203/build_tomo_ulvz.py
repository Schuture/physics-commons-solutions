#!/usr/bin/env python3
"""
Reproducibly build `tomo_ulvz_compact.npz` from pinned public sources:
  1. 12 global S-wave and 3 global P-wave seismic tomography NetCDF3 models from
     github.com/shuleyu/seismic-tomography-models (commit 5219df27963f398cd06a5a64221e2d266dac5be8)
  2. Yu & Garnero (2018) ULVZ Database 0.5-deg Fresnel-zone grids (`All.{yes,no,may}.grd.txt`) from
     github.com/ULVZ-Database/ULVZ-Database (commit f0db20d7cc97f7004508736b8963f3f90889eba1)

Uses only standard scientific Python libraries (numpy, scipy, scikit-learn, urllib) and runs
deterministically on 1 CPU thread.

Usage:
    python3 build_tomo_ulvz.py [--cache-dir DIR] [--out PATH]
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import argparse
import io
import time
import urllib.request
import numpy as np
from scipy.io import netcdf_file
from scipy.interpolate import RegularGridInterpolator
from sklearn.cluster import KMeans

BASE_DIR = os.path.dirname(os.path.abspath(__file__))

TOMO_REPO = "shuleyu/seismic-tomography-models"
TOMO_COMMIT = "5219df27963f398cd06a5a64221e2d266dac5be8"

ULVZ_REPO = "ULVZ-Database/ULVZ-Database"
ULVZ_COMMIT = "f0db20d7cc97f7004508736b8963f3f90889eba1"

# (standardized_name, filename_in_repo, is_absolute_velocity_km_s)
S_MODELS = [
    ("S40RTS",      "S40RTS_dvs.nc",      False),
    ("SEMUCB_WM1",  "SEMUCB-WM1_dvs.nc",  False),
    ("SGLOBE_rani", "SGLOBE-rani_dvs.nc", False),
    ("SEISGLOB2",   "SEISGLOB2_dvs.nc",   False),
    ("SP12RTS",     "SP12RTS_dvs.nc",     False),
    ("SPani",       "SPani_dvs.nc",       False),
    ("TX2011",      "TX2011_dvs.nc",      False),
    ("HMSL_S06",    "HMSL-S06_dvs.nc",    False),
    ("GyPSuM_S",    "GyPSuM_vs.nc",       True),
    ("S362ANI",     "S362ANI_vs.nc",      True),
    ("S362WMANI",   "S362WMANI_vs.nc",    True),
    ("SAW642ANb",   "SAW642ANb_vs.nc",    True),
]

P_MODELS = [
    ("LLNL_G3Dv3", "LLNL-G3Dv3_dvp.nc", False),
    ("MITP08",     "MITP08_dvp.nc",     False),
    ("GAP_P4",     "GAP_P4_dvp.nc",     False),
]

DEPTHS_KM = np.array([400.0, 600.0, 800.0, 1000.0, 1500.0, 2000.0, 2400.0, 2650.0, 2800.0], dtype=np.float32)
LAT_2DEG = np.arange(-89.0, 90.0, 2.0, dtype=np.float32)
LON_2DEG = np.arange(-179.0, 180.0, 2.0, dtype=np.float32)
ULVZ_LAT = np.arange(-89.5, 90.0, 1.0, dtype=np.float32)
ULVZ_LON = np.arange(-179.5, 180.0, 1.0, dtype=np.float32)


def fetch_bytes(url, cache_path=None):
    if cache_path and os.path.isfile(cache_path) and os.path.getsize(cache_path) > 0:
        with open(cache_path, "rb") as f:
            return f.read()
    print(f"  Downloading {url} ...", flush=True)
    req = urllib.request.Request(url, headers={"User-Agent": "PC-002203-rebuilder/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp:
        data = resp.read()
    if cache_path:
        os.makedirs(os.path.dirname(cache_path), exist_ok=True)
        with open(cache_path, "wb") as f:
            f.write(data)
    return data


def process_tomo_model(raw_bytes, is_abs_vel):
    """Interpolate a NetCDF3 tomography volume onto (DEPTHS_KM, LAT_2DEG, LON_2DEG),
    returning area-weighted zero-mean %dv and unit-RMS z-score arrays."""
    with netcdf_file(io.BytesIO(raw_bytes), "r", mmap=False) as nc:
        d = np.array(nc.variables["depth"][:], dtype=np.float64)
        la = np.array(nc.variables["latitude"][:], dtype=np.float64)
        lo = np.array(nc.variables["longitude"][:], dtype=np.float64)
        v = np.array(nc.variables["v"][:], dtype=np.float64)

    # Ensure strictly ascending depth (keep first occurrence at seismic discontinuity duplicates)
    if d[0] > d[-1]:
        d = d[::-1]
        v = v[::-1, :, :]
    ud, uidx = np.unique(d, return_index=True)
    d = ud
    v = v[uidx]

    # Ensure ascending latitude
    if la[0] > la[-1]:
        la = la[::-1]
        v = v[:, ::-1, :]

    # Normalize longitude to [-180, 180), drop duplicate seam, and wrap periodically
    lo_wrap = ((lo + 180.0) % 360.0) - 180.0
    order = np.argsort(lo_wrap)
    lo_s = lo_wrap[order]
    v = v[:, :, order]
    uniq_idx = np.concatenate([[0], np.where(np.diff(lo_s) > 1e-6)[0] + 1])
    lo_s = lo_s[uniq_idx]
    v = v[:, :, uniq_idx]
    lo_pad = np.concatenate([[lo_s[-1] - 360.0], lo_s, [lo_s[0] + 360.0]])
    v_pad = np.concatenate([v[:, :, -1:], v, v[:, :, :1]], axis=2)

    d_tgt = np.clip(DEPTHS_KM.astype(np.float64), d[0], d[-1])
    la_tgt = np.clip(LAT_2DEG.astype(np.float64), la[0], la[-1])
    lo_tgt = LON_2DEG.astype(np.float64)

    interp = RegularGridInterpolator((d, la, lo_pad), v_pad, method="linear", bounds_error=False, fill_value=None)
    DD, LA, LO = np.meshgrid(d_tgt, la_tgt, lo_tgt, indexing="ij")
    out = interp(np.stack([DD, LA, LO], axis=-1))  # (9, 90, 180)

    w2d = np.broadcast_to(np.cos(np.deg2rad(LAT_2DEG.astype(np.float64)))[:, None], (90, 180))
    wsum = w2d.sum()

    dv = np.empty_like(out, dtype=np.float32)
    z = np.empty_like(out, dtype=np.float32)
    for k in range(len(DEPTHS_KM)):
        sl = out[k]
        mu = np.sum(w2d * sl) / wsum
        sd = np.sqrt(np.sum(w2d * (sl - mu) ** 2) / wsum)
        if is_abs_vel:
            dv[k] = (100.0 * (sl - mu) / mu).astype(np.float32)
        else:
            dv[k] = (sl - mu).astype(np.float32)
        z[k] = ((sl - mu) / sd).astype(np.float32)
    return dv, z


def process_ulvz_grid(raw_bytes):
    """Aggregate 0.5-deg Yu & Garnero (2018) Fresnel-zone ASCII grid onto 1-deg cell counts."""
    arr = np.loadtxt(io.BytesIO(raw_bytes), dtype=np.float64)
    iy = np.clip(np.floor(arr[:, 1] + 90.0).astype(int), 0, 179)
    ix = np.clip(np.floor(arr[:, 0] + 180.0).astype(int), 0, 359)
    grid = np.zeros((180, 360), dtype=np.uint8)
    np.add.at(grid, (iy, ix), (arr[:, 2] > 0).astype(np.uint8))
    return grid


def build_npz(out_path, cache_dir=None):
    t0 = time.time()
    print("Building tomo_ulvz_compact.npz from pinned public sources...")
    tomo_base = f"https://raw.githubusercontent.com/{TOMO_REPO}/{TOMO_COMMIT}"
    ulvz_base = f"https://raw.githubusercontent.com/{ULVZ_REPO}/{ULVZ_COMMIT}/2_FresnelZoneAdded"

    s_dv_list, s_z_list = [], []
    for name, fn, is_abs in S_MODELS:
        cpath = os.path.join(cache_dir, "tomo", fn) if cache_dir else None
        raw = fetch_bytes(f"{tomo_base}/{fn}", cpath)
        dv, z = process_tomo_model(raw, is_abs)
        s_dv_list.append(dv)
        s_z_list.append(z)
        print(f"  Processed S-wave model {name:12s} ({fn})", flush=True)

    p_dv_list, p_z_list = [], []
    for name, fn, is_abs in P_MODELS:
        cpath = os.path.join(cache_dir, "tomo", fn) if cache_dir else None
        raw = fetch_bytes(f"{tomo_base}/{fn}", cpath)
        dv, z = process_tomo_model(raw, is_abs)
        p_dv_list.append(dv)
        p_z_list.append(z)
        print(f"  Processed P-wave model {name:12s} ({fn})", flush=True)

    s_dv = np.stack(s_dv_list, axis=0)  # (12, 9, 90, 180)
    s_z = np.stack(s_z_list, axis=0)    # (12, 9, 90, 180)
    p_dv = np.stack(p_dv_list, axis=0)  # (3, 9, 90, 180)
    p_z = np.stack(p_z_list, axis=0)    # (3, 9, 90, 180)

    s_mean_z = s_z.mean(axis=0, dtype=np.float64).astype(np.float32)
    p_mean_z = p_z.mean(axis=0, dtype=np.float64).astype(np.float32)

    # Cottaar & Lekic (2016)-style k=2 k-means LLSVP vote map across lower-mantle depths 2400-2800 km
    llsvp_vote_kmeans = np.zeros((90, 180), dtype=np.uint8)
    for mi in range(len(S_MODELS)):
        feat = s_z[mi, 6:9].astype(np.float64).reshape(3, -1).T  # 2400, 2650, 2800 km
        km = KMeans(n_clusters=2, n_init=20, tol=1e-8, random_state=42).fit(feat)
        slow_lbl = 0 if feat[km.labels_ == 0].mean() < feat[km.labels_ == 1].mean() else 1
        llsvp_vote_kmeans += (km.labels_ == slow_lbl).reshape(90, 180).astype(np.uint8)

    llsvp_vote_rms075 = (s_z <= -0.75).sum(axis=0).astype(np.uint8)
    slab_svote_rms075 = (s_z >= 0.75).sum(axis=0).astype(np.uint8)
    slab_pvote_rms075 = (p_z >= 0.75).sum(axis=0).astype(np.uint8)

    # ULVZ Fresnel-zone grids (All.yes / All.no / All.may merged across all studies in Yu & Garnero 2018)
    ulvz_grids = {}
    for tag in ("yes", "no", "may"):
        fn = f"All.{tag}.grd.txt"
        cpath = os.path.join(cache_dir, "ulvz", fn) if cache_dir else None
        raw = fetch_bytes(f"{ulvz_base}/{fn}", cpath)
        ulvz_grids[tag] = process_ulvz_grid(raw)
        print(f"  Processed ULVZ Fresnel grid {fn}", flush=True)

    np.savez_compressed(
        out_path,
        lat_2deg=LAT_2DEG,
        lon_2deg=LON_2DEG,
        depths=DEPTHS_KM,
        s_names=np.array([m[0] for m in S_MODELS]),
        p_names=np.array([m[0] for m in P_MODELS]),
        s_dv=s_dv,
        p_dv=p_dv,
        s_z=s_z,
        p_z=p_z,
        s_mean_z=s_mean_z,
        p_mean_z=p_mean_z,
        llsvp_vote_kmeans=llsvp_vote_kmeans,
        llsvp_vote_rms075=llsvp_vote_rms075,
        slab_svote_rms075=slab_svote_rms075,
        slab_pvote_rms075=slab_pvote_rms075,
        ulvz_lat=ULVZ_LAT,
        ulvz_lon=ULVZ_LON,
        ulvz_yes=ulvz_grids["yes"],
        ulvz_no=ulvz_grids["no"],
        ulvz_may=ulvz_grids["may"],
        source_tomo_commit=np.array(f"{TOMO_REPO}@{TOMO_COMMIT}"),
        source_ulvz_commit=np.array(f"{ULVZ_REPO}@{ULVZ_COMMIT}"),
    )
    sz_mb = os.path.getsize(out_path) / (1024 * 1024)
    print(f"Saved {out_path} ({sz_mb:.2f} MB) in {time.time() - t0:.1f}s")


def main():
    ap = argparse.ArgumentParser(description="Build tomo_ulvz_compact.npz from pinned public sources.")
    ap.add_argument("--cache-dir", default=None, help="Optional directory to cache downloaded raw source files.")
    ap.add_argument("--out", default=os.path.join(BASE_DIR, "tomo_ulvz_compact.npz"), help="Output .npz path.")
    args = ap.parse_args()
    build_npz(args.out, cache_dir=args.cache_dir)


if __name__ == "__main__":
    main()
