#!/usr/bin/env python3
"""Build data/aprp_clim2d.npz from open CMIP6/ISMIP6 ESGF THREDDS endpoints.

Downloads only the specific NetCDF4 chunks needed for the 20-year monthly 2D
climatologies consumed by analyze_coupled_esms.py (108 arrays across 4 runs:
CESM2 1pctCO2to4x-withism, CESM2 1pctCO2, UKESM1-ice-LL 1pctCO2to4x-withism,
and CESM2 ssp585-withism), computes each 20-year monthly mean in float64,
stores lossless float32 arrays in data/aprp_clim2d.npz (compressed), and
deletes each downloaded NetCDF immediately after reduction.

Usage:
    python3 build_aprp_clim2d.py [--workers 4] [--out data/aprp_clim2d.npz]
"""
import argparse
import os
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import h5py
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
ORNL = "https://esgf-node.ornl.gov/thredds/fileServer/css03_data/CMIP6"
UCAR = "https://esgf-data.ucar.edu/thredds/fileServer/esg_dataroot/CMIP6"
CEDA_THREDDS = "https://esgf.ceda.ac.uk/thredds/fileServer/esg_cmip6/CMIP6"
CEDA_DAP = "https://dap.ceda.ac.uk/badc/cmip6/data/CMIP6"
APRP_VARS = ["rsdt", "rsut", "rsutcs", "rsds", "rsdscs", "rsus", "rsuscs", "clt"]
HDF_LOCK = threading.Lock()


def build_jobs():
    """Return list of (key, rel_url, inst, var, chunk, cy0, cy1)."""
    jobs = []

    def add(tag, act, inst, model, exp, mem, table, var, version, chunk, cname, cy0, cy1):
        fname = f"{var}_{table}_{model}_{exp}_{mem}_gn_{chunk}.nc"
        rel = f"{act}/{inst}/{model}/{exp}/{mem}/{table}/{var}/gn/{version}/{fname}"
        key = f"{tag}__{var}__{cname}"
        jobs.append((key, rel, inst, var, chunk, cy0, cy1))

    # 1. CESM2 1pctCO2to4x-withism: y0001_0020 and y0121_0140
    for v in APRP_VARS:
        add("CESM2_1pct_withism", "ISMIP6", "NCAR", "CESM2", "1pctCO2to4x-withism",
            "r1i1p1f1", "Amon", v, "v20191120", "000101-005012", "y0001_0020", 1, 20)
        add("CESM2_1pct_withism", "ISMIP6", "NCAR", "CESM2", "1pctCO2to4x-withism",
            "r1i1p1f1", "Amon", v, "v20191120", "010101-015012", "y0121_0140", 121, 140)

    # 2. CESM2 1pctCO2 fixed-ice: y0001_0020 and y0121_0140
    for v in APRP_VARS:
        add("CESM2_1pct_fix", "CMIP", "NCAR", "CESM2", "1pctCO2",
            "r1i1p1f1", "Amon", v, "v20190425", "000101-005012", "y0001_0020", 1, 20)
        add("CESM2_1pct_fix", "CMIP", "NCAR", "CESM2", "1pctCO2",
            "r1i1p1f1", "Amon", v, "v20190425", "010101-015012", "y0121_0140", 121, 140)

    # 3. UKESM1-ice-LL 1pctCO2to4x-withism (used only for within-model APRP r_mask): y1970_1989 and y2080_2099
    for v in APRP_VARS:
        add("UKESM1ice_1pct_withism", "ISMIP6", "NERC", "UKESM1-ice-LL", "1pctCO2to4x-withism",
            "r1i1p1f2", "Amon", v, "v20220316", "197001-204912", "y1970_1989", 1970, 1989)
        add("UKESM1ice_1pct_withism", "ISMIP6", "NERC", "UKESM1-ice-LL", "1pctCO2to4x-withism",
            "r1i1p1f2", "Amon", v, "v20220316", "205001-209912", "y2080_2099", 2080, 2099)

    # 4. CESM2 ssp585-withism (2015-2299): 6 20-year epochs x (8 APRP + tas + sftgif)
    ssp_wins = [
        ("201501-206412", "y2015_2034", 2015, 2034),
        ("206501-209912", "y2080_2099", 2080, 2099),
        ("210001-214912", "y2130_2149", 2130, 2149),
        ("215001-219912", "y2180_2199", 2180, 2199),
        ("220001-224912", "y2230_2249", 2230, 2249),
        ("225001-229912", "y2280_2299", 2280, 2299),
    ]
    for chunk, cname, cy0, cy1 in ssp_wins:
        for v in APRP_VARS + ["tas"]:
            add("CESM2_ssp585_withism", "ISMIP6", "NCAR", "CESM2", "ssp585-withism",
                "r1i1p1f1", "Amon", v, "v20210513", chunk, cname, cy0, cy1)
        add("CESM2_ssp585_withism", "ISMIP6", "NCAR", "CESM2", "ssp585-withism",
            "r1i1p1f1", "LImon", "sftgif", "v20210513", chunk, cname, cy0, cy1)

    return jobs


def download_file(urls, dest):
    for attempt in range(4):
        for u in urls:
            if os.path.exists(dest):
                os.remove(dest)
            rc = subprocess.run(
                [
                    "curl", "-sfL", "--retry", "1",
                    "--connect-timeout", "30",
                    "--speed-time", "30", "--speed-limit", "10000",
                    "--max-time", "240", u, "-o", dest,
                ],
                capture_output=True,
            ).returncode
            if rc == 0 and os.path.exists(dest) and os.path.getsize(dest) > 10000:
                return u
        time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed all URLs: {urls}")


def extract_monthly_clim(nc_path, var, chunk, cy0, cy1):
    y0 = int(chunk.split("-")[0][:4])
    y1 = int(chunk.split("-")[1][:4])
    nyr = y1 - y0 + 1
    assert y0 <= cy0 <= cy1 <= y1, f"Window {cy0}-{cy1} outside chunk {chunk}"
    i0 = (cy0 - y0) * 12
    i1 = (cy1 - y0 + 1) * 12
    n_win = cy1 - cy0 + 1
    with HDF_LOCK:
        with h5py.File(nc_path, "r") as f:
            tlen = f["time"].shape[0]
            assert tlen == nyr * 12, f"{nc_path}: expected {nyr*12}, got {tlen}"
            raw = f[var][i0:i1]
            fill = f[var].attrs.get("_FillValue", [1e20])
            fill_val = float(np.asarray(fill).ravel()[0])
    arr = np.where((np.abs(raw) > 1e15) | (raw == fill_val), np.nan, raw).astype(np.float64)
    arr = arr.reshape(n_win, 12, arr.shape[1], arr.shape[2])
    clim = arr.mean(axis=0).astype(np.float32)
    return clim


def process_one(job, cache_dir, dl_dir):
    key, rel, inst, var, chunk, cy0, cy1 = job
    out_npy = os.path.join(cache_dir, f"{key}.npy")
    if os.path.exists(out_npy):
        return key, 0.0, True
    if inst == "NCAR":
        urls = [f"{UCAR}/{rel}", f"{ORNL}/{rel}"]
    else:
        urls = [f"{CEDA_THREDDS}/{rel}", f"{CEDA_DAP}/{rel}", f"{ORNL}/{rel}"]
    nc_path = os.path.join(dl_dir, f"{key}.nc")
    t0 = time.time()
    try:
        download_file(urls, nc_path)
        clim = extract_monthly_clim(nc_path, var, chunk, cy0, cy1)
        np.save(out_npy, clim)
    finally:
        if os.path.exists(nc_path):
            os.remove(nc_path)
    return key, time.time() - t0, False


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=os.path.join(HERE, "data", "aprp_clim2d.npz"),
                    help="Monolithic output .npz path (default: data/aprp_clim2d.npz)")
    ap.add_argument("--shard-dir", default=os.path.join(HERE, "data", "aprp_clim2d"),
                    help="Directory for <35 MB per-run/epoch shards (default: data/aprp_clim2d)")
    ap.add_argument("--sharded", action="store_true",
                    help="Write 9 lossless float32 shards (<35 MB each) to --shard-dir instead of a single file")
    ap.add_argument("--pack-from-shards", action="store_true",
                    help="Offline: assemble --out (data/aprp_clim2d.npz) from existing --shard-dir/*.npz")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--cache-dir", default=os.path.join(os.environ.get("TMPDIR", os.path.join(HERE, "_tmp_aprp")), "aprp_cache"))
    ap.add_argument("--keep-cache", action="store_true")
    args = ap.parse_args()

    if args.pack_from_shards:
        shards = sorted(f for f in os.listdir(args.shard_dir) if f.endswith(".npz"))
        if not shards:
            raise FileNotFoundError(f"No .npz shards found in {args.shard_dir}")
        merged = {}
        for fn in shards:
            with np.load(os.path.join(args.shard_dir, fn)) as z:
                for k in z.files:
                    merged[k] = z[k]
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        np.savez_compressed(args.out, **merged)
        print(f"Packed {len(merged)} arrays from {len(shards)} shards into {args.out} ({os.path.getsize(args.out)/1e6:.1f} MB)")
        return

    jobs = build_jobs()
    cache_dir = os.path.abspath(args.cache_dir)
    dl_dir = os.path.join(cache_dir, "_dl")
    os.makedirs(cache_dir, exist_ok=True)
    os.makedirs(dl_dir, exist_ok=True)

    print(f"Building APRP climatologies ({len(jobs)} 20-yr monthly arrays, workers={args.workers})", flush=True)
    t_start = time.time()
    done = 0
    failed = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(process_one, j, cache_dir, dl_dir): j[0] for j in jobs}
        for fut in as_completed(futs):
            key = futs[fut]
            try:
                k, dt, skipped = fut.result()
                done += 1
                tag = "CACHED" if skipped else f"{dt:.1f}s"
                if done % 10 == 0 or done == len(jobs) or not skipped:
                    print(f"  [{done:3d}/{len(jobs)}] {k} ({tag})", flush=True)
            except Exception as exc:
                failed.append((key, str(exc)))
                print(f"  FAIL {key}: {exc}", flush=True)

    if failed:
        print(f"ERROR: {len(failed)} jobs failed: {failed}", file=sys.stderr)
        sys.exit(1)

    arrays = {j[0]: np.load(os.path.join(cache_dir, f"{j[0]}.npy")) for j in jobs}
    if args.sharded:
        os.makedirs(args.shard_dir, exist_ok=True)
        groups = {}
        for k, v in arrays.items():
            tag, _, win = k.split("__")
            g = f"{tag}__{win}" if tag == "CESM2_ssp585_withism" else tag
            groups.setdefault(g, {})[k] = v
        tot_mb = 0.0
        for g, d in sorted(groups.items()):
            p = os.path.join(args.shard_dir, f"{g}.npz")
            np.savez_compressed(p, **d)
            tot_mb += os.path.getsize(p) / 1e6
        print(f"DONE: {len(groups)} shards in {args.shard_dir} ({tot_mb:.1f} MB total) in {time.time() - t_start:.1f}s", flush=True)
    else:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        print(f"Packing {len(arrays)} arrays into {args.out} (compressed)...", flush=True)
        np.savez_compressed(args.out, **arrays)
        sz_mb = os.path.getsize(args.out) / 1e6
        print(f"DONE: {args.out} ({sz_mb:.1f} MB) in {time.time() - t_start:.1f}s", flush=True)

    if not args.keep_cache:
        shutil.rmtree(cache_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
