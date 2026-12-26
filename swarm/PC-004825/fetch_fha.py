#!/usr/bin/env python3
"""Polite HTTP-Range fetcher for Vlasiator 6D 'FHA' dayside magnetopause subsets.

Dataset: J. Suni & K. Horaites (2024), Vlasiator 6D 'FHA' dataset,
Fairdata Etsin (urn:nbn:fi:att:3ce0f038-2c69-4c7c-8f67-7a71e9e57b56), CC BY 4.0.
Uses Analysator/DCCRG CellID octree formula to crop immediately to the dayside region
so no multi-GB .vlsv files are stored on disk.
"""
import argparse
import os
import re
import struct
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

BASE = "https://a3s.fi/swift/v1/AUTH_81f1cd490d494224880ea77e4f98490d/vlasiator-3d-fha"
RE = 6371e3
NX0, NY0, NZ0 = 128, 92, 92
XMIN, XMAX = -704e6, 320e6
YMIN, YMAX = -368e6, 368e6
ZMIN, ZMAX = -368e6, 368e6
MAX_REF = 3

IDX0 = np.zeros(MAX_REF + 1, dtype=np.int64)
_s = 0
for _r in range(MAX_REF):
    _s += (1 << (3 * _r)) * NX0 * NY0 * NZ0
    IDX0[_r + 1] = _s


def decode_cellids(cids: np.ndarray):
    c = cids.astype(np.int64, copy=False)
    ref = np.zeros(len(c), dtype=np.int64)
    rem = c.copy()
    for r in range(MAX_REF + 1):
        sub = (1 << (3 * r)) * NX0 * NY0 * NZ0
        m = rem > 0
        rem[m] -= sub
        ref[m] += 1
    ref -= 1
    local = c - 1 - IDX0[ref]
    nxr = NX0 * (1 << ref)
    nyr = NY0 * (1 << ref)
    ix = local % nxr
    iy = (local // nxr) % nyr
    iz = local // (nxr * nyr)
    dx = (XMAX - XMIN) / nxr
    x = XMIN + (ix + 0.5) * dx
    y = YMIN + (iy + 0.5) * dx
    z = ZMIN + (iz + 0.5) * dx
    return ref, ix, iy, iz, dx, x, y, z


def fetch_range(path: str, start: int, end: int, max_workers: int = 4) -> bytes:
    url = f"{BASE}/{path}"
    length = end - start + 1
    nchunks = min(max_workers, 4) if length >= 8_000_000 else 1
    edges = [start + (length * i) // nchunks for i in range(nchunks + 1)]

    def _get(a: int, b: int) -> bytes:
        for attempt in range(4):
            try:
                req = urllib.request.Request(url, headers={"Range": f"bytes={a}-{b}"})
                with urllib.request.urlopen(req, timeout=60) as resp:
                    data = resp.read()
                if len(data) != b - a + 1:
                    raise IOError(f"Short read: got {len(data)}, expected {b - a + 1}")
                return data
            except Exception as exc:
                if attempt == 3:
                    raise
                time.sleep(1.5 * (attempt + 1))

    if nchunks == 1:
        return _get(start, end)
    with ThreadPoolExecutor(max_workers=nchunks) as ex:
        parts = list(ex.map(lambda i: _get(edges[i], edges[i + 1] - 1), range(nchunks)))
    return b"".join(parts)


def get_footer(path: str):
    url = f"{BASE}/{path}"
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"Range": "bytes=-65536"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                raw = resp.read().decode("latin1")
            break
        except Exception:
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    i = raw.find("<VLSV>")
    xml = raw[i:] if i >= 0 else raw
    vars_, params = {}, {}
    for line in xml.splitlines():
        mv = re.match(r"\s*<VARIABLE([^>]*)>(\d+)</VARIABLE>", line)
        if mv:
            ad = dict(re.findall(r'(\w+)="([^"]*)"', mv.group(1)))
            if ad.get("mesh") == "SpatialGrid":
                ad["offset"] = int(mv.group(2))
                ad["bytes"] = int(ad["arraysize"]) * int(ad["datasize"]) * int(ad["vectorsize"])
                vars_[ad["name"]] = ad
            continue
        mp = re.match(r"\s*<PARAMETER([^>]*)>(\d+)</PARAMETER>", line)
        if mp:
            ad = dict(re.findall(r'(\w+)="([^"]*)"', mp.group(1)))
            ad["offset"] = int(mp.group(2))
            ad["bytes"] = int(ad["arraysize"]) * int(ad["datasize"]) * int(ad["vectorsize"])
            params[ad["name"]] = ad
    return vars_, params


def fetch_snapshot(idx: int, out_dir: Path, include_plasma: bool = False, workers: int = 4):
    out_path = out_dir / f"fha_{idx:04d}.npz"
    if out_path.exists():
        if not include_plasma:
            return out_path, 0.0, 0
        with np.load(out_path) as existing:
            if "E" in existing.files:
                return out_path, 0.0, 0
    t0 = time.time()
    path = f"bulk1/bulk1.{idx:07d}.vlsv"
    vars_, params = get_footer(path)

    tp = params["time"]
    tval = struct.unpack("<d", fetch_range(path, tp["offset"], tp["offset"] + 7, 1))[0]

    def get_var(name, dtype, vec):
        e = vars_[name]
        raw = fetch_range(path, e["offset"], e["offset"] + e["bytes"] - 1, workers)
        arr = np.frombuffer(raw, dtype=dtype)
        return arr.reshape(-1, vec) if vec > 1 else arr, e["bytes"]

    cids, nb = get_var("CellID", "<u8", 1)
    B, nbb = get_var("vg_b_vol", "<f4", 3)
    n_cells = len(cids)
    total_bytes = nb + nbb
    if "vg_fluxrope" in vars_:
        fr, nbf = get_var("vg_fluxrope", "<f4", 1)
        total_bytes += nbf
    else:
        fr = np.full(n_cells, -1.0, dtype=np.float32)
    if "vg_connection" in vars_:
        cn, nbc = get_var("vg_connection", "<f4", 1)
        total_bytes += nbc
    else:
        cn = np.full(n_cells, -1.0, dtype=np.float32)

    extra = {}
    if include_plasma:
        E, nbe = get_var("vg_e_vol", "<f4", 3)
        V, nbv = get_var("proton/vg_v", "<f4", 3)
        rho, nbr = get_var("proton/vg_rho", "<f4", 1)
        extra = {"E": E, "V": V, "rho": rho}
        total_bytes += nbe + nbv + nbr

    ref, ix, iy, iz, dx, x, y, z = decode_cellids(cids)
    # Keep dayside + cusp + near-magnetopause box (for field-line tracing back to Earth r_m=4.7 R_E)
    mask = (x >= -2.0 * RE) & (x <= 16.0 * RE) & (np.abs(y) <= 16.0 * RE) & (np.abs(z) <= 16.0 * RE)
    save_dict = {
        "time": np.array(tval, dtype=np.float64),
        "idx": np.array(idx, dtype=np.int32),
        "cids": cids[mask],
        "ref": ref[mask].astype(np.int8),
        "ix": ix[mask].astype(np.int16),
        "iy": iy[mask].astype(np.int16),
        "iz": iz[mask].astype(np.int16),
        "B": B[mask],
        "fr": fr[mask],
        "cn": cn[mask].astype(np.int8),
    }
    for k, arr in extra.items():
        save_dict[k] = arr[mask]

    tmp_path = out_path.with_suffix(".tmp.npz")
    np.savez(tmp_path, **save_dict)
    os.replace(tmp_path, out_path)
    return out_path, time.time() - t0, total_bytes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indices", type=int, nargs="+", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--plasma", action="store_true", help="Also fetch vg_e_vol, proton/vg_v, proton/vg_rho")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for idx in args.indices:
        p, dt, nb = fetch_snapshot(idx, args.out, args.plasma, args.workers)
        if nb > 0:
            sz = p.stat().st_size / 1e6
            print(f"[{idx:04d}] fetched {nb/1e6:.1f} MB in {dt:.1f}s ({nb/1e6/dt:.1f} MB/s) -> {p.name} ({sz:.1f} MB)", flush=True)
        else:
            print(f"[{idx:04d}] cached {p.name}", flush=True)


if __name__ == "__main__":
    main()
