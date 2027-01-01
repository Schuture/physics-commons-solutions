#!/usr/bin/env python3
"""
Download and convert the official DES-Dovekie (DES-SN5YR) and Pantheon+ full
covariance matrices into the compact .npz format expected by run_analysis.py.

Upstream releases (pinned commits for deterministic provenance):
  - DES-SN5YR (DES-Dovekie, Popovic et al. 2025, arXiv:2511.07517):
      https://github.com/des-science/DES-SN5YR (commit c9a4fcafc4cbd19bd750dee47fc76194a45c181f)
      4_DISTANCES_COVMAT/STAT+SYS.npz -> data/DES_STAT+SYS.npz
      4_DISTANCES_COVMAT/STATONLY.npz -> data/DES_STATONLY.npz
  - Pantheon+ (Brout et al. 2022, arXiv:2202.04077):
      https://github.com/PantheonPlusSH0ES/DataRelease (commit 82af1443540fa9e046c317545c9b93cbbad573f8)
      Pantheon+_Data/4_DISTANCES_AND_COVAR/Pantheon+SH0ES_STAT+SYS.cov  -> data/PantheonPlus_STAT+SYS.npz
      Pantheon+_Data/4_DISTANCES_AND_COVAR/Pantheon+SH0ES_STATONLY.cov -> data/PantheonPlus_STATONLY.npz

Usage:
  python3 fetch_covariances.py               # fetches missing STAT+SYS .npz files into ./data
  python3 fetch_covariances.py --all --force # re-downloads and verifies all four .npz files
"""

import argparse
import hashlib
import os
import tempfile
import urllib.request
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

DES_COMMIT = "c9a4fcafc4cbd19bd750dee47fc76194a45c181f"
PANTHEON_COMMIT = "82af1443540fa9e046c317545c9b93cbbad573f8"

SOURCES = {
    "DES_STAT+SYS.npz": {
        "url": f"https://raw.githubusercontent.com/des-science/DES-SN5YR/{DES_COMMIT}/4_DISTANCES_COVMAT/STAT%2BSYS.npz",
        "kind": "direct_npz",
        "expected_nsn": 1820,
        "sha256_raw": "ffd3124b32148b1372bd95fda9299269f0352a9f8eee02d416c610e38495463b",
    },
    "DES_STATONLY.npz": {
        "url": f"https://raw.githubusercontent.com/des-science/DES-SN5YR/{DES_COMMIT}/4_DISTANCES_COVMAT/STATONLY.npz",
        "kind": "direct_npz",
        "expected_nsn": 1820,
        "sha256_raw": "ba596d4f035530e53bf5bf2c24359e2dc00ef6449661a30c83bdbe50ae26f6b2",
    },
    "PantheonPlus_STAT+SYS.npz": {
        "url": f"https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/{PANTHEON_COMMIT}/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES_STAT%2BSYS.cov",
        "kind": "pantheon_cov",
        "expected_nsn": 1701,
        "sha256_raw": "abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc",
    },
    "PantheonPlus_STATONLY.npz": {
        "url": f"https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/{PANTHEON_COMMIT}/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES_STATONLY.cov",
        "kind": "pantheon_cov",
        "expected_nsn": 1701,
        "sha256_raw": "9f177129a332735d3637affd20054080d5260815f3ca0809120c05b2c902297f",
    },
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_to(url, dst_path):
    req = urllib.request.Request(url, headers={"User-Agent": "PC-003186-fetch/1.0"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(dst_path, "wb") as out:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)


def convert_pantheon_cov(cov_path, npz_path, expected_nsn):
    with open(cov_path, "r", encoding="utf-8") as f:
        n = int(f.readline().strip())
        vals = np.fromstring(f.read(), sep="\n", dtype=np.float64)
    if n != expected_nsn or vals.size != n * n:
        raise ValueError(f"Unexpected Pantheon+ covariance shape: n={n}, size={vals.size}")
    if not np.all(np.isfinite(vals)):
        raise ValueError("Non-finite entries detected in Pantheon+ covariance")
    C = vals.reshape((n, n))
    sym_err = float(np.max(np.abs(C - C.T)))
    if not np.isfinite(sym_err) or sym_err > 1e-6:
        raise ValueError(f"Pantheon+ covariance asymmetry too large: {sym_err:.3e}")
    triu = C[np.triu_indices(n)]
    np.savez_compressed(npz_path, nsn=np.array([n], dtype=np.int64), cov_triu=triu)
    return n, sym_err


def verify_des_npz(npz_path, expected_nsn):
    with np.load(npz_path, allow_pickle=False) as d:
        n = int(d["nsn"][0])
        cov = d["cov"]
        expected_len = n * (n + 1) // 2
        if n != expected_nsn or cov.size != expected_len:
            raise ValueError(f"Unexpected DES npz shape: n={n}, len={cov.size}")
        if not np.all(np.isfinite(cov)):
            raise ValueError("Non-finite entries detected in DES npz covariance")
    return n


def main():
    parser = argparse.ArgumentParser(description="Fetch and convert official DES-Dovekie & Pantheon+ covariances.")
    parser.add_argument("--data-dir", default=os.path.join(HERE, "data"))
    parser.add_argument("--all", action="store_true", help="Also fetch STATONLY matrices in addition to STAT+SYS.")
    parser.add_argument("--force", action="store_true", help="Re-download even if destination .npz already exists.")
    args = parser.parse_args()

    os.makedirs(args.data_dir, exist_ok=True)
    targets = list(SOURCES.keys()) if args.all else ["DES_STAT+SYS.npz", "PantheonPlus_STAT+SYS.npz"]

    for fname in targets:
        spec = SOURCES[fname]
        dst = os.path.join(args.data_dir, fname)
        if os.path.exists(dst) and not args.force:
            print(f"[skip] {fname} already exists at {dst} (use --force to re-download)")
            continue
        print(f"[fetch] {fname} <- {spec['url']}", flush=True)
        with tempfile.TemporaryDirectory(dir=args.data_dir) as tmpdir:
            raw_path = os.path.join(tmpdir, "download.tmp")
            download_to(spec["url"], raw_path)
            digest = sha256_file(raw_path)
            if spec["sha256_raw"] is not None and digest != spec["sha256_raw"]:
                raise RuntimeError(f"SHA-256 mismatch for {fname}: got {digest}, expected {spec['sha256_raw']}")
            if spec["kind"] == "direct_npz":
                n = verify_des_npz(raw_path, spec["expected_nsn"])
                os.replace(raw_path, dst)
                print(f"[ok]   {fname}: n={n}, sha256={digest[:16]}..., size={os.path.getsize(dst):,} bytes")
            else:
                tmp_npz = os.path.join(tmpdir, "converted.npz")
                n, sym_err = convert_pantheon_cov(raw_path, tmp_npz, spec["expected_nsn"])
                os.replace(tmp_npz, dst)
                print(f"[ok]   {fname}: n={n}, max|C-C^T|={sym_err:.2e}, raw_sha256={digest[:16]}..., size={os.path.getsize(dst):,} bytes")


if __name__ == "__main__":
    main()
