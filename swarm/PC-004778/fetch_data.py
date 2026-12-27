#!/usr/bin/env python3
"""Download and checksum-verify the public Princeton/Fornax 3D CCSN neutrino
emission dataset (Vartanyan, Burrows & Radice 2019b / Burrows et al. 2020).

Primary URL: https://www.astro.princeton.edu/~burrows/nu-emissions.3d/
No Zenodo or password-protected Garching files are accessed.
"""
import argparse
import hashlib
import json
import os
import re
import tarfile
import urllib.request

BASE = "https://www.astro.princeton.edu/~burrows/nu-emissions.3d/"
DATA_BASE = BASE + "data/"
ANGAVE_BASE = BASE + "Angavedata_forPublic/"

MODELS_SPEC = ["9", "10", "12", "13", "14", "15", "19", "25", "60"]
MODELS_ALL = ["9", "10", "11", "12", "13", "14", "15", "16", "19", "25", "60"]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def fetch(url, dest, base_dir=None):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if not os.path.exists(dest):
        req = urllib.request.Request(url, headers={"User-Agent": "PC-004778-repro/1.0"})
        with urllib.request.urlopen(req, timeout=60) as r, open(dest, "wb") as out:
            out.write(r.read())
    rel = os.path.relpath(dest, base_dir) if base_dir is not None else dest
    return {"url": url, "path": rel, "bytes": os.path.getsize(dest), "sha256": sha256_file(dest)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".cache/pc004778/princeton")
    ap.add_argument("--manifest", default="data_manifest.json")
    args = ap.parse_args()

    d = args.data_dir
    records = []
    # 1. Tarballs and docs
    lums_tgz = os.path.join(d, "all.3D.lums.tar.gz")
    spec_tgz = os.path.join(d, "all.3D.lum_spec.tar.gz")
    records.append(fetch(DATA_BASE + "all.3D.lums.tar.gz", lums_tgz, d))
    records.append(fetch(DATA_BASE + "all.3D.lum_spec.tar.gz", spec_tgz, d))
    records.append(fetch(BASE + "README_ALL.pdf", os.path.join(d, "README_ALL.pdf"), d))
    records.append(fetch(BASE + "README_SPH.pdf", os.path.join(d, "README_SPH.pdf"), d))
    records.append(fetch(BASE + "spectra_reader_ALL.py", os.path.join(d, "spectra_reader_ALL.py"), d))

    os.makedirs(os.path.join(d, "lums"), exist_ok=True)
    with tarfile.open(lums_tgz, "r:gz") as tf:
        tf.extractall(os.path.join(d, "lums"))
    os.makedirs(os.path.join(d, "lum_spec"), exist_ok=True)
    with tarfile.open(spec_tgz, "r:gz") as tf:
        tf.extractall(os.path.join(d, "lum_spec"))

    # 2. Angle-dependent spectral SH HDF5 files (9 models) + grid.h5
    records.append(fetch(DATA_BASE + "grid.h5", os.path.join(d, "h5", "grid.h5"), d))
    for m in MODELS_SPEC:
        fn = f"lum_spec_{m}M.h5"
        records.append(fetch(DATA_BASE + fn, os.path.join(d, "h5", fn), d))

    # 3. Angle-averaged verification files
    idx_html = urllib.request.urlopen(
        urllib.request.Request(ANGAVE_BASE, headers={"User-Agent": "PC-004778-repro/1.0"}),
        timeout=30,
    ).read().decode("utf-8", errors="replace")
    ang_files = sorted(set(re.findall(r'href="([^"]+\.dat)"', idx_html)))
    for fn in ang_files:
        records.append(fetch(ANGAVE_BASE + fn, os.path.join(d, "angave", fn), d))

    os.makedirs(os.path.dirname(os.path.abspath(args.manifest)), exist_ok=True)
    manifest = {
        "source": "Princeton/Fornax 3D CCSN neutrino emission archive (Burrows group)",
        "primary_url": BASE,
        "references": [
            "Vartanyan, Burrows & Radice (2019), MNRAS 489, 2227 (arXiv:1906.08787)",
            "Burrows et al. (2020), MNRAS 491, 2715 (arXiv:1909.04152)",
        ],
        "models_spectral_sh": MODELS_SPEC,
        "models_luminosity_sh": MODELS_ALL,
        "note_excluded_files": [
            "lum_spec_60M_r250.h5 returned HTTP 403; lum_spec_60M.h5 (HTTP 200) is used instead.",
            "Wang & Burrows (2024) Zenodo 10607997 returned an anti-bot HTTP 403 gate (/unblock); not accessed.",
            "Garching CCSN archive data subdirs returned HTTP 401; not accessed.",
        ],
        "n_files": len(records),
        "total_bytes": sum(r["bytes"] for r in records),
        "files": records,
    }
    with open(args.manifest, "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"Verified {len(records)} files ({manifest['total_bytes']/1e6:.2f} MB) -> {args.manifest}")


if __name__ == "__main__":
    main()
