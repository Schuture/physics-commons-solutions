#!/usr/bin/env python3
"""Download and verify external data files for PC-007591.

Default action ensures that the KiDS-Legacy bandpowers FITS file, KiDS photo-z
covariance, and all seven DESI DR1 ShapeFit+BAO HDF5 files are present at their
expected paths under data/ and match their verified SHA-256 checksums:

  - data/KiDS_Legacy_bandpowers.fits
  - data/kids_nz_cov.txt
  - data/desi_sf/likelihood_bao_syst_Lya_GCcomb_z1.8-4.2.h5
  - data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_BGS_BRIGHT-21.5_GCcomb_z0.1-0.4_thetacut0.05.h5
  - data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_ELG_LOPnotqso_GCcomb_z1.1-1.6_thetacut0.05.h5
  - data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.4-0.6_thetacut0.05.h5
  - data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.6-0.8_thetacut0.05.h5
  - data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.8-1.1_thetacut0.05.h5
  - data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_QSO_GCcomb_z0.8-2.1_thetacut0.05.h5

Optional --with-lambda also downloads the public NASA LAMBDA ACT DR6.02
gamma_camb MCMC chains and converts them (with standard 30% per-chain burn-in)
into .npz files in the cache directory used by extract_act_inputs.py,
Section 2 of analyze_gamma.py, and Section 5 of extra_checks.py.
"""
import argparse
import hashlib
import os
import shutil
import sys
import tarfile
import tempfile
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))

KIDS_TARBALL_URL = (
    "https://kids.strw.leidenuniv.nl/sci_data/"
    "KiDS_Legacy_cosmic_shear_data_release.tar.gz"
)
KIDS_FILES = {
    "data/KiDS_Legacy_bandpowers.fits": (
        "KiDS_Legacy_cosmic_shear_data_release/data/KiDS_Legacy_bandpowers.fits",
        "6b2a3e1be3854ddf5deb63c4bdaba4219d9eea951623c8ab816c3b47930ca53d",
    ),
    "data/kids_nz_cov.txt": (
        "KiDS_Legacy_cosmic_shear_data_release/data/Nz_covariance.txt",
        "a84722e6170ddb74232f9b392fefecb1273d610e2893ee1c704a16ac4bad2cfa",
    ),
}

DESI_SF_BASE_URL = (
    "https://data.desi.lbl.gov/public/dr1/vac/dr1/"
    "full-shape-bao-clustering/v1.0/data/likelihood/"
)
DESI_SF_FILES = {
    "data/desi_sf/likelihood_bao_syst_Lya_GCcomb_z1.8-4.2.h5": (
        "likelihood_bao_syst_Lya_GCcomb_z1.8-4.2.h5",
        "0ad45b0bd906d3bca2d2c5f0e4644b2e14966797bc732ec1a9832a907f7799eb",
    ),
    "data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_BGS_BRIGHT-21.5_GCcomb_z0.1-0.4_thetacut0.05.h5": (
        "likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_BGS_BRIGHT-21.5_GCcomb_z0.1-0.4_thetacut0.05.h5",
        "4f836a69b4c1fe9ee9b4edb716e8467ea2c2b7666a0439fa8f3265d63de65c41",
    ),
    "data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_ELG_LOPnotqso_GCcomb_z1.1-1.6_thetacut0.05.h5": (
        "likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_ELG_LOPnotqso_GCcomb_z1.1-1.6_thetacut0.05.h5",
        "5bdcf7f873b6f9c5168893ea67b10ccdeb7cabb2cc2b106653a79acf85b677a2",
    ),
    "data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.4-0.6_thetacut0.05.h5": (
        "likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.4-0.6_thetacut0.05.h5",
        "fdad35c791e069c43058298625332c307e53827075126717d8730bda9b30d766",
    ),
    "data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.6-0.8_thetacut0.05.h5": (
        "likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.6-0.8_thetacut0.05.h5",
        "b8e08ca9e4de83ef8f667ce6c9e11a5bd72b9ce6fd7562b032937a5abbf4af0f",
    ),
    "data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.8-1.1_thetacut0.05.h5": (
        "likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_LRG_GCcomb_z0.8-1.1_thetacut0.05.h5",
        "297690bca6a174dd3ec17e851b0e7932126cb903e3b0f635f4ae679538ee0c12",
    ),
    "data/desi_sf/likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_QSO_GCcomb_z0.8-2.1_thetacut0.05.h5": (
        "likelihood_shapefit_spectrum-poles-rotated+bao-recon_syst-rotation-hod-photo_QSO_GCcomb_z0.8-2.1_thetacut0.05.h5",
        "bb76db24aa1659eedbccb794ab48a73cef26239eace8147019c737ba18ec67d7",
    ),
}

LAMBDA_BASE_URL = "https://lambda.gsfc.nasa.gov/data/act/chains/gamma/"
LAMBDA_CHAINS = {
    "p_actbase.npz": "p-actbase_gamma_camb.tar.gz",
    "p_actbase_l_b.npz": "p-actbase-l-b_gamma_camb.tar.gz",
    "p_actbase_l_b_fsig8.npz": "p-actbase-l-b-fsig8_gamma_camb.tar.gz",
    "w_actbase_l_bboss16_fsig8.npz": "w-actbase-l-bboss16-fsig8_gamma_camb.tar.gz",
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_url(url, out_path):
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": "PC-007591-download/1.0"})
    tmp_path = out_path + ".part"
    try:
        with urllib.request.urlopen(req, timeout=120) as resp, open(tmp_path, "wb") as f:
            shutil.copyfileobj(resp, f, length=1 << 20)
        os.replace(tmp_path, out_path)
    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise


def verify_all(dest):
    ok = True
    all_specs = [(rel, sha) for rel, (_, sha) in list(KIDS_FILES.items()) + list(DESI_SF_FILES.items())]
    for rel, expected_sha in all_specs:
        full = os.path.join(dest, rel)
        if not os.path.isfile(full):
            print(f"MISSING  {rel}")
            ok = False
            continue
        got = sha256_file(full)
        if got != expected_sha:
            print(f"MISMATCH {rel} (got {got}, expected {expected_sha})")
            ok = False
        else:
            print(f"OK       {rel}")
    return ok


def fetch_desi_sf(dest, force=False):
    for rel, (remote_name, expected_sha) in DESI_SF_FILES.items():
        full = os.path.join(dest, rel)
        if (not force) and os.path.isfile(full) and sha256_file(full) == expected_sha:
            print(f"[cached] {rel}")
            continue
        url = DESI_SF_BASE_URL + urllib.parse.quote(remote_name)
        print(f"[fetch]  {url} -> {rel}")
        download_url(url, full)
        got = sha256_file(full)
        if got != expected_sha:
            raise RuntimeError(f"SHA-256 mismatch for {rel}: got {got}, expected {expected_sha}")
        print(f"[ok]     {rel}")


def fetch_kids(dest, force=False):
    needed = []
    for rel, (member, expected_sha) in KIDS_FILES.items():
        full = os.path.join(dest, rel)
        if (not force) and os.path.isfile(full) and sha256_file(full) == expected_sha:
            print(f"[cached] {rel}")
        else:
            needed.append((rel, member, expected_sha))
    if not needed:
        return
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as td:
        tgz = os.path.join(td, "KiDS_Legacy_cosmic_shear_data_release.tar.gz")
        print(f"[fetch]  {KIDS_TARBALL_URL}")
        download_url(KIDS_TARBALL_URL, tgz)
        with tarfile.open(tgz, "r:gz") as tf:
            for rel, member, expected_sha in needed:
                full = os.path.join(dest, rel)
                os.makedirs(os.path.dirname(full), exist_ok=True)
                src = tf.extractfile(member)
                if src is None:
                    raise RuntimeError(f"Member {member} not found in {KIDS_TARBALL_URL}")
                with src, open(full, "wb") as dst:
                    shutil.copyfileobj(src, dst)
                got = sha256_file(full)
                if got != expected_sha:
                    raise RuntimeError(f"SHA-256 mismatch for {rel}: got {got}, expected {expected_sha}")
                print(f"[ok]     {rel}")


def fetch_lambda_chains(cache_dir, force=False, burn_frac=0.3):
    import numpy as np

    os.makedirs(cache_dir, exist_ok=True)
    for npz_name, tar_name in LAMBDA_CHAINS.items():
        out_npz = os.path.join(cache_dir, npz_name)
        if (not force) and os.path.isfile(out_npz):
            print(f"[cached] {out_npz}")
            continue
        url = LAMBDA_BASE_URL + tar_name
        with tempfile.TemporaryDirectory(dir=cache_dir) as td:
            tgz = os.path.join(td, tar_name)
            print(f"[fetch]  {url}")
            download_url(url, tgz)
            chunks = []
            cols = None
            with tarfile.open(tgz, "r:gz") as tf:
                txts = sorted(
                    (
                        m
                        for m in tf.getmembers()
                        if m.name.endswith(".txt") and m.name.split(".")[-2].isdigit()
                    ),
                    key=lambda m: m.name,
                )
                for m in txts:
                    with tf.extractfile(m) as f:
                        hdr = f.readline().decode("utf-8").lstrip("#").split()
                        if cols is None:
                            cols = hdr
                        arr = np.loadtxt(f, dtype=np.float64)
                    chunks.append(arr[int(burn_frac * len(arr)):])
            data = np.vstack(chunks)
            np.savez(out_npz, cols=np.array(cols), data=data)
            print(f"[ok]     {out_npz} ({data.shape[0]} rows, {data.shape[1]} cols)")


def main():
    parser = argparse.ArgumentParser(description="Download/verify PC-007591 external data files.")
    parser.add_argument("--dest", default=HERE, help="Target folder containing data/ (default: script directory)")
    parser.add_argument("--verify", action="store_true", help="Verify checksums only without downloading")
    parser.add_argument("--force", action="store_true", help="Re-download files even if already valid")
    parser.add_argument(
        "--with-lambda",
        action="store_true",
        help="Also download optional NASA LAMBDA ACT DR6.02 gamma_camb chains into cache",
    )
    parser.add_argument(
        "--cache-dir",
        default=os.environ.get("PC007591_CACHE")
        or (
            os.path.join(os.environ["TMPDIR"], "PC-007591")
            if os.environ.get("TMPDIR")
            else os.path.join(HERE, ".cache")
        ),
        help="Cache directory for optional LAMBDA .npz files",
    )
    args = parser.parse_args()

    if args.verify:
        sys.exit(0 if verify_all(args.dest) else 1)

    fetch_desi_sf(args.dest, force=args.force)
    fetch_kids(args.dest, force=args.force)
    if args.with_lambda:
        fetch_lambda_chains(args.cache_dir, force=args.force)
    print("All requested data files are in place and verified.")


if __name__ == "__main__":
    main()
