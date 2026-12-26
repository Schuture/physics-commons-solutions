#!/usr/bin/env python3
"""Download all public BAO and SN datasets used in PC-015573 and verify SHA-256 checksums."""
from __future__ import annotations

import argparse
import hashlib
import sys
import urllib.request
from pathlib import Path

BASE_BAO = "https://raw.githubusercontent.com/CobayaSampler/bao_data/master"
BASE_SN = "https://raw.githubusercontent.com/CobayaSampler/sn_data/master"
BASE_U3 = "https://raw.githubusercontent.com/rubind/union3_release/main"

BAO_FILES = {
    "dr1/desi_2024_gaussian_bao_ALL_GCcomb_mean.txt": f"{BASE_BAO}/desi_2024_gaussian_bao_ALL_GCcomb_mean.txt",
    "dr1/desi_2024_gaussian_bao_ALL_GCcomb_cov.txt": f"{BASE_BAO}/desi_2024_gaussian_bao_ALL_GCcomb_cov.txt",
    "dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt": f"{BASE_BAO}/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt",
    "dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt": f"{BASE_BAO}/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt",
}

SN_FILES = {
    "lcparam_full_long_zhel.txt": (f"{BASE_SN}/Pantheon/lcparam_full_long_zhel.txt", "4e865e819eda499530b04da6965ab7aac0407878789b105732cb1f9b99a64323"),
    "sys_full_long.txt": (f"{BASE_SN}/Pantheon/sys_full_long.txt", "0ec3388b984a708f27bcedf7171c8a3e74621aca73dabb41a21246e9ae3fb53d"),
    "Pantheon+SH0ES.dat": (f"{BASE_SN}/PantheonPlus/Pantheon%2BSH0ES.dat", "1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8"),
    "Pantheon+SH0ES_STAT+SYS.cov": (f"{BASE_SN}/PantheonPlus/Pantheon%2BSH0ES_STAT%2BSYS.cov", "abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc"),
    "DES-SN5YR_HD.csv": (f"{BASE_SN}/DESY5/DES-SN5YR_HD.csv", "95ab1e9f5460a056de37d2b4e28df73ce0c7fd471baba9fb37f1667f41b7901c"),
    "covsys_000.txt": (f"{BASE_SN}/DESY5/covsys_000.txt", "a9e8deeb219375dcb507eaff261eede8314175729be41dae18235a817f68a474"),
    "DES-Dovekie_HD.csv": (f"{BASE_SN}/DES-Dovekie/DES-Dovekie_HD.csv", "c614821f2108f97279b753d1376b4200006ab0e95ab218d081db733fe7afd372"),
    "covtot_inv_000.npz": (f"{BASE_SN}/DES-Dovekie/covtot_inv_000.npz", "ffd3124b32148b1372bd95fda9299269f0352a9f8eee02d416c610e38495463b"),
    "u3_lcparam_full.txt": (f"{BASE_SN}/Union3/lcparam_full.txt", "a840fe71c606bda11b869dbfcacc21c0199a5dc393f3790d10a7b58de97deae7"),
    "u3_mag_covmat.txt": (f"{BASE_SN}/Union3/mag_covmat.txt", "64c79abd24bf5154bc1e38ad0c031e31dd6247cdcc5ca930829698169809a146"),
    "mu_mat_union3.1_1.7.fits": (f"{BASE_U3}/mu_mat_union3.1_UNITY1.7_template_cosmo%3D2_0_mu.fits", "ce1cc90f9206d98c2398e79885c612777e679cf9a5cbf041ce8d420920afbc2e"),
    "mu_mat_union3.1_1.8.fits": (f"{BASE_U3}/mu_mat_union3.1_UNITY1.8_template_cosmo%3D2_0_mu.fits", "bfebb15f64f2c39eb33fca91a6b370cfaebbe8946fcdd58c8d1019ea302482b9"),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bao-dir", required=True)
    ap.add_argument("--sn-dir", required=True)
    args = ap.parse_args()

    bao_dir = Path(args.bao_dir)
    sn_dir = Path(args.sn_dir)
    for rel, url in BAO_FILES.items():
        dst = bao_dir / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        if not dst.exists():
            print(f"Downloading {rel}...")
            urllib.request.urlretrieve(url, dst)
    for rel, (url, digest) in SN_FILES.items():
        dst = sn_dir / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        if not dst.exists():
            print(f"Downloading {rel}...")
            urllib.request.urlretrieve(url, dst)
        got = sha256(dst)
        if got != digest:
            print(f"CHECKSUM MISMATCH for {rel}: got {got}, expected {digest}", file=sys.stderr)
            return 1
        print(f"OK {rel} ({got[:12]}...)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
