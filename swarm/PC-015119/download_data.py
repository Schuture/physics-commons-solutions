#!/usr/bin/env python3
"""Download public DESI DR2 BAO and Type Ia supernova datasets into target directory."""
import os
import sys
import urllib.request

URLS = {
    "desi_dr2_mean.txt": "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt",
    "desi_dr2_cov.txt": "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt",
    "union3_lcparam.txt": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/Union3/lcparam_full.txt",
    "union3_cov.txt": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/Union3/mag_covmat.txt",
    "pantheonplus.dat": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/PantheonPlus/Pantheon%2BSH0ES.dat",
    "pantheonplus_cov.txt": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/PantheonPlus/Pantheon%2BSH0ES_STAT%2BSYS.cov",
    "desy5_hd.csv": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/DESY5/DES-SN5YR_HD.csv",
    "desy5_covsys.txt": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/DESY5/covsys_000.txt",
    "dovekie_hd.csv": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/DES-Dovekie/DES-Dovekie_HD.csv",
    "dovekie_covtot_inv.npz": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/DES-Dovekie/covtot_inv_000.npz",
}


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else ".tmp/PC-015119/data"
    os.makedirs(outdir, exist_ok=True)
    for fname, url in URLS.items():
        dest = os.path.join(outdir, fname)
        if os.path.exists(dest) and os.path.getsize(dest) > 0:
            print(f"[skip] {dest} ({os.path.getsize(dest)} bytes)")
            continue
        print(f"[download] {fname} ...")
        req = urllib.request.Request(url, headers={"User-Agent": "python-urllib/3"})
        with urllib.request.urlopen(req, timeout=60) as r, open(dest, "wb") as f:
            f.write(r.read())
        print(f"[ok] {dest} ({os.path.getsize(dest)} bytes)")


if __name__ == "__main__":
    main()
