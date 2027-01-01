#!/usr/bin/env python3
"""Fetch the five published NetCDF kernel files directly into data/:
  - Four Scott et al. (2020) / Myers et al. (2021) observational meteorological
    low-cloud radiative kernels (CERES-FBCT, MODIS, ISCCP-H, PATMOS-x with ERA5)
    from https://github.com/tamyers87/meteorological_cloud_radiative_kernels
  - Zelinka observational cloud radiative kernels (obs_cloud_kernels4.nc)
    from https://github.com/mzelinka/cloud-radiative-kernels

Skips files already present in data/ unless --force is passed.
"""
import os
import sys
import subprocess
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_SUB = os.path.dirname(os.path.dirname(_HERE))
OUT_DIR = os.path.join(_SUB, "data")
os.makedirs(OUT_DIR, exist_ok=True)

FILES = [
    (
        "Scott_Myers_meteorological_kernels_CERES-FBCT_ERA5.nc",
        "https://raw.githubusercontent.com/tamyers87/meteorological_cloud_radiative_kernels/main/obs/Scott_Myers_meteorological_kernels_CERES-FBCT_ERA5.nc",
    ),
    (
        "Scott_Myers_meteorological_kernels_MODIS_ERA5.nc",
        "https://raw.githubusercontent.com/tamyers87/meteorological_cloud_radiative_kernels/main/obs/Scott_Myers_meteorological_kernels_MODIS_ERA5.nc",
    ),
    (
        "Scott_Myers_meteorological_kernels_ISCCP-H_ERA5.nc",
        "https://raw.githubusercontent.com/tamyers87/meteorological_cloud_radiative_kernels/main/obs/Scott_Myers_meteorological_kernels_ISCCP-H_ERA5.nc",
    ),
    (
        "Scott_Myers_meteorological_kernels_PATMOS-x_ERA5.nc",
        "https://raw.githubusercontent.com/tamyers87/meteorological_cloud_radiative_kernels/main/obs/Scott_Myers_meteorological_kernels_PATMOS-x_ERA5.nc",
    ),
    (
        "obs_cloud_kernels4.nc",
        "https://raw.githubusercontent.com/mzelinka/cloud-radiative-kernels/master/data/obs_cloud_kernels4.nc",
    ),
]


def download(url, dest):
    tmp = dest + ".part"
    for attempt in range(4):
        r = subprocess.run(["curl", "-sfL", "--max-time", "120", "-o", tmp, url])
        if r.returncode == 0 and os.path.exists(tmp) and os.path.getsize(tmp) > 100000:
            os.replace(tmp, dest)
            return
        if os.path.exists(tmp):
            os.remove(tmp)
        time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}")


def main():
    force = "--force" in sys.argv[1:]
    for fname, url in FILES:
        dest = os.path.join(OUT_DIR, fname)
        if os.path.exists(dest) and os.path.getsize(dest) > 100000 and not force:
            print(f"SKIP {fname} (already in data/, {os.path.getsize(dest)/1e6:.2f} MB)")
            continue
        print(f"Fetching {fname} ...")
        download(url, dest)
        print(f"Saved {dest} ({os.path.getsize(dest)/1e6:.2f} MB)")


if __name__ == "__main__":
    main()
