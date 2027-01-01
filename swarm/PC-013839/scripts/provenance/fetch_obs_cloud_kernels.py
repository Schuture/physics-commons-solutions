#!/usr/bin/env python3
"""Download Zelinka observational cloud radiative kernels (obs_cloud_kernels4.nc)
from https://github.com/mzelinka/cloud-radiative-kernels (Zhou et al. 2013;
Zelinka et al. 2012) into data/ and verify its SHA-256 checksum.
"""
import hashlib, os, subprocess

_HERE = os.path.dirname(os.path.abspath(__file__))
_SUB = os.path.dirname(os.path.dirname(_HERE))
OUT_DIR = os.environ.get("PC013839_DATA_DIR", os.path.join(_SUB, "data"))
os.makedirs(OUT_DIR, exist_ok=True)

URL = "https://raw.githubusercontent.com/mzelinka/cloud-radiative-kernels/master/data/obs_cloud_kernels4.nc"
EXPECTED_SHA256 = "391c91a435d86532d52b12733217a82966c8b75081ed57833f2d2b7c3c38b8b7"
DEST = os.path.join(OUT_DIR, "obs_cloud_kernels4.nc")

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()

if os.path.exists(DEST) and sha256(DEST) == EXPECTED_SHA256:
    print(f"Verified existing {DEST} (sha256={EXPECTED_SHA256[:12]}...)")
else:
    print(f"Downloading {URL} -> {DEST}", flush=True)
    subprocess.run(["curl", "-sfL", "--retry", "3", "--max-time", "120", "-o", DEST, URL], check=True)
    got = sha256(DEST)
    if got != EXPECTED_SHA256:
        raise RuntimeError(f"SHA256 mismatch for {DEST}: got {got}, expected {EXPECTED_SHA256}")
    print(f"Saved and verified {DEST} ({os.path.getsize(DEST)/1e6:.2f} MB, sha256={got[:12]}...)")
