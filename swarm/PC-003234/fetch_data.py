#!/usr/bin/env python3
"""
Download and verify the 12 public Roskilde Glass and Time Data Repository ZIP archives
used in PC-003234 (https://glass.ruc.dk/data/).
Raw data remain owned by the original authors under the ReadMe terms in each archive
and are NOT redistributed inside submission/PC-003234/.
"""
import argparse
import hashlib
import urllib.request
import zipfile
from pathlib import Path

BASE_URL = "https://glass.ruc.dk/data/data/"

ARCHIVES = {
    "J_Chem_Phys_123_234511_data.zip":      "7d3ba852d7f73fdc426fd4180e8e34278edf8fb04a45ed647f8ab10e29c651d7",
    "J_Chem_Phys_129_184502_data.zip":      "4ab9d3fb19fd2277bf7bb37f3e231a99d379b2cd64f61535d0a4867bf23d3e7e",
    "J_Chem_Phys_130_154508_data.zip":      "441ef33cbeb961c2701afa1f5a09e5c27401cd1aec1ba737ad57b9fe5a7fde90",
    "J_Chem_Phys_136_081102_data.zip":      "e7b3f17c8ddbd0154d58558c86f6a7e2219387fe05c04607350921bf5261dc7b",
    "J_Chem_Phys_138_12A543_data.zip":      "599c42c04e8b96da5a8bf17801d6bd4bed63d3ddbfdc1463257ae2e8bfbb171e",
    "J_Chem_Phys_139_101101_data.zip":      "53d0f558e2eb805316afd72bfb0e724523826ae20477f876c9bd70f6b7a9e393",
    "J_Chem_Phys_141_101104_data.zip":      "8f56d1e9c9817f77da9b0af74458a52b9143fcb206a0893d2eb73db82a5bf310",
    "J_Chem_Phys_146_154504_2017_data.zip": "6a3654a376cedf3e4f195573dc2f4e3d774c78bc788c48859be47b5772f513db",
    "J_Chem_Phys_154_184508_2021_data.zip": "7d038f6e5e22e478aada3bedfab2a4dff917726d66e221425c9560e137133c63",
    "J_Phys_Chem_B_112_16320_data.zip":     "6bf2e73ff4fcca9b2d6bc7824e18701a68069bb1c001cccd24058336a5816f12",
    "J_non_Cryst_Solids_357_267_data.zip":  "9d5b0b2dfce7aff9f4baeeae92fa06aa31a1fb33c3a9fa5c63246320c69c9ce8",
    "PCCP_20_1716_2018_data.zip":           "b9d976b8f60048288d58d6ce3cc14615c8f3112541c8b477a2637a307f655a42",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_and_extract(data_dir: Path):
    zdir = data_dir / "roskilde"
    edir = data_dir / "extracted"
    zdir.mkdir(parents=True, exist_ok=True)
    edir.mkdir(parents=True, exist_ok=True)
    for fn, expected in ARCHIVES.items():
        zp = zdir / fn
        if not zp.exists() or sha256_file(zp) != expected:
            print(f"Downloading {fn}...")
            urllib.request.urlretrieve(BASE_URL + fn, zp)
        got = sha256_file(zp)
        if got != expected:
            raise RuntimeError(f"SHA256 mismatch for {fn}: expected {expected}, got {got}")
        with zipfile.ZipFile(zp) as z:
            z.extractall(edir)
        print(f"Verified & extracted: {fn}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=Path(".tmp/PC-003234"))
    args = ap.parse_args()
    fetch_and_extract(args.data_dir)
