"""Fetch the four weights to .tmp beside the submission and verify SHA-256.

The potential files are not included. The original GitHub revisions and
NIST potential identifiers are specified in the URLs below.
"""
from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path

FILES = [
    (
        "pace_weights/output_potential.yace",
        "https://raw.githubusercontent.com/KazumaIto0810/Fe-H_PACE/d6efe913dc32528cc11510fb82cf45a9790c1eff/output_potential.yace",
        "7369cb30d8279d83ff97721745bc0d5e0d352043785760eace044793aa7fc83d",
    ),
    (
        "pace_weights/FeH_NQC_PACE.yace",
        "https://raw.githubusercontent.com/KazumaIto0810/Fe-H_NQC-PACE/a0e58f9aa2df329c252e466c2f54f4edf776359c/FeH_NQC_PACE.yace",
        "22e89043b85571efd4ccd8691caaba809ea7d7c7ee70911e3686dd272dfb00b1",
    ),
    (
        "pc01440/potentials/FeH_Wen.eam.fs",
        "https://www.ctcms.nist.gov/potentials/Download/2021--Wen-M--Fe-H/1/FeH_Wen.eam.fs",
        "bafd5981d3d811431a9a8bef4ed65c2394bd73443c40da5bbd3e9d921379b1a3",
    ),
    (
        "pc01440/potentials/Fe_H_Kumar2023.eam.fs",
        "https://www.ctcms.nist.gov/potentials/Download/2023--Kumar-P-Ludhwani-M-M-Das-S-et-al--Fe-H/1/Fe_H_Kumar2023.eam.fs",
        "2df107d53d9bc1494cf4650e5f839382ab8734dbbe08d9443df2af768cd8c038",
    ),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    root = Path(__file__).resolve().parents[1] / ".tmp"
    for rel, url, expected in FILES:
        dest = root / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        if not dest.exists():
            print(f"Downloading {url} -> {dest}")
            temp = dest.with_suffix(dest.suffix + ".part")
            subprocess.run(["curl", "-fsSL", "--retry", "3", "-o", str(temp), url],
                           check=True)
            if sha256_file(temp) != expected:
                raise ValueError(f"Checksum mismatch for {rel}")
            temp.replace(dest)
        got = sha256_file(dest)
        if got != expected:
            raise ValueError(f"Checksum mismatch for {rel}, got {got}")
        print(f"{rel} OK  {got}")


if __name__ == "__main__":
    main()
