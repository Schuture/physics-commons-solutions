"""Download and SHA256-verify open Fe-H potentials into ./.tmp/ (never redistributed inside submission/).

Sources:
  - Fe-H_PACE (Ito 2026, IJHE 242, 155600, arXiv:2512.22934):
      GitHub KazumaIto0810/Fe-H_PACE (commit d6efe913...) — license: None (do not redistribute)
  - Fe-H_NQC-PACE (Ito 2026, arXiv:2608.16652):
      GitHub KazumaIto0810/Fe-H_NQC-PACE (commit a0e58f9a...) — license: None (do not redistribute)
  - FeH_Wen.eam.fs (Wen 2021, Comput. Mater. Sci. 197, 110640):
      NIST IPR 2021--Wen-M--Fe-H
  - Fe_H_Kumar2023.eam.fs (Kumar et al. 2023, Int. J. Plasticity 165, 103613):
      NIST IPR 2023--Kumar-P-Ludhwani-M-M-Das-S-et-al--Fe-H
"""

from __future__ import annotations

import hashlib
import urllib.request
from pathlib import Path

FILES = [
    (
        "pace_weights/output_potential.yace",
        "https://raw.githubusercontent.com/KazumaIto0810/Fe-H_PACE/main/output_potential.yace",
        "7369cb30d8279d83ff97721745bc0d5e0d352043785760eace044793aa7fc83d",
    ),
    (
        "pace_weights/FeH_NQC_PACE.yace",
        "https://raw.githubusercontent.com/KazumaIto0810/Fe-H_NQC-PACE/main/FeH_NQC_PACE.yace",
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
    root = Path(__file__).resolve().parents[2] / ".tmp"
    for rel, url, expected in FILES:
        dest = root / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        if not dest.exists():
            print(f"Downloading {url} -> {dest}")
            urllib.request.urlretrieve(url, dest)
        got = sha256_file(dest)
        ok = "OK" if got == expected else f"MISMATCH (got {got})"
        print(f"{rel}: {ok}")


if __name__ == "__main__":
    main()
