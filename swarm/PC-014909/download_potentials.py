#!/usr/bin/env python3
"""Reproducible downloader + SHA256 verifier for upstream Fe-H PACE potentials.

Note: Neither upstream GitHub repository specifies an OSI license (license: None),
so .yace weights are NOT redistributed in submission/PC-014909/. Run this script
to fetch the exact pinned commits used in this study and verify SHA256 checksums.
"""
from __future__ import annotations
import hashlib
import urllib.request
from pathlib import Path

ASSETS = [
    {
        "name": "output_potential.yace",
        "repo": "KazumaIto0810/Fe-H_PACE",
        "commit": "d6efe913dc32528cc11510fb82cf45a9790c1eff",
        "url": "https://raw.githubusercontent.com/KazumaIto0810/Fe-H_PACE/d6efe913dc32528cc11510fb82cf45a9790c1eff/output_potential.yace",
        "sha256": "7369cb30d8279d83ff97721745bc0d5e0d352043785760eace044793aa7fc83d",
        "bytes": 376637,
    },
    {
        "name": "FeH_NQC_PACE.yace",
        "repo": "KazumaIto0810/Fe-H_NQC-PACE",
        "commit": "a0e58f9aa2df329c252e466c2f54f4edf776359c",
        "url": "https://raw.githubusercontent.com/KazumaIto0810/Fe-H_NQC-PACE/a0e58f9aa2df329c252e466c2f54f4edf776359c/FeH_NQC_PACE.yace",
        "sha256": "22e89043b85571efd4ccd8691caaba809ea7d7c7ee70911e3686dd272dfb00b1",
        "bytes": 376986,
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main(dest_dir: str = ".tmp/pace_weights") -> None:
    dest = Path(dest_dir)
    dest.mkdir(parents=True, exist_ok=True)
    for item in ASSETS:
        out = dest / item["name"]
        if not out.exists():
            print(f"Downloading {item['repo']}@{item['commit'][:8]}/{item['name']} ...")
            urllib.request.urlretrieve(item["url"], out)
        digest = sha256_file(out)
        size = out.stat().st_size
        if digest != item["sha256"] or size != item["bytes"]:
            raise RuntimeError(
                f"Checksum/size mismatch for {out}: got {digest} ({size} B), "
                f"expected {item['sha256']} ({item['bytes']} B)"
            )
        print(f"OK  {out}  ({size} B, sha256={digest})")


if __name__ == "__main__":
    import sys
    main(sys.argv[1] if len(sys.argv) > 1 else ".tmp/pace_weights")
