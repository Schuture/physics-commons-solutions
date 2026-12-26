#!/usr/bin/env python3
"""Fetch only the inputs used by this submission.

Use --focus for the derived NR sample archive, --sxs for the broader SXS
catalog, or --cce for the six CCE diagnostic series. No downloads are
necessary for the offline checks. The cache directory can be overridden
with PC2462_DATA. These are public CaltechDATA records.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import zipfile
import zlib

HERE = Path(__file__).resolve().parent
DATA_DIR = Path(os.environ.get("PC2462_DATA", HERE.parent / ".tmp" / "PC-002462" / "data"))


def curl_download(url: str, dst: Path, timeout: int = 180) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(dst.suffix + ".part")
    try:
        subprocess.run(["curl", "-sSL", "--fail", "--retry", "2", "-m", str(timeout),
                        url, "-o", str(tmp)], check=True)
        tmp.replace(dst)
    finally:
        tmp.unlink(missing_ok=True)


def verify_files(sid, info, fetch):
    """Compare to file sizes and MD5 values published by CaltechDATA."""
    for name, digest in info["files"].items():
        path = DATA_DIR / "sxs" / f"{sid}_{name.replace(':', '_')}"
        if not path.exists() and fetch:
            url = f"https://data.caltech.edu/records/{info['record']}/files/{name}?download=1"
            curl_download(url, path)
        if not path.exists():
            raise FileNotFoundError(f"{path.name} missing. Use download_data.py --sxs.")
        md5 = hashlib.md5(usedforsecurity=False)
        with path.open("rb") as f:
            for block in iter(lambda: f.read(1024 * 1024), b""):
                md5.update(block)
        if path.stat().st_size != digest["bytes"] or md5.hexdigest() != digest["md5"]:
            raise ValueError(f"Catalog checksum mismatch for {path.name}")


class PublicZip(io.RawIOBase):
    """Seekable CaltechDATA ZIP reader using byte ranges, without extracting paths."""
    def __init__(self, name, size):
        self.url = f"https://data.caltech.edu/records/dg36q-8nm21/files/{name}.zip?download=1"
        self.size, self.offset, self.link = size, 0, None

    def seekable(self):
        return True

    def tell(self):
        return self.offset

    def seek(self, offset, whence=0):
        self.offset = [0, self.offset, self.size][whence] + offset
        if self.offset < 0:
            raise OSError("Negative seek")
        return self.offset

    def read(self, n=-1):
        end = self.size if n < 0 else min(self.size, self.offset+n)
        if end <= self.offset:
            return b""
        length = end - self.offset
        if length > 200_000_000:
            raise ValueError("Refusing unexpectedly large range")
        for trial in range(3):
            if self.link is None:
                response = subprocess.check_output(
                    ["curl", "-sS", "-m", "30", "--retry", "2", "--fail",
                     "-o", os.devnull, "-w", "%{redirect_url}", self.url]
                ).decode().strip()
                self.link = response if response.startswith("https://") else self.url
            proc = subprocess.run(
                ["curl", "-sSL", "--fail", "-m", "180", "--max-filesize", str(length),
                 "-r", f"{self.offset}-{end-1}", self.link],
                stdout=subprocess.PIPE,
            )
            if proc.returncode == 0 and len(proc.stdout) == length:
                self.offset = end
                return proc.stdout
            self.link = None
        raise OSError(f"Could not read range {self.offset}-{end-1} from {self.url}")


def cce_files(name, config, fetch):
    """Read pinned members by name. zipfile and the manifest both check the CRC."""
    root = DATA_DIR / "cce" / name
    missing = []
    for rel, rec in config["members"].items():
        dst = root / rel
        if dst.exists():
            if dst.stat().st_size != rec["bytes"] or zlib.crc32(dst.read_bytes()) != rec["crc32"]:
                raise ValueError(f"Unexpected member content for {name}/{rel}")
        else:
            missing.append(rel)
    if not missing:
        return
    if not fetch:
        raise FileNotFoundError(f"Missing CCE data for {name}. Use download_data.py --cce.")
    with PublicZip(name, config["zip_bytes"]) as remote, zipfile.ZipFile(remote) as zf:
        for rel in missing:
            item = config["members"][rel]
            data = zf.read(item["key"])
            if len(data) != item["bytes"] or zlib.crc32(data) != item["crc32"]:
                raise ValueError(f"Bad ZIP member {name}/{rel}")
            dst = root / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_bytes(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("focus", "sxs", "cce"):
        parser.add_argument("--"+name, action="store_true")
    args = parser.parse_args()
    if not any(vars(args).values()):
        parser.print_help()
        return
    for take, catalog in ((args.focus, "nr_sources.json"), (args.sxs, "sxs_catalog.json")):
        if take:
            for sid, info in json.loads((HERE / catalog).read_text()).items():
                verify_files(sid, info, True)
                print("Verified", sid, flush=True)
    if args.cce:
        for name, info in json.loads((HERE / "cce_catalog.json").read_text()).items():
            cce_files(name, info, True)
            print("Verified", name, flush=True)


if __name__ == "__main__":
    main()
