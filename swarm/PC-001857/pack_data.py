#!/usr/bin/env python3
"""Store snapshots, step logs and labels in a portable deterministic archive."""
import argparse
import csv
import hashlib
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
from generate import manifest


def paths():
    for name, row in manifest().items():
        start = int(row["seed_start"])
        for cfg in range(start,start+int(row["n_cfg"])):
            for suffix in ("cfg","lbl","csv","evt"):
                yield f"{name}/c{cfg}.{suffix}"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=Path("data"))
    p.add_argument("--archive",type=Path,default=Path("data.zip"))
    p.add_argument("--index",type=Path,default=Path("data_index.csv"))
    p.add_argument("--create",action="store_true",help="make zip and index from generated data")
    p.add_argument("--verify-only",action="store_true",help="verify archive without extraction")
    a = p.parse_args()
    if a.create:
        with ZipFile(a.archive, "w") as archive, a.index.open("w",newline="") as ix:
            writer = csv.writer(ix,lineterminator="\n")
            writer.writerow(["name","bytes","sha256"])
            for path in paths():
                data = (a.data/path).read_bytes()
                writer.writerow([path,len(data),hashlib.sha256(data).hexdigest()])
                archive.writestr(ZipInfo(path), data, compress_type=ZIP_DEFLATED, compresslevel=5)
    with ZipFile(a.archive) as archive, a.index.open() as ix:
        rows = list(csv.DictReader(ix))
        if list(paths()) != archive.namelist() or [r["name"] for r in rows] != list(paths()):
            raise ValueError("archive inventory mismatch")
        for row in rows:
            name = row["name"]
            data = archive.read(name)
            if len(data)!=int(row["bytes"]) or hashlib.sha256(data).hexdigest()!=row["sha256"]:
                raise ValueError(f"bad archive member {name}")
            if not a.create and not a.verify_only:
                path = a.data/name
                if path.exists() and path.read_bytes()!=data:
                    raise ValueError(f"conflicting file {path}, choose a fresh --data directory")
                path.parent.mkdir(exist_ok=True,parents=True)
                if not path.exists():
                    path.write_bytes(data)
    print(f"{len(rows)} data files verified")


if __name__=="__main__":
    main()
