#!/usr/bin/env python3
"""Generate controls, or remeasure all delivered controls from saved positions."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import zipfile

import analyze_ice0 as A
from replay import FLAGS

HERE = A.HERE
INPUT = HERE / "controls"/"ice0.cell"
DATA = A.DATA / "controls"


def pack(directory):
    """Make a portable collection with individual engine-readable XYZ entries."""
    directory=Path(directory)
    with (directory/"seed_frames.csv").open() as f:
        keys=[r["key"] for r in csv.DictReader(f)]
    with zipfile.ZipFile(directory/"xyz.zip","w") as zf:
        for name in sorted(keys):
            entry=zipfile.ZipInfo(name+".xyz")
            zf.writestr(entry,(directory/"xyz"/entry.filename).read_bytes(),
                        compress_type=zipfile.ZIP_DEFLATED,compresslevel=2)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output",type=Path,help="new scratch directory")
    ap.add_argument("--simulate",action="store_true",help="repeat seeded MD instead of reading stored coordinates")
    args=ap.parse_args()
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    cmd=[os.environ.get("CXX","g++"),*FLAGS,str(HERE/"controls"/"seeds.cpp"),"-o",str(out/"seeds")]
    subprocess.run(cmd,check=True)
    run=[str(out/"seeds"),str(INPUT),str(out)]
    subprocess.run([*run,"geometry"],check=True)
    if args.simulate:
        subprocess.run([*run,"run"],check=True)
        pack(out)
        actual=out/"seed_frames.csv"
    else:
        rows=A.read_csv(DATA/"seed_frames.csv")
        with zipfile.ZipFile(DATA/"xyz.zip") as archive:
            for row in rows:
                name=row["key"]+".xyz"
                A.check(Path(name).name==name,"invalid key")
                (out/"xyz"/name).write_bytes(archive.read(name))
        subprocess.run([*run,"read"],check=True)
        actual=out/"recount.csv"
    compare=DATA/"seed_frames.csv"
    if not args.simulate or compare.is_file():
        A.check(actual.read_bytes()==compare.read_bytes(),
                "seed rows differ (check compiler and math library for MD replay)")
        print("All seed rows agree with stored counts")


if __name__=="__main__":
    main()
