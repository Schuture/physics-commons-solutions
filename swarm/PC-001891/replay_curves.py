#!/usr/bin/env python3
"""List or rerun the nine archived Monte Carlo curves, one at a time.

Compile the two programs with bash run_all.sh first. Command arguments are
read from archived JSON headers. Replays use a fresh directory and leave the
archive unchanged. Byte identity can depend on the compiler and math library.
"""
import argparse
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parent
CURVES = ROOT / "data" / "curves"


def command(row):
    common = ["eq_sw", "prod_sw", "nblocks", "seed"]
    if row.get("model") == "potts3d":
        program = "potts3d"
        fields = ["L", "T"] + common
    else:
        program = "coulomb_mc"
        fields = ["q", "L", "Q", "T"] + common + ["pot", "dyn"]
    return [program] + [str(row[key]) for key in fields]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*", help="curve names without .json, omit to list")
    parser.add_argument("--all", action="store_true", help="rerun all nine in sequence")
    args = parser.parse_args()
    files = {p.stem: p for p in sorted(CURVES.glob("*.json"))}
    if args.all and args.names:
        parser.error("Use either --all or individual names")
    for name in args.names:
        if name not in files:
            parser.error(f"Unknown curve {name}")
    if not args.all and not args.names:
        for name, path in files.items():
            values = json.loads(path.read_text())
            print(f"{name:27s}  ./{' '.join(command(values))} replay.json")
        return

    with TemporaryDirectory(dir=ROOT, prefix="replay.") as work:
        for name in (list(files) if args.all else args.names):
            path = files[name]
            original = json.loads(path.read_text())
            argv = command(original)
            argv[0] = str(ROOT / argv[0])
            destination = Path(work) / path.name
            print(f"Replaying {name}...", flush=True)
            subprocess.run([*argv, str(destination)], check=True)
            if path.read_bytes() == destination.read_bytes():
                print(f"{name} matched byte for byte", flush=True)
                continue
            replay = json.loads(destination.read_text())
            diff = sorted(k for k in original.keys() | replay.keys()
                          if k not in original or k not in replay or original[k] != replay[k])
            if diff:
                raise ValueError(f"{name} differs in {diff}")
            print(f"{name} matched after JSON parsing", flush=True)


if __name__ == "__main__":
    main()
