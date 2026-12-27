#!/usr/bin/env python3
"""Serial simulation driver. The distributed tables can be read without rebuilding.
A seed is the unique configuration ID across temperatures, sizes and models.
"""
import argparse
import csv
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
NAMES = ("configs", "modes", "harm", "gamma", "pw")


def states():
    with (ROOT / "states.tsv").open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def jobs():
    for s in states():
        for suffix, size in (("1", 1024), ("4", 4096)):
            first = int(s["seed" + suffix])
            for seed in range(first, first + int(s["n" + suffix])):
                yield s, size, seed


def arguments(s, size, seed):
    # Same ceiling for all three KA temperatures. It only filters saved modes.
    return ["--model", s["model"], "--N", str(size), "--Tp", s["Tp"], "--rho", s["rho"],
            "--eq_sweeps", s["eq_sweeps"], "--seed0", str(seed), "--nconf", "1",
            "--do_phm", str(int(size == 1024)), "--omega_max", s["omega_max"],
            "--late_newton", str(int(s["model"] == "KALJ" and size == 4096)),
            "--nharm", "128" if size == 4096 and s["tag"] == "T030" else "32"]


def snapshots(path):
    """Yield (seed, uncompressed minimum in the C++ text format)."""
    with gzip.open(path, "rb") as f:
        for line in f:
            seed, size = map(int, line.split())
            block = f.read(size)
            if len(block) != size:
                raise ValueError(f"truncated minimum for seed {seed}")
            yield seed, block


def collect(chunks, minima, target, subset):
    target.mkdir(exist_ok=True, parents=True)
    keys = [seed for _, _, seed in subset]
    if len(set(keys)) != len(keys):
        raise ValueError("duplicate seeds")
    for name in NAMES:
        with (target / f"{name}.tsv").open("wb") as out:
            header = None
            for seed in keys:
                with (chunks / f"{seed}_{name}.tsv").open("rb") as inp:
                    line = inp.readline()
                    if header is None:
                        header = line
                        out.write(line)
                    if not header or line != header:
                        raise ValueError(f"bad header {seed} {name}")
                    rows = inp.readlines()
                    if name == 'configs' and len(rows) != 1:
                        raise ValueError(f"missing or duplicate configuration {seed}")
                    if any(int(r.split(b"\t", 1)[0]) != seed for r in rows):
                        raise ValueError(f"mismatched seed {seed} {name}")
                    out.writelines(rows)
    with (target / "minima.txt.gz").open("wb") as fp:
        with gzip.GzipFile(filename="", fileobj=fp, mode="wb", mtime=0, compresslevel=5) as out:
            for seed in keys:
                b = (minima / str(seed)).read_bytes()
                out.write(f"{seed} {len(b)}\n".encode())
                out.write(b)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary", type=Path, required=True)
    p.add_argument("--dest", type=Path, default=Path("recomputed"))
    p.add_argument("--from-minima", action="store_true", help="skip MC and quench")
    p.add_argument("--seed", type=int, action="append", help="optional subset for spot checks")
    p.add_argument("--limit", type=float, help="override output cutoff for a spot check")
    p.add_argument("--grid", type=int, help="override seeding grid for a spot check")
    args = p.parse_args()
    if args.dest.resolve() in (ROOT, ROOT / "data"):
        p.error("choose a separate output directory")
    if (args.limit or args.grid) and not args.seed:
        p.error("use --seed to select a configuration for a sensitivity check")
    subset = [j for j in jobs() if not args.seed or j[2] in args.seed]
    keys = {i for _, _, i in subset}
    if not keys or (args.seed and keys != set(args.seed)):
        p.error("unknown seed")
    args.dest.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=args.dest) as td:
        work = Path(td)
        if args.from_minima:
            for seed, b in snapshots(ROOT / "data" / "minima.txt.gz"):
                if seed in keys:
                    (work / str(seed)).write_bytes(b)
        for s, n, seed in subset:
            opts = arguments(s, n, seed)
            if args.limit:
                opts[opts.index("--omega_max") + 1] = str(args.limit)
            if args.grid:
                opts += ["--grid_m", str(args.grid)]
            opts += ["--out", str(work / str(seed)),
                     "--minimum" if args.from_minima else "--dump", str(work / str(seed))]
            subprocess.run([str(args.binary.resolve()), *opts], check=True)
        collect(work, work, args.dest / "data", subset)
    if not args.seed:
        subprocess.run([sys.executable, str(ROOT / "analyze_11568.py"), "--data",
                        str(args.dest / "data"), "--out", str(args.dest)], check=True)
    else:
        print("Spot-check output in", args.dest / "data")


if __name__ == "__main__":
    main()
