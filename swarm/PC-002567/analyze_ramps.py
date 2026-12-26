#!/usr/bin/env python3
"""Paired differences in vacancy fraction for the independent local XY ramps."""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
RAW = HERE / "xy_data" / "xy_ramps.csv"
CASES = ((0.41, "coarse"), (0.42, "coarse"), (0.42, "shifted"), (0.42, "added"))
GRID_ID = {"coarse": 0, "added": 1, "shifted": 2}


def aggregate(path, reps=8):
    by_run = defaultdict(list)
    with Path(path).open() as file:
        for r in csv.DictReader(file):
            L, T, grid, rep = int(r["L"]), float(r["T"]), r["grid"], int(r["rep"])
            D = float(r["D"])
            seed = int(r["seed"])
            count = int(r["total_vacancies"])
            nsamp = int(r["samples"])
            if (L, int(r["equil"]), nsamp) != (16, 10000, 100000):
                raise ValueError("Unexpected lattice or sweep counts")
            if seed != 100000*round(T*100) + 1000*GRID_ID[grid] + rep:
                raise ValueError("Unexpected seed")
            if not 0 <= count <= nsamp*L*L:
                raise ValueError("Invalid vacancy sum")
            by_run[T, grid, rep].append(((r["direction"], D), count/(nsamp*L*L)))
    if set(by_run) != {(T, g, i) for T, g in CASES for i in range(1, reps+1)}:
        raise ValueError("Missing or extra cycles")
    for T, grid in CASES:
        Ds = [1.0, 1.1, 1.2, 1.3]
        if grid == "added":
            Ds.insert(2, 1.18)
        if grid == "shifted":
            Ds[2] = 1.18
        keys = [("up", D) for D in Ds] + [("down", D) for D in Ds[-2::-1]]
        cycles = []
        for rep in range(1, reps+1):
            run = by_run[T, grid, rep]
            if [key for key, _ in run] != keys:
                raise ValueError(f"Scan path mismatch at {T}, {grid}, replicate {rep}")
            cycles.append(dict(run))
        for D in Ds[:-1]:
            up = [c["up", D] for c in cycles]
            down = [c["down", D] for c in cycles]
            diff = [v2-v1 for v1, v2 in zip(up, down)]
            yield dict(T=T, grid=grid, D=D, V_up=mean(up), V_down=mean(down),
                       lag=mean(diff), se=stdev(diff)/math.sqrt(reps),
                       minimum=min(diff), maximum=max(diff), diffs=diff)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("raw", type=Path, default=RAW, nargs="?")
    ap.add_argument("--individual", action="store_true", help="print all paired lags")
    args = ap.parse_args()
    print(" T   grid      D      V_up     V_down   down-up      SE     min      max")
    for r in aggregate(args.raw):
        print("{T:.2f} {grid:7s} {D:.2f}   {V_up:.5f}   {V_down:.5f}  "
              "{lag:+.5f}  {se:.5f}  {minimum:+.4f}  {maximum:+.4f}".format(**r))
        if args.individual:
            print("    ", "  ".join(f"{x:+.5f}" for x in r["diffs"]))


if __name__ == "__main__":
    main()
