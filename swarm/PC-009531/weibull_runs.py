"""Simulation design for the stress-controlled Weibull comparison in §4.

An invocation of epm_sim takes one PRNG stream through the listed stresses in
order. Restart that stream for each geometry at a given design and size.
"""
import argparse
from pathlib import Path
import subprocess

BASE = Path(__file__).resolve().parent
# L: (realizations per stress, initial seed, stresses in hundredths).
# The first three stress blocks of the archived full runs are paired.
ORIGINAL = {
    128: (200, 811, (40, 55, 70)),
    256: (150, 301, (40, 55, 70, 85, 100, 120)),
    512: (60, 812, (40, 55, 70)),
}
# A disjoint, finer grid experiment. The stress blocks use fresh disorder.
FINE = {
    128: (400, 9531128, tuple(range(35, 62, 2))),
    256: (300, 9531256, tuple(range(43, 66, 2))),
    512: (160, 9531512, tuple(range(47, 66, 2))),
}
GEOMS = {"tip": "tip_cohesive", "row": "row_cohesive", "2dcoh": "2d_cohesive"}


def design(L, label, fine):
    n, seed, grid = (FINE if fine else ORIGINAL)[L]
    if not fine and label != "2dcoh":
        grid = grid[:3]
    return n, seed, grid


def filename(L, label, fine):
    tag = "_fine" if fine else ""
    return f"expB_wb15_{label}_L{L}{tag}.csv"


def run(exe, dest, L, label, fine):
    n, seed, grid = design(L, label, fine)
    stresses = ",".join(f"{i/100:.2f}" for i in grid)
    path = dest / filename(L, label, fine)
    args = [str(exe), "expB", str(L), "picard", "1.0", "weibull", "1.0", "1.5",
            stresses, "1", "16", str(n), "stress", GEOMS[label], str(seed), str(path)]
    print(" ".join(args), flush=True)
    subprocess.run(args, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part", choices=["masks", "original", "fine", "all"],
                        help="original regenerates the archived full-2D blocks only")
    parser.add_argument("--exe", type=Path, default=BASE / "epm_sim")
    parser.add_argument("--data", type=Path, default=BASE / "data")
    parser.add_argument("--size", type=int, choices=tuple(ORIGINAL))
    args = parser.parse_args()
    args.data.mkdir(exist_ok=True, parents=True)
    for size in ORIGINAL:
        if args.size and size != args.size:
            continue
        if args.part in ("masks", "all"):
            for geom in ["row", "tip"]:
                run(args.exe.resolve(), args.data, size, geom, False)
        if args.part in ("original", "all"):
            run(args.exe.resolve(), args.data, size, "2dcoh", False)
        if args.part in ("fine", "all"):
            for geom in ["row", "2dcoh"]:
                run(args.exe.resolve(), args.data, size, geom, True)
