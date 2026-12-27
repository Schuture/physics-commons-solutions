"""Verify the saved SDP witnesses without compiling C or running optimizers."""

import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path

from study import DATA, SIZES  # sets thread counts before the array imports
import numpy as np

from verify import FieldData, lower_bound, require


def error_interval(u, ref):
    """Outward relative excess interval for the stored binary64 number u."""
    a, b = F(u) / F(ref["upper"]) - 1, F(u) / F(ref["lower"]) - 1

    def down(x):
        v = float(x)
        return math.nextafter(v, -math.inf) if F(v) > x else v

    return [down(a), -down(-b)]


def accepted(u, ref):
    return F(u) <= F(10001, 10000) * F(ref["lower"])


def check_all(folder, N, compact=False):
    path = folder / f"reference_{N:02d}_1.json"
    ref = json.loads(path.read_text())
    field = FieldData(N)
    R = ref["cert"]
    require(ref["N"] == N and ref["engine"] == "reference", "mislabeled reference")
    require(field.bound(ref["y"])["upper"] <= R["upper"], "reference upper")
    with np.load(path.with_suffix(".npz"), allow_pickle=False) as f:
        lo = lower_bound(N, f["T"])
    require(lo["lower"] >= R["lower"], "reference lower")
    require(
        1 <= R["lower"] <= R["upper"] and F(R["upper"]) - F(R["lower"]) < F(15, 10**9),
        "reference width",
    )
    print(f"N={N:2d}  SDP in [{R['lower']!r}, {R['upper']!r}]", flush=True)
    cache = {}
    if N == 2 and (folder / "vacuum_pilots.json").exists():
        for test in json.loads((folder / "vacuum_pilots.json").read_text()):
            require(field.bound(test["y"])["upper"] <= test["upper"], "invalid vacuum pilot")
    count = 0
    methods = set()
    uppers = {}
    for file in sorted(folder.glob(f"*_{N:02d}_*.json")):
        if file == path:
            continue
        r = json.loads(file.read_text())
        name = r["engine"]
        require(r["N"] == N and r["n"] == (N + 6) ** 2 and r["m"] == N * N, f"{file.name} size")
        if "failure" in r["cert"]:
            print("  skipped failed solve", file.name, r["cert"]["failure"])
            continue
        key = tuple(r["y"])
        if key not in cache:
            cache[key] = field.bound(key)["upper"]
        u = r["cert"]["upper"]
        require(cache[key] <= u, f"{file.name} upper")
        require(u >= R["lower"], f"{file.name} weak duality")
        e = error_interval(u, R)
        ok = accepted(u, R)
        if not compact:
            print(
                f"  {file.name:30s} U={u:.13g} excess=[{max(e[0], 0):.6g},"
                f"{e[1]:.6g}]  {'PASS' if ok else 'OUTSIDE TARGET'}"
            )
        if name in (
            "newton",
            "newton_floor",
            "sparse",
            "polar",
            "sparse_matched",
            "sparse_fieldmatched",
            "field",
        ):
            require(ok, f"{file.name} exceeds 1e-4")
        if name == "sparse":
            require(F(u) / F(R["lower"]) - 1 < F(366, 10**8), f"{file.name} excess")
        if name == "newton":
            require(F(u) <= F(R["upper"]), f"{file.name} above reference upper")
        if name == "polar_loose" and N == 6:
            require(F(u) / F(R["upper"]) - 1 > F(218, 10**6), "loose Clarabel excess")
        uppers.setdefault(name, set()).add(F(u))
        count += 1
        methods.add(name)
    require(
        {"sparse", "newton", "newton_floor"} <= methods,
        f"N={N} missing sparse or newton solution",
    )
    require(max(uppers["newton"]) < min(uppers["sparse"]), f"N={N} newton not tighter than sparse")
    if "polar" in uppers:
        require(max(uppers["newton"]) < min(uppers["polar"]), f"N={N} newton not tighter than polar")
    if "field" in uppers:
        require(max(uppers["newton"]) < min(uppers["field"]), f"N={N} newton not tighter than field")
    if 3 <= N <= 6:
        require("sparse_fieldmatched" in methods, "missing matched field comparison")
    if N == 8:
        require({"polar", "sparse_matched"} <= methods, "missing reduced N=8 comparison")
    if N <= 6:
        require({"polar", "sparse_matched", "field"} <= methods, f"N={N} missing comparison")
    print(f"  Verified {count} solver outputs ({len(cache)} distinct vectors).")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--N", nargs="+", type=int, default=SIZES)
    p.add_argument("--folder", type=Path, default=DATA / "study")
    p.add_argument("--compact", action="store_true")
    args = p.parse_args()
    for N in args.N:
        check_all(args.folder, N, args.compact)
