#!/usr/bin/env python3
"""Optional replay of a single numerical search, separate from certification.

Use e.g. python3 search/replay.py certificates 1. See README.md.
Inputs are the box and search settings. No functional coefficients are fed
to the search. The integer output can vary by floating-point environment.
"""

from pathlib import Path
import os
import sys
import json
import importlib
import subprocess

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from build import work, allfiles, make
from verify import check_tile, UNIT
from seed import integerize

EARLY = [
    "-.-",
    "driver.try_mixed",
    *["refine.work"] * 4,
    *["deep.high"] * 5,
    "precision.hard",
    "far.seek",
    "precision.hard",
    "precision.hard",
    "sector.conditional",
    "extend.reach",
    "sector_map.conditional_map",
    "sector_inner.sharper",
    "shelf.broad",
    "resolve.adaptive",
]
# region, degree, step, iteration cap
FOCUS = {21: ("core", 10, 0.00057, 16), 22: ("wing", 11, 0.00057, 14), 23: ("wing", 11, 0.00056, 16)}
# region, degree, step, iteration cap, full-corner pass
TRAIL = {
    24: ("core", 10, 0.00050, 18, 0),
    25: ("core", 10, 0.00055, 17, 0),
    26: ("core", 10, 0.00052, 18, 0),
    27: ("core", 10, 0.0005, 19, 0),
    28: ("tip", 10, 0.00046, 19, 0),
}
# region, samples, step, curvature, iterations
LENS = {24: ("core", 2, 0.00076, 0.55, 17), 25: ("core", 2, 0.00062, 1.06, 18)}
HIGH = {
    43: ("wing", 11, 0.00046, 19, 7, 1.02, 1300000, 1740000),
    37: ("wing", 11, 0.00048, 19, 7, 1.02, 1300000, 1740000),
    40: ("wing", 11, 0.00048, 19, 7, 1.02, 1300000, 1740000),
    33: ("wing", 11, 0.00051, 19, 7, 1.02, 1300000, 1740000),
    29: ("wing", 11, 0.00064, 17, 6, 0.83, 1300000, 1740000),
    30: ("wing", 11, 0.00056, 18, 6, 1.02, 1300000, 1740000),
}
PATCH_O = {
    30: ("wing", 11, 3, 0.00065, 18, 0.27),
    31: ("tip", 10, 3, 0.00063, 19, 0.32),
    29: ("tip", 10, 3, 0.00043, 19, 0.35),
    28: ("core", 10, 3, 0.00055, 19, 0.38),
    26: ("core", 10, 3, 0.00058, 18, 0.35),
    27: ("core", 10, 3, 0.00056, 19, 0.25),
}
REFINED = {41: ("tip", 10, 0.00064), 39: ("tip", 10, 0.00064)}
GUARDED = {
    45: ("tip", 10, 0.00070, 23),
    46: ("tip", 10, 0.00056, 22),
    **{j: ("tip", 10, 0.00068, 23) for j in range(47, 67)},
    58: ("tip", 10, 0.00050, 24),
    **{j: ("wing", 11, 0.00057, 23) for j in (61, 62, 65, 66, 68, 69, 70, 71, 72, 73)},
}
GUARDED_O = {j: ("tip", 10, 0.00068, 23) for j in range(32, 38)}
PRICE = {17: 800, 19: 350, 20: 320, 21: 3000, 23: 285, 24: 2700, 26: 278, 27: 310, 29: 1250, 30: 1360}
BALANCE = {38: ("tip", 10, 0.00038), 35: ("tip", 10, 0.000425), 36: ("tip", 10, 0.00038)}
JOINT = {34: ("tip", 10, 0.00046, 20, 3, 0.42)}
PATCH_R = {31: ("core", 10, 3, 0.0005, 20, 0.25), 32: ("tip", 10, 3, 0.00045, 20, 0.32)}
SPREAD = {
    "w00": (250, 0.01),
    "w10": (2000, 0.02),
    "w11": (2000, 0.02),
    "w12": (2000, 0.02),
    "w20": (2000, 0.02),
    "w21": (2000, 0.02),
}
GAP = {
    "bridge00": 0.00125,
    "bridge01": 0.00125,
    "bridge20": 0.00125,
    "bridge21": 0.0008,
    "bridge22": 0.00115,
}
MOBILE = {"m10": (0.0, 0.001, 0.00125), "m11": (0.0, 0.01, 0.00115)}


def prepare(n, h, source, label):
    work.mkdir(parents=True, exist_ok=True)
    folder = source[0]
    order = int(source[1:]) if folder in ("r", "o") and source[1:].isdigit() else -1
    if (
        (folder == "r" and order >= 20)
        or (folder == "o" and order in (LENS | PATCH_O | GUARDED_O))
        or (label == "a" and n > 23)
        or folder == "j"
    ):
        if label == "a" or folder == "j":
            region, degree = "tip", 10
        elif folder == "o":
            region = (LENS | PATCH_O | GUARDED_O)[order][0]
            degree = 10 if region in ("core", "tip") else 11
        else:
            region, degree = (
                ("core", 10)
                if order == 20
                else (FOCUS | TRAIL | HIGH | PATCH_R | JOINT | BALANCE | REFINED | GUARDED)[order][:2]
            )
        # Separate process to keep the change of dense solver in precision.py local.
        b = {25: 9, 27: 10, 29: 11, 31: 11, 33: 12, 35: 13, 37: 14}.get(n, round(0.37 * n))
        if not (work / f"local-{region}-{n}-{b}-{degree}" / "finished").exists():
            gen = "fastgen.py" if n >= 33 or region == "wing" and n >= 29 else "local.py"
            if gen == "local.py":
                for args in allfiles(n, h):
                    make(args)
            cmd = [
                sys.executable,
                "-B",
                str(root / "search" / gen),
                str(n),
                str(b),
                str(degree),
                region,
            ]
            subprocess.run(cmd, check=True)
    else:
        for args in allfiles(n, h):
            if (
                label
                not in (
                    "s",
                    "g",
                    "b",
                    "f",
                    "th",
                    "tl",
                    "ch",
                    "cl",
                    "wl",
                    "wh",
                    "dl",
                    "dh",
                    "pl",
                    "ph",
                )
                or not args[-2]
            ):
                make(args)


def search(r, src):
    kind, n, h, B, _, *ext = r
    rect = [x / UNIT for x in B]
    if src[1:].isdigit() and (
        (src[0] == "r" and int(src[1:]) >= 36) or (src[0] == "o" and int(src[1:]) >= 29)
    ):
        os.environ["N3_GEOMETRY"] = "1"
    prepare(n, h, src, kind)
    if src.startswith("j"):
        import guarded

        guarded.enable()
        return guarded.balance.find(
            B,
            n,
            kind,
            tuple(ext[:2] + ext[3:]),
            "tip",
            10,
            step=0.00068,
            thin=1,
            sparse=True,
            cycles=23,
        )
    if src.startswith("br") and src[2:].isdigit():
        from bare import attempt

        return attempt(B, n)
    if src.startswith("fi"):
        from scalar_interval import attempt
        from price_scalar import price

        tag, z, m = attempt(B, n)
        if tag == "OK":
            z = z + [price(z)]
        return tag, z, m
    if src.startswith("dc"):
        from direct_scalar import find

        return find(B, n, ext[0], extra=1.04 if int(src[2:]) >= 3 else 1.0)
    if src.startswith("ag"):
        os.environ["N3_GEOMETRY"] = "1"
        from alignment import attempt

        return attempt(B, n, *ext[:3])
    if src.startswith("b") and src[1:].isdigit():
        if int(src[1:]) in PRICE:
            from priced import attempt

            return attempt(B, n, *ext, price=PRICE[int(src[1:])])
        from span import find

        return find(B, n, *ext, step=0.00056 if int(src[1:]) >= 49 else 0.00135)
    if src.startswith("sp"):
        from spectral_search import attempt

        return attempt(B, n, kind, *ext[:4], samples=701 if int(src[2:]) >= 10 else 151)
    if src.startswith("nt"):
        from near import attempt

        return attempt(B, n, kind, *ext[:2])
    if src in MOBILE:
        from mobile import try_at

        return try_at(B, n, ext[0], *MOBILE[src])
    if src in SPREAD:
        from spread import try_price

        price, unit = SPREAD[src]
        return try_price(B, n, ext[0], unit, price)
    if src.startswith("bridge"):
        from gap import attempt

        return attempt(B, n, ext[0], step=GAP[src], threshold=1.0e-13, maxit=20)
    if src == "seed" or src.startswith("caps"):
        from one import One

        v, y = One(n, h).solve(rect, int(src == "seed"))
        if y is None:
            return "no", None, [v]
        z = ["s", n, h, B, integerize(y)]
        return check_tile(z), z, [v]
    if src.startswith("pole"):
        import pole

        g = pole.Limit(n, h, step=0.0025)
        ob = pole.Exchange(g, rect, mid=1)
        v, l, y, j, t = pole.O.search(ob, False, keep=1e10, threshold=5.0e-9, scale=1, tol=0.001)
        z = ["p", n, h, B, integerize(y)]
        return check_tile(z), z, [v, l, j, t]
    if src.startswith("rim"):
        from single import cutattempt, Cut

        b = {25: 9.0, 29: 10.0, 31: 11.0}[n]
        return cutattempt(Cut(n, h, b), B, maxit=18)[:3]
    if src.startswith("s"):
        from lpcut import PrecisionCut, witness

        b = {25: 9, 29: 10, 31: 11, 33: 11, 35: 12, 37: 13, 39: 14, 41: 15}[n]
        return witness(PrecisionCut(n, h, b), B, threshold=1.0e-13)[:3]
    if src == "ope6":
        import ope

        return ope.attempt(B, n, kind, ext[0])
    if src.startswith("o"):
        order = int(src[1:])
        if order in GUARDED_O:
            import guarded

            guarded.enable()
            zone, degree, step, cycles = GUARDED_O[order]
            return guarded.balance.find(
                B, n, kind, (ext[0],), zone, degree, step=step, thin=1, sparse=True, cycles=cycles
            )
        if order in PATCH_O:
            import patchwork

            return patchwork.attempt(B, n, kind, ext[0], None, *PATCH_O[order])
        if order in LENS:
            from lens import seek

            return seek(B, n, kind, ext[0], *LENS[order])
        import opemap

        k = opemap.kinds.index(kind)
        opemap.bounds = {k: ext[0]}
        return opemap.task((B, 10 * n + k))
    i = int(src[1:])
    if i < len(EARLY):
        name, func = EARLY[i].split(".")
        return getattr(importlib.import_module(name), func)((B, n))
    if i in REFINED:
        import refined

        refined.enable()
        zone, degree, step = REFINED[i]
        return refined.balance.find(
            B,
            n,
            kind,
            tuple(ext[:2] + ext[3:]),
            zone,
            degree,
            step=step,
            thin=1,
            sparse=True,
            cycles=21,
        )
    if i in GUARDED:
        import guarded

        if i in (68, 69, 70, 71, 72, 73):
            import midleg as guarded

            guarded.enable(i >= 70)
        else:
            guarded.enable()
        zone, degree, step, cycles = GUARDED[i]
        return guarded.balance.find(
            B,
            n,
            kind,
            tuple(ext[:2] + ext[3:]),
            zone,
            degree,
            step=step,
            thin=1,
            sparse=True,
            cycles=cycles,
        )
    if i in BALANCE:
        import balance

        zone, degree, step = BALANCE[i]
        return balance.find(
            B, n, kind, tuple(ext[:2] + ext[3:]), zone, degree, step=step, thin=1, sparse=True
        )
    if i in JOINT:
        import joint

        return joint.find(B, n, (*ext[:2], *ext[3:]), *JOINT[i])
    if i in PATCH_R:
        import patchwork

        return patchwork.attempt(
            B, n, None, None, tuple(ext[:2]) if kind == "c" else None, *PATCH_R[i]
        )
    if i in FOCUS:
        import focus

        focus.zone, focus.deg, focus.resolution, focus.loops = FOCUS[i]
        return focus.try_one((B, n))
    if i in TRAIL:
        import trail

        if kind == "c":
            os.environ["N3_SECTOR"] = ",".join(map(str, ext[:2]))
        trail.where, trail.degree, trail.st, trail.cycles, trail.late = TRAIL[i]
        return trail.go((B, n))
    if i in HIGH:
        import highmap as hm

        hm.where, hm.degree, hm.st, hm.cycles, hm.depth, hm.amt, hm.lo, hm.hi = HIGH[i]
        return hm.task((B, n))
    raise ValueError(src)


if __name__ == "__main__":
    data, index, *out = sys.argv[1:]
    i = int(index)
    src = next(
        s
        for f, k, s, m in map(
            json.loads, (root / "output" / "provenance.jsonl").read_text().splitlines()
        )
        if (f, k) == (data, i)
    )
    r = json.loads((root / (data + ".jsonl")).read_text().splitlines()[i - 1])
    print(data, i, src, r[:4], flush=True)
    tag, z, info = search(r, src)
    print(tag, info, "bitwise equality", z == r, flush=True)
    if out and tag == "OK":
        with open(out[0], "x") as f:
            print(json.dumps(z), file=f)
