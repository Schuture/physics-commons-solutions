#!/usr/bin/env python3
"""Second geometry check. Standard library only, independent of verify.covered.

This does not certify the functionals. Run verify.py for that. Sweep in the
epsilon direction, calculate the exact complement in each horizontal strip
and check all of its projections. Run from any directory.
"""

import ast
import json
from collections import Counter
from decimal import Decimal
from pathlib import Path

root = Path(__file__).resolve().parent
UNIT = 10**8


def ensure(boolean, *message):
    if not boolean:
        raise ValueError(message)


def constants():
    module = ast.parse((root / "verify.py").read_text())
    result = {}
    for node in module.body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id in {"TARGET", "OPE"}:
                    result[target.id] = ast.literal_eval(node.value)
    return result["TARGET"], result["OPE"]


def rows(name):
    with (root / (name + ".jsonl")).open() as stream:
        return [json.loads(line) for line in stream if line.strip()]


def number(x, divisor=UNIT):
    return format((Decimal(x) / divisor).normalize(), "f")


def segments(x0, x1, intervals):
    """Gaps between consecutive closed intervals, giving open gaps at joins."""
    end = x0
    for a, b in sorted(intervals):
        if a > end:
            yield (end, min(a, x1))
        end = max(end, b)
        if end >= x1:
            return
    yield (end, x1)


def holes(box, rectangles):
    """Report closures of gaps in nondegenerate horizontal strips.

    The input rectangles and target are closed. If every positive-height
    strip is covered in its interior, its closure is covered by the same
    finite list. For a horizontal segment we check the strip at the segment.
    """
    a, b, c, d = box
    ensure(a < b and c <= d, "target", box)
    records = [(u, v, y, z) for u, v, y, z in rectangles if v > a and u < b and z >= c and y <= d]
    ends = sorted({c, d} | {t for r in records for t in r[2:] if c < t < d})
    for lo, hi in zip(ends, ends[1:]) if c != d else [(c, d)]:
        spans = ((x0, x1) for x0, x1, y0, y1 in records if y0 <= lo and y1 >= hi)
        for s, t in segments(a, b, spans):
            yield s, t, lo, hi


def covered(target, boxes):
    gap = next(holes(target, boxes), None)
    ensure(gap is None, "uncovered", gap, "in", target)


def scan():
    (x0, x1, a, b, c, d), ope = constants()
    main, extra = rows("certificates"), rows("ope")
    island = (a, b, c, d)
    for kind, n, h, box, weights, *data in main + extra:
        ensure(all(type(t) is int for t in [n, h, *box, *weights, *data]))
        left, right, low, high = box
        ensure(UNIT // 2 <= left < right < 3 * UNIT and UNIT // 2 <= low < high <= 3 * UNIT)
        if kind != "s":
            ensure(low > right)
    covered((x0, x1, 3 * UNIT, 3 * UNIT), [r[3] for r in main if r[0] == "s"])
    gaps = list(holes((x0, x1, UNIT // 2, 3 * UNIT), [r[3] for r in main]))
    # A gap reaching an edge could contain that edge. All internal edges of
    # a gap in the interior of a horizontal strip are covered at their x
    # endpoints. Check the four desired boundaries explicitly as well.
    for x, t, y, z in gaps:
        ensure(a <= x < t <= b and c <= y < z <= d, "projection", x, t, y, z)
    for target in (
        (x0, a, UNIT // 2, 3 * UNIT),
        (b, x1, UNIT // 2, 3 * UNIT),
        (a, b, c, c),
        (a, b, d, d),
    ):
        covered(target, [r[3] for r in main])
    print("Dimension records", len(main), sorted(Counter(r[0] for r in main).items()))
    print("Uncovered open strip pieces", len(gaps))
    if gaps:
        hull = [fn(g[i] for g in gaps) for i, fn in enumerate((min, max, min, max))]
        print("Smallest bounding rectangle of the complement, endpoints", *map(number, hull))
    print("Closed exterior verified for strict widths", number(b - a), number(d - c))

    def check_ope(target, kind, bound):
        direction = 1 if kind in ("xl", "rl") else -1
        available = [r[3] for r in extra if r[0] == kind and direction * (r[5] - bound) >= 0]
        covered(target, available)

    uses = 0
    for kind, n, h, box, w, *data in main:
        if kind in ("c", "v"):
            check_ope(box, "rl", data[0])
            check_ope(box, "rh", data[1])
            uses += 2
        if kind == "v":
            check_ope(box, "xl", data[3])
            check_ope(box, "xh", data[4])
            uses += 2
    for side, bound in ope.items():
        check_ope(island, side, bound)
    print("OPE records", len(extra), "conditional coverage checks", uses)
    for key in ("xl", "xh", "rl", "rh"):
        print(key, number(ope[key], 10**6))
    print("eee endpoints", *(number(ope["x" + k] * ope["r" + k], 10**12) for k in ("l", "h")))
    for table in ("bands", "strength"):
        current = x1
        bridges = rows("extension")
        for end, gap, cost in rows(table):
            covered((current, end, UNIT // 2, 3 * UNIT), [r[3] for r in bridges if r[5] <= gap])
            current = end
        print(table, "reach ignoring costs", number(current), "(costs checked in extension.py)")
    stress = rows("stress")
    bounds = rows("stress_targets")
    for kind, width, bound in bounds:
        dw = 1 if kind in ("th", "cl") else -1
        db = 1 if kind in ("tl", "cl") else -1
        subset = [
            r[3]
            for r in stress
            if r[0] == kind and dw * (r[5] - width) >= 0 and db * (r[6] - bound) >= 0
        ]
        covered(island, subset)
    print("Near-conservation targets", len(bounds))
    population = rows("intervals")
    for u, v, a, m, b, n, cost in rows("windows"):
        # Clip horizontal projections using exact fractions, without the
        # inward integer rounding used by intervals.usable.
        from fractions import Fraction

        support = []
        for _, _, _, (s, t, y, z), _, lo, hi in population:
            if (not m and a > lo) or (not n and b < hi):
                continue
            if m:
                t = min(t, Fraction(100 * (lo - a), m))
            if n:
                s = max(s, Fraction(100 * (hi - b), n))
            if s < t:
                support.append((s, t, y, z))
        covered((u, v, UNIT // 2, 3 * UNIT), support)
    print("Interior windows", len(rows("windows")), "(costs checked in intervals.py)")
    measures = rows("spectral")
    bounds = rows("spectral_targets")
    for kind, spin, left, right, bound in bounds:
        sign = 1 if kind[1] == "l" else -1
        subset = [
            r[3]
            for r in measures
            if r[0] == kind
            and r[5] == spin
            and (kind[0] == "w" or (r[6], r[7]) == (left, right))
            and sign * (r[6] - left) >= 0
            and sign * (right - r[7]) >= 0
            and sign * (r[8] - bound) >= 0
        ]
        covered(island, subset)
    print("Primary weight and moment bounds", len(bounds))
    atlas = json.loads((root / "polish.json").read_text())
    cells = [r[0] for r in atlas["cells"]]
    covered(island, [r[3] for r in main] + cells)
    supports = extra + rows("supplement")
    S, T, U, V = atlas["reference"][:4]
    for i in atlas["supports"]:
        l, h, j, k = supports[i - 1][3]
        ensure(l <= S < T <= h and j <= U < V <= k)
    for l, h, j, k in cells:
        ensure(S <= l < h <= T and U <= j < k <= V)
    print("Joint couplings", len(cells), "cells,", len(atlas["planes"]), "bounds")
    alignment = rows("angle")
    for lo, hi, q in rows("angle_targets"):
        covered(island, [z[3] for z in alignment if z[5] <= lo and z[6] >= hi and z[7] <= q])
    print("Stress direction", len(rows("angle_targets")), "bounds")
    direct = rows("solo")
    for label, start, end, lo, hi, val in rows("solo_targets"):
        both = [
            r[3][:2]
            for r in direct
            if r[0] == "f" and r[3][2] >= lo and r[3][3] <= hi and r[5] >= val
        ]
        for a, b in [(UNIT // 2, lo), (hi, 3 * UNIT)]:
            use = [r[3] for r in direct if r[0] == label == "s" and r[3][2] <= a and r[3][3] >= b]
            covered((start, end, a, b), use + [[s, t, a, b] for s, t in both])
    print("Single-correlator intervals", len(rows("solo_targets")))
    print("PASS geometry only")


if __name__ == "__main__":
    scan()
