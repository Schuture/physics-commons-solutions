#!/usr/bin/env python3
"""Cross-reference the statement and displayed bounds with the verified targets.

This script does not test a single functional. verify.py is the proof checker.
Uses exact fractions for all decimal strings and the derived inequalities.
"""

from fractions import Fraction as Q
from geometry import constants, rows, ensure, root, UNIT
import json
import re

notes = (root / "NOTES.md").read_text()


def table(name):
    start = "<!-- " + name + "-summary -->"
    stop = "<!-- " + name + "-summary-end -->"
    body = notes.split(start, 1)[1].split(stop, 1)[0]
    for line in body.splitlines():
        if line.startswith("|"):
            pieces = [s.strip().replace("$", "") for s in line[1:-1].split("|")]
            if re.match(r"^(\[|[0-9])", pieces[0]) or (
                name == "polish" and pieces[0] != "expression" and not pieces[0].startswith("-")
            ):
                yield pieces


def scale(t):
    u = Q(t) * UNIT
    ensure(u.denominator == 1)
    return int(u)


def pair(s):
    ensure(s[0] == "[" and s[-1] == "]")
    return list(map(scale, s[1:-1].split(",")))


def line(s):
    if "+" not in s:
        return [scale(s), 0]
    m, b = s.split("+")
    ensure(m in ("s", "2s"))
    return [scale(b), 100 if m == "s" else 200]


def intervals():
    for k, src in [("bands", "extension"), ("strength", "strength")]:
        goal = rows(k)
        actual = [[scale(s), scale(g)] + list(map(int, ext)) for s, g, *ext in table(src)]
        ensure(actual == [r[: len(actual[0])] for r in goal], k)
        print(k, len(goal))
    for a, b, c in rows("bands") + rows("strength"):
        ensure(c >= 1 and b > 3 * UNIT)
    allbands = [pair(s) + line(a) + line(b) + [int(c)] for s, a, b, c in table("interior")]
    ensure(allbands == rows("windows"))
    print("spin-two interior intervals", len(allbands))
    both = []
    for s, l, h, *values in table("solo"):
        both.append(
            (["f"] if values else ["s"])
            + pair(s)
            + [scale(l), scale(h), scale(values[0]) if values else 0]
        )
    ensure(sorted(both) == sorted(rows("solo_targets")))
    print("single-correlator targets", len(both))


def stress():
    data = rows("stress_targets")
    count = 0
    for d, *values in table("stress"):
        for k, b in zip(("tl", "th", "cl", "ch"), values, strict=True):
            if b == "–":
                continue
            a = 1 if k in ("tl", "ch") else -1
            t = 1 if k in ("th", "ch") else -1
            ensure(
                any(
                    K == k and a * (scale(d) - D) >= 0 and t * (scale(b) - B) >= 0 for K, D, B in data
                ),
                k,
                d,
                b,
            )
            count += 1
    print("stress inequalities", count)
    A = Q(1412570, 518154)
    target, _ = constants()
    ensure(A < Q(target[4], target[3]))
    n = 0
    for d, b, x, y, z in table("angle"):
        t = max(Q(f, UNIT) for k, w, f in data if k == "tl" and w <= scale(d))
        ensure(
            any(
                lo == 0 and h >= scale(d) and bound <= scale(b)
                for lo, h, bound in rows("angle_targets")
            )
        )
        b, x, y, z = map(Q, (b, x, y, z))
        ensure(A * A * t > b and min(x, y, z) > 0)
        ensure(A * t > x and (A * t - x) ** 2 > b * t)
        ensure(A * A * t + b > y and (A * A * t + b - y) ** 2 > 4 * A * A * t * b)
        ensure(z * z < 1 - b / (A * A * t))
        n += 1
    ensure(n > 0)
    print("coupling vector inequalities", 4 * n)


def spectral():
    data = rows("spectral_targets")
    number = 0
    for j, l, h, *values in table("spectral"):
        k = "w" if len(values) == 2 else {"1": "d", "P": "p"}[values.pop(0)]
        for side, b in zip("lh", values, strict=True):
            if b == "–":
                continue
            s = 1 if side == "l" else -1
            ensure(
                any(
                    K == k + side
                    and J == int(j)
                    and s * (B - scale(b)) >= 0
                    and (
                        (L, H) == (scale(l), scale(h))
                        or (k == "w" and s * (L - scale(l)) >= 0 and s * (H - scale(h)) <= 0)
                    )
                    for K, J, L, H, B in data
                ),
                k,
                side,
                j,
                l,
                h,
                b,
            )
            number += 1
    print("primary spectrum inequalities", number)


def support():
    data = json.loads((root / "polish.json").read_text())
    expressions = {
        "L": [0, 0, 1, 0, 0],
        "r": [0, 0, 0, 1, 0],
        "V": [0, 0, 0, 0, 1],
        "L+2s": [2, 0, 1, 0, 0],
        "r-12s": [-12, 0, 0, 1, 0],
        "V-10s": [-10, 0, 0, 0, 1],
        "20L+28s+e": [28, 1, 20, 0, 0],
        "10r-90s-e": [-90, -1, 0, 10, 0],
        "10V-87s+3e": [-87, 3, 0, 0, 10],
    }
    check = []
    bounds = {}
    for k, lo, hi in table("polish"):
        v = expressions[k]
        a, b = Q(lo), Q(hi)
        check.append([a * 10**10] + [-x * 10**10 for x in v])
        check.append([-b * 10**10] + [x * 10**10 for x in v])
        bounds[k] = [a, b]
    ensure(check == data["planes"])
    print("joint inequalities", len(check))
    result = json.loads((root / "result.json").read_text())
    vals = list(map(Q, re.findall(r"[0-9]+\.[0-9]+", result["statement"])))
    t, ope = constants()
    ensure(vals == [Q(q, UNIT) for q in t] + bounds["L"] + bounds["V"] + bounds["r"])
    ensure(t[3] - t[2] < 1000 and t[5] - t[4] < 10000)
    for k, y in [("L", "x"), ("r", "r")]:
        ensure(Q(ope[y + "l"], 10**6) < bounds[k][0] < bounds[k][1] < Q(ope[y + "h"], 10**6))
    print("result.json matches the target rectangle, OPE bounds and ratio")
    print("exact widths", Q(t[3] - t[2], UNIT), Q(t[5] - t[4], UNIT))


if __name__ == "__main__":
    intervals()
    stress()
    spectral()
    support()
    print("PASS comparisons with displayed numbers only")


def check_shape():
    from geometry import covered, number

    (x0, x1, a, b, c, d), _ = constants()
    boxes = [row[3] for row in rows("certificates")]
    strips = []
    prev = c
    for segment, left, right in table("shape"):
        y, z = pair(segment)
        u, v = scale(left), scale(right)
        ensure(y == prev and y < z and a <= u < v <= b)
        covered((x0, u, y, z), boxes)
        covered((v, x1, y, z), boxes)
        prev = z
        strips.append((u, v, y, z))
    ensure(prev == d)
    area = sum((v - u) * (z - y) for u, v, y, z in strips)
    ensure(area == 5910000 and number(area, UNIT**2) in notes)
    print("Closed strip checks", len(strips), "area bound", number(area, UNIT**2))
    for slope, lo, hi in [(1, 89443000, 89452400), (2, 37628300, 37637500)]:
        ensure(min(y - slope * v for u, v, y, z in strips) == lo)
        ensure(max(z - slope * u for u, v, y, z in strips) == hi)
        expr = "e-s" if slope == 1 else "e-2s"
        ensure(f"{number(lo)}<{expr}<{number(hi)}" in notes)
        print(number(lo), "<", expr, "<", number(hi))


if __name__ == "__main__":
    check_shape()
    print("PASS dimension strip implications")
