"""Assemble exact covers from passing records, find holes for further search."""

from pathlib import Path
import sys, json
from collections import Counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify import UNIT, covered, check_regions, load_data
from itertools import groupby


def ints(*args):
    return [round(v * UNIT) for v in args]


def rects(start, end, ls, rs, le, re):
    return [
        [start, ls, UNIT // 2, 3 * UNIT],
        [rs, end, UNIT // 2, 3 * UNIT],
        [ls, rs, UNIT // 2, le],
        [ls, rs, re, 3 * UNIT],
    ]


def read(fns):
    return [r for f in fns for r in load_data(f)]


def save(path, R):
    with open(path, "w") as f:
        for r in R:
            print(json.dumps(r, separators=(",", ":")), file=f)


def reduce(R):
    # Greedily drop records covered by cheaper or larger records.
    cost = lambda r: (r[0] != "s", r[1], r[2], -(r[3][1] - r[3][0]) * (r[3][3] - r[3][2]))
    R = sorted(R, key=cost)
    out = []
    for i in reversed(range(len(R))):
        B = R[i][3]
        if not covered(B, [a[3] for a in R[:i] + out if a[0] == "s" or R[i][0] != "s"]):
            out.append(R[i])
    return list(reversed(out))


def holes(T, boxes):
    a, b, c, d = T
    xs = sorted({a, b} | {x for B in boxes for x in B[:2] if a < x < b})
    out = []
    for s, t in zip(xs, xs[1:]):
        end = c
        for h, k in sorted((e, f) for r, u, e, f in boxes if r <= s and t <= u and c < f and e < d):
            if h > end:
                out.append([s, t, end, h])
            end = max(end, k)
            if end >= d:
                break
        if end < d:
            out.append([s, t, end, d])
    rem = []
    for e, g in groupby(sorted(out, key=lambda r: r[2:]), key=lambda r: r[2:]):
        for s, t, h, k in g:
            if rem and rem[-1][1:] == [s, h, k]:
                rem[-1][1] = t
            else:
                rem.append([s, t, h, k])
    return rem


def gaps(target, R):
    boxes = [r[3] for r in R]
    return [b for rect in rects(*target) for b in holes(rect, boxes)]


goal = ints(0.5, 0.55, 0.510, 0.530, 1.3, 1.49)
if __name__ == "__main__":
    R = read(sys.argv[1:])
    print(len(R), Counter((r[0], r[1]) for r in R))
    R = reduce(R)
    print(len(R), Counter((r[0], r[1]) for r in R))
    latest = gaps(goal, R)
    for h in latest:
        print([u / UNIT for u in h])
    print(len(latest), "gaps")
