"""Independent check of the supplementary statement on an even spin-two interval.
The no-gap enclosure in verify.py does not use any of these records.
"""

import sys
import time
from fractions import Fraction
from pathlib import Path
from multiprocessing import get_context
import verify as V
import weights as W
from domains import UNIT, leg_axes, leg_bounds, project
from radial import require
import numpy as np


def split_penalty(X, identity, D, left, right, gap, depth=9):
    """Prove A(s,3+z) >= -C I(s) z(gap-z) for 0 <= z <= gap.
    X is the numerator at 3+z. D is the exact unshifted denominator.
    Both A and I use the weight denominator of weights.transform.
    """
    S = leg_axes([left, right, 0, 0])[0]
    # Only the two distinct s corners are needed.
    R = leg_bounds(X, S)[0][::2]
    lower = leg_bounds(identity, S)[0][::2]
    p, q = gap.numerator, gap.denominator
    den = W.shift(D, 3)
    u = W.chart(R, 0, p, q)
    n = u.shape[-1]
    if (lower > 0).all() and (u[:, [0, -1]] >= 0).all():
        # q z(gap-z) Z(3+z) with a nonnegative denominator cleared.
        poly = np.zeros(n, object)
        require(len(den) + 2 <= n)
        poly[1 : len(den) + 1] = den * p
        poly[2 : len(den) + 2] -= den * q
        v = W.chart(poly, 0, p, q)
        require(v[0] == v[-1] == 0 and (v[1:-1] > 0).all())
        # q*u + C*lower*v >= 0. R and lower have identical positive scales.
        return max(1, int(np.max(-((u[:, 1:-1] * q) // (lower * v[1:-1])))))
    require(depth > 0 and right - left > 1, "penalty could not be proved")
    mid = (left + right) // 2
    return max(
        split_penalty(X, identity, D, a, b, gap, depth - 1) for a, b in [(left, mid), (mid, right)]
    )


def penalty(r):
    _, N, H, box, y, g = r
    require(N >= 3 and g > 3 * UNIT)
    F = W.action(N, y, True)
    table = V.tab(N, H, 2, False)
    X = project(table, F, False)
    a = F[0][0]
    I = np.stack([a, np.zeros_like(a)])[:, None, :]
    return split_penalty(X, I, table[1], *box[:2], Fraction(g - 3 * UNIT, UNIT))


def check(r):
    kind, n, h, box, y, g = r
    require(kind == "g" and box[2:] == [UNIT // 2, 3 * UNIT])
    require(V.check_tile(["s", n, h, box, y], spin2=g) == "OK", "gap tile")
    return penalty(r)


def coverage(rows, bounds, start, factors):
    left = start
    for right, g, cost in bounds:
        require(all(type(x) is int for x in (right, g, cost)))
        require(left < right < 3 * UNIT and g > 3 * UNIT and cost > 0)
        boxes = [r[3] for r, c in zip(rows, factors) if r[5] <= g and c <= cost]
        require(V.covered([left, right, UNIT // 2, 3 * UNIT], boxes, True), "gap band")
        left = right
    return left


def run(jobs):
    start = time.time()
    path = Path(__file__).resolve().parent
    rows = V.load_data(path / "extension.jsonl")
    bands = V.load_data(path / "bands.jsonl")
    strength = V.load_data(path / "strength.jsonl")
    require(rows and bands and strength and 1 <= jobs <= 8)
    for r in rows:
        require(len(r) == 6 and type(r[1]) is int and 3 <= r[1] <= 55)
        W.transform(r[1])
    V.preload([("s", r[1], r[2]) for r in rows], jobs=jobs)
    with get_context("fork").Pool(jobs) as pool:
        values = pool.map(check, rows, chunksize=1)
    end = coverage(rows, bands, V.TARGET[1], values)
    coverage(rows, strength, V.TARGET[1], values)
    print("additional bands", bands)
    print("stronger weight bounds", strength)
    print(
        "PASS wider-window supplement to",
        end,
        "with",
        len(rows),
        "tiles in %.1f s" % (time.time() - start),
        flush=True,
    )


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
