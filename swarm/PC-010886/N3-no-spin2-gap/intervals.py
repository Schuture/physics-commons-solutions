"""Optional spin-two weight certificates with both ends strictly above three.
No cap on the number of operators on either side of the indicated interval.
"""

from multiprocessing import get_context
from pathlib import Path
import sys
import time
import verify as V
import numpy as np
from domains import UNIT, leg_axes, leg_bounds, project, check_line
from radial import require
import weights as W


def lower(X, I, Z, a, b, s, t, depth=10):
    """On s..t, A(D)>=0 below a and A(D)>=-C*I*(D-a)*(b-D) on a..b.

    X/Z is the grouped action in the positive variable z=D-3 before
    accounting for external dependence. Here I and X/Z use the same
    normalization. Use integer units for the endpoints of z.
    """
    axis = leg_axes((s, t, 0, 0))[0]
    P = leg_bounds(X, axis)[0][::2]
    Q = leg_bounds(I, axis)[0][::2]
    # Closed lower interval, including the conserved endpoint.
    if (Q > 0).all() and check_line(W.chart(P, 0, a, UNIT)[:, None, :]):
        M = W.chart(P, a, b, UNIT)
        if (M[:, [0, -1]] >= 0).all():
            n = M.shape[-1]
            require(n >= len(Z) + 2)
            # (UNIT*z-a)(b-UNIT*z) * Z
            penalty = np.zeros(n, object)
            penalty[: len(Z)] -= a * b * Z
            penalty[1 : len(Z) + 1] += (a + b) * UNIT * Z
            penalty[2 : len(Z) + 2] -= UNIT**2 * Z
            B = W.chart(penalty, a, b, UNIT)
            require(B[0] == 0 and B[-1] == 0 and (B[1:-1] > 0).all())
            cost = -((M[:, 1:-1] * UNIT**2) // (Q * B[1:-1]))
            return max(1, int(cost.max()))
    require(depth > 0 and t - s > 1, "lower spin-two interval")
    u = (s + t) // 2
    return max(lower(X, I, Z, a, b, h, k, depth - 1) for h, k in ((s, u), (u, t)))


def check(r):
    kind, n, h, box, y, left, right = r
    require(kind == "b" and box[2:] == [UNIT // 2, 3 * UNIT])
    require(type(left) is int and type(right) is int and 3 * UNIT < left < right)
    require(V.check_tile(["s", n, h, box, y], spin2=right) == "OK", "upper spin-two interval")
    F = W.action(n, y, True)
    p = V.tab(n, h, 2, False)
    X = project(p, F, False)
    Z = W.shift(p[1], 3)
    A = F[0][0]
    I = np.stack([A, np.zeros_like(A)])[:, None, :]
    return lower(X, I, Z, left - 3 * UNIT, right - 3 * UNIT, *box[:2])


def usable(r, target):
    """The record interval must be contained in the requested interval.
    Round the left abscissa up, right abscissa down, on the verifier grid.
    """
    start, end, a, m, b, n, *extra = target
    s, t, e, f = r[3]
    lo, hi = r[5:]
    s = max(s, start)
    t = min(t, end)
    if n:
        s = max(s, -((100 * (b - hi)) // n))
    elif b < hi:
        return None
    if m:
        t = min(t, (100 * (lo - a)) // m)
    elif lo < a:
        return None
    if s >= t:
        return None
    require(100 * a + m * t <= 100 * lo and 100 * b + n * s >= 100 * hi)
    return [s, t, e, f]


def coverage(data, cost, targets):
    require(len(cost) == len(data))
    for target in targets:
        start, end, a, m, b, n, c = target
        require(all(type(x) is int for x in target))
        require(UNIT // 2 <= start < end < 3 * UNIT and m >= 0 and n >= 0 and c >= 1)
        for x in (start, end):
            require(300 * UNIT < 100 * a + m * x < 100 * b + n * x)
        use = [z for r, h in zip(data, cost) if h <= c and (z := usable(r, target))]
        require(V.covered([start, end, UNIT // 2, 3 * UNIT], use, True), "missing spin-two interval")


def run(jobs):
    t = time.time()
    p = Path(__file__).resolve().parent
    data = V.load_data(p / "intervals.jsonl")
    targets = V.load_data(p / "windows.jsonl")
    require(data and targets and 1 <= jobs <= 8)
    for k, n, h, *x in data:
        require(type(n) is int and 3 <= n <= 55 and n % 2 == 1)
        W.transform(n)
    V.preload([("s", r[1], r[2]) for r in data], jobs=jobs)
    with get_context("fork").Pool(jobs) as pool:
        cost = pool.map(check, data, chunksize=1)
    coverage(data, cost, targets)
    print("population windows", targets)
    print("PASS spin-two intervals", len(data), "tiles in %.1f s" % (time.time() - t), flush=True)


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
