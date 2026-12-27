"""Exact checks of single-correlator spin-two weight near conservation."""

from fractions import Fraction
from pathlib import Path
from multiprocessing import get_context
import time
import sys
import verify as V
import weights as W
from domains import UNIT, check_line, even_bounds, project, tail, tails_ok
from radial import require
from light import test, conv_even, id_poly


def near_sign(X, den, box, N, width, direction, mult):
    """Test A(D)>=direction*mult on [3,3+width] and A>=0 above.
    X is a cleared numerator in the coordinate z=D-3.
    """
    a = Fraction(width, UNIT)
    p, q = a.numerator, a.denominator
    Z = even_bounds(X, box, True)
    if not check_line(W.affine(Z, p, q, q)):
        return False
    G = X.copy()
    G[0, : len(den), 0] -= W.shift(den, 3) * (direction * mult * W.transform(N)[1])
    Y = even_bounds(G, box, True)
    return check_line(W.chart(Y, 0, p, q))


def check(r, sub=10):
    kind, n, h, box, y, width, bound, m = r
    require(kind in ("tl", "th", "cl", "ch"))
    require(all(type(v) is int for v in (width, bound, m)))
    require(0 <= width <= UNIT and bound > 0 and m > 0)
    require(width > 0 or kind in ("th", "cl"))
    N, H, B, F = V.unpack(["s", n, h, box, y])
    require(H >= 6)
    # direction=+1 gives an upper bound, direction=-1 a lower bound.
    direction = 1 if kind in ("th", "cl") else -1
    ward = kind.startswith("c")
    if ward:
        require(N >= 3)
    I = id_poly(F)
    # (4*r_*)^3 = 6336-4480*sqrt(2)
    q = m * (bound if ward else UNIT)
    a = m * (UNIT if ward else bound) * direction * (2**N) * W.transform(N)[1]
    power = 2 if ward else 0
    I[0, power, 0] += 6336 * a
    I[1, power, 0] -= 4480 * a
    if not test(I, B, I.shape[-1]):
        return "identity"
    T = tail(N, H, F)
    domain = B[:2] + (0, 0)
    if not V.by_parts(lambda b: tails_ok(T, b, True), domain, sub):
        return "tail"
    U = conv_even(project(V.tab(N, H, 0, False, True), F, False))
    if not test(U, B, U.shape[-1]):
        return "epsilon"
    for l in range(0, H - 1, 2):
        block = V.tab(N, H, l, False)
        X = project(block, F, False)

        def ok(b):
            if l == 2:
                return near_sign(X, block[1], b, N, width, direction, q)
            return check_line(even_bounds(X, b, True))

        if not V.by_parts(ok, domain, sub):
            return "spin " + str(l)
    return "OK"


def worker(item):
    i, r = item
    tag = check(r)
    require(tag == "OK", f"spin-two record {i} failed at {tag}")
    return 1


def coverage(rows, targets, box):
    require(rows and targets)
    for kind, width, bound in targets:
        require(kind in ("tl", "th", "cl", "ch"))
        require(all(type(v) is int for v in (width, bound)))
        require(0 <= width <= UNIT and bound > 0)
        # An upper bound on T covers smaller widths. For a given b,
        # the Ward comparison is against s^2/b, hence the reversed sense.
        ok = [
            B
            for k, n, h, B, y, w, c, m in rows
            if k == kind
            and (w >= width if k in ("th", "cl") else w <= width)
            and (c <= bound if k.endswith("h") else c >= bound)
        ]
        require(V.covered(box, ok, True), "missing spin-two bound")


def run(jobs):
    require(1 <= jobs <= 8)
    start = time.time()
    path = Path(__file__).resolve().parent
    data = V.load_data(path / "stress.jsonl")
    bounds = V.load_data(path / "stress_targets.jsonl")
    coverage(data, bounds, V.TARGET[2:])
    for r in data:
        V.unpack(["s", *r[1:5]])
    V.preload([("s", r[1], r[2]) for r in data], jobs=jobs)
    with get_context("fork").Pool(jobs) as pool:
        require(sum(pool.map(worker, enumerate(data, 1))) == len(data))
    print("spin-two weights near conservation", bounds, flush=True)
    print(
        "PASS", len(data), "near-conservation records in %.1f s" % (time.time() - start), flush=True
    )


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
