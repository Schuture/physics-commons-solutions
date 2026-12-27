"""Exact checks for moments of primary OPE weight in a finite interval."""

from pathlib import Path
from multiprocessing import get_context
import time
import sys
import numpy as np
import verify as V
import weights as W
from domains import UNIT, even_bounds, check_line, tail, tails_ok, project
from radial import require
from light import test, conv_even, id_poly


KINDS = ("wl", "wh", "dl", "dh", "pl", "ph")


def polynomial(kind, begin, end, bound, m, shift):
    """Numerator to subtract from the action on z = D - shift."""
    a, b, c = (x - shift * UNIT for x in (begin, end, bound))
    sign = 1 if kind[1] == "h" else -1
    if kind[0] == "w":
        result = [UNIT]
    else:
        result = [-c, UNIT]
        if kind[0] == "p":
            result = np.convolve(np.convolve(np.array(result, object), [-a, UNIT]), [b, -UNIT])
    return np.asarray(result, object) * (sign * m)


def window_sign(X, den, box, N, shift, begin, end, offset):
    """Use D=shift+z. Check the action on the two exterior sets and
    after subtracting offset on the window, all endpoints included.
    """
    a = begin - shift * UNIT
    b = end - shift * UNIT
    bounds = even_bounds(X, box, True)
    if not check_line(W.chart(bounds, 0, a, UNIT)):
        return False
    if not check_line(W.affine(bounds, b, UNIT, UNIT)):
        return False
    modified = X.copy()
    q = np.convolve(W.shift(den, shift), offset)
    require(modified.shape[1] >= len(q))
    modified[0, : len(q), 0] -= q * W.transform(N)[1]
    return check_line(W.chart(even_bounds(modified, box, True), a, b, UNIT))


def check(r, sub=10):
    kind, n, h, box, y, spin, left, right, bound, m = r
    require(kind in KINDS)
    require(all(type(v) is int for v in (spin, left, right, bound, m)))
    require(0 <= spin < h - 1 and spin % 2 == 0)
    base = max(3, spin + 1)
    require(base * UNIT <= left < right < h * UNIT and bound > 0 and m > 0)
    N, H, B, F = V.unpack(["s", n, h, box, y])
    off = polynomial(kind, left, right, bound, m, base)
    I = id_poly(F)
    if kind[0] == "w":
        direction = 1 if kind == "wh" else -1
        a = m * bound * direction * (2**N) * W.transform(N)[1]
        I[0, 0, 0] += 6336 * a
        I[1, 0, 0] -= 4480 * a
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
            if l == spin:
                return window_sign(X, block[1], b, N, base, left, right, off)
            return check_line(even_bounds(X, b, True))

        if not V.by_parts(ok, domain, sub):
            return "spin " + str(l)
    return "OK"


def worker(item):
    i, r = item
    tag = check(r)
    require(tag == "OK", f"weight record {i} failed at {tag}")
    return 1


def coverage(rows, targets, box):
    require(rows and targets)
    for kind, spin, left, right, bound in targets:
        require(kind in KINDS)
        require(all(type(v) is int for v in (spin, left, right, bound)))
        require(spin >= 0 and spin % 2 == 0 and max(3, spin + 1) * UNIT <= left < right and bound > 0)
        boxes = [
            B
            for k, n, h, B, y, j, a, b, c, m in rows
            if k == kind
            and spin == j
            and (
                (k == "wh" and a <= left and b >= right and c <= bound)
                or (k == "wl" and a >= left and b <= right and c >= bound)
                or (
                    k[0] in ("p", "d")
                    and a == left
                    and b == right
                    and (c <= bound if k[1] == "h" else c >= bound)
                )
            )
        ]
        require(V.covered(box, boxes, True), "missing primary weight bound")


def run(jobs):
    require(1 <= jobs <= 8)
    start = time.time()
    path = Path(__file__).resolve().parent
    data = V.load_data(path / "spectral.jsonl")
    bounds = V.load_data(path / "spectral_targets.jsonl")
    coverage(data, bounds, V.TARGET[2:])
    for r in data:
        V.unpack(["s", *r[1:5]])
    V.preload([("s", r[1], r[2]) for r in data], jobs=jobs)
    with get_context("fork").Pool(jobs) as pool:
        require(sum(pool.map(worker, enumerate(data, 1))) == len(data))
    print("primary spectral weights and moments", bounds, flush=True)
    print(
        "PASS",
        len(data),
        "primary weight and moment records in %.1f s" % (time.time() - start),
        flush=True,
    )


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
