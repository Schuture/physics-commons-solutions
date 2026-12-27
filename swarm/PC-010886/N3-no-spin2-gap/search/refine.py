"""Refine a list of outstanding rectangles using the dense subsolver."""

import driver as D, oracle as O, dense, sys, traceback, time
from driver import sizes
from regions import *
from seed import check_tile, integerize
from functools import lru_cache

O.qp = dense.solve


@lru_cache(8)
def gr(n, h, B, st):
    return O.Template(n, h, B=B, step=st)


def solve(box, n, B=None, st=0.0015, mid=0, tol=0.0005, parts=None):
    H = sizes[n]
    if B is None:
        B = max(3.5, 0.5 * n - 1)
    g = gr(n, H, B, st) if parts is None else O.Template(n, H, B=B, step=st, parts=parts)
    rect = [x / UNIT for x in box]
    ob = O.Exchange(g, rect, mid=mid)
    val, lo, y, j, dt = O.search(ob, False, keep=1.0e14, threshold=3e-11, maxit=16, scale=1, tol=tol)
    tag = "no"
    rec = None
    t = time.time()
    if lo > 1e-12 and val > 1e-12:
        rec = ["m", n, H, box, integerize(y)]
        tag = check_tile(rec, sub=7)
    return tag, rec, [val, lo, j, round(dt, 2), round(time.time() - t, 2)]


def work(task):
    box, n = task
    try:
        return solve(box, n)
    except Exception:
        return "error", None, [traceback.format_exc()]


def child(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 5) / UNIT
    if w < 0.0008 and n < 17:
        return [(B, 17)]
    if w < 0.0001:
        return []
    return [(b, n) for b in D.splitbox(B)]


def main():
    folder, cores, input_file = sys.argv[1:4]
    init = json.load(open(input_file))
    D.run(folder, int(cores), init, child, ns=sorted(set(n for _, n in init)), func=work)


if __name__ == "__main__":
    main()
