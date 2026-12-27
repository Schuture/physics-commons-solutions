"""Exact mixed checks of weight perpendicular to the stress Ward ratio."""

from pathlib import Path
from multiprocessing import get_context
from fractions import Fraction
import time
import sys
import verify as V
import weights as W
from domains import UNIT, even_bounds, check_line, project
from radial import require


def check(r, sub=10):
    label, n, h, box, y, lo, hi, bound, m = r
    require(label == "a" and all(type(i) is int for i in (lo, hi, bound, m)))
    require(0 <= lo <= hi and 3 * UNIT + hi < h * UNIT and bound > 0 and m > 0 and h >= 6)
    rec = ["m", n, h, box, y]
    tag = V.check_tile(rec, sub=sub, spin_cost=m * bound)
    if tag != "OK":
        return tag
    N, H, B, F = V.unpack(rec)
    block = V.tab(N, H, 2, False)
    X = project(block, F, False)
    Z = W.shift(block[1], 3) * (m * UNIT * W.transform(N)[1])
    for ratio in (Fraction(B[2], B[1]), Fraction(B[3], B[0])):
        # u/v is an endpoint of the range of e/s. The cost matrix
        # is the square of (-u/v,1). Store twice its off-diagonal.
        u, v = ratio.numerator, ratio.denominator
        G = X * (v * v)
        for j, cost in enumerate((u * u, v * v, -2 * u * v)):
            G[0, j, : len(Z), 0] -= Z * cost
        if not V.by_parts(lambda b: check_line(W.chart(even_bounds(G, b), lo, hi, UNIT)), B, sub):
            return "direction"
    return "OK"


def worker(task):
    index, r = task
    tag = check(r)
    require(tag == "OK", f"alignment record {index} failed at {tag}")
    return 1


def coverage(rows, targets, box):
    require(rows and targets)
    for left, right, bound in targets:
        require(all(type(q) is int for q in (left, right, bound)))
        require(0 <= left <= right and bound > 0)
        boxes = [r[3] for r in rows if r[5] <= left and r[6] >= right and r[7] <= bound]
        require(V.covered(box, boxes, True), "missing alignment bound")


def run(jobs):
    require(1 <= jobs <= 8)
    start = time.time()
    path = Path(__file__).resolve().parent
    data = V.load_data(path / "angle.jsonl")
    bounds = V.load_data(path / "angle_targets.jsonl")
    coverage(data, bounds, V.TARGET[2:])
    for r in data:
        V.unpack(["m", *r[1:5]])
    V.preload([("m", r[1], r[2]) for r in data], jobs=jobs)
    with get_context("fork").Pool(jobs) as pool:
        require(sum(pool.map(worker, enumerate(data, 1))) == len(data))
    print("alignment bounds", bounds, flush=True)
    print("PASS", len(data), "alignment records in %.1f s" % (time.time() - start), flush=True)


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
