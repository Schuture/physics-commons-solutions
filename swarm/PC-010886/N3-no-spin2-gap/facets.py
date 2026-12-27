"""Strict affine bounds over a known box with independent ratio support."""

from multiprocessing import get_context
from pathlib import Path
import time
import sys
import verify as V
from radial import require
import inequalities as IQ
from domains import UNIT


def check_one(r):
    kind, n, h, B, y, lo, hi, q, a, b, t, w = r
    require(kind == "a")
    return V.check_tile(
        ["m", n, h, B, y], inequality=IQ.sector_offsets(lo, hi, q), plane=(a, b, t, w)
    )


def worker(job):
    i, r = job
    tag = check_one(r)
    require(tag == "OK", f"plane record {i} failed at {tag}")
    return 1


def coverage(data, extra, rect, targets):
    require(data and targets)
    for r in data:
        V.check_ope(extra, r[3], {"rl": r[5], "rh": r[6]})
    for target in targets:
        a, b, t = target
        require(all(type(x) is int for x in target) and (a or b))
        boxes = [r[3] for r in data if r[8:10] == [a, b] and r[10] <= t]
        require(V.covered(rect, boxes, True), "missing affine bound")


def run(jobs):
    require(1 <= jobs <= 8)
    start = time.time()
    path = Path(__file__).resolve().parent
    data = V.load_data(path / "facets.jsonl")
    targets = V.load_data(path / "affine.jsonl")
    extra = V.load_data(path / "ope.jsonl")
    coverage(data, extra, V.TARGET[2:], targets)
    V.preload(data, jobs=jobs)
    with get_context("fork").Pool(jobs) as p:
        require(sum(p.map(worker, enumerate(data, 1))) == len(data))
    print("affine bounds on the two dimensions in units of 1/" + str(UNIT), targets, flush=True)
    print("PASS", len(data), "affine certificates in %.1f s" % (time.time() - start), flush=True)


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
