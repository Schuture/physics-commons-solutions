"""Two one-correlator consequences of the same regular scalar test.

The certificate for a type f record is the *same* functional tested
on both pieces. Records of type s can instead be used separately on
each side under the additional restriction on the relevant scalars.
"""

import sys
import time
from pathlib import Path
from multiprocessing import get_context
import verify as V
import numpy as np
import light
from domains import project
from radial import require
from domains import UNIT


def pieces(row):
    kind, n, h, (s, t, lo, hi), y, *ext = row
    if kind == "s":
        require(not ext)
        return [row]
    require(kind == "f")
    require(len(ext) == 1 and type(ext[0]) is int and ext[0] > 0)
    require(all(type(v) is int for v in (lo, hi)) and UNIT // 2 < lo < hi < 3 * UNIT)
    return [["s", n, h, [s, t, a, b], y] for a, b in ((UNIT // 2, lo), (hi, 3 * UNIT))]


def light_bound(row):
    kind, n, h, box, y, bound = row
    _, _, B, F = V.unpack(["s", n, h, box, y])
    table = V.tab(n, h, 0, False, True)
    P = light.conv_even(project(table, F, False)) * bound
    I = F[0][0]
    Z = table[1]
    # Action > -I * UNIT/bound on the intervening interval. The
    # derivative denominator is already common to P and I.
    P[0, :, : len(Z)] += UNIT * np.outer(I, Z)
    return light.test(P, B, P.shape[-1], depth=36)


def coverage(rows, targets):
    require(rows and targets)
    for kind, start, end, lower, upper, bound in targets:
        require(all(type(x) is int for x in (start, end, lower, upper, bound)))
        require((kind == "s" and not bound) or (kind == "f" and bound >= 1))
        require(UNIT // 2 <= start < end < 3 * UNIT and UNIT // 2 < lower < upper < 3 * UNIT)
        for side in (0, 1):
            available = []
            for k, n, h, (s, t, lo, hi), y, *extra in rows:
                good = k == "f" and lo >= lower and hi <= upper and extra[0] >= bound
                if kind == "s" and k == "s":
                    good = (
                        (lo == UNIT // 2 and hi >= lower)
                        if side == 0
                        else (lo <= upper and hi == 3 * UNIT)
                    )
                require(kind in ("s", "f") and k in ("s", "f"))
                if good:
                    available.append([s, t, 0, 0])
            require(
                V.covered((start, end, 0, 0), available, True), "missing single-correlator interval"
            )


def run(jobs):
    require(1 <= jobs <= 8)
    start = time.time()
    root = Path(__file__).resolve().parent
    data = V.load_data(root / "solo.jsonl")
    targets = V.load_data(root / "solo_targets.jsonl")
    records = [r for row in data for r in pieces(row)]
    for r in records:
        V.unpack(r)
    coverage(data, targets)
    V.preload(records, jobs=jobs)
    with get_context("fork").Pool(jobs) as pool:
        for i, tag in enumerate(pool.imap(V.check_tile, records, chunksize=1), 1):
            require(tag == "OK", f"single-correlator piece {i} failed at {tag}")
        for ok in pool.imap(light_bound, (r for r in data if r[0] == "f")):
            require(ok, "single-correlator weight test")
    print("single-correlator bounds", targets)
    print(
        "PASS",
        len(data),
        "records using",
        len(records),
        "scalar tests in %.1f s" % (time.time() - start),
        flush=True,
    )


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
