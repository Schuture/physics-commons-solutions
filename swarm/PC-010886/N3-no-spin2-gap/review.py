#!/usr/bin/env python3
"""Optional high-order cross-check with full integer tables.

Recheck the signs of one representative highest-order functional *without*
compressing any table or any weight. Forward raw values in the sqrt(2) ring
through the integer products, applying the sqrt bracket only afterwards.
This does not replace verify.py and checks no geometric coverage.
"""

import sys, os

for x in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[x] = "1"
from pathlib import Path
import verify as V
import domains as D
import radial as R
from accelerate import Projection, gmp


def full(N, H, l, mixed, isolated=False):
    # One order at a time, no sharing of lifted levels across orders.
    a = 0 if isolated else l + 1 if l else 3
    raw, den = R.lifted(l, H - a - 1, mixed)
    exact = Projection.build(raw, den, N, a, mixed)
    R.require(not hasattr(exact, "rounded"))
    if isolated or l % 10 == 0:
        print(
            "uncompressed",
            "odd" if mixed else "even",
            "light" if isolated else "ordinary",
            "spin",
            l,
            flush=True,
        )
    return exact, den


def direct(A, F, box, *args):
    # Return affine bounds only. The previous quadratic shortcut is disabled.
    return D.fused_odd_bounds(A, F, box, rounded=False)


def run(box=None):
    data = V.load_data(Path(__file__).resolve().parent / "certificates.jsonl")
    if box is None:
        box = [51814600, 51814900, 141257300, 141258200]
    i, row = next((i, r) for i, r in enumerate(data, 1) if r[3] == box)
    print("Reviewing", i, row[:4], flush=True)
    R.require(gmp is not None and row[0] == "v" and row[1] == 43)
    # Substitute full tables and affine bounds just for this process.
    V.tab = full
    V.fused_odd_bounds = direct
    V.quadratic_odd_bounds = direct
    print("PASS full-table signs", V.worker((i, row)), flush=True)


if __name__ == "__main__":
    run(list(map(int, sys.argv[1:])) or None)
