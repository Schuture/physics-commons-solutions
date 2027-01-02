"""Finite-sample intervals for the default fresh-path P3 implementation.

Only the probability of exhaustion is estimated statistically. The effect
of every possible successful arrival is bounded by enumerating all starting
states at the top with a matrix power. The interval is for each circuit.
"""
import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from math import comb
from pathlib import Path
from time import perf_counter
import numpy as np

from bench import cases, random, circuit, write, DATA, HERE
from common import evaluate
from informative import Weights, floor
from reference import exact
from chain import conditional
from excursion import bridge, horizontal, attempt


def lower_probability(n, r, denominator=1 << 20, inverse_level=1024):
    """Grid lower confidence limit at the r-th success. Integer comparisons."""
    if n < r or r < 1:
        raise ValueError("invalid stopping count")
    D = denominator
    lo, hi = 0, D
    rhs = (inverse_level-1)*D**n
    while hi-lo > 1:
        v = (hi+lo)//2
        small = sum(comb(n, i)*v**i*(D-v)**(r-1-i) for i in range(r))
        if inverse_level*(D-v)**(n-r+1)*small >= rhs:
            lo = v
        else:
            hi = v
    return lo/D


def worst_radius(w, steps):
    K = horizontal(w)
    X = np.eye(len(w))
    for _ in range(steps):
        X = K @ X
    assert np.max(abs(X.sum(axis=1)-1)) < 1.e-10
    return .5*np.max(np.abs(X-w/w.sum()).sum(axis=1))


def fresh(case, r=32, cap=20000):
    m, a, nu, rep = case
    N, k = 8, int(np.ceil(a*m))
    U = circuit(m, rep)
    R = U[:, :k]
    P, click, diag = exact(R, nu, N)
    t = perf_counter()
    table = Weights(R, a, nu, N)
    rows = table.table()
    w = np.maximum(floor(m), rows.sum(axis=1))
    rad = worst_radius(w, m*m)
    error = evaluate(conditional(w/w.sum(), rows), P, click)
    t2 = perf_counter()
    hits = work = 0
    rng = random(2, m, rep, int(a*1000))
    for n in range(1, cap+1):
        path = bridge(U, k, a, nu, N, rng)
        # The final deterministic table is identical for all fresh paths.
        path[-1] = table
        result, calls = attempt(path, rng)
        work += calls
        hits += result is not None
        if hits == r:
            break
    pmin = lower_probability(n, r) if hits == r else 0.
    emax = (1-pmin)**(m**4)
    width = rad+emax+diag["ref_l1"]
    row = dict(m=m, alpha=a, k=k, nu=nu, rep=rep, N=N, attempts=n,
               hits=hits, requested=r, steps=work, success_lower=pmin,
               timeout_upper=emax, worst_tv=rad, top_s=t2-t,
               trials_s=perf_counter()-t2, ref_l1=diag["ref_l1"])
    # Bind future stopping records to the actual numerical inputs at generation.
    from bindings import tie
    row.update(tie(row,U,rows))
    for key, value in error.items():
        row[key+"_center"] = value
        row[key+"_lo"] = max(0., value-width)
        row[key+"_hi"] = min(1., value+width)
    print(case, n, hits, round(row["trials_s"], 2), flush=True)
    return row


def task(job):
    case, root, resume = job
    path = root/("_".join(map(str, case))+".json")
    if resume and path.is_file():
        return json.loads(path.read_text())
    row = fresh(case)
    path.with_suffix(".part").write_text(json.dumps(row, allow_nan=False))
    path.with_suffix(".part").replace(path)
    return row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--resume", action="store_true")
    p.add_argument("--smoke", action="store_true")
    args = p.parse_args()
    assert 1 <= args.jobs <= 16
    grid = cases("excursion")
    if args.smoke:
        print(fresh(grid[0], 2))
    else:
        grid = sorted(grid, key=lambda x: (-x[0], x[-1]))
        root = Path(os.environ.get("TMPDIR", HERE/".work"))/"w7-checkpoints"/"fresh"
        root.mkdir(exist_ok=True, parents=True)
        with ProcessPoolExecutor(args.jobs) as pool:
            jobs = [(case, root, args.resume) for case in grid]
            write(args.data/"fresh.csv", list(pool.map(task, jobs)))

