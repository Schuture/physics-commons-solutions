"""Capped excursions with and without the W2 gates, at a common two-pair cap.

Reuse exactly the same auxiliary rotations on either treatment. Also run
one fresh-path online gated sample for each circuit, as a separate check.
"""
import argparse
from pathlib import Path

import numpy as np
from bench import DATA, circuit, random, write
from excursion import bridge, pooled, draw
from informative import warm_law
from reference import exact
from common import evaluate
from windows import experiment


def record(m, k, nu, rep):
    U = circuit(m, rep)
    R = U[:, :k]
    a = k / m
    P, click, diagnostic = exact(R, nu, (m+1)//2)
    cold = {x["window"]: x for x in experiment(R, a, nu, rep)}
    first = None
    rows = []
    for method, name in [("subset", "open"), ("gates", "both")]:
        path = bridge(U, k, a, nu, 2, random(1, m, rep), backend=method)
        if first is not None:
            assert all(np.array_equal(x.R, y.R) for x, y in zip(first, path))
        else:
            first = path
        q, info = pooled([path])
        warm, _ = warm_law(path[-1].table(), m, k, nu)
        check = evaluate(warm, P, click)
        for key in ("joint", "click"):
            assert abs(check[key]-cold[name][key]) < 1.e-10
        res = dict(m=m, k=k, nu=nu, rep=rep, window=name,
                   warm=check["joint"], **info, **evaluate(q, P, click),
                   ref_l1=diagnostic["ref_l1"])
        if name == "both":
            n, s, tried, steps, failed = draw(U, k, a, nu, 2,
                                              random(15, m, rep), backend=method)
            assert n % 2 == 0 and 0 <= s < 1 << m and s.bit_count() <= n
            res.update(draw_n=n, draw_mask=s, draw_trials=tried, draw_steps=steps,
                       draw_timeout=int(failed))
        rows.append(res)
    print(m, k, nu, rep, *(round(x["joint"], 6) for x in rows), flush=True)
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=DATA)
    ap.add_argument("--one", action="store_true")
    args = ap.parse_args()
    if args.one:
        print(record(6, 3, .5, 0))
    else:
        rows = []
        for m, k, nu in [(6, 3, .5), (8, 4, .5), (8, 3, 1.)]:
            for rep in range(3):
                rows.extend(record(m, k, nu, rep))
        write(args.data/"gated_p3.csv", rows)
