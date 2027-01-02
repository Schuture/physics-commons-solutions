"""Finite F14 tilt grid and a numerical C=1 alignment screen.

The same fitted subspace is used on retained masks with and without the
screen. Other than the smaller cases that already bypass the fit, the
screen assigns zero weights if no trial has mismatch <= 1/m.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter
import argparse
from math import ceil

import numpy as np

from bench import cases, circuit, random, test_fit, DATA, write
from common import evaluate, tv
from excursion import draw
from field import tilt_mesh
from informative import Weights, clip, warm_law
from reference import exact


def experiment(case):
    t0 = perf_counter()
    m, a, v, rep = case
    U = circuit(m, rep)
    k, N = ceil(a*m), 8
    assert k > 2
    R = U[:, :k]
    tab = Weights(R, a, v, N, fit_rule="mesh")
    grid = sorted(tilt_mesh(m, tab.param.a))
    assert np.max(np.diff(grid)) <= 1/m**2 + 1.e-14
    P, click, diag = exact(R, v, N)
    raw, descriptions = tab.all_degrees()
    w = clip(raw[-1])
    screened = w.copy()
    for s, item in enumerate(descriptions):
        if "fitted" in item and (not item["fitted"] or item["mismatch"] > 1/m):
            screened[s] = 0
    # Exercise the independent online branch of the rejection test.
    alg = Weights(R, a, v, N, fit_rule="aligned")
    for s in range(0, 1 << m, 1 if m == 6 else 23):
        assert np.max(abs(alg.row(s)-screened[s])) < 1.e-11
    info = test_fit(descriptions, click, m)
    output = dict(m=m, alpha=a, nu=v, k=k, rep=rep, N=N, grid=len(grid),
                  spacing=grid[1]-grid[0], nominal_v=tab.param.a, ref_l1=diag["ref_l1"],
                  **info)
    for name, weights in (("mesh", w), ("screened", screened)):
        q, stat = warm_law(weights, m, k, v)
        assert abs(q.sum()-1) < 1.e-10
        vals = dict(**evaluate(q, P, click), mixing=tv(q.sum(axis=1), stat),
                    mass=weights.sum())
        output.update({name+"_"+field: value for field, value in vals.items()})
    # One additional fresh draw per setting, independent of all reference arrays.
    if rep == 0:
        n, s, ntry, steps, fail = draw(U, k, a, v, N, random(16, m, rep),
                                       fit_rule="aligned")
        assert n % 2 == 0 and s.bit_count() <= n
        output.update(draw_n=n, draw_mask=s, draw_attempts=ntry,
                      draw_steps=steps, draw_timeout=int(fail))
    output["seconds"] = perf_counter()-t0
    print(*case, round(output["seconds"], 3), flush=True)
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--one", action="store_true")
    args = p.parse_args()
    if args.one:
        print(experiment(cases("excursion")[0]))
    else:
        assert 1 <= args.jobs <= 16
        grid = sorted(cases("excursion"), key=lambda c: (-c[0], c[-1]))
        with ProcessPoolExecutor(args.jobs) as pool:
            rows = list(pool.map(experiment, grid))
        write(args.data/"mesh.csv", rows)
