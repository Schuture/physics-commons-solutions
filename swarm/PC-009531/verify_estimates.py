#!/usr/bin/env python3
"""Quick independent check of the Section 4 point estimates.

Read the archived observations without the simulation or analysis modules.
Use SciPy's isotonic regression for the two crossings and a root solver
for the logistic score equations. For sampling errors and their percentiles,
run weibull_analysis.py to repeat the paired bootstrap.
"""
import csv
import json
import os
from pathlib import Path

for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy.optimize import isotonic_regression, root
from scipy.special import expit

BASE = Path(__file__).resolve().parent


def load(name):
    return json.loads((BASE/name).read_text())


def observations(L, tag, geom, grid, n):
    suffix = "_fine" if tag == "fine" else ""
    path = BASE/"data"/f"expB_wb15_{geom}_L{L}{suffix}.csv"
    with path.open() as f:
        rows = list(csv.DictReader(f))
    # Key by actual field, excluding any extra stress blocks in the archive.
    keyed = {(float(r["dSigma"]), int(r["sample"])): r for r in rows}
    assert len(keyed) == len(rows)
    trials = [keyed[x, i] for x in grid for i in range(n)]
    hits = np.array([int(r["advance"])+16 >= L//2 for r in trials], dtype=int)
    caps = np.array([int(r["n_total_ev"]) >= 80*L for r in trials], dtype=int)
    return hits.reshape(-1, n), caps.reshape(-1, n)


def inverse(grid, p):
    fit = isotonic_regression(p).x
    assert fit[0] <= .5 <= fit[-1]
    exact = grid[fit == .5]
    if len(exact):
        return (exact[0]+exact[-1])/2
    return np.interp(.5, fit, grid)


def logit_crossing(grid, p, window):
    idx = np.isin(grid, window)
    assert idx.sum() == 7
    z = np.stack([np.ones(7), (grid[idx]-.55)/.02])
    fit = root(lambda u: z @ (p[idx]-expit(u @ z)), [0., 0.])
    assert fit.success and np.max(np.abs(fit.fun)) < 1e-8
    a, b = fit.x
    return .55-.02*a/b


def verify(L, item):
    th = item["thresholds"]
    estimated = th["primary"]
    for tag in ("original", "fine"):
        points = item[tag]["points"]
        grid = np.array([r["dSigma"] for r in points])
        n = item[tag]["n_per_stress"]
        hits = {}
        masks = {"row": "row", "full": "2dcoh"}
        if tag == "original":
            masks["tip"] = "tip"
        for k, geom in masks.items():
            y, caps = observations(L, tag, geom, grid, n)
            assert np.array_equal(y.sum(axis=1), [r[k]["count"] for r in points])
            assert np.array_equal(caps.sum(axis=1), [r[k]["cap"] for r in points])
            hits[k] = y
            if tag == "fine":
                p = y.mean(axis=1)
                d = inverse(grid, p)
                assert abs(d-estimated[k]["dSigma"]) < 1e-12
                if k == "full":
                    change = inverse(grid, (y+caps).mean(axis=1))-d
                    assert abs(change-th["shift_if_caps_count_as_full_runaway"]) < 1e-12
                logit = logit_crossing(grid, p, th["local_logit_grid"][k])
                assert abs(logit-th["sensitivity_local_logit"][k]["dSigma"]) < 1e-9
        for a, b in [("full", "row"), ("row", "tip")]:
            if b not in hits:
                continue
            for pt, delta in zip(points, hits[a]-hits[b]):
                info = pt[a+"_minus_"+b]
                assert abs(delta.mean()-info["delta"]) < 1e-12
                assert abs(delta.std(ddof=1)/np.sqrt(n)-info["se"]) < 1e-12

    s, r, f = [estimated[k]["dSigma"] for k in ("straight", "row", "full")]
    assert abs(s-r-estimated["in_line"]["dSigma"]) < 1e-12
    assert abs(r-f-estimated["off_band"]["dSigma"]) < 1e-12


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to run this check.")
    summary = load("weibull_summary.json")["sizes"]
    reported = load("result.json")["weibull_controls"]["by_size"]
    for size in ("128", "256", "512"):
        verify(int(size), summary[size])
        assert summary[size]["thresholds"]["primary"] == reported[size]["threshold_estimates"]
        print(f"L={size}: counts, paired probability changes, crossings and metadata agree.")
