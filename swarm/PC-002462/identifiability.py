#!/usr/bin/env python3
"""Numerical example for identifiability.md. Independent of the fit pipeline."""
import itertools
import json
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
KEYS = ("3991_Lev3", "3997_Lev3", "3998_Lev3")


def line(x, y):
    """Two-parameter unweighted fit by direct centering."""
    slope = np.dot(x - np.mean(x), y - np.mean(y)) / np.sum((x-np.mean(x))**2)
    return np.mean(y) - slope*np.mean(x), slope


def example(x, y, intercept):
    """Explicit log-Lagrange interpolation with freely prescribed slope at zero."""
    nodes = np.r_[0., x]
    values = np.r_[intercept, y]
    p = Polynomial([0.])
    for i, v in enumerate(nodes):
        b = Polynomial.fromroots(np.delete(nodes, i))
        p = p + np.log(values[i]) * b / b(v)
    g = Polynomial([0., 1.])
    for xi in x:
        g *= Polynomial([1., -1./xi])
    checks = []
    for target in (0., 0.5):
        logf = p + (4 * target - p.deriv()(0.)) * g
        predictions = np.exp(logf(nodes))
        np.testing.assert_allclose(predictions, values, rtol=1e-11, atol=0)
        ratio = logf.deriv()(0.) / 4
        np.testing.assert_allclose(ratio, target, atol=1e-12)
        checks.append((ratio, float(np.max(abs(predictions / values - 1.)))))
    return checks


def run(verbose=True):
    meta = json.loads((HERE / "nr_metadata.json").read_text())
    x = np.array([meta[k]["eta"] for k in KEYS])
    ratios = {}
    with np.load(HERE / "nr_samples.npz", allow_pickle=False) as d:
        for n in (2, 3, 4):
            for kind in ("point", "rms"):
                y = []
                for k, xi in zip(KEYS, x):
                    t, z = d[k + "_u"], d[k + f"_N{n}"]
                    if not (t[0] <= 397.5 and 402.5 <= t[-1]):
                        raise ValueError("Incomplete u=400 data")
                    if kind == "point":
                        amp = abs(CubicSpline(t, z, extrapolate=False)(400.))
                    else:
                        selected = z[np.abs(t-400.) <= 2.5]
                        amp = np.linalg.norm(selected) / np.sqrt(selected.size)
                    y.append(amp / xi)
                y = np.array(y)
                c1, c2 = line(x, y)
                ratios[(n, kind)] = 25 * c2 / c1
                if verbose:
                    print(f"N={n}, {kind}, 100*(0.25 c2/c1) = {ratios[(n,kind)]:.5f}%")
                if n == 2 and kind == "point":
                    for pair in itertools.combinations(range(3), 2):
                        a, b = line(x[list(pair)], y[list(pair)])
                        if verbose:
                            print(f"  q={pair[0]+1},{pair[1]+1}: {25*b/a:.5f}%")
                    for ratio, err in example(x, y, c1):
                        if verbose:
                            print(f"  Interpolant: 0.25 c2/c1 = {ratio:.1f}, max relative mismatch {err:.2e}")
    return ratios


if __name__ == "__main__":
    run()
