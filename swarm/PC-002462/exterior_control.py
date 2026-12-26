#!/usr/bin/env python3
"""Check the linear extraction bias by evolving the homogeneous exterior.

No fit to a series in 1/r is used to compute the news at null infinity.
See exterior_control.md for the transformation, discretization and scope.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.interpolate import CubicSpline
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent


def radial_matrices(degree):
    """Lobatto points and nodal differentiation and integration on [0,1]."""
    z = -np.cos(np.pi*np.arange(degree+1)/degree)
    y = (z+1)/2
    basis = np.linalg.solve(cheb.chebvander(z, degree), np.eye(degree+1))
    d = 2*cheb.chebval(z, cheb.chebder(basis)).T
    integ = cheb.chebval(z, cheb.chebint(basis, lbnd=-1)).T / 2
    integ[0, :] = 0.
    np.testing.assert_allclose(d@(y*y), 2*y, atol=2e-11, rtol=0)
    np.testing.assert_allclose(integ@(y*y), y**3/3, atol=2e-13, rtol=0)
    return y, d, integ


def propagate(signal, dt, radius, degree=16, mass=1.):
    """Solve for the outgoing radiation field with given interior Dirichlet data."""
    if radius <= 2*mass or dt <= 0 or abs(signal[0]) > 1e-14:
        raise ValueError("Check tube radius, time step and initial data")
    y, d, integ = radial_matrices(degree)
    e = mass*(1-y)/radius
    a = (1-2*e)*(1-y)**2/radius
    b = (16*(6+6*e) + 36*e**2*(4+2*e)) / (4+6*e)**2 / radius
    k = len(y)
    # Evolve (g, s, s') under a piecewise-linear boundary history s.
    generator = np.zeros((k+2, k+2))
    generator[:k, :k] = (d*a[None, :] - b[:, None]*integ)/2
    generator[:k, k] = -b/2
    generator[k, k+1] = 1.
    step = expm(dt*generator)
    evolution = step[:k, :k].copy()
    end = step[:k, k+1]/dt
    start = step[:k, k] - end
    source = signal[:-1, None]*start + signal[1:, None]*end
    g = np.zeros((len(signal), k))
    for i, src in enumerate(source):
        g[i+1] = evolution@g[i] + src
    return signal + g@integ[-1]


def flat_test(dt):
    """Exact outgoing flat quadrupole F'' + 3F'/r + 3F/r^2."""
    t, radius, width = np.arange(-200., 400., dt), 300., 15.
    f = np.exp(-.5*(t/width)**2)
    df = -t/width**2*f
    ddf = ((t/width)**2-1.)/width**2*f
    signal = ddf + 3*df/radius + 3*f/radius**2
    propagated = propagate(signal, dt, radius, mass=0.)
    return float(np.max(abs(propagated-ddf))/np.max(abs(ddf)))


def measure(raw, u, comparison, tag, label, degree, stride):
    """Retain the matched clock and compare to the near fit on the same grid."""
    j = list(raw["labels"]).index(label)
    radius = raw[tag+"_r"][j]
    x = raw[tag+"_x"][j]
    dt = raw[tag+"_params"][0] * .5 * stride
    tpk = comparison["linear_extraction"][tag]["peak_tau_N2"]
    signal = raw[f"{tag}_history_{label}"][::stride]
    times = dt*np.arange(len(signal))-x-tpk
    y = propagate(signal, dt, radius, degree)
    source = CubicSpline(times, y, extrapolate=False)
    rows = []
    for r in comparison["nr_vs_rwz_3994"]:
        center = r["u_Mf"]
        times_w = u[np.abs(u-center) <= 2.5]
        if len(times_w) != r["samples"]:
            raise ValueError("Mismatched observations")
        amplitude = float(np.linalg.norm(source(times_w))/np.sqrt(len(times_w)))
        near = r["orders"]["2"]
        near_value = near["linear_per_eta"] if tag == "base" else near["linear_variants"][tag]
        row = {"u_Mf": center, "exterior_rms": amplitude, "loss_N2_pct": 100*(1-near_value/amplitude)}
        if tag == "base":
            control = r["far_controls"]["far"]["3"]
            row["relative_to_far_pct"] = 100*(amplitude/control-1)
        rows.append(row)
    return {"grid": tag, "label": label, "r": radius, "degree": degree,
            "dt": dt, "measurements": rows}


def compute():
    with np.load(HERE / "nr_samples.npz", allow_pickle=False) as nr:
        u = nr["3994_Lev3_u"]
    comparison = json.loads((HERE / "results_headon_sep.json").read_text())
    errors = [flat_test(dt) for dt in (.2, .1, .05)]
    if errors[-1] > 3e-7 or np.min(np.array(errors[:-1])/errors[1:]) < 3.9:
        raise ValueError("Flat quadrupole check failed")
    settings = [(tag, label, 16, 1) for tag in ("base", "fine") for label in (300, 627, 1200)]
    settings.extend([("base", 300, 8, 1), ("base", 300, 24, 1), ("base", 300, 16, 2)])
    with np.load(HERE / "rwz_samples.npz", allow_pickle=False) as raw:
        runs = [measure(raw, u, comparison, *cfg) for cfg in settings]
    return {"flat_dt": [.2, .1, .05], "flat_max_error_over_peak": errors, "runs": runs}


if __name__ == "__main__":
    result = compute()
    print("Flat pulse errors / peak:", result["flat_max_error_over_peak"])
    print("Grid, observer, radial degree, dt, linear order-2 loss (%) at 400 and 480")
    for run in result["runs"]:
        print(run["grid"], run["label"], run["degree"], run["dt"],
              *(f"{row['loss_N2_pct']:.5f}" for row in run["measurements"] if row["u_Mf"] in (400, 480)))
    target = HERE / "results_exterior.json"
    target.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
