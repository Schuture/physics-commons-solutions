#!/usr/bin/env python3
"""Reproduce the fast-growth formulas and test the propagation signs in §3.

The transfer checks exercise examples only. The proof of the comparison
for local scalar media is the differential inequality in Proposition 3a.
"""
import csv
from math import exp, expm1, hypot, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent


def ratios(w2, eps, sigma, duration_product=8.0):
    """c=omega_1=1. All thicknesses are in d_Roz units."""
    dr = -log(eps)*(1-1/w2)/(2*pi)
    z = hypot(sigma, 1.)
    k = (z/sigma)*(1+sqrt(eps))/(1-sqrt(eps))
    p = log((k+1)/(k-1))/(2*z)
    vacuum = -log(eps)/(4*sigma)
    eta = 1/sqrt(expm1(2*duration_product))
    lower = max(0., -log(sqrt(eps)+eta)/(2*sigma))
    upper = -log(eps+(1-eps)*exp(-2*duration_product))/(4*sigma)
    assert 1/sigma <= .2 and sigma*vacuum <= 1.25
    assert 0 < lower <= upper <= vacuum
    inside = expm1(2*duration_product-4*sigma*upper)/expm1(2*duration_product)
    assert abs(inside-eps) < 1.e-14
    return dict(w1=1, w2=w2, eps=eps, sigma=sigma, d_roz=dr, poynting=p/dr,
                vacuum_line=vacuum/dr, width_pct_of_vacuum=100*(1-p/vacuum),
                sigma_Tp=duration_product, eta=eta, finite_lower=lower/dr,
                finite_upper=upper/dr, finite_pct_over_lower=100*(upper/lower-1),
                vacuum_at_finite_threshold_in=inside,
                vacuum_at_finite_threshold_stored=1-inside,
                vacuum_at_finite_threshold_late=1-inside)


def check_propagation():
    """Compare direct impedance propagation and numerical integration of W.

    The sector endpoints for the material are exercised by s and 1/s,
    with a constant conductance and Lorentz kernels also included.
    """
    rng = np.random.default_rng(9453)
    error = 0.
    for sigma in [5., 10.]:
        s = sigma + 1j
        for test in range(12):
            Z, W, depth = 0j, 0j, 0.
            for u in rng.dirichlet(np.ones(4))*1.25/sigma:
                strengths = 10.**rng.uniform(-2, 1, 4)
                if 1 <= test <= 4:
                    strengths[np.arange(4) != test-1] = 0.
                if test == 0:
                    strengths[:] = 0.
                a, b, g, f = strengths
                q = a*s + b/s + g + f*s/(s*s + .3*s + 4.)
                n = np.sqrt(1+q/s)
                th = np.tanh(n*s*u)
                Z = (Z+th/n)/(1+n*th*Z)
                sol = solve_ivp(lambda _, v: s-q*np.sinh(v)**2, (0., u), [W],
                                method='DOP853', rtol=1.e-11, atol=2.e-13)
                assert sol.success
                W = sol.y[0, -1]
                depth += u
                assert 0 <= W.real <= sigma*depth+1.e-10
                assert abs(W.imag) <= W.real/sigma+1.e-10
                r = (Z-1)/(Z+1)
                error = max(error, abs(r+np.exp(-2*W)))
                assert abs(r) >= exp(-2*sigma*depth)-1.e-10
    assert error < 1e-9
    print(f"96 layer updates, maximum reflection-amplitude difference {error:.3g}")


def main():
    with (HERE/'table_fast_growth.csv').open('w', newline='') as f:
        writer = None
        for w2, eps in [(2, .01), (2, .10), (5, .01), (1.2, .01)]:
            for sigma in [5, 10]:
                row = ratios(w2, eps, sigma)
                if writer is None:
                    writer = csv.DictWriter(f, fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                if w2 == 2 and eps == .01:
                    print(f"sigma={sigma}, line {row['vacuum_line']:.8f}, "
                          f"finite [{row['finite_lower']:.8f}, {row['finite_upper']:.8f}]")
    check_propagation()


if __name__ == '__main__':
    main()
