"""Circular fixed-duration response to delta F^(1)(p) = r F^(0)(p).

The same constant r multiplies the leading energy and angular-momentum
fluxes in the error of the *coefficient*. Only eps*r multiplies the
leading flux in the physical evolution. See solution.md, section 3.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from kerr_geodesics import kerr_isco

BASE = Path(__file__).resolve().parent
G_SI = 6.67430e-11
C_SI = 2.99792458e8
MSUN_SI = 1.98840987e30
SEC_PER_YR = 365.25 * 86400.0
M_SEC = G_SI * 1.0e6 * MSUN_SI / C_SI**3
EPS = 1.e-5
T_YEAR = EPS * SEC_PER_YR / M_SEC
PHASE_BUDGET = 0.1


def dE_dp(p, a):
    """Derivative of circular specific energy, at fixed dimensionless a."""
    return ((1 - 6/p + 8*a/p**1.5 - 3*a*a/p**2)
            / (2*p**2 * (1 - 3/p + 2*a/p**1.5)**1.5))


def evolve_budget(a, p_i, budget_ratio, energy_flux, steps=100):
    """Integrate the reference and two perturbed circular inspirals in time.

    The radial drift follows angular momentum balance with dL/dp from a
    complex step. This calculation never uses the integral of E'/F_E or
    the analytic sensitivity. The two trials use physical flux multipliers
    1 +/- EPS*budget_ratio. Integrate the phase differences in GW radians.
    """
    def drift(p):
        z = p + 1.e-20j
        root = np.sqrt(z)
        L = root * (z-2*a/root+a*a/z) / np.sqrt(z*z-3*z+2*a*root)
        Lp = L.imag / 1.e-20
        return -energy_flux(p)*(p**1.5+a) / Lp

    def phase_rate(p, other):
        # Evaluate the difference in azimuthal frequencies using the
        # difference of two cubes to reduce subtraction of close values.
        q, u = np.sqrt(p), np.sqrt(other)
        return (2/EPS * (p-other) * (p+q*u+other) /
                ((q+u)*(p*q+a)*(other*u+a)))

    lam = EPS * budget_ratio

    def rhs(t, state):
        p, plus, minus = state[:3]
        return [drift(p), (1+lam)*drift(plus), (1-lam)*drift(minus),
                phase_rate(p, plus), phase_rate(p, minus)]

    sol = solve_ivp(rhs, (0., T_YEAR), [p_i, p_i, p_i, 0., 0.],
                    method="DOP853", rtol=3.e-10, atol=1.e-11,
                    max_step=T_YEAR/steps, t_eval=[T_YEAR])
    if not sol.success:
        raise RuntimeError(sol.message)
    p, plus, minus, dplus, dminus = sol.y[:, -1]
    return dict(flux_step=lam, reference_end=p, plus_end=plus, minus_end=minus,
                plus_phase_gw_rad=dplus, minus_phase_gw_rad=dminus)


def circular_window(a, rows, *, compare_snap=True, finite_difference=True,
                    log_flux=False):
    """Solve for the initial radius and compare fixed-time and fixed-p_f phases.

    The default spline has exactly the original coordinates (log(p-p_isco), F).
    Quadrature is split at all spline knots. The input needs only p and dE_tot0.
    """
    p_isco = kerr_isco(a)
    p_f = p_isco + 0.50
    ps = np.array([r["p"] for r in rows])
    flux = np.array([r["dE_tot0"] for r in rows])
    sp = CubicSpline(np.log(ps-p_isco), np.log(flux) if log_flux else flux,
                     extrapolate=False)
    if np.any(flux <= 0) or (not log_flux and sp.roots().size):
        raise ValueError("A positive circular flux is required for a monotone inspiral.")

    def om(p):
        return 1/(p**1.5+a)

    def energy_flux(p):
        val = sp(np.log(p-p_isco))
        return np.exp(val) if log_flux else val

    def weight(p):
        return dE_dp(p, a) / energy_flux(p)

    def integral(function, lo, hi):
        knots = ps[(ps > lo) & (ps < hi)]
        return quad(function, lo, hi, points=knots, epsabs=1e-12, epsrel=1e-12)[0]

    def duration(pi):
        return integral(weight, p_f, pi)

    def summary(pi):
        T = duration(pi)
        phi = integral(lambda p: om(p)*weight(p), p_f, pi)
        S = 2 * integral(lambda p: (om(p_f)-om(p))*weight(p), p_f, pi)
        return dict(p_i=float(pi), years=T/T_YEAR, S_fixed_time=S,
                    S_fixed_pf=-2*phi, Phi0_gw=2*phi/EPS,
                    abs_delta_F1_over_F0=PHASE_BUDGET/abs(S))

    pi = brentq(lambda x: duration(x)-T_YEAR, p_f, ps[-1], xtol=1.e-13)
    out = dict(p_f=float(p_f), one_year=summary(pi))
    if compare_snap:
        # The previous driver took the first grid site reaching the target.
        scan = np.linspace(ps[-1], p_f, 2001)
        times = cumulative_trapezoid(-weight(scan), scan, initial=0.)
        j = np.searchsorted(times[-1]-times[::-1], T_YEAR)
        out["snapped_start"] = summary(scan[::-1][j])

    if finite_difference:
        # Independent nonlinear endpoint check. Scale the total leading
        # flux by 1+lambda and evolve from the same p_i for the same time.
        def phase(lam):
            def remainder(x):
                return integral(weight, x, pi) - (1 + lam)*T_YEAR
            end = brentq(remainder, ps[0], pi, xtol=1.e-13)
            return 2*integral(lambda p: om(p)*weight(p), end, pi)/(1 + lam)
        checks = []
        for step in (1.e-4, 1.e-5, 1.e-6):
            value = (phase(step)-phase(-step))/(2*step)
            checks.append(dict(step=step, S=value,
                               rel=abs(value/out["one_year"]["S_fixed_time"]-1)))
        out["centered_differences"] = checks
        out["time_evolution"] = evolve_budget(
            a, pi, out["one_year"]["abs_delta_F1_over_F0"], energy_flux)
    return out


def all_windows():
    grid = json.loads((BASE / "data/kerr_sn_flux_grid.json").read_text())["grid"]
    return {key: circular_window(float(key), rows) for key, rows in grid.items()}


if __name__ == "__main__":
    print(json.dumps(all_windows(), indent=2, allow_nan=False))
