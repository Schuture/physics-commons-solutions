#!/usr/bin/env python3
"""Optional audit of the finite examples and resolution in Section 2.3.

First check all 36 finite grid points by integrating in the original size
coordinate x. No analytic temperature derivative or peak derivative is
used in this part. This simple rule is for the finite grid only. It would
miss the narrow, moving response layer at very large barriers.

Then repeat all 60 production points with finer settings in the main solver.
"""
import json
import math
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar


def integrate_size(fun, pivot=None):
    cuts = [0.5, 1., 2.]
    if pivot is not None and 0. < pivot < 8.:
        cuts.append(pivot)
    return quad(fun, 0., 8., points=sorted(set(cuts)),
                epsabs=3.e-13, epsrel=2.e-12, limit=100)[0]


def finite_state(row, T):
    """Total excess free energy, correlator and Poisson variance at T."""
    eps, nu = 1. - T, row["nu"]
    sigma = eps**(2 * nu)
    if row["mode"] == "KKT":
        L = eps**nu / math.sqrt(row["K"])
    else:
        strain = row["K"] * eps**((1 + row["eta"]) * nu)
        L = (sigma / (2 * strain))**(1/3)
    gamma = sigma * L**2 / T

    def density(x):
        return math.exp(-gamma * (x*x - 1.5*x**3 + 0.5*x**5))

    def volume(x):
        return x**3 * density(x)

    Z3, Z0 = integrate_size(volume), integrate_size(density)
    free = 1.5 * sigma / L - eps**(3*nu) - T * math.log(L*Z0) * Z0 / (L**3 * Z3)

    def F(log_t):
        def integrand(x):
            return volume(x) * math.exp(-math.exp(log_t - gamma*x*x))
        return integrate_size(integrand, math.sqrt(max(0., log_t)/gamma)) / Z3

    def coop(log_t):
        def integrand(x):
            r = math.exp(log_t - gamma*x*x)
            return volume(x) * x**3 * math.exp(-r) * (-math.expm1(-r))
        return L**3 * integrate_size(integrand, math.sqrt(max(0., log_t)/gamma)) / Z3

    return free, F, coop


def finite_errors(row):
    T, gamma = row["T"], row["gamma"]
    h = 0.0005 * (1. - T)
    f = [finite_state(row, T+i*h)[0] for i in range(-2, 3)]
    ct = 1.5 + T * math.fsum([f[0], -16*f[1], 30*f[2], -16*f[3], f[4]]) / (12*h*h)
    h = 0.0001 * (1. - T) / max(1., math.sqrt(gamma))
    _, F, coop = finite_state(row, T)
    fm2, fm1, fp1, fp2 = [finite_state(row, T+i*h)[1] for i in (-2, -1, 1, 2)]

    def therm(log_t):
        deriv = math.fsum([fm2(log_t), -8*fm1(log_t), 8*fp1(log_t), -fp2(log_t)]) / (12*h)
        return (T*deriv)**2 / ct

    lo, hi = -7., 8. + gamma + 7 * math.sqrt(gamma)
    X = brentq(lambda v: F(v) - math.exp(-1), lo, hi)
    errors = {"absolute X": abs(X - row["ln_tau_a"]), "absolute c_tot": abs(ct - row["c_tot"])}
    for name, curve in (("coop", coop), ("therm", therm), ("nvt", lambda v: coop(v) + therm(v))):
        peak = minimize_scalar(lambda v: -curve(v), bounds=(lo, hi),
                               method="bounded", options={"xatol": 1.e-6})
        if not peak.success:
            raise ArithmeticError(peak.message)
        errors["relative " + name] = abs(-peak.fun / row["chi4_" + name + "_pk"] - 1.)
    return errors


def refinement_errors(row):
    from level1_fld_mosaic import fld_mosaic_observables
    fine = fld_mosaic_observables(row["T"], row["K"], mode=row["mode"],
                                  n_quad=48, Lmax_fac=8., scan_step=0.25)
    keys = ["ln_tau_a", "sd_log_tau", "c_tot", "R_nvt",
            "chi4_coop_pk", "chi4_therm_pk", "chi4_nvt_pk"]
    return {key: abs(fine[key] / row[key] - 1.) for key in keys}


def audit(label, rows, errors, tolerance):
    worst = {}
    for row in rows:
        for field, error in errors(row).items():
            if not math.isfinite(error) or error > tolerance:
                raise AssertionError((row["mode"], row["K"], row["T"], field, error))
            worst[field] = max(worst.get(field, 0.), error)
    print(f"{label} ({len(rows)} rows), largest differences")
    for field, value in worst.items():
        print(f"  {field:24s} {value:.3e}")


if __name__ == "__main__":
    data = json.loads((Path(__file__).resolve().parent / "data" / "level1_data.json").read_text())
    audit("Direct integration in x", data["tables"], finite_errors, 1.e-6)
    endpoints = [r for model in data["slopes"].values()
                 for window in model["windows"] for r in window["points"]]
    audit("Refinement, relative", data["tables"] + data["KKT_ratio"] + endpoints,
          refinement_errors, 1.e-8)
    print("Grid checks passed.")
