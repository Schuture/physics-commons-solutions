#!/usr/bin/env python3
"""Checks for Sections 2.1 and 2.2 of solution.md.

1. Take a thermal interval to the half-line and integrate the missing weight.
2. Invert the exact spherical shell junction law at fixed outer mass, then
   difference the horizon area and the interior Brown-York energy separately.
3. Compare states of two finite registers with equal marginals.

These are checks of distinct steps. The shells do not model quantum entropy
and the two registers do not implement a spatial split of gravitational states.
"""
import json
import math
from pathlib import Path

import mpmath as mp


def modular_weights():
    """u = 2 pi y / beta. The stress tensor is in conformal coordinates."""
    # Cardy and Tonni (32), multiplied by 2*pi for K=-log rho,
    # translated to [0,L]. T is the interval length in u units.
    def interval(u, T):
        return 2 * mp.sinh(u / 2) * mp.sinh((T - u) / 2) / mp.sinh(T / 2)

    def half_line(u):
        return -mp.expm1(-u)

    points = []
    for t in ["0", "0.01", "0.05", "0.1", "0.25", "0.5", "1"]:
        u = 2 * mp.pi * mp.mpf(t)
        w = half_line(u)
        assert abs(interval(u, 120) - w) < mp.mpf("1e-45")
        points.append(dict(y_over_beta=t, weight=mp.nstr(w, 16),
                           deficit=mp.nstr(1 - w, 16)))

    # Box profiles in u test the entropy substitution. Normalize beta*Delta E_R
    # to 1. The integrated deficit D is dimensionless (in nats).
    boxes = []
    for start in [0, 1, 3, 5, 10]:
        exact = mp.exp(-start) * (1 - mp.exp(-1))
        numerical = 1 - mp.quad(half_line, [start, start + 1])
        assert abs(numerical - exact) < mp.mpf("1e-45")
        assert 0 < numerical < mp.exp(-start)
        boxes.append(dict(u_min=start, u_max=start + 1,
                          delta_K=mp.nstr(1 - numerical, 16),
                          beta_delta_E_minus_delta_K=mp.nstr(numerical, 16)))
    # Independent finite-interval convergence for the first box.
    limit = mp.exp(-1)
    convergence = []
    for T in [4, 8, 16, 32]:
        val = mp.quad(lambda u: interval(u, T), [0, 1])
        convergence.append(dict(T=T, delta_K=mp.nstr(val, 16),
                                abs_error=mp.nstr(abs(val - limit), 12)))
    assert all(mp.mpf(a["abs_error"]) > mp.mpf(b["abs_error"])
               for a, b in zip(convergence, convergence[1:]))
    # A compact classical displacement of a free scalar can realize the
    # mismatch. Let chi be proportional to sin^2(pi*(u-a)) on (a,a+1)
    # and zero outside. Its energy density at zero initial velocity is
    # proportional to (chi')^2. Smooth displacements approximate this
    # finite-energy profile, which is normalized below to beta_H E=1.
    a = mp.mpf("0.1")
    def energy(u):
        return 2 * mp.sin(2 * mp.pi * (u - a))**2

    integrated = mp.quad(energy, [a, a + 1])
    modular = mp.quad(lambda u: half_line(u) * energy(u), [a, a + 1])
    missing = mp.exp(-a) * (1 - mp.exp(-1)) / (1 + 1 / (4 * mp.pi)**2)
    assert abs(integrated - 1) < mp.mpf("1e-45")
    assert abs(1 - modular - missing) < mp.mpf("1e-45")
    return {"u": "2*pi*y/beta_H", "point_values": points,
            "boxes_beta_delta_E_R_1": boxes, "interval_to_half_line": convergence,
            "free_scalar_displacement": {
                "u_min": "0.1", "u_max": "1.1", "beta_delta_E": mp.nstr(integrated, 16),
                "delta_K": mp.nstr(modular, 16), "deficit": mp.nstr(missing, 16)}}


def shell_test(charges):
    """Nonlinear check using three supported shells in Schwarzschild vacuum.

    Units r_s=1. From outside inward their radii are 4, 2 (clock), 4/3.
    Their proper masses are lambda times the specified dimensionless Killing
    charges divided by beta_H*N(r). N uses the original background only.
    With M_ADM held fixed this completely determines all three interior masses.
    """
    G = mp.mpf("0.01")
    M0 = 1 / (2 * G)
    beta = 4 * mp.pi
    radii = (mp.mpf(4) / 3, mp.mpf(2), mp.mpf(4))
    r_a, r_c, r_r = radii
    e_a, e_clock, e_r = map(mp.mpf, charges)

    def lapse(r, mass):
        return mp.sqrt(1 - 2 * G * mass / r)

    def by(r, mass):
        return r * (1 - lapse(r, mass)) / G

    beta_c = beta * lapse(r_c, M0)
    masses = [mp.mpf(e) / (beta * lapse(r, M0)) for e, r in zip(charges, radii)]

    def inner_mass(r, outer, proper_mass):
        # sqrt(f_in) = sqrt(f_out) + G m / r on the ordinary branch.
        if proper_mass == 0:
            return outer
        root = lapse(r, outer) + G * proper_mass / r
        assert 0 < root < 1
        inner = r * (1 - root**2) / (2 * G)
        assert abs(by(r, outer) - by(r, inner) - proper_mass) < mp.mpf("1e-50")
        return inner

    def observables(lam):
        outside_clock = inner_mass(r_r, M0, lam * masses[2])
        inside_clock = inner_mass(r_c, outside_clock, lam * masses[1])
        at_horizon = inner_mass(r_a, inside_clock, lam * masses[0])
        # Area and quasilocal energy from separate mass parameters.
        delta_S_B = 4 * mp.pi * G * (at_horizon**2 - M0**2)
        beta_c_delta_BY = beta_c * (by(r_c, inside_clock) - by(r_c, M0))
        return delta_S_B, beta_c_delta_BY

    # Derivatives at zero shell masses. The signed extension used by mp.diff
    # is only an algebraic check. Rows below use positive perturbations.
    target_B = -(e_a + e_clock + e_r)
    target_BY = -(e_clock + e_r)
    for j, target in enumerate([target_B, target_BY]):
        deriv = mp.diff(lambda z: observables(z)[j], 0)
        assert abs(deriv - target) < mp.mpf("1e-45")

    rows = []
    for lam_string in ["1", "0.1", "0.01", "0.001", "0.0001"]:
        lam = mp.mpf(lam_string)
        ds, db = [x / lam for x in observables(lam)]
        rows.append(dict(amplitude=lam_string, delta_S_B_per_amplitude=mp.nstr(ds, 16),
                         beta_c_delta_BY_minus_per_amplitude=mp.nstr(db, 16),
                         abs_full_law_residual=mp.nstr(abs(ds - target_B), 12),
                         gap_if_annulus_omitted=mp.nstr(db - ds, 16)))
    errors = [mp.mpf(row["abs_full_law_residual"]) for row in rows]
    assert all(9 < a / b < 11 for a, b in zip(errors, errors[1:]))
    assert abs(mp.mpf(rows[-1]["gap_if_annulus_omitted"]) - e_a) < mp.mpf("1e-6")
    return {"beta_H_dE_annulus": float(e_a), "beta_c_dH_clock": float(e_clock),
            "beta_H_dE_far": float(e_r), "dS_B": float(target_B),
            "beta_c_dBY_minus": float(target_BY), "rows": rows}


def fixed_marginals():
    """Finite regulated example with unchanged marginal energies and entropies."""
    base, other = (4, 2, 2, 1), (5, 1, 1, 2)   # basis 00, 01, 10, 11
    p, q = [[k / 9 for k in weights] for weights in (base, other)]
    assert sum(base) == sum(other) == 9

    def marginals(r):
        a, b, c, d = r
        return ((a + b, c + d), (a + c, b + d))

    def entropy(r):
        return -math.fsum(k * math.log(k) for k in r)

    a0, r0 = marginals(p)
    a1, r1 = marginals(q)
    assert marginals(base) == marginals(other)
    dA, dR = entropy(a1) - entropy(a0), entropy(r1) - entropy(r0)
    dW = entropy(q) - entropy(p)
    rel = math.fsum(y * math.log(y / x) for x, y in zip(p, q))
    assert max(abs(dA), abs(dR), abs(rel + dW)) < 1e-14 and rel > 0
    return {"reference_ninths": base, "perturbed_ninths": other,
            "delta_S_A": dA, "delta_S_R": dR, "delta_S_W": dW,
            "delta_mutual_information": dA + dR - dW, "relative_entropy_W": rel}


def main():
    with mp.workdps(60):
        data = {"thermal_half_line": modular_weights(),
                "shells": {"G": 0.01, "r_s": 1, "radii": ["4/3", "2", "4"],
                           "annulus_only": shell_test(["1", "0", "0"]),
                           "all_three": shell_test(["1", "0.25", "0.5"])},
                "correlation_example": fixed_marginals()}
    dest = Path(__file__).with_name("wedge_results.json")
    dest.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print("First thermal box:", data["thermal_half_line"]["boxes_beta_delta_E_R_1"][0])
    print("Shell slopes:", [(name, data["shells"][name]["dS_B"],
                             data["shells"][name]["beta_c_dBY_minus"])
                            for name in ["annulus_only", "all_three"]])
    print("Fixed marginals, delta S_W:", data["correlation_example"]["delta_S_W"])


if __name__ == "__main__":
    main()
