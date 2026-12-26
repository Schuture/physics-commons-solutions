#!/usr/bin/env python3
"""Independent numerical check of Sections 1 and 4 using only Python's standard library.

Run after derive_and_verify_counterterms.py or with the supplied JSON files.
The calculation uses Eq. (33) of hep-lat/9705003 directly in g3^2 units.
Neither SymPy nor the matching script is imported.
"""

import json
from decimal import Decimal as D, localcontext
from itertools import product
from pathlib import Path


def read_json(name):
    return json.loads(Path(__file__).with_name(name).read_text(), parse_float=D)


def compare(label, computed, recorded, tol=D("2e-13")):
    if abs(computed - recorded) > tol:
        raise ValueError(f"{label}: {computed} vs {recorded}")


def verify():
    with localcontext() as context:
        context.prec = 60
        verify_in_g3_units()


def verify_in_g3_units():
    data = read_json("counterterm_results.json")["mass_prescription_check"]
    claim = read_json("result.json")["mass_prescription_check"]
    # Direct transcription of the Section 4 input, independent of the JSON output.
    x, y, z, c0 = map(D, ("0.1561", "0.2371", "0.3097", "0.01465"))
    a, gamma = D("0.25"), D(1)
    pi = D("3.141592653589793238462643383279502884197169399375105820974945")
    sigma, zeta, delta = map(D, ("3.175911535625", "0.08849", "1.942130"))
    rho, k1, k4 = map(D, ("-0.313964", "0.958382", "1.204295"))
    f = 16 * pi**2
    tad = sigma / (4 * pi * a)
    finite = sigma**2 / 4 - delta
    log0 = (6 / a).ln() + zeta
    # z = g3'^2/g3^2. The last term in the pure gauge part depends on gamma.
    su2 = 15 * sigma**2 / 32 + D(5) / 8 + pi * sigma / 6
    su2 += -11 * delta / 4 - 3 * rho + 2 * k1 - k4
    mixed = sigma**2 / 4 - 1 - 2 * delta
    u1 = mixed - 8 * rho + 8 * pi * sigma / (3 * gamma**2)
    pure = 3 * su2 / 2 + 3 * z * mixed / 8 + z**2 * u1 / 16

    def log_coeff(t):
        return (51 - 18 * z - 5 * z**2) / 16 + 9 * t + 3 * z * t - 12 * t**2

    def masses(dt, u, v, *, finite_control=True):
        # An infinitesimal scale displacement dt = d ln(mu), with u and v
        # tagging powers of c0 and I. Varying v holds a fixed in the logarithm.
        c = u * c0
        tadpole = v * tad
        L = log0 - dt
        m2 = y - dt * log_coeff(-x) / f
        lam = -x + dt * c * (-18 - 6 * z - 96 * x) / f
        c += dt * 204 * c**2 / f
        cL = c + 204 * c**2 * L / f
        lamL = (
            lam
            - 12 * cL * tadpole
            - c * ((18 + 6 * z - 96 * lam) * L + (18 + 6 * z) * finite) / f
        )
        base = m2 - (3 + z + 12 * lamL) * tadpole / 2 - 36 * cL * tadpole**2
        sr = (log_coeff(lam) * L + pure + 3 * lam * (3 + z) * finite) / f
        t_fin = lamL if finite_control else lam
        alternative = (log_coeff(lamL) * L + pure + 3 * t_fin * (3 + z) * finite) / f
        return base - sr, base - alternative

    # At c0=0 the quartics coincide and the mass is scale independent.
    baseline = masses(0, 0, 1)[0]
    for value in masses(1, 0, 1):
        compare("super-renormalizable limit", value, baseline, D("1e-50"))

    good, control = masses(0, 1, 1)
    shift = control - good
    pct = 100 * shift / y
    compare("prescribed mass", good, data["mL2_prescribed"])
    compare("control mass", control, data["mL2_control"])
    compare("mass shift", shift, data["shift_control_minus_prescribed"])
    _, log_only = masses(0, 1, 1, finite_control=False)
    compare("L part", log_only - good, data["shift_L_part"])
    compare("finite part", control - log_only, data["shift_finite_part"])
    compare("fraction of y (%)", pct, data["shift_pct_y"])
    compare(
        "result mass shift",
        shift,
        claim["shift_control_minus_prescribed_over_g3_fourth"],
    )
    compare("result fraction of y (%)", pct, claim["shift_pct_y"])

    # Mixed central difference at u=v=0. The expression is at most
    # quadratic in v, so v=+/-1 extracts its linear coefficient exactly.
    h = D("1e-12")

    def linear_in_c_and_I(dt):
        total = [D(0), D(0)]
        for p, q in product([-1, 1], repeat=2):
            for i, value in enumerate(masses(dt, p * h, q)):
                total[i] += p * q * value / (4 * h)
        return total

    prescribed_cI, control_cI = linear_in_c_and_I(0)
    leading = control_cI - prescribed_cI
    compare("leading shift", leading, data["shift_leading_c6_I"])
    compare(
        "leading shift (% of y)", 100 * leading / y, data["shift_leading_c6_I_pct_y"]
    )
    up, down = linear_in_c_and_I(h), linear_in_c_and_I(-h)
    projected = [(hi - lo) / (2 * h) for hi, lo in zip(up, down)]
    expected = -12 * c0 * tad * (9 + 3 * z + 24 * x) / f
    compare("prescribed scale derivative at cI", projected[0], D(0), D("1e-22"))
    compare("control scale derivative at cI", projected[1], expected, D("1e-22"))
    for key, value in zip(("prescribed", "control"), projected):
        compare(key, value, data["d_mL2_d_log_mu_c6_I_" + key])
    print(f"mL^2/g3^4 = {good:.9f} (prescribed), {control:.9f} (control)")
    print(f"control minus prescribed = {shift:+.9f} ({pct:+.5f}% of y)")
    print(f"leading cI part alone = {leading:+.9f} ({100 * leading / y:+.5f}% of y)")
    print(
        f"cI part of d(mL^2/g3^4)/d ln(mu) = {projected[0]:.2E} (prescribed), {projected[1]:.9f} (control)"
    )


if __name__ == "__main__":
    verify()
