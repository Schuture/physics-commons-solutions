"""Extra checks for PC-012678, run after the ODE and two-ray studies.

Eliminate divergent exponentials by differences of raw actions. This
test uses neither fitted FG amplitudes nor the analytic coefficients
of the divergences. Separately, vary the final height in distinct shots.
"""
import json
from pathlib import Path

import mpmath as mp
import numpy as np

import complex_ode_study as study
from two_leg_check import integrate_tail

HERE = Path(__file__).resolve().parent


def eliminate_powers(values):
    """Project out exp(k*y), k=1,2,3, on a consecutive, unit-spaced grid.

    Each operator (E-exp(k))/(1-exp(k)), E f(y)=f(y+1), preserves
    constants. Apply to I_h itself, and to unit differences of I_a.
    """
    for k in (1, 2, 3):
        r = mp.exp(k)
        values = [(b - r*a)/(1-r) for a, b in zip(values, values[1:])]
    return values


def check_3b_resonant(model):
    mp.mp.dps = 65
    pts = [row for row in model["horizontal_splits"] if row["y_h"] >= 14]
    heights = [row["y_h"] for row in pts]
    assert heights == list(range(14, 21))
    horizontal = [mp.mpc(*row["Ih_raw"]) for row in pts]
    vertical = [mp.mpc(*row["Ia_raw"]) for row in pts]
    H = eliminate_powers(horizontal)
    S = eliminate_powers([b-a for a, b in zip(vertical, vertical[1:])])
    H0 = mp.mpf(model["Re_Ih_finite_pred"])
    S0 = mp.mpf(model["Im_Ia_log_slope_pred"])
    assert abs(H[-1].real-H0) < abs(H[0].real-H0) < mp.mpf("5e-5")
    assert abs(S[-1].imag-S0) < mp.mpf("5e-5")
    rows = []
    for y, h in zip(heights, H):
        row = {"horizontal_window": [y, y+3],
               "Re_Ih_estimate": mp.nstr(h.real, 15),
               "Im_Ih_estimate": mp.nstr(h.imag, 15),
               "Re_error": mp.nstr(h.real-H0, 8)}
        if y-heights[0] < len(S):
            slope = S[y-heights[0]]
            row["vertical_window"] = [y, y+4]
            row["Im_Ia_slope_estimate"] = mp.nstr(slope.imag, 15)
            row["slope_error"] = mp.nstr(slope.imag-S0, 8)
        rows.append(row)
    print("m2=5/4, power elimination:", rows[-1], rows[-2]["Im_Ia_slope_estimate"])
    return {"description": "Unit forward differences eliminate exp(k*y), k=1,2,3.",
            "Re_Ih_pred": str(H0), "Im_Ia_slope_pred": str(S0), "estimates": rows}


def check_3a_actions(legs, model):
    # Linear extrapolation to t=exp(-Y/3)=0 using the raw Taylor data.
    # No compactified action output is used to estimate the limits.
    R0 = complex(*legs["UV"]["reference"]["R"])
    R = {(row["ray"], row["Y"]): complex(*row["raw_R"])
         for row in legs["raw_checks"]}
    estimates = []
    for y in (12, 18):
        rate = np.log(abs(R["plus", y]-R["minus", y]) /
                      abs(R["plus", y+6]-R["minus", y+6])) / 6
        r = np.exp(-2.)
        result = {"heights": [y, y+6], "raw_gap_rate": float(rate)}
        for ray in ("minus", "plus"):
            limit = (R[ray, y+6]-r*R[ray, y])/(1-r)
            result[ray+"_R_extrapolated"] = [float(limit.real), float(limit.imag)]
            result[ray+"_abs_delta_from_compact"] = float(abs(limit-R0))
        estimates.append(result)
    assert max(estimates[-1][ray+"_abs_delta_from_compact"]
               for ray in ("minus", "plus")) < 1.e-6

    def mpc_string(s):
        return complex(s.replace(" ", ""))

    # The trajectory reconstructed from the SP for each split and the
    # independent finite-endpoint shoot used by two_leg_check.py agree.
    y6 = next(row for row in model["vertical_splits"] if row["y_h"] == 6)
    minus = complex(float(y6["Re_I_reg_a"]), float(y6["Im_I_reg_a"]))
    plus = mpc_string(model["opposite_leg_xa_plus"]["I_reg_plus"])
    shot_err = max(abs(z-complex(*legs["rows"][0]["R_"+key]))
                   for z, key in ((minus, "minus"), (plus, "plus")))
    assert shot_err < 1.e-9
    print("m2=20/9, raw-action extrapolation:", estimates[-1])
    return {"raw_extrapolations": estimates, "max_abs_difference_at_6": shot_err}


def check_3a_phase():
    """Separate final-time shots. No large double-precision actions used."""
    rows = []
    guess = (-2.17, 1.63)
    for yf in (6, 8, 10, 12, 14):
        th, xr, a, _, p, _, _ = study.shoot_fast_quad(0.8, 3., 20./9., yf, guess=guess)
        guess = th, xr
        _, a6, _, p6, dp6, _ = study.dop853_quad(
            0.8*np.exp(1j*th), 3., 20./9., [complex(xr, 0), complex(xr, 6)])[-1]
        # Estimate the two coefficients by continuing the fields from
        # Y=6 to t=0. The R component of this system is passive.
        z = np.exp(-2.)
        start = np.array([z**3*a6, p6/z**4, -3*(1j*dp6+4*p6/3)/z**5, 0j])
        _, alpha, beta, _ = integrate_tail(start, 0, 32)["UV"]
        rows.append({"y_f": yf, "theta0": float(th), "x_r": float(xr),
                     "alpha_r": [float(alpha.real), float(alpha.imag)],
                     "beta_r": [float(beta.real), float(beta.imag)],
                     "max_relative_endpoint_imaginary_part":
                         float(max(abs(a.imag/a), abs(p.imag/p))),
                     "leading_prediction_for_Im_alpha_r": float(-np.exp(-yf/3)*beta.imag)})
    print("m2=20/9, Im(alpha_r) for separate shots:", [round(r["alpha_r"][1], 7) for r in rows])
    return rows


def check_linear():
    """Compare the closed map with the regular hypergeometric function."""
    mp.mp.dps = 40
    b, chi = mp.mpf(100), mp.mpf("0.01")
    tf = mp.pi/2 + 1j*mp.acosh(b)
    def p(t):
        return mp.hyp2f1(1, 2, 2, mp.sin(t/2)**2)
    rows = []
    for bh in (10, 50, 100, 500):
        formula = chi*(1-1j*mp.sqrt(b**2-1))/(1+mp.sqrt(1+bh**2))
        from_field = chi*p(1j*mp.asinh(bh))/p(tf)
        assert abs(formula-from_field) < mp.mpf("1e-35")
        rows.append({"b_h": bh, "b_h_chi_h": mp.nstr(bh*formula, 14),
                     "error_in_chi_h": mp.nstr(abs(from_field-formula), 6)})
    return rows


def main():
    models = json.loads((HERE/"data_ode_models.json").read_text(encoding="utf-8"))
    legs = json.loads((HERE/"data_two_legs.json").read_text(encoding="utf-8"))
    out = {
        "check_3b_resonant": check_3b_resonant(models["model3b_m2_5_4_resonant"]),
        "check_3a_actions": check_3a_actions(legs, models["model3a_m2_20_9"]),
        "check_3a_separate_shots": check_3a_phase(),
        "exact_linear_m2_2_b100_chi0p01": check_linear(),
    }
    (HERE/"data_patch_checks.json").write_text(
        json.dumps(out, indent=2, allow_nan=False)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
