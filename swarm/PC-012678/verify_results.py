"""Fast checks of the published data, without integrating the ODEs again.

Read-only. Run with Python 3 and mpmath in a folder with the supplied
JSON files, or after regenerating them using README.md.
"""
import cmath
import json
from math import exp, log, pi
from pathlib import Path

import mpmath as mp


def read(name):
    return json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))


def check_rays():
    data = read("data_two_legs.json")
    result = read("result.json")["controlled_example"]
    uv = data["UV"]["reference"]
    c, alpha, beta = (complex(*uv[k]) for k in ("c_r", "alpha_r", "beta_r"))
    expected = -pi**2 * c**3 * beta**2 / 3
    rows = {r["Y"]: r for r in data["rows"]}
    raw = {(r["ray"], r["Y"]): complex(*r["raw_R"]) for r in data["raw_checks"]}
    assert data["shot"]["y_f"] == 6
    print("Y     |gap|         exp(Y/3) |gap|   |source gap|")
    gap = {}
    for y, row in rows.items():
        gap[y] = complex(*row["R_plus"]) - complex(*row["R_minus"])
        scaled = gap[y]*exp(y/3)
        scalar = complex(*row["tilde_chi_plus"]) - complex(*row["tilde_chi_minus"])
        assert abs(abs(gap[y]) - row["abs_gap"]) < 1e-13
        assert abs(abs(scalar) - row["abs_source_gap"]) < 1e-13
        assert abs(scaled - complex(*row["scaled_gap"])) < 1e-11
        print(f"{y:2}   {abs(gap[y]):12.7g}    {abs(scaled):12.8f}   {abs(scalar):11.7f}")
    rate = log(abs(gap[21]/gap[24]))/3
    print("Rate over [21,24]", rate, "predicted scaled gap", expected)
    assert abs(rate - 1/3) < 1.e-7
    assert abs(gap[24]*exp(8) - expected) < 1.e-5
    for y, tol in [(24, 5e-11), (48, 5e-12)]:
        assert abs(abs(gap[y]) - result[f"abs_gap_at_y_h_{y}"]) < tol
    for leg, sign in (("minus", -1), ("plus", 1)):
        z = complex(*data["UV"][leg]["R"])
        src = complex(*data["UV"][leg]["source"])
        assert abs(src - abs(c)**(4/3)*alpha*cmath.exp(sign*2j*pi/3)) < 1.e-12
        assert abs(z - complex(*uv["R"])) < 1.e-12
        assert abs(z - complex(*result["UV_R_both"])) < 8.e-9
        assert abs(src - complex(*result["UV_rescaled_scalar_"+leg])) < 8.e-9
        start = complex(*rows[6]["R_"+leg])
        assert abs(start - complex(*result["at_y_h_6"]["R_"+leg])) < 8.e-9
        # Remove the e^(-Y/3) term from two direct, unscaled Taylor runs.
        limit = (raw[leg, 24] - exp(-2)*raw[leg, 18])/(1-exp(-2))
        print(leg, "R(0)", z, "source", src, "direct extrapolation", limit)
        assert abs(limit - z) < 7.2e-8
        for y in (9, 12, 18, 24):
            assert abs(raw[leg, y] - complex(*rows[y]["R_"+leg])) < 2.e-11


def amplitude(s):
    # mpmath prints complex numbers in the form "(a +/- bj)".
    a, sign, b = s[1:-2].split()
    assert sign in ("+", "-")
    return mp.mpc(a, sign+b)


def check_resonance():
    mp.mp.dps = 60
    data = read("data_ode_models.json")["model3b_m2_5_4_resonant"]
    c, a = amplitude(data["c_r"]), amplitude(data["alpha_r"])
    d0 = a**2*c/8
    d1 = 3*c*(5*a**4*c**2-64)/256
    d2, d3 = -a**2*c**3/2, 3*c**3
    predicted = 2*mp.pi**3*d0
    assert abs(predicted-amplitude(data["Ih_finite_pred"])) < mp.mpf("1e-15")
    vertical = {}
    print("Y    horizontal remainder     distance to", mp.nstr(predicted, 12))
    for row in data["horizontal_splits"]:
        y = row["y_h"]
        q = mp.exp(y)
        # Evaluate the divergent primitive separately at w_r and w_-.
        def primitive(inv_w):
            return 4*mp.j*mp.pi**2*(d1*inv_w+d2*inv_w**2/2+d3*inv_w**3/3)
        h = mp.mpc(*row["Ih_raw"]) - (primitive(q)-primitive(mp.j*q))
        vertical[y] = mp.mpc(*row["Ia_raw"]) - primitive(mp.j*q)
        saved = mp.mpc(row["Re_Ih_finite_extracted"], row["Im_Ih_finite_extracted"])
        assert abs(h-saved) < mp.mpf("1e-15")
        if y in (6, 8, 12, 16, 20):
            print(f"{y:2}", mp.nstr(h, 13), mp.nstr(abs(h-predicted), 6))
    slope = (vertical[20]-vertical[19]).imag
    print("Imaginary increment over [19,20]", mp.nstr(slope, 12))
    assert abs(slope-4*mp.pi**2*d0.real) < mp.mpf("1e-9")
    assert abs(slope-mp.mpf(data["Im_Ia_log_slope_meas_19_20"])) < mp.mpf("1e-15")


if __name__ == "__main__":
    check_rays()
    check_resonance()
