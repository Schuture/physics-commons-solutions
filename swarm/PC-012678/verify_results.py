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


def check_plus_ray_homotopy():
    data = read("data_plus_ray_homotopy.json")
    legs = read("data_two_legs.json")
    res = read("result.json")["controlled_example"]["plus_ray_homotopy"]
    bp = data["branch_points_upper_sheet"]
    for key, rkey in (("tau_1", "branch_point_tau_1"), ("tau_2", "branch_point_tau_2")):
        t = complex(*bp[key]["tau_float"])
        tr = complex(*res[rkey])
        assert abs(t - tr) < 1e-7
    y0 = next(r for r in data["straight_plus_ray_downward"]["rows"] if r["y"] == 0.0)
    assert abs(y0["abs_a"] - res["abs_a_at_x_a_plus_y_0"]) < 1e-7
    assert data["straight_plus_ray_downward"]["dop853_vs_mpmath_rel_diff_at_y0"] < 1e-11
    hc = data["homotopy_classes_at_xap_plus_6i"]
    up = hc["upper_above_tau1_and_tau2"]
    lo = hc["lower_along_real_axis_below_tau1"]
    mi = hc["middle_above_tau1_below_tau2"]
    assert abs(complex(*up["R"]) - complex(*legs["rows"][0]["R_plus"])) < 1e-9
    assert abs(complex(*lo["a"]) - complex(*res["real_axis_lower_continuation_a_at_y_6"])) < 1e-7
    assert abs(complex(*lo["a"]) - complex(*up["a"])) > 100
    assert abs(complex(*mi["a"]) - complex(*up["a"])) > 100
    for chk in up["path_agreement_vs_yc6"].values():
        assert max(chk["rel_diff_a"], chk["rel_diff_phi"], chk["rel_diff_I"]) < 1e-25
    for chk in lo["path_agreement_vs_real_axis"].values():
        assert max(chk["rel_diff_a"], chk["rel_diff_phi"], chk["rel_diff_I"]) < 1e-25
    assert max(data["upper_box_1p25_to_6_mpmath_loop"].values()) < 1e-26
    mc = data["gamma_minus_to_sp"]["minus_down_vs_sp_closure"]
    assert mc["rel_diff_a"] < 1e-26 and mc["rel_diff_phi"] < 1e-25
    assert mc["rel_diff_I_vs_I_at_y6"] < 1e-28 and mc["abs_diff_I"] < 1e-20
    assert data["gamma_plus_to_tau2"]["endpoint_dist_to_tau2"] < 1e-6
    gp_mp = data["gamma_plus_to_tau2"]["mpmath_checks_near_tau2"]
    assert all(c["abs_tau_mp_minus_dop"] < 1e-10 for c in gp_mp)
    assert abs(complex(*gp_mp[-1]["s_over_analytic_cube_root_ray"]) - 1.0) < 1e-8
    brk = {r["y_c"]: r for r in data["connector_height_bracket_dop853"]}
    assert brk[1.234]["rel_diff_vs_lower_a"] < 1e-10 and brk[1.234]["rel_diff_vs_upper_a"] > 1.0
    assert brk[1.235]["rel_diff_vs_upper_a"] < 1e-10 and brk[1.235]["rel_diff_vs_lower_a"] > 1.0
    print("Plus-ray homotopy verified: tau_1 =", bp["tau_1"]["tau_float"],
          "tau_2 =", bp["tau_2"]["tau_float"], "|a(x_a^+ + 0i)| =", y0["abs_a"])


if __name__ == "__main__":
    check_rays()
    check_plus_ray_homotopy()
    check_resonance()
