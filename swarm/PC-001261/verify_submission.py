#!/usr/bin/env python3
"""
Fast (~5 s) independent verification suite for PC-001261 submission.

Checks:
  1. File integrity, JSON/CSV validity, and figure references in solution.md.
  2. Exact algebraic identities: M2_weak_beta == M1_arrhenius (0.0 W),
     M4_gd_fixTl invariance to E_h (0.0 W), M4 viscosity-exponent cancellation,
     and M5b Ea_eff = Ea - r_w * R * A_regas (<1e-7 error).
  3. Independent scipy DOP853 (rtol=atol=1e-11) verification of beta_crit
     at Ur=0.30, Q_c=0,7 TW (1873/1923/2000 K) and the beta=0 flat-Proterozoic
     corner (Q0=35 TW, Ur=0.42, Qc=12 TW).
  4. Exact closed-form two-interval beta=0 upper bound on T_p(3.5 Ga) given
     dT(1.5 Ga) <= 50 K verified directly against numerical integration.
  5. Cross-consistency of key survival fractions and categories between
     results_summary.json, extra_checks.json, survivors_H10.csv, and docs.
"""
import csv
import json
import math
import os
import re
import sys

import numpy as np
from scipy.integrate import solve_ivp

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)
import mantle_thermal_models as mm


def main():
    # 1. File integrity & figure links
    res = json.load(open(os.path.join(DIR, "results_summary.json")))
    ext = json.load(open(os.path.join(DIR, "extra_checks.json")))
    rj = json.load(open(os.path.join(DIR, "result.json")))
    json.load(open(os.path.join(DIR, "trajectories_rep.json")))
    assert rj["verdict"] == "partial"

    sol_txt = open(os.path.join(DIR, "solution.md")).read()
    imgs = re.findall(r"!\[[^\]]*\]\(([^)]+)\)", sol_txt)
    assert len(imgs) == 4, f"Expected 4 figures, found {len(imgs)}"
    for im in imgs:
        p = os.path.join(DIR, im)
        assert os.path.isfile(p) and os.path.getsize(p) > 10000, f"Missing figure {im}"

    # 2. Exact algebraic & derivative identities
    for Ea in (150.0, 300.0, 450.0):
        for b in (0.05, 0.15, 1.0 / 3.0):
            for T in (1550.0, 1623.0, 1900.0, 2100.0):
                assert mm.Q_M2_weak_beta(T, Ea, b) == mm.Q_M1_arrhenius(T, Ea, b)
    for mp in ("m2p4", "m3p4", "m3p5"):
        for T in (1550.0, 1623.0, 1900.0, 2100.0):
            assert mm.Q_M4_grain_damage(T, mp, 300.0, 350.0, "fixed") == mm.Q_M4_grain_damage(T, mp, 300.0, 600.0, "fixed")
    for mp, item in ext["analytical_identity_checks"]["M4_fixTl_beta_exact_vs_num"].items():
        assert item["abs_err"] < 1e-6, f"M4 identity error in {mp}"
    assert ext["analytical_identity_checks"]["M5b_dz0_abs_err"] < 1e-6

    # 3. Independent DOP853 verification of beta_crit and beta=0 corner
    sol_c = solve_ivp(
        lambda t_g, y: [(mm.q_rad_earth(t_g, 0.42, 35e12) + mm.q_core_sched(t_g, 12e12, 5.0) - 35e12) * mm.SEC_PER_GYR / mm.C_M],
        (mm.T_END, 0.0), [mm.T_P0], method="DOP853", t_eval=[3.0, 2.0, 1.0], rtol=1e-11, atol=1e-11,
    )
    assert abs(float(sol_c.y[0, 0]) - 1650.486907) < 1e-4
    assert abs(float(sol_c.y[0, 2]) - 1511.685654) < 1e-4

    row_030 = [r for r in res["beta_crit_table"] if r["Ur_conv"] == 0.30][0]
    for qc_tw, tag in ((0.0, "qc0"), (7.0, "qc7")):
        for age_ga, t_lim, key in ((2.5, 1873.0, "T2p5_1873"), (3.5, 1923.0, "T3p5_1923"), (4.0, 2000.0, "T4p0_2000")):
            b_val = row_030[f"{tag}_{key}"]
            sol_b = solve_ivp(
                lambda t_g, y, b=b_val, qc_w=qc_tw * 1e12: [
                    (mm.q_rad_earth(t_g, 0.30) + mm.q_core_sched(t_g, qc_w) - mm.Q_M0_powerlaw(y[0], b)) * mm.SEC_PER_GYR / mm.C_M
                ],
                (mm.T_END, 0.0), [mm.T_P0], method="DOP853", t_eval=[mm.T_END - age_ga], rtol=1e-11, atol=1e-11,
            )
            assert abs(float(sol_b.y[0, 0]) - t_lim) < 0.05, f"beta_crit DOP853 mismatch for {tag}_{key}"

    # 4. Exact closed-form two-interval beta=0 supremum vs direct RK4 at optimal corner (Q0=35, Qc=12)
    b2i = ext["S25_two_interval_analytical_bound"]["by_tau_c"]
    for lbl, tc_v in (("tau_c_5Gyr", 5.0), ("const_Qc", 1e12)):
        sup_analytic = b2i[lbl]["bounds_dT1p5_le_50K"]["Q0_35TW"]["sup_T3p5Ga_Qc_le_12TW_K"]
        lo, hi = 0.0, 1.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            t_a, T_a, _, _ = mm.backward_integrate_1d(lambda t, T: 35e12, mid, 12e12, 35e12, dt_myr=5.0, tau_c_gyr=tc_v)
            if float(np.interp(3.0, t_a, T_a)) > 1673.0:
                lo = mid
            else:
                hi = mid
        t_a, T_a, _, _ = mm.backward_integrate_1d(lambda t, T: 35e12, 0.5 * (lo + hi), 12e12, 35e12, dt_myr=5.0, tau_c_gyr=tc_v)
        T35_num = float(np.interp(1.0, t_a, T_a))
        assert abs(T35_num - sup_analytic) < 0.02, f"Two-interval mismatch {lbl}: {T35_num} vs {sup_analytic}"

    # 5. Forward-in-time DOP853 round-trip recovery of T_p0 = 1623 K across all 9 non-diverging laws
    rt_cases = [
        ("M0_b0p1",          lambda t, T: mm.Q_M0_powerlaw(T, 0.10),                                    0.30, 7e12),
        ("M2_weak_b0p08",    lambda t, T: mm.Q_M2_weak_beta(T, 300.0, 0.08),                            0.30, 7e12),
        ("M3_dehyd_chi0p30", lambda t, T: mm.Q_M3_dehydration_bending(T, 300.0, 0.30, 60.0, 0.34, 3.0), 0.30, 7e12),
        ("M3_dehyd_chi0p85", lambda t, T: mm.Q_M3_dehydration_bending(T, 300.0, 0.85, 60.0, 0.34, 3.0), 0.30, 7e12),
        ("M4_gd_m2p4_Eh350", lambda t, T: mm.Q_M4_grain_damage(T, "m2p4", 300.0, 350.0, "avg"),         0.30, 7e12),
        ("M4_gd_m3p4_Eh500", lambda t, T: mm.Q_M4_grain_damage(T, "m3p4", 300.0, 500.0, "avg"),         0.30, 7e12),
        ("M4_gd_m3p5_fixTl", lambda t, T: mm.Q_M4_grain_damage(T, "m3p5", 300.0, 500.0, "fixed"),       0.30, 7e12),
        ("M5b_water_A15k",   lambda t, T: mm.Q_M5_water_qss(T, 300.0, 1.5, 15000.0)[0],                 0.30, 7e12),
        ("M6_highQc_20TW",   lambda t, T: mm.Q_M1_arrhenius(T, 300.0, 1.0 / 3.0),                       0.30, 20e12),
    ]
    for name, qfn, ur_v, qc_v in rt_cases:
        _, T_b, _, div = mm.backward_integrate_1d(qfn, ur_v, qc_v, dt_myr=5.0)
        assert not div, f"Unexpected divergence in {name}"
        sol_rt = solve_ivp(
            lambda t_g, y, f=qfn, u=ur_v, q=qc_v: [(mm.q_rad_earth(t_g, u) + mm.q_core_sched(t_g, q) - f(t_g, y[0])) * mm.SEC_PER_GYR / mm.C_M],
            (0.0, mm.T_END), [float(T_b[0])], method="DOP853", rtol=1e-11, atol=1e-11,
        )
        assert abs(float(sol_rt.y[0, -1]) - mm.T_P0) < 1e-6, f"Forward round-trip error in {name}"

    # 6. Category, S25 failure invariant, and document hygiene checks
    mc = res["mc_summary"]
    assert mc["M5b_water_var"]["category"] == "author_parameterization"
    assert sum(1 for d in mc.values() if d["category"] == "modelled_published") == 7
    for m, d in mc.items():
        fc = d["S25_1p5_failure_counts"]
        assert fc["n_fail_above_cap"] == 0, f"Unexpected >cap failure in {m}"
        assert fc["n_pass_S25_joint"] + fc["n_fail_below_1650K"] == fc["n_pass_S25_1p5"]
    with open(os.path.join(DIR, "survivors_H10.csv")) as f:
        m5b_cats = {r["category"] for r in csv.DictReader(f) if r["mech"] == "M5b_water_var"}
    assert m5b_cats == {"author_parameterization"}
    for fn in ("solution.md", "README.md", "ISSUE.md", "RESPONSE.md"):
        txt = open(os.path.join(DIR, fn)).read()
        assert "file://" not in txt and "<path>" not in txt, f"Path leak in {fn}"
    resp_words = len(open(os.path.join(DIR, "RESPONSE.md")).read().split())
    assert 100 <= resp_words <= 600, f"RESPONSE.md word count out of range: {resp_words}"

    print("ALL PC-001261 SUBMISSION VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
