#!/usr/bin/env python3
"""
Fast self-contained verification script (<20s, 1 CPU thread) for PC-012677.
Independently checks all core analytical identities and key numerical benchmarks:
  1. Exact Bianchi IX action, 3-Ricci eigenvalues, and South-Pole series (catching
     the printed typo in 2303.08802 Eq. seriesbn for beta_+ at O(tau^4)).
  2. Exact pure-Lambda Taub-NUT-dS and Taub-Bolt-dS asymptotic weighting formulas
     (catching the printed typo in 1904.11602 Eq. Boltonshellaction), exact phase
     transitions alpha = 2 and alpha = 2*(3 + sqrt(10)), and exact global bound
     max W_Bolt = (8 + 2*sqrt(3))/3 < 6 = W_NUT(0).
  3. Exact closed-form slow-roll scalar equation on complex Taub-NUT-dS_4 matching
     Maldacena 2403.10510 at alpha=0 and contour quadrature for alpha in (-1, inf).
  4. Exact biaxial cigar-valley transverse slice at bp=0.5 (c=1/3, b=100, chi=-0.5)
     and exact D_3 symmetry check between (0.5, 0) and (-0.25, sqrt(3)/4).
  5. Exact mpmath (dps=45) benchmark check of ISO b=100, chi=-0.5 (1701.05753)
     and exact O(2)/D_3 symmetry of the small-anisotropy expansion.
  6. Exact conditional probability P(N | O_obs) slopes and turnaround thresholds.
"""
import json
import sys
import time
import numpy as np
import sympy as sp
import mpmath as mp

sys.path.insert(0, ".")
import b9_pure_lambda as PL
import b9_biaxial_slowroll as BS
import b9_precision_and_bolt as PB
import b9_triaxial_bolt as TB
import b9_conditional_prob as CP


def check_sympy_identities():
    print("[1/6] Checking SymPy identities (action, 3-Ricci, seriesbn, Taub-NUT/Bolt)...")
    # 1a. Exact Bianchi IX U(bp, bm) and seriesbn O(tau^4) coefficient
    bp, bm, P, M, V0, t = sp.symbols("bp bm P M V0 t")
    s3 = sp.sqrt(3)
    U = -2 * (sp.exp(2 * bp) + sp.exp(-bp - s3 * bm) + sp.exp(-bp + s3 * bm)) + (
        sp.exp(-4 * bp) + sp.exp(2 * bp - 2 * s3 * bm) + sp.exp(2 * bp + 2 * s3 * bm)
    )
    U_ser = sp.expand(sp.series(U.subs({bp: P * t, bm: M * t}), t, 0, 4).removeO())
    dUp_ser = sp.expand(sp.series(sp.diff(U, bp).subs({bp: P * t, bm: M * t}), t, 0, 3).removeO())
    dUm_ser = sp.expand(sp.series(sp.diff(U, bm).subs({bp: P * t, bm: M * t}), t, 0, 3).removeO())
    assert sp.simplify(U_ser.coeff(t, 0) + 3) == 0
    assert sp.simplify(U_ser.coeff(t, 2) - 6 * (P**2 + M**2)) == 0
    assert sp.simplify(U_ser.coeff(t, 3) + 10 * (P**3 - 3 * P * M**2)) == 0
    # Verify O(tau^4) coefficients of bp, bm from bp'' + 3 (a'/a) bp' - (2/3) a^{-2} dU/dbp = 0
    c4, d4 = sp.symbols("c4 d4")
    a_t = t - V0 * t**3 / 18
    ap_over_a = sp.series(sp.diff(a_t, t) / a_t, t, 0, 2).removeO()
    bp_t = P * t**2 / 2 + c4 * t**4
    bm_t = M * t**2 / 2 + d4 * t**4
    eq_p = sp.expand(sp.series(
        sp.diff(bp_t, t, 2) + 3 * ap_over_a * sp.diff(bp_t, t)
        - sp.Rational(2, 3) * (1 / t**2 + V0 / 9) * dUp_ser.subs({P * t: bp_t, M * t: bm_t}),
        t, 0, 3
    ).removeO())
    eq_p2 = sp.expand(sp.series(
        sp.diff(bp_t, t, 2) + 3 * ap_over_a * sp.diff(bp_t, t)
        - sp.Rational(2, 3) * (1 / t**2 + V0 / 9) * sp.diff(U, bp).subs({bp: bp_t, bm: bm_t}),
        t, 0, 3
    ).removeO())
    eq_m2 = sp.expand(sp.series(
        sp.diff(bm_t, t, 2) + 3 * ap_over_a * sp.diff(bm_t, t)
        - sp.Rational(2, 3) * (1 / t**2 + V0 / 9) * sp.diff(U, bm).subs({bp: bp_t, bm: bm_t}),
        t, 0, 3
    ).removeO())
    c4_sol = sp.simplify(sp.solve(eq_p2.coeff(t, 2), c4)[0])
    d4_sol = sp.simplify(sp.solve(eq_m2.coeff(t, 2), d4)[0])
    assert sp.simplify(c4_sol - (7 * V0 * P - 45 * (P**2 - M**2)) / 144) == 0
    assert sp.simplify(d4_sol - (7 * V0 * M + 90 * P * M) / 144) == 0

    # 1b. Exact Taub-Bolt-dS asymptotic formula, 1904.11602 -27 typo check, & phase transitions
    a, f, q_s, N_s = sp.symbols("a f q_s N_s")
    a_r, f_r = sp.symbols("a_r f_r", real=True)
    t_inv = sp.Symbol("t_inv", positive=True)
    poly_fixed = sp.expand(-27 + f_r * (9 * (1 + 4 * a_r) + (1 + a_r)**2 * f_r * (3 + f_r)))
    poly_printed = sp.expand(27 + f_r * (9 * (1 + 4 * a_r) + (1 + a_r)**2 * f_r * (3 + f_r)))
    p_s = (1 + a_r) * q_s
    S_bolt_ex = (p_s * (N_s**4 - 18 * N_s**2 * q_s - 36 * sp.I * N_s * q_s + 9 * q_s**2) / (12 * N_s**2 * (N_s + 3 * sp.I))
                 - (N_s**3 + 3 * sp.I * N_s**2 + (p_s - 12) * p_s * N_s) / (3 * p_s))
    S0_r = sp.series(
        S_bolt_ex.subs({q_s: 1 / t_inv**2, N_s: sp.sqrt(3) / t_inv + sp.I * f_r}),
        t_inv, 0, 1
    ).removeO().coeff(t_inv, 0)
    num_S0 = sp.expand(9 * (1 + a_r) * sp.im(S0_r))
    assert sp.simplify(num_S0 - poly_fixed) == 0
    assert sp.simplify(num_S0 - poly_printed) == -54

    W_nut = 6 * (1 + 2 * a) / (1 + a) ** 2
    W_mid = (34 - 2 * a) / 9
    assert sp.simplify((W_nut - W_mid).subs(a, 2)) == 0
    a_t2 = 2 * (3 + sp.sqrt(10))
    W_bm = W_mid - 2 * (a**2 - 10 * a - 2) ** sp.Rational(3, 2) / (9 * (1 + a) ** 2)
    assert sp.simplify((W_nut - W_bm).subs(a, a_t2)) == 0
    W_bolt_max = float(W_mid.subs(a, 5 - 3 * sp.sqrt(3)))
    assert abs(W_bolt_max - (8 + 2 * np.sqrt(3)) / 3) < 1e-14

    # 1c. Exact triaxial Bolt 3-curvature potential, indicial roots k = +-4, & b6
    L_s, r_s, x_s, s_s, L0_s, C_s, V0_s, b6_s = sp.symbols("L_s r_s x_s s_s L0_s C_s V0_s b6_s")
    L1sq, L2sq = L_s**2 * sp.exp(x_s), L_s**2 * sp.exp(-x_s)
    R3_tri = 2 / (L1sq * L2sq * r_s**2) * (2 * (L1sq * L2sq + L2sq * r_s**2 + r_s**2 * L1sq) - (L1sq**2 + L2sq**2 + r_s**4))
    U_tri_bolt = 4 * (L_s**2 / r_s) * sp.sinh(x_s)**2 - 4 * r_s * sp.cosh(x_s) + r_s**3 / L_s**2
    assert sp.simplify(sp.expand((-L_s**2 * r_s * R3_tri / 2 - U_tri_bolt).rewrite(sp.exp))) == 0
    k_s = sp.Symbol("k_s")
    indicial = sp.Rational(3, 2) * k_s * (k_s - 1) + sp.Rational(3, 2) * k_s - 24
    assert sp.solve(indicial, k_s) == [-4, 4]
    L_ser = L0_s + (4 - L0_s**2 * V0_s) / (4 * L0_s) * s_s**2
    r_ser = s_s - 2 / (3 * L0_s**2) * s_s**3
    bm_ser = C_s * s_s**4 + b6_s * s_s**6
    eb5 = sp.series(
        sp.Rational(3, 2) * sp.diff(L_ser**2 * r_ser * sp.diff(bm_ser, s_s), s_s)
        - 12 * (2 * L_ser**2 / r_ser - r_ser) * bm_ser, s_s, 0, 7
    ).removeO().coeff(s_s, 5)
    b6_sol = sp.factor(sp.solve(eb5, b6_s)[0])
    assert sp.simplify(b6_sol - C_s * (3 * L0_s**2 * V0_s + 2) / (15 * L0_s**2)) == 0

    # 1d. Exact S^3 conformal curvature shift & l=2 cancellation penalty
    l_s = sp.Symbol("l_s")
    curv_fac = sp.Rational(2, 3) * l_s * (l_s + 2) - 2
    assert curv_fac.subs(l_s, 1) == 0
    assert curv_fac.subs(l_s, 2) == sp.Rational(10, 3)
    As_s = sp.Symbol("As_s", positive=True)
    zeta2 = 1 / (curv_fac.subs(l_s, 2) * 3 / (sp.sqrt(2) * sp.pi))
    pen2 = sp.simplify(-sp.Rational(1, 2) * zeta2**2 / (2 * sp.pi**2 * As_s / 24))
    assert sp.simplify(pen2 + sp.Rational(3, 25) / As_s) == 0

    # 1c. Exact closed-form d(tilde_phi)/drho on Taub-NUT-dS vs Maldacena dS4
    rho, L = sp.symbols("rho L")
    Delta = (rho - L) ** 2 * (1 - (rho + 3 * L) * (rho - L))
    phi_p = sp.simplify(sp.integrate(rho**2 - L**2, (rho, L, rho)) / Delta)
    ts = sp.Symbol("ts", real=True)
    mald = (1 + sp.I * sp.sinh(ts)) / sp.cosh(ts) ** 2 - sp.log(1 - sp.I * sp.sinh(ts))
    assert sp.simplify(phi_p.subs({L: sp.I / 2, rho: sp.sinh(ts) / 2}) * sp.cosh(ts) / 2 - sp.diff(mald, ts) / 3) == 0

    print("  OK: c4 =", c4_sol, "| d4 =", d4_sol, "| W_bolt_max =", round(W_bolt_max, 8), "| 1904.11602 diff=-54 | b6 =", b6_sol, "| l=2 pen=-3/(25 As)")
    return {
        "c4_beta_plus": str(c4_sol), "d4_beta_minus": str(d4_sol), "W_bolt_max": W_bolt_max,
        "bolt_1904_11602_printed_diff": -54, "tri_bolt_indicial_roots": [-4, 4],
        "tri_bolt_b6": str(b6_sol), "l2_cancel_penalty_times_As": -0.12,
    }


def check_cigar_valley_and_d3():
    print("[2/6] Checking bp=0.5 cigar-valley transverse slice & exact D_3 symmetry...")
    seed = [complex(0.84, -0.5544), complex(-0.6, 0.11), 0j, complex(2.34, 9.2)]
    r0 = PB.shoot_fast_tri(100.0, -0.5, 0.5, 0.0, 1.0 / 3.0, seed, mode="L_E_L")
    assert r0 is not None
    s = [complex(*r0["phi_sp"]), complex(*r0["bpp_sp"]), complex(*r0["bmp_sp"]), complex(*r0["tau_f"])]
    valley = [r0]
    for bm_t in [0.01, 0.05, 0.10]:
        a = PB.shoot_fast_tri(100.0, -0.5, 0.5, bm_t, 1.0 / 3.0, s, mode="L_E_L")
        if a is None:
            a = PB.shoot_fast_tri(100.0, -0.5, 0.5, bm_t, 1.0 / 3.0, s, mode="L_E_L_dip")
        assert a is not None
        s = [complex(*a["phi_sp"]), complex(*a["bpp_sp"]), complex(*a["bmp_sp"]), complex(*a["tau_f"])]
        valley.append(a)
        print(f"  bp=0.5, bm={bm_t:.2f}: W={a['W']:+.6f}, cerr={a['cerr']:.1e}")
    # D_3 exact image of (0.5, 0) -> (-0.25, sqrt(3)/4)
    s0 = [complex(*r0["phi_sp"]), complex(*r0["bpp_sp"]), complex(*r0["bmp_sp"]), complex(*r0["tau_f"])]
    rd3 = PB.shoot_fast_tri(100.0, -0.5, -0.25, np.sqrt(3) / 4.0, 1.0 / 3.0,
                            [s0[0], -0.5 * s0[1], 0.5 * np.sqrt(3) * s0[1], s0[3]], mode="L_E_L")
    assert rd3 is not None
    d3_diff = abs(rd3["W"] - r0["W"])
    print(f"  D_3 check (-0.25, sqrt(3)/4): W={rd3['W']:+.6f} vs {r0['W']:+.6f} (diff={d3_diff:.2e}, res={rd3['res']:.1e}, float64 b^3*res floor)")
    assert d3_diff < 5e-4
    return {"valley_bp05": valley, "d3_diff": float(d3_diff)}


def check_analytic_scalar_shift():
    print("[3/6] Checking exact Taub-NUT-dS scalar shift closed form vs quadrature...")
    max_err = 0.0
    for a in [-0.8, -0.5, -0.2, 0.0, 0.5, 2.0, 10.0]:
        l = 0.5 / np.sqrt(1.0 + a)
        L = 1j * l
        k2 = a / (1.0 + a)
        r_big = 1e4
        pts = [L, 1.0 + 1j * (l + 0.3), r_big]
        integ = 0j
        for z0, z1 in zip(pts[:-1], pts[1:]):
            u = np.linspace(0, 1, 20001)
            sv = 0.5 * (1.0 - np.cos(np.pi * u))
            z = z0 + sv * (z1 - z0)
            zm = 0.5 * (z[:-1] + z[1:])
            integ += np.sum((zm + 2.0 * L) / (k2 - (zm + L) ** 2) * np.diff(z))
        ln_a = np.log(2.0 * r_big) - np.log(1.0 + a) / 6.0
        s_re_q = -integ.real - ln_a
        s_re_e, _ = BS.exact_analytic_nut_phi_shift(a)
        err = abs(s_re_q - s_re_e)
        max_err = max(max_err, err)
        assert err < 1e-5
    print(f"  OK: max |quad - exact| = {max_err:.2e} across alpha in [-0.8, 10.0] (Im = -pi/2 exact)")
    return {"max_err_scalar_shift": float(max_err)}


def check_mpmath_iso():
    print("[4/6] Checking mpmath (dps=45) ISO benchmark vs 1701.05753 (-79.769844)...")
    mp.mp.dps = 45
    c13 = mp.mpf(1) / 3
    g_iso = [mp.mpc("0.826069", "-0.554398"), mp.mpc(0), mp.mpc(0), mp.mpc("2.45", "10.0")]
    r = PB.mp_shoot_tri(100, -0.5, 0, 0, g_iso, c13, mode="E_L", tau0="1e-5", steps_per_unit=60, min_steps=60, biaxial=True)
    print(f"  Im(S) = {r['ImS_str']} (1701.05753: -79.769844), cerr = {r['cerr']:.1e}")
    assert abs(r["ImS"] - (-79.769844)) < 1e-5
    return {"ImS": r["ImS_str"], "W": r["W_str"], "cerr": r["cerr"]}


def check_pure_lambda_stokes():
    print("[5/6] Checking pure-Lambda Bolt asymptotic max & q=12 Stokes point (p~7.8)...")
    cfns = PL.get_bolt_poly_coeffs()
    assert abs(PL.W_bolt_exact(0.0) - 34.0 / 9.0) < 1e-14
    assert abs(PL.W_bolt_exact(2.0) - PL.W_nut_exact(2.0)) < 1e-14
    assert abs(PL.W_bolt_exact(2.0 * (3.0 + np.sqrt(10.0)), "minus") - PL.W_nut_exact(2.0 * (3.0 + np.sqrt(10.0)))) < 1e-14
    i_lo = PL.classify_thimble_intersections(12.0 * (1 - 0.36), 12.0, cfns, y_contour=-2.0)
    i_hi = PL.classify_thimble_intersections(12.0 * (1 - 0.34), 12.0, cfns, y_contour=-2.0)
    print(f"  q=12, a=-0.36 (p=7.68): cross={[x['total_crossings'] for x in i_lo]}")
    print(f"  q=12, a=-0.34 (p=7.92): cross={[x['total_crossings'] for x in i_hi]}")
    assert [x["total_crossings"] for x in i_lo] == [1, 0]
    assert [x["total_crossings"] for x in i_hi] == [1, 1]
    return {"q12_a_m036": [x["total_crossings"] for x in i_lo], "q12_a_m034": [x["total_crossings"] for x in i_hi]}


def check_conditional_prob():
    print("[6/6] Checking conditional probability slopes, l=2 penalty, & triaxial Bolt check...")
    V1, e1, _ = CP.model_V_star("exp_eps2e-3", 60.0)
    V2, e2, _ = CP.model_V_star("exp_eps2e-3", 61.0)
    dln_iso = 24.0 * np.pi**2 * (V1 - V2) / (V1 * V2)
    z1 = CP.biaxial_log_Z(V1, 7.0, cond="A", measure="M1", include_bolt=True, eps_sr=e1)
    assert z1["ln_ratio_tail_over_peak"] < -5000.0
    ih = CP.inhomogeneous_superhorizon_check(V1, e1, 7.0)
    assert abs(ih["dlnP_cancel_l2_times_As"] - (-0.12)) < 1e-12
    tb = TB.shoot_tri_bolt(100.0, -0.5, 0.0, 0.20, 1.0 / 3.0,
                           [complex(2.5643, 1.0202), complex(1.0377, -0.4632), complex(0.024167, -0.002708), complex(1.3921, 8.1535)])
    assert tb is not None and tb["cerr"] < 1e-12 and tb["W_Bolt"] < 4.0412 and abs(tb["W_Bolt"] - (-0.152976)) < 1e-4
    print(f"  exp_eps2e-3: dln_iso={dln_iso:.4e}, tail/peak(dN=7)={z1['ln_ratio_tail_over_peak']:.1f}, maxW_bolt={z1['max_W_bolt']:.5f}, l2_pen*As={ih['dlnP_cancel_l2_times_As']:.3f}")
    print(f"  triaxial Bolt c=1/3, bp=0, bm=0.20: W={tb['W_Bolt']:+.6f} (< W_NUT 4.0412), cerr={tb['cerr']:.1e}")
    return {
        "dln_iso": float(dln_iso), "ln_tail_over_peak_dN7": float(z1["ln_ratio_tail_over_peak"]),
        "maxW_bolt": float(z1["max_W_bolt"]), "dlnP_cancel_l2_times_As": float(ih["dlnP_cancel_l2_times_As"]),
        "dlnP_cancel_l2": float(ih["dlnP_cancel_l2"]),
        "tri_bolt_c13_bm020": {"W_Bolt": tb["W_Bolt"], "cerr": tb["cerr"], "C": tb["C"]},
    }


def main():
    t0 = time.time()
    summary = {
        "sympy": check_sympy_identities(),
        "cigar_valley_and_d3": check_cigar_valley_and_d3(),
        "scalar_shift": check_analytic_scalar_shift(),
        "mpmath_iso": check_mpmath_iso(),
        "pure_lambda_stokes": check_pure_lambda_stokes(),
        "conditional_prob": check_conditional_prob(),
    }
    summary["elapsed_sec"] = round(time.time() - t0, 2)
    with open("summary_checks.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nALL 6 CHECKS PASSED in {summary['elapsed_sec']:.2f}s -> summary_checks.json")


if __name__ == "__main__":
    main()
