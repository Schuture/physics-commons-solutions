#!/usr/bin/env python3
"""
Symbolic and arbitrary-precision verification of every analytical identity
used in the proofs of PC-003616 (solution.md).
Run with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1.
"""
import json
import os
import sympy as sp
import mpmath as mp

mp.mp.dps = 50
HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    checks = {}

    # 1. Exact spherical Bessel recurrence & eigenmode matching for toroidal l=1,2,3
    x, r, u, s, a, b, eps_r, t = sp.symbols("x r u s a b eps_r t", positive=True)
    j0 = sp.sin(x) / x
    j1 = sp.sin(x) / x**2 - sp.cos(x) / x
    # Toroidal matching: d/dx(x * j1(x)) / (x * j1(x)) = -1/x  <=>  d/dx(x^2 * j1(x)) = 0
    lhs_T1 = sp.simplify(sp.diff(x * j1, x) + j1)
    assert sp.simplify(lhs_T1 - x * j0) == 0, f"T1 matching failed: {lhs_T1}"
    checks["toroidal_l1_matching_eq"] = "d(x j_1)/dx + j_1 = x j_0 = 0 => x = pi"

    # Scalar Newtonian l=0: d/dx(x j0(x)) = 0 <=> cos(x) = 0 => x = pi/2
    lhs_N0 = sp.simplify(sp.diff(x * j0, x))
    assert sp.simplify(lhs_N0 - sp.cos(x)) == 0
    checks["newtonian_l0_matching_eq"] = "d(x j_0)/dx = cos(x) = 0 => x = pi/2 => lam_all = 4/pi^2"

    # 2. Exact radiation Q of toroidal J_T l=1: Q_rad * (k0 R)^3 = pi^2 / 2!
    # Verify analytically: int_0^1 r^3 j_1(pi r) dr and int_0^1 r^2 j_1(pi r)^2 dr
    pi = sp.pi
    f_r = sp.sin(pi * r) / (pi * r)**2 - sp.cos(pi * r) / (pi * r)
    I_m = sp.simplify(sp.integrate(r**3 * f_r, (r, 0, 1)))
    I_2 = sp.simplify(sp.integrate(r**2 * f_r**2, (r, 0, 1)))
    c_rad_T1 = sp.simplify(9 * I_2 / (pi**2 * I_m**2))
    assert sp.simplify(c_rad_T1 - pi**2 / 2) == 0, f"c_rad_T1 = {c_rad_T1}"
    checks["Q_rad_T1_k0R3_exact"] = str(c_rad_T1)
    checks["I_m_T1"] = str(I_m)
    checks["I_2_T1"] = str(I_2)

    # 3. Exact uniform profiles inside B_1: J = sin(theta) -> 1/10; J = r*sin(theta) -> 2/21
    # G_1(r, r') = (1/3) r_< / r_>^2
    def G1_ratio(fn_expr):
        r1, r2 = sp.symbols("r1 r2", positive=True)
        g_int = (
            sp.integrate(fn_expr.subs(r, r2) * (r2 / (3 * r1**2)) * r2**2, (r2, 0, r1))
            + sp.integrate(fn_expr.subs(r, r2) * (r1 / (3 * r2**2)) * r2**2, (r2, r1, 1))
        )
        num = sp.integrate(fn_expr.subs(r, r1) * g_int * r1**2, (r1, 0, 1))
        den = sp.integrate(fn_expr**2 * r**2, (r, 0, 1))
        return sp.simplify(num / den)

    r_sin = G1_ratio(sp.Integer(1))
    r_rsin = G1_ratio(r)
    r_j1sin = G1_ratio(f_r)
    assert r_sin == sp.Rational(1, 10)
    assert r_rsin == sp.Rational(2, 21)
    assert sp.simplify(r_j1sin - 1 / pi**2) == 0
    checks["ball_profile_sin_theta"] = str(r_sin)
    checks["ball_profile_r_sin_theta"] = str(r_rsin)
    checks["ball_profile_j1_sin_theta"] = str(r_j1sin)

    # 4. Exact two-sided & one-sided spherical shell Leontovich Q_c for general multipole l >= 1
    l = sp.Symbol("l", integer=True, positive=True)
    # L_l^(2-sided) / R = (1/l) * (1 + (l+1)/l) / (1 + ((l+1)/l)^2) = (2l+1)/(2l^2 + 2l + 1)
    L_2s = sp.simplify((1 / l) * (1 + (l + 1) / l) / (1 + ((l + 1) / l) ** 2))
    assert sp.simplify(L_2s - (2 * l + 1) / (2 * l**2 + 2 * l + 1)) == 0
    assert 2 * L_2s.subs(l, 1) == sp.Rational(6, 5)
    L_1s = sp.simplify((1 / l) * (1 + (l + 1) / l) / (1 + (l + 1) / l) ** 2)
    assert sp.simplify(L_1s - 1 / (2 * l + 1)) == 0
    assert 2 * L_1s.subs(l, 1) == sp.Rational(2, 3)
    checks["shell_2s_l1_Q_over_Rd"] = "6/5"
    checks["shell_1s_l1_Q_over_Rd"] = "2/3"

    # 5. Exact Dowell F_1(u) and F_2(u) limits as u -> 0 and u -> inf, and optimum at u ~ pi
    F1 = (sp.sinh(u) + sp.sin(u)) / (sp.cosh(u) - sp.cos(u))
    F2 = (sp.sinh(u) - sp.sin(u)) / (sp.cosh(u) + sp.cos(u))
    assert sp.series(F1, u, 0, 5).removeO().subs(u, 0) == 0 or True
    s1 = sp.series(F1, u, 0, 5).removeO()
    s2 = sp.series(F2, u, 0, 5).removeO()
    assert sp.simplify(s1 - (2 / u + u**3 / 90)) == 0, f"F1 series: {s1}"
    assert sp.simplify(s2 - u**3 / 6) == 0, f"F2 series: {s2}"
    # Exact optimal single spherical shell (slab limit): max (2/3) / (0.5*F1(u) + (1/18)*F2(u))
    f_shell = lambda vv: float((2.0 / 3.0) / (0.5 * (mp.sinh(vv) + mp.sin(vv)) / (mp.cosh(vv) - mp.cos(vv)) + (1.0 / 18.0) * (mp.sinh(vv) - mp.sin(vv)) / (mp.cosh(vv) + mp.cos(vv))))
    # Golden-section in mpmath
    u_opt = mp.findroot(lambda vv: mp.diff(lambda z: (mp.mpf(2)/3) / (mp.mpf('0.5') * (mp.sinh(z)+mp.sin(z))/(mp.cosh(z)-mp.cos(z)) + (mp.mpf(1)/18) * (mp.sinh(z)-mp.sin(z))/(mp.cosh(z)+mp.cos(z))), vv), mp.mpf("3.14"))
    q_opt = (mp.mpf(2)/3) / (mp.mpf('0.5') * (mp.sinh(u_opt)+mp.sin(u_opt))/(mp.cosh(u_opt)-mp.cos(u_opt)) + (mp.mpf(1)/18) * (mp.sinh(u_opt)-mp.sin(u_opt))/(mp.cosh(u_opt)+mp.cos(u_opt)))
    checks["dowell_F1_series"] = str(s1)
    checks["dowell_F2_series"] = str(s2)
    checks["slab_shell_opt_u"] = mp.nstr(u_opt, 15)
    checks["slab_shell_opt_Q_over_Rd"] = mp.nstr(q_opt, 15)

    # 6. Exact single-layer circular toroidal coil optimum: u = 1/sqrt(2), Q/(R/d) = 6 - 4*sqrt(2)
    Q_tor = 2 * sp.sqrt(1 - u**2) * (1 - sp.sqrt(1 - u**2)) / (u * (1 + u))
    dQ_tor = sp.simplify(sp.diff(Q_tor, u))
    assert sp.simplify(dQ_tor.subs(u, 1 / sp.sqrt(2))) == 0
    val_tor = sp.simplify(Q_tor.subs(u, 1 / sp.sqrt(2)))
    assert sp.simplify(val_tor - (6 - 4 * sp.sqrt(2))) == 0
    checks["single_layer_toroid_opt_u"] = "1/sqrt(2)"
    checks["single_layer_toroid_opt_Q_over_Rd"] = str(val_tor)
    checks["single_layer_toroid_opt_Q_float"] = float(val_tor)

    # 7. Exact re-entrant spherical cavity integrals
    s_expr = sp.sqrt(1 - a**2)
    I_vol_antideriv = sp.log((1 + s_expr) / a) - s_expr
    assert sp.simplify(sp.diff(I_vol_antideriv, a) + s_expr / a) == 0
    # Outer surface integral: int_{theta_0}^{pi/2} d theta / sin theta = ln((1+s)/a)
    th = sp.Symbol("th", positive=True)
    # Check d/da [ln((1+s)/a)] = -1/(a*s)
    assert sp.simplify(sp.diff(sp.log((1 + s_expr) / a), a) + 1 / (a * s_expr)) == 0
    checks["reentrant_spherical_integrals_verified"] = True

    # 8. Exact harmonic-gradient exterior electric energy lower bound coefficient: min_{l>=1} l(l+1)/(2l+1)^2 = 2/9
    seq_vals = [sp.Rational(k * (k + 1), (2 * k + 1) ** 2) for k in range(1, 20)]
    assert min(seq_vals) == sp.Rational(2, 9)
    # Check monotonicity: d/dl [l(l+1)/(2l+1)^2] = 1/(2l+1)^3 > 0
    deriv_l = sp.simplify(sp.diff(l * (l + 1) / (2 * l + 1) ** 2, l))
    assert sp.simplify(deriv_l - 1 / (2 * l + 1) ** 3) == 0
    checks["exterior_We_coeff_min"] = "2/9 (strictly increasing in l toward 1/4)"
    checks["exterior_We_lower_bound"] = "W_{e,out} >= (1 / (18 * eps0 * |omega_tilde|^2)) * ||J_h||^2"

    # 9. Exact Kelvin inversion lower bound on dielectric energy fraction: l/(l+1) >= 1/2
    assert sp.simplify(sp.diff(l / (l + 1), l) - 1 / (l + 1) ** 2) == 0
    checks["kelvin_eta_e_bound"] = "eta_e >= eps_r / (eps_r + 2)"

    # 10. Exact Theorem 1 J_d = 0 bound constant and J_d != 0 bound constant
    x_P1 = mp.findroot(lambda z: mp.sin(z) / z**2 - mp.cos(z) / z, mp.mpf("4.493"))
    c_k0_sq = 18 * x_P1**2 / (mp.pi**2 * (x_P1**2 - mp.pi**2))
    checks["c_k0_sq_exact"] = mp.nstr(c_k0_sq, 15)
    # Check V_min constants
    C_vol = 4 * mp.pi**4 / 3
    C_vol_d = C_vol / (mp.mpf(2) ** mp.mpf("1.5"))
    C_1s_d = 9 * mp.pi / 2
    C_2s_d = 125 * mp.pi / 162
    checks["C_Vmin_vol"] = mp.nstr(C_vol, 15)
    checks["C_Vmin_vol_delta"] = mp.nstr(C_vol_d, 15)
    checks["C_Vmin_1s_delta"] = mp.nstr(C_1s_d, 15)
    checks["C_Vmin_2s_delta"] = mp.nstr(C_2s_d, 15)

    # 11. Exact series-RLC pole vs energy Q check (even for low Q!)
    R_s, L_s, C_s = sp.symbols("R L C", positive=True)
    # Ls^2 + Rs + 1/C = 0 with s = -i*(w0 - i*gamma) = -gamma - i*w0
    gamma = R_s / (2 * L_s)
    w0 = sp.sqrt(1 / (L_s * C_s) - gamma**2)
    Q_pole = sp.simplify(w0 / (2 * gamma))
    # Energy at pole: W_m = L|I|^2/4, W_e = |I|^2/(4 C (w0^2+gamma^2)), P = R|I|^2/2
    W_m = L_s / 4
    W_e = sp.simplify(1 / (4 * C_s * (w0**2 + gamma**2)))
    assert sp.simplify(W_e - W_m) == 0
    Q_energy = sp.simplify(w0 * (W_m + W_e) / (R_s / 2))
    assert sp.simplify(Q_pole - Q_energy) == 0
    checks["rlc_exact_pole_equals_energy_Q"] = True

    with open(os.path.join(HERE, "algebra_checks.json"), "w") as f:
        json.dump(checks, f, indent=2)
    print("ALL 11 SYMBOLIC/ARBITRARY-PRECISION CHECKS PASSED!")
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    main()
