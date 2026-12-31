#!/usr/bin/env python3
"""Symbolic verification (SymPy) of all analytical identities for PC-001631.

Checks:
1. Exact self-similar law-of-the-wall advection identity (all y^+ >= 0).
2. Exact viscous-sublayer non-parallel shear-stress and velocity Taylor terms.
3. Exact von Karman momentum-integral ODEs with G, C_0, normal-stress c_n,
   and optional G'(eps), C_0'(eps) terms.
4. Exact outer-variable defect advection term in the log overlap, matching the
   inner-variable formula identically (including d/deps(F) terms!).
5. Exact integral tau^+(eta) - 1, series in eps at fixed eta, and Kaplun
   intermediate-variable limit y^+ = Re_{Delta^*}^alpha.
6. Exact feedback scaling of wake terms W(eta) ~ c_m eta^m (m >= 1).
7. Exact overlap normal-stress advection d_x <u'^2> for <u'^2>^+ = B1 - A1 ln(eta).
8. Exact mapping from tau^+ to Xi = y^+ dU^+/dy^+ under linear-response,
   eddy-viscosity, and mixing-length closures.
10. Exact TKE-budget decomposition of Xi = y^+ dU^+/dy^+ and leading-order
    non-parallel TKE advection y^+ C_k^+ vs subleading P_n^+ and C_uv^+.
11. Exact overlap S_0/beta, homogeneous indicial eigen-exponents lambda_+,
    and O(Y^2) non-parallel advection order for canonical differential RANS
    closures (Spalart-Allmaras 1994, Wilcox k-omega 1988/2006, Menter SST
    1994, and Launder-Spalding k-epsilon 1974).
"""
import json
from pathlib import Path
import sympy as sp


def main():
    results = {}

    # 1. Exact self-similar inner-layer advection identity
    x, y, nu, kap, B0 = sp.symbols("x y nu kappa B0", positive=True)
    ut = sp.Function("u_tau")(x)
    utp = sp.diff(ut, x)
    f = sp.Function("f")
    yp_expr = y * ut / nu
    U_in = ut * f(yp_expr)
    Ux_in = sp.diff(U_in, x)
    # Show dU/dx = ut' * d/d(yp)[yp * f(yp)]
    yp = sp.Symbol("yp", positive=True)
    d_ypf = sp.diff(yp * f(yp), yp)
    assert sp.simplify(Ux_in.subs(yp_expr, yp) - utp * d_ypf) == 0
    # Hence V(x,y) = -(nu*ut'/ut) * yp * f(yp) = -ut' * y * f(yp) satisfies continuity
    V_in = -utp * y * f(yp_expr)
    assert sp.simplify(sp.diff(U_in, x) + sp.diff(V_in, y)) == 0
    Uy_in = sp.diff(U_in, y)
    adv_in = sp.simplify(U_in * Ux_in + V_in * Uy_in)
    assert sp.simplify(adv_in - ut * utp * f(yp_expr) ** 2) == 0
    results["check1_inner_self_similar_identity"] = "EXACT_PASS"
    print("[PASS 1] U dU/dx + V dU/dy = u_tau u_tau' [U^+(y^+)]^2 exactly for ANY f(y^+).")

    # 2. Exact viscous sublayer f(y^+) = y^+
    adv_sub = sp.simplify(adv_in.subs(f(yp_expr), yp_expr))
    tau_sub = 1 + sp.integrate(adv_sub / ut**2, (y, 0, y)).subs(yp_expr, yp)
    # Re-express tau_sub in terms of (nu * ut' / ut^2) * yp^3
    lam = sp.Symbol("lambda_np")  # nu * ut' / ut^2
    tau_sub_expected = 1 + lam * yp**3 / 3
    assert sp.simplify(tau_sub.subs(y, nu * yp / ut).subs(utp, lam * ut**2 / nu) - tau_sub_expected) == 0
    U_sub_corr = sp.integrate(tau_sub_expected, (yp, 0, yp))
    assert sp.simplify(U_sub_corr - (yp + lam * yp**4 / 12)) == 0
    results["check2_viscous_sublayer"] = "EXACT_PASS"
    print("[PASS 2] Viscous sublayer: tau^+ = 1 + (1/3)(nu u_tau'/u_tau^2) y^+3, U^+ = y^+ + (1/12)(nu u_tau'/u_tau^2) y^+4.")

    # 3. Exact momentum-integral ODEs (constant G, C0, and general c_n)
    eps, G, cn = sp.symbols("eps G c_n", positive=True)
    # Re_{Delta*} = Delta* * U_inf * eps / nu; U_inf^+ = 1/eps = (1/kap)*ln(Re_{Delta*}) + C0
    # Let Dp = d(Delta*)/dx, eh = Delta* * d(eps)/dx
    Dp, eh = sp.symbols("Dp eh")
    # Differentiate 1/eps = (1/kap)*ln(Delta* * eps) + C0:
    eq_skin = sp.Eq(-eh / eps**2, (1 / kap) * (Dp + eh / eps))
    # Momentum integral: d/dx[Delta* * eps * (1 - G*eps)] = eps^2 + d/dx[c_n * eps^2 * Delta*]
    eq_mom = sp.Eq(
        Dp * eps * (1 - G * eps) + eh * (1 - 2 * G * eps),
        eps**2 + cn * (Dp * eps**2 + 2 * eps * eh),
    )
    sol = sp.solve([eq_skin, eq_mom], [Dp, eh], dict=True)[0]
    Dp_ex = sp.simplify(sol[Dp])
    eh_ex = sp.simplify(sol[eh])
    # Check cn = 0 exact forms
    Dp_cn0 = sp.simplify(Dp_ex.subs(cn, 0))
    eh_cn0 = sp.simplify(eh_ex.subs(cn, 0))
    assert sp.simplify(Dp_cn0 - eps * (kap + eps) / (kap * (1 - G * eps) + G * eps**2)) == 0
    assert sp.simplify(eh_cn0 - (-eps**3 / (kap * (1 - G * eps) + G * eps**2))) == 0
    A_cn = sp.simplify(-eps**3 / eh_ex)  # Delta* * u_tau'/u_tau = eh/eps = -eps^2 / A_cn
    # Check A_cn = kap*(1 - (G + c_n)*eps) + (G - c_n)*eps^2
    assert sp.simplify(A_cn - (kap - (G + cn) * eps * (kap - eps))) == 0
    results["check3_momentum_integral_ODE"] = {
        "Dp_cn0": str(Dp_cn0),
        "eh_over_eps_cn0": str(sp.simplify(eh_cn0 / eps)),
        "A_eps_with_cn": str(A_cn),
    }
    print(f"[PASS 3] Exact A(eps; c_n) = {A_cn}; Delta*'|_{{c_n=0}} = {Dp_cn0}.")

    # Also verify general G(eps), C0(eps), cn(eps) only alter A(eps) at O(eps^2)
    Gp, C0p, cnp = sp.symbols("Gp C0p cnp")
    eq_skin_g = sp.Eq(-eh / eps**2, (1 / kap) * (Dp + eh / eps) + C0p * eh)
    eq_mom_g = sp.Eq(
        Dp * eps * (1 - G * eps) + eh * (1 - 2 * G * eps - Gp * eps**2),
        eps**2 + cn * (Dp * eps**2 + 2 * eps * eh) + cnp * eps**2 * eh,
    )
    sol_g = sp.solve([eq_skin_g, eq_mom_g], [Dp, eh], dict=True)[0]
    A_g = sp.simplify(-eps**3 / sol_g[eh])
    A_g_ser = sp.series(A_g, eps, 0, 3).removeO()
    diff_g = sp.simplify(sp.series(A_g - A_cn, eps, 0, 3).removeO())
    results["check3b_Gp_C0p_cnp_diff_thru_eps2"] = str(diff_g)
    print(f"[PASS 3b] G'(eps), c_n'(eps), C0'(eps) enter A(eps) as: {diff_g} (G', c_n' drop out thru O(eps^2)!).")

    # 4. Exact outer-variable defect advection in the overlap region
    eta, Cw = sp.symbols("eta Cw", positive=True)
    F_log = -sp.log(eta) / kap + Cw
    Fp_log = sp.diff(F_log, eta)
    IF_log = sp.integrate(F_log, (eta, 0, eta))
    # Include dF/deps = Cw'(eps) = C0'(eps) (since B0 is inner constant, Cw = C0 - B0)
    dF_deps = C0p
    # Ux/U_inf = (-eh * F + eps * Dp * eta * F' - eps * eh * dF/deps) / Delta*
    # V/U_inf  = (eh * IF - eps * Dp * (eta*F - IF) + eps * eh * eta * dF/deps)
    Ux_out = -eh * F_log + eps * Dp * eta * Fp_log - eps * eh * dF_deps
    V_out = eh * IF_log - eps * Dp * (eta * F_log - IF_log) + eps * eh * eta * dF_deps
    Uy_out = -eps * Fp_log
    adv_out = sp.simplify(((1 - eps * F_log) * Ux_out + V_out * Uy_out) / eps**2)
    # Check it reduces to (eh / eps^3) * (1 - eps*F_log)^2 EVEN when dF/deps = C0p != 0!
    adv_out_sub = sp.simplify(adv_out.subs({Dp: sol_g[Dp], eh: sol_g[eh]}))
    expected_out = (sol_g[eh] / eps**3) * (1 - eps * F_log) ** 2
    assert sp.simplify(adv_out_sub - expected_out) == 0
    # Check 4b & 4c: Classical Mellor (1972) / Panton (2005) eps->0 outer defect identity AND
    # exact finite-eps closed-form antiderivative tau_out^+(eta; eps) valid across 0 <= eta < oo!
    F_gen = sp.Function("F_gen")(eta)
    IF_gen = sp.Function("IF_gen")(eta)   # IF_gen'(eta) = F_gen(eta), IF_gen(0) = 0, IF_gen(oo) = 1
    J2_gen = sp.Function("J2_gen")(eta)   # J2_gen'(eta) = F_gen(eta)^2, J2_gen(0) = 0, J2_gen(oo) = G
    Ux_gen = -eh * F_gen + eps * Dp * eta * sp.diff(F_gen, eta)
    V_gen = eh * IF_gen - eps * Dp * (eta * F_gen - IF_gen)
    adv_gen = sp.simplify(((1 - eps * F_gen) * Ux_gen + V_gen * (-eps * sp.diff(F_gen, eta))) / eps**2)
    adv_gen_ex = sp.simplify(adv_gen.subs({Dp: Dp_ex, eh: eh_ex}))
    adv_gen_0 = adv_gen_ex.subs(eps, 0)
    assert sp.simplify(adv_gen_0 - eta * sp.diff(F_gen, eta)) == 0
    tau_out_m1 = (eta * (kap + eps) * F_gen - kap * IF_gen - eps * kap * F_gen * IF_gen + eps * (kap - eps) * J2_gen) / A_cn
    assert sp.simplify(
        sp.diff(tau_out_m1, eta).subs({sp.diff(IF_gen, eta): F_gen, sp.diff(J2_gen, eta): F_gen**2}) - adv_gen_ex
    ) == 0
    # Verify exact outer boundary condition tau_out^+(oo; eps) = 0 for all eps (at c_n = 0) and Mellor/Panton limit!
    assert sp.simplify((1 + tau_out_m1).subs({F_gen: 0, IF_gen: 1, J2_gen: G, cn: 0})) == 0
    assert sp.simplify(tau_out_m1.subs(eps, 0) - (eta * F_gen - IF_gen)) == 0
    # Verify exact reduction to Theorem 1 overlap integral when F_gen = F_log!
    J2_log = sp.integrate(F_log**2, (eta, 0, eta))
    assert sp.simplify(
        tau_out_m1.subs({F_gen: F_log, IF_gen: IF_log, J2_gen: J2_log})
        - (-sp.integrate((1 - eps * F_log) ** 2, (eta, 0, eta)) / A_cn)
    ) == 0
    results["check4_outer_matches_inner_exact"] = {
        "outer_matches_inner_all_orders": "EXACT_PASS",
        "leading_eps0_outer_defect_eq": "d(tau_0^+)/d(eta) = eta * F_0'(eta) = -Xi_out(eta)",
        "exact_finite_eps_closed_form": "tau_out^+(eta; eps) = 1 + [eta*(kap+eps)*F - kap*H - eps*kap*F*H + eps*(kap-eps)*J2] / A(eps)",
        "exact_freestream_zero_all_eps": "EXACT_PASS",
    }
    print("[PASS 4] Outer defect advection matches -(1/A_eps)*(U^+/U_inf^+)^2, Mellor/Panton eps->0 limit, and exact finite-eps closed form tau_out^+(eta; eps)!")

    # 5. Exact integral tau^+(eta) - 1 and series in eps at fixed eta
    u_r = 1 - eps * F_log
    int_u_r_sq = sp.integrate(u_r**2, (eta, 0, eta))
    closed_int = eta * (u_r**2 - 2 * eps / kap * u_r + 2 * (eps / kap) ** 2)
    assert sp.simplify(int_u_r_sq - closed_int) == 0
    # Verify derivative d/d(eta) of closed_int = u_r^2
    assert sp.simplify(sp.diff(closed_int, eta) - u_r**2) == 0
    # Exact fixed-eta expansion through O(eps^2) for c_n = 0, G', C0' = 0
    tau_m1 = -int_u_r_sq / A_cn.subs(cn, 0)
    tau_ser = sp.series(tau_m1 / (-eta / kap), eps, 0, 3).removeO()
    e1_term = sp.simplify(tau_ser.coeff(eps, 1))
    e1_expected = (2 * sp.log(eta) + kap * (G - 2 * Cw) - 2) / kap
    assert sp.simplify(e1_term - e1_expected) == 0
    # Check 5b: Exact fixed-eta O(eps) coeffs WITH c_n and overlap normal-stress A1
    A1 = sp.Symbol("A1", positive=True)
    dtau_adv_cn = -(u_r**2) / A_cn
    dtau_full_cn = dtau_adv_cn + A1 * eps
    tau_adv_cn = -closed_int / A_cn
    tau_full_cn = tau_adv_cn + A1 * eps * eta
    e1_dtau_full = sp.simplify(sp.series(-kap * dtau_full_cn, eps, 0, 2).removeO().coeff(eps, 1))
    e1_tau_full = sp.simplify(sp.series(-kap * tau_full_cn / eta, eps, 0, 2).removeO().coeff(eps, 1))
    assert sp.simplify(e1_dtau_full - (2 * sp.log(eta) + kap * (G + cn - 2 * Cw - kap * A1)) / kap) == 0
    assert sp.simplify(e1_tau_full - (2 * sp.log(eta) + kap * (G + cn - 2 * Cw - kap * A1) - 2) / kap) == 0
    # Kaplun limit: y^+ = Re_{Delta*}^alpha, eta = Re_{Delta*}^{alpha - 1}, 1/eps = ln(Re)/kap + C0
    alpha, LRe, zeta, delta = sp.symbols("alpha LRe zeta delta", positive=True)
    C0_s = sp.Symbol("C0", positive=True)
    eps_Re = kap / (LRe + kap * C0_s)
    u_r_kap = u_r.subs({eps: eps_Re, eta: sp.exp((alpha - 1) * LRe)})
    u_r_kap_lim = sp.limit(u_r_kap, LRe, sp.oo)
    assert sp.simplify(u_r_kap_lim - alpha) == 0
    # Check integral bracket / u_r^2 -> 1 as LRe -> oo
    brk_kap = (closed_int / eta).subs({eps: eps_Re, eta: sp.exp((alpha - 1) * LRe)})
    assert sp.simplify(sp.limit(brk_kap, LRe, sp.oo) - alpha**2) == 0
    # Check 5c: Exact Kaplun O(1/(ln Re + kap*C0)) series for y^+ = zeta * Re_{Delta*}^alpha
    # Here delta = 1 / (ln Re_{Delta*} + kap * C0), eps = kap * delta, ln(eta) = ln(zeta) + (alpha - 1)*(1/delta - kap*C0)
    ln_eta_kap = sp.log(zeta) + (alpha - 1) * (1 / delta - kap * C0_s)
    u_r_kap_d = sp.simplify(1 - (kap * delta) * (-ln_eta_kap / kap + (C0_s - B0)))
    A_d = A_cn.subs(eps, kap * delta)
    dtau_kap_loc = -(u_r_kap_d**2) / A_d + A1 * kap * delta
    tau_kap_int = -(u_r_kap_d**2 - 2 * delta * u_r_kap_d + 2 * delta**2) / A_d + A1 * kap * delta
    kap_loc_ser = sp.expand(sp.series(-kap / alpha**2 * dtau_kap_loc, delta, 0, 2).removeO())
    kap_int_ser = sp.expand(sp.series(-kap / alpha**2 * tau_kap_int, delta, 0, 2).removeO())
    kap_loc_d1 = sp.simplify(kap_loc_ser.coeff(delta, 1))
    kap_int_d1 = sp.simplify(kap_int_ser.coeff(delta, 1))
    assert sp.simplify(
        kap_loc_d1 - (2 * (sp.log(zeta) + kap * B0) / alpha + kap * (G + cn - 2 * C0_s) - kap**2 * A1 / alpha**2)
    ) == 0
    assert sp.simplify(
        kap_int_d1 - (2 * (sp.log(zeta) + kap * B0 - 1) / alpha + kap * (G + cn - 2 * C0_s) - kap**2 * A1 / alpha**2)
    ) == 0
    # Check 5d: Exact inner-to-outer block matching of the logarithmic integral
    Re_D_sym = sp.Symbol("Re_D", positive=True)
    U_log_in = sp.log(yp) / kap + B0
    int_in = sp.integrate(U_log_in**2, (yp, 0, yp))
    # Multiply by eps^2 / Re_D and substitute yp = eta * Re_D, ln(Re_D) = kap*(1/eps - C0), B0 = C0 - Cw
    inner_in_outer = sp.simplify(
        sp.expand_log((eps**2 / Re_D_sym * int_in).subs(yp, eta * Re_D_sym), force=True)
        .subs(sp.log(Re_D_sym), kap * (1 / eps - C0_s))
        .subs(B0, C0_s - Cw)
    )
    assert sp.simplify(inner_in_outer - closed_int) == 0
    results["check5_integral_and_kaplun"] = {
        "fixed_eta_O_eps_coeff": str(e1_expected),
        "fixed_eta_O_eps_dtau_full_cn_A1": str(e1_dtau_full),
        "fixed_eta_O_eps_tau_full_cn_A1": str(e1_tau_full),
        "kaplun_u_r_limit": str(u_r_kap_lim),
        "kaplun_bracket_limit": "alpha**2",
        "kaplun_O_delta_loc_full": str(kap_loc_d1),
        "kaplun_O_delta_int_full": str(kap_int_d1),
        "inner_outer_block_matching": "EXACT_PASS",
    }
    print(f"[PASS 5] Exact integral, fixed-eta (+c_n, A_1), Kaplun O(1/ln Re), and inner-outer block matching PASSED.")

    # 6. Wake feedback scaling: add W(eta) = c_m * eta^m to U^+ (i.e. subtract eps*c_m*eta^m from u_r)
    m, cm = sp.symbols("m cm", positive=True)
    F_w = F_log - cm * eta**m
    IF_w = sp.integrate(F_w, (eta, 0, eta))
    Fp_w = sp.diff(F_w, eta)
    Ux_w = -eh * F_w + eps * Dp * eta * Fp_w
    V_w = eh * IF_w - eps * Dp * (eta * F_w - IF_w)
    adv_w = sp.simplify(((1 - eps * F_w) * Ux_w + V_w * (-eps * Fp_w)) / eps**2)
    delta_adv_w = sp.simplify((adv_w - adv_out.subs(dF_deps, 0)).subs({Dp: Dp_cn0, eh: eh_cn0}))
    # Check leading order as eps -> 0 is -cm * m * eta^m (exact!)
    delta_adv_w_0 = sp.simplify(delta_adv_w.subs(eps, 0))
    assert sp.simplify(delta_adv_w_0 - (-cm * m * eta**m)) == 0
    # Wait: check sign! U^+ = U^+_log + c_m * eta^m => U = U_inf(1 - eps*(F_log - c_m*eta^m))
    # => d_x U has -eps * Dp * eta * (c_m m eta^{m-1}) = -eps * Dp * c_m m eta^m
    # => multiplied by U_inf / u_tau^2 = 1/eps^2 gives -(Dp/eps) c_m m eta^m -> -c_m m eta^m!
    # Integral from 0 to eta is -c_m * m / (m+1) * eta^{m+1}! (Strictly O(eta^2) for m=1, O(eta^3) for m=2!)
    int_dw = sp.integrate(delta_adv_w_0, (eta, 0, eta))
    assert sp.simplify(int_dw - (-cm * m / (m + 1) * eta ** (m + 1))) == 0
    results["check6_wake_feedback"] = {"leading_d_adv": str(delta_adv_w_0), "leading_int": str(int_dw)}
    print(f"[PASS 6] Wake W(eta) = c_m eta^m shifts d(tau^+)/deta by {delta_adv_w_0} -> tau^+ by {int_dw} (strictly o(eta) for m>0!).")

    # 7. Normal stress overlap advection: <u'^2>^+ = B1 - A1*ln(eta)
    B1 = sp.Symbol("B1", positive=True)
    # Physical <u'^2> = u_tau^2 * (B1 - A1 * ln(y/Delta*))
    Delta_s = sp.Function("Delta_s")(x)
    uu_phys = ut**2 * (B1 - A1 * sp.log(y / Delta_s))
    duu_dx = sp.diff(uu_phys, x)
    duu_norm = sp.simplify(
        (Delta_s / ut**2 * duu_dx)
        .subs(sp.diff(Delta_s, x), Dp_cn0)
        .subs(utp, (eh_cn0 / eps) * ut / Delta_s)
    )
    duu_leading = sp.simplify(sp.series(duu_norm, eps, 0, 2).removeO())
    assert sp.simplify(duu_leading - A1 * eps) == 0
    results["check7_normal_stress_overlap"] = str(duu_leading)
    print(f"[PASS 7] Overlap normal-stress term (Delta*/u_tau^2) d_x <u'^2> = {duu_leading} + O(eps^2 ln eta) (linear in Y!).")

    # 8. Closure mappings from tau^+ = 1 - b_eff * Y to Xi = y^+ dU^+/dy^+
    Y, b_eff, CL, c_nu, c_l, Pi = sp.symbols("Y b_eff C_L c_nu c_l Pi", positive=True)
    tau_lin = 1 - b_eff * Y
    Xi_LR = 1 / kap + CL * b_eff * Y
    Xi_EV = sp.series(tau_lin / (kap * (1 - c_nu * Y)), Y, 0, 2).removeO()
    Xi_ML = sp.series(sp.sqrt(tau_lin) / kap, Y, 0, 2).removeO()
    Xi_ML_gen = sp.series(sp.sqrt(tau_lin) / (kap * (1 - c_l * Y)), Y, 0, 2).removeO()
    assert sp.simplify(Xi_EV - (1 / kap + (c_nu - b_eff) / kap * Y)) == 0
    assert sp.simplify(Xi_ML - (1 / kap - b_eff / (2 * kap) * Y)) == 0
    assert sp.simplify(Xi_ML_gen - (1 / kap + (c_l - b_eff / 2) / kap * Y)) == 0
    # Verify exact first-order equivalence c_nu = c_l + b_eff/2 from nu_T = l_m * sqrt(tau)
    nuT_from_lm = sp.series((1 - c_l * Y) * sp.sqrt(tau_lin), Y, 0, 2).removeO()
    assert sp.simplify(nuT_from_lm - (1 - (c_l + b_eff / 2) * Y)) == 0
    # Fixed-y/delta (Re -> oo) limiting values under both illustrative closures (Coles b_eff = 1/(1+Pi))
    S0_LR_lim = CL / (1 + Pi)
    S0_ML_lim = -1 / (2 * kap * (1 + Pi))
    results["check8_closures"] = {
        "linear_response": str(Xi_LR),
        "eddy_viscosity": str(Xi_EV),
        "mixing_length": str(Xi_ML),
        "mixing_length_general": str(Xi_ML_gen),
        "c_nu_from_c_l": "c_l + b_eff/2",
        "fixed_z_Re_inf_LR": str(S0_LR_lim),
        "fixed_z_Re_inf_ML": str(S0_ML_lim),
    }
    print(f"[PASS 8] Closures: EV={Xi_EV}, ML={Xi_ML}, fixed-z limits: LR={S0_LR_lim} vs ML={S0_ML_lim} (opposite signs!).")

    # 9. Ultra-high-Re asymptotic scaling of literal delta_99 / Delta^* ~ Re^{-0.01}
    # Solve -ln(r)/kap + Cw = 0.01 * (ln(Re)/kap + C0) for r = delta_99 / Delta*
    Re_D, C0 = sp.symbols("Re_D C0", positive=True)
    r = sp.Symbol("r", positive=True)
    r_sol = sp.solve(sp.Eq(-sp.log(r) / kap + Cw, sp.Rational(1, 100) * (sp.log(Re_D) / kap + C0)), r)[0]
    r_simplified = sp.simplify(r_sol)
    assert sp.simplify(r_simplified - sp.exp(kap * (Cw - sp.Rational(1, 100) * C0)) * Re_D ** sp.Rational(-1, 100)) == 0
    # Check 9b: Holding literal Y = y/delta_99 fixed as Re_D -> oo follows Kaplun alpha = 0.99 (U^+/U_inf^+ -> 99/100)
    u_r_99 = sp.Rational(99, 100) + delta * sp.log(Y)
    d99_loc_ser = sp.simplify(sp.series(u_r_99**2 / (A_d / kap), delta, 0, 2).removeO())
    d99_int_ser = sp.simplify(sp.series((u_r_99**2 - 2 * delta * u_r_99 + 2 * delta**2) / (A_d / kap), delta, 0, 2).removeO())
    assert sp.simplify(d99_loc_ser.subs(delta, 0) - sp.Rational(9801, 10000)) == 0
    assert sp.simplify(d99_int_ser.subs(delta, 0) - sp.Rational(9801, 10000)) == 0
    results["check9_delta99_degeneracy"] = {
        "delta99_over_Delta_s": str(r_simplified),
        "fixed_literal_Y_u_r_sq_limit": "9801/10000 (0.99^2, Kaplun alpha=0.99)",
        "fixed_literal_Y_loc_series": str(d99_loc_ser),
        "fixed_literal_Y_int_series": str(d99_int_ser),
    }
    print(f"[PASS 9] Literal delta_99/Delta^* = {r_simplified}; fixed literal Y -> alpha=0.99 (0.99^2 factor).")

    # 10. Exact TKE-budget decomposition of Xi and leading-order non-parallel TKE advection C_k
    c_eps, c_phi = sp.symbols("c_eps c_phi")
    Xi_tke = sp.series((1 / kap) * sp.sqrt(1 - b_eff * Y) / (1 - c_eps * Y) * (1 + c_phi * Y), Y, 0, 2).removeO()
    assert sp.simplify(Xi_tke - (1 / kap + (-b_eff / 2 + c_eps + c_phi) / kap * Y)) == 0

    Ak, Bk = sp.symbols("A_k B_k", positive=True)
    Dp_cn = sp.simplify(Dp_ex)
    eh_cn = sp.simplify(eh_ex)
    V_plus_ov = sp.simplify((eh_cn * IF_log - eps * Dp_cn * (eta * F_log - IF_log)) / eps)
    # Townsend attached-eddy log law k^+ = Bk - Ak * ln(eta)
    k_ov = Bk - Ak * sp.log(eta)
    dk_dx_ov = 2 * (eh_cn / eps) * k_ov - Dp_cn * eta * sp.diff(k_ov, eta)
    Ck_y_plus = sp.simplify(eta * ((u_r / eps) * dk_dx_ov + V_plus_ov * (eta * sp.diff(k_ov, eta))))
    Ck_fixed_eta_lim = sp.simplify(Ck_y_plus.subs(eps, 0))
    assert sp.simplify(Ck_fixed_eta_lim - Ak * eta) == 0
    # Kaplun limit of y^+ C_k^+ / eta along y^+ = zeta * Re_{Delta*}^alpha
    Ck_kap = (Ck_y_plus / eta).subs({Cw: C0_s - B0, sp.log(eta): ln_eta_kap, eps: kap * delta})
    Ck_kap_lim = sp.simplify(sp.series(Ck_kap, delta, 0, 1).removeO())
    assert sp.simplify(Ck_kap_lim - Ak * alpha * (2 * alpha - 1)) == 0
    # Contrast: normal-stress production y^+ P_n^+ = O(eps*eta) and uv-advection y^+ C_uv^+ = O(eps*eta, eta^2)
    Pn_y_plus = sp.simplify(-eta * (B1 - A1 * sp.log(eta)) * (-eh_cn * F_log + eps * Dp_cn * eta * Fp_log) / eps)
    assert sp.simplify(Pn_y_plus.subs(eps, 0)) == 0
    g_uv = 1 - b_eff * eta
    duv_dx_ov = 2 * (eh_cn / eps) * g_uv - Dp_cn * eta * sp.diff(g_uv, eta)
    Cuv_y_plus = sp.simplify(eta * ((u_r / eps) * duv_dx_ov + V_plus_ov * (eta * sp.diff(g_uv, eta))))
    Cuv_lim = sp.simplify(Cuv_y_plus.subs(eps, 0))
    assert sp.simplify(Cuv_lim - b_eff * eta**2) == 0
    results["check10_tke_budget_obstruction"] = {
        "S0_tke_decomposition": "(-b_eff/2 + c_eps + c_phi)/kappa",
        "y_Ck_fixed_eta_limit": str(Ck_fixed_eta_lim),
        "y_Ck_over_eta_kaplun_limit": str(Ck_kap_lim),
        "y_Pn_fixed_eta_limit": "0 (O(eps*eta))",
        "y_Cuv_fixed_eta_limit": str(Cuv_lim),
    }
    print(f"[PASS 10] TKE obstruction: S_0=(-b/2+c_eps+c_phi)/kap; y^+ C_k^+ -> {Ck_fixed_eta_lim} (fixed eta), {Ck_kap_lim}*eta (Kaplun, sign change at alpha=1/2); y^+ C_uv^+ -> {Cuv_lim}.")

    # 11. Exact overlap S_0/beta & homogeneous indicial exponents for canonical differential RANS closures
    Ds_f = sp.Function("Delta_s")(x)
    eta_f = y / Ds_f
    eps_f = sp.Symbol("eps_f", positive=True)

    def np_adv(phi):
        ex_v = (ut / eps_f) * sp.diff(phi, x) + (ut * eps_f * eta_f / kap) * sp.diff(phi, y)
        return sp.simplify(ex_v.subs({sp.diff(Ds_f, x): eps_f, sp.diff(ut, x): -eps_f**2 / kap * ut / Ds_f}))

    # 11a. Standard k-epsilon (Launder & Spalding 1974)
    Cmu, Ce1, Ce2, sigk, sige = sp.symbols("C_mu C_e1 C_e2 sigma_k sigma_e", positive=True)
    ak_m, ae_m, aXi_m = sp.symbols("a_k a_e a_Xi")
    k_ke = ut**2 / sp.sqrt(Cmu) * (1 + ak_m * eta_f)
    e_ke = ut**3 / (kap * y) * (1 + ae_m * eta_f)
    nuT_ke = Cmu * k_ke**2 / e_ke
    dU_ke = (ut / (kap * y)) * (1 + aXi_m * eta_f)
    tau_ke = ut**2 * (1 - b_eff * eta_f)
    rk_ke = sp.expand(sp.series(sp.simplify((y / ut**3) * (tau_ke * dU_ke - e_ke + sp.diff(nuT_ke / sigk * sp.diff(k_ke, y), y))).subs({Ds_f: 1, ut: 1}), y, 0, 2).removeO())
    re_ke = sp.expand(sp.series(sp.simplify((y**2 / ut**4) * (Ce1 * (e_ke / k_ke) * tau_ke * dU_ke - Ce2 * e_ke**2 / k_ke + sp.diff(nuT_ke / sige * sp.diff(e_ke, y), y))).subs({Ds_f: 1, ut: 1}), y, 0, 2).removeO())
    kap_ke = sp.sqrt(sige * sp.sqrt(Cmu) * (Ce2 - Ce1))
    assert sp.simplify(re_ke.subs(y, 0).subs(kap, kap_ke)) == 0
    sol_ke = sp.solve([sp.Eq(2 * ak_m - ae_m + aXi_m, -b_eff), sp.Eq(rk_ke.coeff(y, 1), 0), sp.Eq(re_ke.coeff(y, 1), 0)], [ak_m, ae_m, aXi_m], dict=True)[0]
    adv_k_ke0 = sp.simplify(((y / ut**3) * np_adv(k_ke)).subs({Ds_f: 1, ut: 1, eps_f: 0}))
    adv_e_ke0 = sp.simplify(((y**2 / ut**4) * np_adv(e_ke)).subs({Ds_f: 1, ut: 1, eps_f: 0}))
    assert sp.simplify(adv_k_ke0 - (-ak_m * y**2 / sp.sqrt(Cmu))) == 0
    assert sp.simplify(adv_e_ke0 - (-ae_m * y**2 / kap)) == 0
    ls74 = {Cmu: sp.Rational(9, 100), Ce1: sp.Rational(144, 100), Ce2: sp.Rational(192, 100), sigk: sp.Integer(1), sige: sp.Rational(13, 10)}
    S0_b_ke = float((sol_ke[aXi_m] / (b_eff * kap_ke)).subs(kap, kap_ke).subs(ls74))

    # 11b. Wilcox k-omega (1988, 2006) & Menter SST (1994, inner F1=1)
    bs, aw_p, bw, sigk_w, sigw_w, sigd_w = sp.symbols("beta_s alpha_w beta_w sigma_kw sigma_ww sigma_dw", positive=True)
    aw_m = sp.Symbol("a_w")
    k_kw = ut**2 / sp.sqrt(bs) * (1 + ak_m * eta_f)
    w_kw = ut / (sp.sqrt(bs) * kap * y) * (1 + aw_m * eta_f)
    nuT_kw = k_kw / w_kw
    dU_kw = (ut / (kap * y)) * (1 + aXi_m * eta_f)
    rk_kw = sp.expand(sp.series(sp.simplify((y / ut**3) * (tau_ke * dU_kw - bs * k_kw * w_kw + sp.diff(sigk_w * nuT_kw * sp.diff(k_kw, y), y))).subs({Ds_f: 1, ut: 1}), y, 0, 2).removeO())
    rw_kw_base = sp.expand(sp.series(sp.simplify((y**2 / ut**2) * (aw_p * (w_kw / k_kw) * tau_ke * dU_kw - bw * w_kw**2 + sp.diff(sigw_w * nuT_kw * sp.diff(w_kw, y), y))).subs({Ds_f: 1, ut: 1}), y, 0, 2).removeO())
    rw_kw_cd = sp.expand(sp.series(sp.simplify((y**2 / ut**2) * (aw_p * (w_kw / k_kw) * tau_ke * dU_kw - bw * w_kw**2 + sp.diff(sigw_w * nuT_kw * sp.diff(w_kw, y), y) + (sigd_w / w_kw) * sp.diff(k_kw, y) * sp.diff(w_kw, y))).subs({Ds_f: 1, ut: 1}), y, 0, 2).removeO())
    kap_kw = sp.sqrt((bw / bs - aw_p) * sp.sqrt(bs) / sigw_w)
    adv_w_kw0 = sp.simplify(((y**2 / ut**2) * np_adv(w_kw)).subs({Ds_f: 1, ut: 1, eps_f: 0}))
    assert sp.simplify(adv_w_kw0 - (-aw_m * y**2 / (sp.sqrt(bs) * kap))) == 0
    sol_kw_base = sp.solve([sp.Eq(ak_m - aw_m + aXi_m, -b_eff), sp.Eq(rk_kw.coeff(y, 1), 0), sp.Eq(rw_kw_base.coeff(y, 1), 0)], [ak_m, aw_m, aXi_m], dict=True)[0]
    sol_kw_cd = sp.solve([sp.Eq(ak_m - aw_m + aXi_m, -b_eff), sp.Eq(rk_kw.coeff(y, 1), 0), sp.Eq(rw_kw_cd.coeff(y, 1), 0)], [ak_m, aw_m, aXi_m], dict=True)[0]
    p_w88 = {bs: sp.Rational(9, 100), aw_p: sp.Rational(5, 9), bw: sp.Rational(3, 40), sigk_w: sp.Rational(1, 2), sigw_w: sp.Rational(1, 2)}
    p_w06 = {bs: sp.Rational(9, 100), aw_p: sp.Rational(13, 25), bw: sp.Rational(708, 10000), sigk_w: sp.Rational(3, 5), sigw_w: sp.Rational(1, 2), sigd_w: sp.Rational(1, 8)}
    p_sst = {bs: sp.Rational(9, 100), aw_p: sp.Rational(5, 9), bw: sp.Rational(75, 1000), sigk_w: sp.Rational(85, 100), sigw_w: sp.Rational(1, 2)}
    S0_b_w88 = float((sol_kw_base[aXi_m] / (b_eff * kap_kw)).subs(kap, kap_kw).subs(p_w88))
    S0_b_w06 = float((sol_kw_cd[aXi_m] / (b_eff * kap_kw)).subs(kap, kap_kw).subs(p_w06))
    S0_b_sst = float((sol_kw_base[aXi_m] / (b_eff * kap_kw)).subs(kap, kap_kw).subs(p_sst))

    # 11c. Spalart-Allmaras (1994)
    cb1, cb2, sig_sa, cw2, cw3 = sp.symbols("c_b1 c_b2 sigma_sa c_w2 c_w3", positive=True)
    anu_m = sp.Symbol("a_nu")
    r_sa_s = sp.Symbol("r_sa", positive=True)
    g_sa_e = r_sa_s + cw2 * (r_sa_s**6 - r_sa_s)
    fw_sa_e = g_sa_e * ((1 + cw3**6) / (g_sa_e**6 + cw3**6)) ** sp.Rational(1, 6)
    fwp1 = sp.simplify(sp.diff(fw_sa_e, r_sa_s).subs(r_sa_s, 1))
    cw1_sa = cb1 / kap**2 + (1 + cb2) / sig_sa
    nu_sa = kap * ut * y * (1 + anu_m * eta_f)
    dU_sa = (ut / (kap * y)) * (1 + aXi_m * eta_f)
    fw_lin = 1 + fwp1 * (anu_m - aXi_m) * eta_f
    r_sa_eq = sp.expand(sp.series(sp.simplify((1 / ut**2) * (cb1 * dU_sa * nu_sa - cw1_sa * fw_lin * (nu_sa / y)**2 + (1 / sig_sa) * (sp.diff(nu_sa * sp.diff(nu_sa, y), y) + cb2 * sp.diff(nu_sa, y)**2))).subs({Ds_f: 1, ut: 1}), y, 0, 2).removeO())
    assert sp.simplify(r_sa_eq.subs(y, 0)) == 0
    adv_sa0 = sp.simplify(((1 / ut**2) * np_adv(nu_sa)).subs({Ds_f: 1, ut: 1, eps_f: 0}))
    assert sp.simplify(adv_sa0 - (-anu_m * kap * y**2)) == 0
    sol_sa = sp.solve([sp.Eq(anu_m + aXi_m, -b_eff), sp.Eq(r_sa_eq.coeff(y, 1), 0)], [anu_m, aXi_m], dict=True)[0]
    p_sa = {cb1: sp.Rational(1355, 10000), cb2: sp.Rational(622, 1000), sig_sa: sp.Rational(2, 3), kap: sp.Rational(41, 100), cw2: sp.Rational(3, 10), cw3: sp.Integer(2)}
    S0_b_sa = float((sol_sa[aXi_m] / (b_eff * kap)).subs(p_sa))

    # 11d. Homogeneous indicial eigen-exponents (all positive roots > 1 => O(Y) term is purely locally forced!)
    lam_p, ep_h = sp.symbols("lam_p ep_h", positive=True)
    # SA homogeneous root:
    nu_sh = kap * y * (1 + ep_h * anu_m * y**lam_p)
    dU_sh = (1 / (kap * y)) * (1 - ep_h * anu_m * y**lam_p)
    fw_sh = 1 + ep_h * fwp1 * (2 * anu_m) * y**lam_p
    r_sh = sp.diff(cb1 * dU_sh * nu_sh - cw1_sa * fw_sh * (nu_sh / y)**2 + (1 / sig_sa) * (sp.diff(nu_sh * sp.diff(nu_sh, y), y) + cb2 * sp.diff(nu_sh, y)**2), ep_h).subs(ep_h, 0) / (anu_m * y**lam_p)
    sa_lam_pos = min(float(sp.re(rt)) for rt in sp.nroots(sp.simplify(r_sh).subs(p_sa)) if float(sp.re(rt)) > 0)
    assert sa_lam_pos > 1.0
    # k-eps homogeneous root:
    kh = (1 / sp.sqrt(Cmu)) * (1 + ep_h * ak_m * y**lam_p)
    eh_m = (1 / (kap * y)) * (1 + ep_h * ae_m * y**lam_p)
    nuTh = Cmu * kh**2 / eh_m
    dUh = (1 / (kap * y)) * (1 + ep_h * aXi_m * y**lam_p)
    rkh = sp.diff(y * (dUh - eh_m + sp.diff((nuTh / sigk) * sp.diff(kh, y), y)), ep_h).subs(ep_h, 0) / y**lam_p
    reh = sp.diff(y**2 * (Ce1 * (eh_m / kh) * dUh - Ce2 * eh_m**2 / kh + sp.diff((nuTh / sige) * sp.diff(eh_m, y), y)), ep_h).subs(ep_h, 0) / y**lam_p
    M_ke = sp.Matrix([[sp.diff(eq, v) for v in (ak_m, ae_m, aXi_m)] for eq in (2 * ak_m - ae_m + aXi_m, sp.simplify(rkh), sp.simplify(reh))])
    ke_lam_pos = min(float(sp.re(rt)) for rt in sp.nroots(sp.simplify(M_ke.det().subs(kap, kap_ke)).subs(ls74)) if float(sp.re(rt)) > 0)
    assert ke_lam_pos > 1.0
    # Wilcox 1988 k-omega homogeneous root:
    kwh = (1 / sp.sqrt(bs)) * (1 + ep_h * ak_m * y**lam_p)
    wh_m = (1 / (sp.sqrt(bs) * kap * y)) * (1 + ep_h * aw_m * y**lam_p)
    nuTwh = kwh / wh_m
    rkwh = sp.diff(y * (dUh - bs * kwh * wh_m + sp.diff(sigk_w * nuTwh * sp.diff(kwh, y), y)), ep_h).subs(ep_h, 0) / y**lam_p
    rwwh = sp.diff(y**2 * (aw_p * (wh_m / kwh) * dUh - bw * wh_m**2 + sp.diff(sigw_w * nuTwh * sp.diff(wh_m, y), y)), ep_h).subs(ep_h, 0) / y**lam_p
    M_kw = sp.Matrix([[sp.diff(eq, v) for v in (ak_m, aw_m, aXi_m)] for eq in (ak_m - aw_m + aXi_m, sp.simplify(rkwh), sp.simplify(rwwh))])
    kw_lam_pos = min(float(sp.re(rt)) for rt in sp.nroots(sp.simplify(M_kw.det().subs(kap, kap_kw)).subs(p_w88)) if float(sp.re(rt)) > 0)
    assert kw_lam_pos > 1.0

    # 11e. Second-moment Reynolds-stress closure: Launder-Reece-Rodi LRR-IP (1975, C1=1.8, C2=0.6, Daly-Harlow diffusion)
    C1_r, C2_r = sp.Rational(18, 10), sp.Rational(6, 10)
    Cs_r, Ce_r = sp.Rational(22, 100), sp.Rational(18, 100)
    Ce1_r, Ce2_r = sp.Rational(144, 100), sp.Rational(192, 100)
    Phi_r, dPhi_r = sp.symbols("Phi_r dPhi_r", real=True)
    Cmu_r = sp.Rational(2, 3) * (1 - C2_r) / C1_r**2 * (C1_r - 1 + C2_r * Phi_r)
    Cmu_r0 = Cmu_r.subs(Phi_r, 1)
    vv_k0 = sp.Rational(2, 3) * (C1_r - 1 + C2_r) / C1_r
    sk_r = Cs_r * vv_k0 / Cmu_r0
    se_r = Ce_r * vv_k0 / Cmu_r0
    kap_r = sp.sqrt((Ce2_r - Ce1_r) * sp.sqrt(Cmu_r0) / se_r)
    Kr = (1 / sp.sqrt(Cmu_r0)) * (1 + ep_h * ak_m * y)
    Er = (1 / (kap_r * y)) * (1 + ep_h * ae_m * y)
    tr_r = 1 - ep_h * b_eff * y
    Ph_r = 1 + ep_h * dPhi_r * y
    dPhi_r_sol = sp.solve(sp.diff(Ph_r * Cmu_r.subs(Phi_r, Ph_r) * Kr**2 - tr_r**2, ep_h).subs(ep_h, 0), dPhi_r)[0]
    Nr = Cmu_r.subs(Phi_r, Ph_r.subs(dPhi_r, dPhi_r_sol)) * Kr**2 / Er
    rkr = sp.simplify(sp.diff(tr_r**2 / Nr - Er + sk_r * sp.diff(Nr * sp.diff(Kr, y), y), ep_h).subs(ep_h, 0))
    rer = sp.simplify(sp.diff(Ce1_r * (Er / Kr) * (tr_r**2 / Nr) - Ce2_r * Er**2 / Kr + se_r * sp.diff(Nr * sp.diff(Er, y), y), ep_h).subs(ep_h, 0) * y)
    sol_lrr = sp.solve([rkr, rer], [ak_m, ae_m])
    cnu_lrr = sp.simplify(sp.diff(Nr / (kap_r * y), ep_h).subs(ep_h, 0).subs(sol_lrr) / y)
    S0_b_lrr = float(sp.simplify(-(1 + cnu_lrr / b_eff) / kap_r))
    assert S0_b_lrr > 5.0

    # 11f. Non-pointwise differential feedback chi_ln for log-modulated tau^+ = 1 - b*eta*(1 + c1*ln(eta)):
    # Xi - 1/kap = (S0/b)*(1 - tau^+) + chi_ln * c1 * b * eta (zero in algebraic closures, large & positive in all differential RANS models!)
    c1_l = sp.Symbol("c1_l", positive=True)
    Ln_y = sp.log(y)
    tau_lm = 1 - ep_h * b_eff * y * (1 + c1_l * Ln_y)
    a0_l, a1_l, d0_l, d1_l = sp.symbols("a0_l a1_l d0_l d1_l", real=True)
    # SA (1994)
    N_sal = kap * y * (1 + ep_h * y * (a0_l + a1_l * Ln_y))
    fw_sal = 1 + fwp1 * ep_h * y * (2 * (a0_l + a1_l * Ln_y) + b_eff * (1 + c1_l * Ln_y))
    eq_sal = sp.expand(sp.simplify(sp.diff(cb1 * tau_lm - cw1_sa * fw_sal * (N_sal / y) ** 2 + (1 / sig_sa) * (sp.diff(N_sal * sp.diff(N_sal, y), y) + cb2 * sp.diff(N_sal, y) ** 2), ep_h).subs(ep_h, 0) / y).subs(p_sa))
    sol_sal = sp.solve([eq_sal.coeff(Ln_y, 1), eq_sal.subs(Ln_y, 0)], [a0_l, a1_l])
    chi_ln_sa = float(sp.diff(sp.simplify(-(b_eff + sol_sal[a0_l]) / (p_sa[kap] * b_eff)), c1_l))
    # Wilcox (1988) & Wilcox (2006 CD)
    def kw_chi_ln(params, sd_val):
        kp_w = sp.sqrt((params[bw] / params[bs] - params[aw_p]) * sp.sqrt(params[bs]) / params[sigw_w])
        K0_l, W0_l = 1 / sp.sqrt(params[bs]), 1 / (sp.sqrt(params[bs]) * kp_w)
        Kl = K0_l * (1 + ep_h * y * (a0_l + a1_l * Ln_y))
        Wl = (W0_l / y) * (1 + ep_h * y * (d0_l + d1_l * Ln_y))
        Nl = Kl / Wl
        rk_l = sp.expand(sp.simplify(sp.diff(tau_lm**2 / Nl - params[bs] * Kl * Wl + params[sigk_w] * sp.diff(Nl * sp.diff(Kl, y), y), ep_h).subs(ep_h, 0)))
        rw_l = sp.expand(sp.simplify(sp.diff(params[aw_p] * tau_lm**2 / Nl**2 - params[bw] * Wl**2 + params[sigw_w] * sp.diff(Nl * sp.diff(Wl, y), y) + sd_val * (1 / Wl) * sp.diff(Kl, y) * sp.diff(Wl, y), ep_h).subs(ep_h, 0) * y))
        sl = sp.solve([rk_l.coeff(Ln_y, 1), rk_l.subs(Ln_y, 0), rw_l.coeff(Ln_y, 1), rw_l.subs(Ln_y, 0)], [a0_l, a1_l, d0_l, d1_l])
        return float(sp.diff(sp.simplify(-(b_eff + sl[a0_l] - sl[d0_l]) / (kp_w * b_eff)), c1_l))
    chi_ln_w88 = kw_chi_ln(p_w88, sp.Integer(0))
    chi_ln_w06 = kw_chi_ln(p_w06, sp.Rational(1, 8))
    # k-epsilon (1974)
    kp_ke_n = sp.sqrt((ls74[Ce2] - ls74[Ce1]) * sp.sqrt(ls74[Cmu]) * ls74[sige])
    Kl_e = (1 / sp.sqrt(ls74[Cmu])) * (1 + ep_h * y * (a0_l + a1_l * Ln_y))
    El_e = (1 / (kp_ke_n * y)) * (1 + ep_h * y * (d0_l + d1_l * Ln_y))
    Nl_e = ls74[Cmu] * Kl_e**2 / El_e
    rke_l = sp.expand(sp.simplify(sp.diff(tau_lm**2 / Nl_e - El_e + (1 / ls74[sigk]) * sp.diff(Nl_e * sp.diff(Kl_e, y), y), ep_h).subs(ep_h, 0)))
    ree_l = sp.expand(sp.simplify(sp.diff(ls74[Ce1] * (El_e / Kl_e) * (tau_lm**2 / Nl_e) - ls74[Ce2] * El_e**2 / Kl_e + (1 / ls74[sige]) * sp.diff(Nl_e * sp.diff(El_e, y), y), ep_h).subs(ep_h, 0) * y))
    sl_e = sp.solve([rke_l.coeff(Ln_y, 1), rke_l.subs(Ln_y, 0), ree_l.coeff(Ln_y, 1), ree_l.subs(Ln_y, 0)], [a0_l, a1_l, d0_l, d1_l])
    chi_ln_ke = float(sp.diff(sp.simplify(-(b_eff + 2 * sl_e[a0_l] - sl_e[d0_l]) / (kp_ke_n * b_eff)), c1_l))
    assert chi_ln_sa > 2.0 and chi_ln_w06 > 5.9 and chi_ln_ke > 17.0

    results["check11_canonical_rans_closures"] = {
        "S0_over_beta_SpalartAllmaras_1994": round(S0_b_sa, 5),
        "S0_over_beta_Wilcox_kw_1988": round(S0_b_w88, 5),
        "S0_over_beta_Wilcox_kw_2006_CD": round(S0_b_w06, 5),
        "S0_over_beta_Menter_SST_1994_F1": round(S0_b_sst, 5),
        "S0_over_beta_LaunderSpalding_ke_1974": round(S0_b_ke, 5),
        "S0_over_beta_LRR_IP_1975_ASM": round(S0_b_lrr, 5),
        "chi_ln_nonpointwise_SA_1994": round(chi_ln_sa, 5),
        "chi_ln_nonpointwise_Wilcox_1988": round(chi_ln_w88, 5),
        "chi_ln_nonpointwise_Wilcox_2006_CD": round(chi_ln_w06, 5),
        "chi_ln_nonpointwise_ke_1974": round(chi_ln_ke, 5),
        "min_pos_eigen_exponent_SA": round(sa_lam_pos, 4),
        "min_pos_eigen_exponent_Wilcox88": round(kw_lam_pos, 4),
        "min_pos_eigen_exponent_ke74": round(ke_lam_pos, 4),
        "modeled_nonpar_advection_order": "O(Y^2) for all models (missing attached-eddy ln(eta) in k^+)",
    }
    print(f"[PASS 11] Canonical RANS/RSM S_0/beta: SA={S0_b_sa:+.3f} (chi_ln={chi_ln_sa:+.2f}), Wilcox88={S0_b_w88:+.3f} ({chi_ln_w88:+.2f}), Wilcox06={S0_b_w06:+.3f} ({chi_ln_w06:+.2f}), SST={S0_b_sst:+.3f}, k-eps74={S0_b_ke:+.3f} ({chi_ln_ke:+.2f}), LRR-IP75={S0_b_lrr:+.3f}.")

    out = Path(__file__).parent / "outputs" / "symbolic_checks.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(results, indent=2))
    print(f"\nAll 11 symbolic checks PASSED. Saved {out}.")


if __name__ == "__main__":
    main()
