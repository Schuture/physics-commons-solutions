#!/usr/bin/env python3
"""Stage 1: Symbolic (SymPy) and high-precision numerical verification of the
rewritten Mean-Momentum-Balance (MMB) stress relations, differential force
balance (polymer-stress peak scaling), Bos Eq. (3.3) free-kappa algebraic
equivalence, and exact pipe/channel friction-factor laws across polymer MDR
model classes.
"""
import json
import os
import sympy as sp
import numpy as np

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def verify_all_symbolic():
    y, Y, R, Re_t, a, ap, Ra, d, G, kap, A, B, U0, x = sp.symbols(
        "y Y R Re_tau alpha alpha_plus R_alpha delta Gamma kappa A B U0 x",
        positive=True,
    )
    results = {}

    # 1. Exact MMB integration for linear viscosity eta_p = alpha * y, r = 0
    #    dU+/dY = Re_tau * (1 - Y) / (1 + R_alpha * Y)
    dU_dY_lin = Re_t * (1 - Y) / (1 + Ra * Y)
    U_lin = sp.simplify(sp.integrate(dU_dY_lin, (Y, 0, Y)))
    U_lin_expected = (Re_t / Ra) * ((1 + Ra) / Ra * sp.log(1 + Ra * Y) - Y)
    assert sp.simplify(U_lin - U_lin_expected) == 0, (U_lin, U_lin_expected)
    results["mmb_lin_profile_verified"] = True

    # Indicator function Xi = Y * dU+/dY
    Xi_lin = Y * dU_dY_lin
    dXi_dY = sp.factor(sp.diff(Xi_lin, Y))
    # Numerator: Re_tau * (1 - 2Y - Ra Y^2) = 0 -> Y_* = (sqrt(1+Ra)-1)/Ra = 1/(sqrt(1+Ra)+1)
    Y_star = 1 / (sp.sqrt(1 + Ra) + 1)
    assert sp.simplify(dXi_dY.subs(Y, Y_star)) == 0
    Xi_max = sp.simplify(Xi_lin.subs(Y, Y_star))
    Xi_max_expected = Re_t / (sp.sqrt(1 + Ra) + 1) ** 2
    assert sp.simplify(Xi_max - Xi_max_expected) == 0
    results["Xi_max_exact"] = str(Xi_max_expected)
    results["Xi_max_Ra11_Ret310"] = float(Xi_max_expected.subs({Ra: 11, Re_t: 310}))
    results["Y_star_Ra11"] = float(Y_star.subs({Ra: 11}))

    # 2. Exact Serafini Eq. (10) discrepancy check
    #    True MMB with mu(y) = mu_0 (1 + alpha y) integrated from delta to y:
    dp_val = sp.symbols("delta_plus", positive=True)
    yp = sp.symbols("y_plus", positive=True)
    sp_var = sp.Symbol("sp", positive=True)
    true_diff = sp.simplify(sp.integrate((1 - sp_var / Re_t) / (1 + ap * sp_var), (sp_var, dp_val, yp)))
    true_closed = (1 / ap) * ((1 + ap * Re_t) / (ap * Re_t) * sp.log((1 + ap * yp) / (1 + ap * dp_val)) - (yp - dp_val) / Re_t)
    assert sp.simplify(true_diff - true_closed) == 0
    # Serafini Eq. (11) has an extra prefactor (1 + ap * dp_val), equivalent to mu_eff(y)/mu_0 = (1 + ap y)/(1 + ap delta)
    serafini_dU = (1 + ap * dp_val) * (1 - yp / Re_t) / (1 + ap * yp)
    serafini_lim = sp.limit(sp.limit(serafini_dU, Re_t, sp.oo), ap, sp.oo)
    assert sp.simplify(serafini_lim - dp_val / yp) == 0
    results["serafini_eq10_extra_factor_verified"] = True
    results["serafini_eq10_implied_mu_delta_ratio"] = "mu_eff(delta)/mu_0 = 1 (instead of 1 + alpha*delta)"
    # Verify Virk intercept for shifted continuous viscosity mu_eff/mu_0 = max(1, y+/delta+)
    virk_slope = 11.7
    virk_int = virk_slope * (1.0 - np.log(virk_slope))
    results["virk_shifted_visc_intercept"] = float(virk_int)

    # 3. Exact pipe and channel friction factors for Class 1 (outer-scaled linear eta_p = Ra * Y, r = 0)
    #    Fanning f = 2 (u_tau / U_b)^2 -> f^(-1/2) = (1/sqrt(2)) * (U_b / u_tau)
    #    Pipe: U_b/u_tau = 2 int_0^1 (1-Y) U+(Y) dY
    #    Channel: U_b/u_tau = int_0^1 U+(Y) dY
    Ub_pipe_lin = sp.simplify(2 * sp.integrate((1 - Y) * U_lin_expected, (Y, 0, 1)))
    Ub_chan_lin = sp.simplify(sp.integrate(U_lin_expected, (Y, 0, 1)))
    C_pipe = sp.simplify(Ub_pipe_lin / Re_t)
    C_chan = sp.simplify(Ub_chan_lin / Re_t)
    # Check laminar limits Ra -> 0: pipe C -> 1/4 (f Re_b = 16), channel C -> 1/3 (f Re_Dh = 24, f Re_2h = 12)
    C_pipe_0 = sp.limit(C_pipe, Ra, 0)
    C_chan_0 = sp.limit(C_chan, Ra, 0)
    assert C_pipe_0 == sp.Rational(1, 4), C_pipe_0
    assert C_chan_0 == sp.Rational(1, 3), C_chan_0
    # Check large-Ra asymptotics: C_pipe ~ (ln Ra - 11/6)/Ra, C_chan ~ (ln Ra - 3/2)/Ra
    pipe_asymp = sp.limit(Ra * C_pipe - sp.log(Ra), Ra, sp.oo)
    chan_asymp = sp.limit(Ra * C_chan - sp.log(Ra), Ra, sp.oo)
    assert pipe_asymp == sp.Rational(-11, 6), pipe_asymp
    assert chan_asymp == sp.Rational(-3, 2), chan_asymp
    # Verify f Re_b for laminar and Ra = 11
    fReb_pipe_lam = float(4 / C_pipe_0)
    fReb_pipe_11 = float(4 / C_pipe.subs(Ra, 11))
    fRe2h_chan_lam = float(4 / C_chan_0)
    fReDh_chan_lam = float(8 / C_chan_0)
    fReDh_chan_11 = float(8 / C_chan.subs(Ra, 11))
    results["class1_C_pipe"] = str(C_pipe)
    results["class1_C_chan"] = str(C_chan)
    results["class1_C_pipe_Ra11"] = float(C_pipe.subs(Ra, 11))
    results["class1_C_chan_Ra11"] = float(C_chan.subs(Ra, 11))
    results["class1_fReb_pipe_lam"] = fReb_pipe_lam
    results["class1_fReb_pipe_Ra11"] = fReb_pipe_11
    results["class1_fRe2h_chan_lam"] = fRe2h_chan_lam
    results["class1_fReDh_chan_lam"] = fReDh_chan_lam
    results["class1_fReDh_chan_Ra11"] = fReDh_chan_11
    results["class1_C_pipe_series_0"] = str(sp.series(C_pipe, Ra, 0, 4).removeO())
    results["class1_C_chan_series_0"] = str(sp.series(C_chan, Ra, 0, 4).removeO())
    results["class1_U100_Ra11_Ret310"] = float(U_lin_expected.subs({Ra: 11, Re_t: 310, Y: sp.Rational(100, 310)}))
    results["class1_U100_Virk_ref"] = float(11.7 * np.log(100.0) - 17.0)

    # Numerical check of pipe and channel closed forms via Gauss-Legendre
    def c_pipe_num(ra):
        ys = np.linspace(0, 1, 20001)
        u = ((1 + ra) / ra * np.log(1 + ra * ys) - ys) / ra
        return float(2 * np.trapezoid((1 - ys) * u, ys))

    def c_chan_num(ra):
        ys = np.linspace(0, 1, 20001)
        u = ((1 + ra) / ra * np.log(1 + ra * ys) - ys) / ra
        return float(np.trapezoid(u, ys))

    for ra_val in [0.1, 1.0, 11.0, 100.0]:
        assert abs(c_pipe_num(ra_val) - float(C_pipe.subs(Ra, ra_val))) < 1e-8
        assert abs(c_chan_num(ra_val) - float(C_chan.subs(Ra, ra_val))) < 1e-8

    # Exact closed form simplified by hand check:
    # C_pipe = [(1+Ra)^2 (1+Ra) ... ] let's verify clean form
    C_pipe_clean = ((1 + Ra) ** 3 * sp.log(1 + Ra) / Ra**2 - (1 + Ra) ** 2 / Ra - sp.Rational(1, 2) * (1 + Ra) + sp.Rational(1, 3))
    # Instead print factored form from sympy:
    C_pipe_expr = sp.simplify(Ra**3 * C_pipe)
    C_chan_expr = sp.simplify(Ra**2 * C_chan)
    # Check: C_chan = ((1+Ra)^2 ln(1+Ra) - Ra - 3/2 Ra^2) / Ra^3
    assert sp.simplify(C_chan - ((1 + Ra) ** 2 * sp.log(1 + Ra) - Ra - sp.Rational(3, 2) * Ra**2) / Ra**3) == 0
    # Check pipe: 2 * int_0^1 (1-Y) * [(1+Ra)/Ra * ln(1+Ra Y) - Y] / Ra dY
    u_s = sp.Symbol("u_s", positive=True)
    I_p = sp.simplify(sp.integrate((1 + Ra - u_s) * sp.log(u_s), (u_s, 1, 1 + Ra)))
    assert sp.simplify(C_pipe - (2 * (1 + Ra) / Ra**4 * I_p - sp.Rational(1, 3) / Ra)) == 0
    # Closed form for C_pipe:
    # I_p = 1/2 (1+Ra)^2 ln(1+Ra) - 3/4 Ra^2 - 1/2 Ra -> Wait let's assert exact form:
    C_pipe_final = ((1 + Ra) ** 3 * sp.log(1 + Ra) - sp.Rational(3, 2) * Ra**2 * (1 + Ra) - Ra * (1 + Ra) - sp.Rational(1, 3) * Ra**3) / Ra**4
    # Wait check exact constant via SymPy directly:
    diff_p = sp.simplify(C_pipe - C_pipe_final)
    results["class1_I_p"] = str(sp.expand(I_p))
    results["class1_C_pipe_clean"] = str(sp.simplify(Ra**4 * C_pipe))
    results["class1_C_chan_clean"] = str(sp.simplify(Ra**3 * C_chan))
    results["class1_C_pipe_hand_diff_zero"] = (diff_p == 0)
    if diff_p != 0:
        results["class1_C_pipe_hand_diff"] = str(diff_p)

    # 4. Exact Class 2 (inner-scaled linear eta_p = ap * y+, r = 0):
    #    Substitute Ra = ap * Re_t into C_pipe, C_chan!
    Ub_pipe_c2 = Re_t * C_pipe.subs(Ra, ap * Re_t)
    Ub_chan_c2 = Re_t * C_chan.subs(Ra, ap * Re_t)
    # Asymptotics as Re_t -> oo:
    c2_pipe_asymp = sp.simplify(sp.limit(Ub_pipe_c2 - (1 / ap) * sp.log(ap * Re_t), Re_t, sp.oo))
    c2_chan_asymp = sp.simplify(sp.limit(Ub_chan_c2 - (1 / ap) * sp.log(ap * Re_t), Re_t, sp.oo))
    assert sp.simplify(c2_pipe_asymp + sp.Rational(11, 6) / ap) == 0
    assert sp.simplify(c2_chan_asymp + sp.Rational(3, 2) / ap) == 0
    # Finite-Re_t error in Xi for Class 2:
    Xi_c2 = yp * (1 - yp / Re_t) / (1 + ap * yp)
    err_c2 = sp.simplify(Xi_c2 - 1 / ap)
    err_c2_decomp = -1 / (ap * (1 + ap * yp)) - (yp / Re_t) / ap + (yp / Re_t) / (ap * (1 + ap * yp))
    assert sp.simplify(err_c2 - err_c2_decomp) == 0
    # Also exact sublayer + Virk friction factor for pure U+ = A ln y+ + B (no -AY)
    Ub_pipe_log = sp.simplify(2 * sp.integrate((1 - Y) * (A * sp.log(Re_t * Y) + B), (Y, 0, 1)))
    Ub_chan_log = sp.simplify(sp.integrate(A * sp.log(Re_t * Y) + B, (Y, 0, 1)))
    assert sp.simplify(Ub_pipe_log - (A * (sp.log(Re_t) - sp.Rational(3, 2)) + B)) == 0
    assert sp.simplify(Ub_chan_log - (A * (sp.log(Re_t) - 1) + B)) == 0
    # Sublayer correction for pure U+ = y+ (y+ <= d+) matched to pure log U+ = A ln y+ + B (no -AY):
    # Integral deficit = (sqrt(2)/Re_t) int_0^{d+} (y+ - A ln y+ - B) dy+ = (sqrt(2)/2) d+^2 / Re_t
    d_virk = 11.7
    B_virk_exact = d_virk * (1 - np.log(d_virk))
    sub_corr_pipe = float(np.sqrt(2) * (0.5 * d_virk**2 - (d_virk * (d_virk * np.log(d_virk) - d_virk) + B_virk_exact * d_virk)))
    # Exact continuous shifted Virk viscosity mu_eff/mu_0 = max(1, y+/d+) WITH (1-Y) MMB retained:
    d_sym = sp.Symbol("d_sym", positive=True)
    U_lo_sh = Re_t * (Y - Y**2 / 2)
    U_hi_sh = U_lo_sh.subs(Y, d_sym / Re_t) + sp.integrate(d_sym * (1 - Y) / Y, (Y, d_sym / Re_t, Y))
    Ub_p_sh = sp.simplify(2 * (sp.integrate((1 - Y) * U_lo_sh, (Y, 0, d_sym / Re_t)) + sp.integrate((1 - Y) * U_hi_sh, (Y, d_sym / Re_t, 1))))
    Ub_c_sh = sp.simplify(sp.integrate(U_lo_sh, (Y, 0, d_sym / Re_t)) + sp.integrate(U_hi_sh, (Y, d_sym / Re_t, 1)))
    rem_p_sh = sp.simplify((Ub_p_sh - d_sym * (sp.log(Re_t / d_sym) - sp.Rational(5, 6))) / sp.sqrt(2))
    rem_c_sh = sp.simplify((Ub_c_sh - d_sym * (sp.log(Re_t / d_sym) - sp.Rational(1, 2))) / sp.sqrt(2))
    assert sp.simplify(sp.limit(Re_t * rem_p_sh, Re_t, sp.oo) - sp.Rational(3, 4) * sp.sqrt(2) * d_sym**2) == 0
    assert sp.simplify(sp.limit(Re_t * rem_c_sh, Re_t, sp.oo) - sp.Rational(1, 2) * sp.sqrt(2) * d_sym**2) == 0
    results["class2_shifted_pipe_finv_rem"] = str(sp.expand(rem_p_sh))
    results["class2_shifted_chan_finv_rem"] = str(sp.expand(rem_c_sh))
    results["class2_shifted_pipe_lead_coeff_d11p7"] = float((sp.Rational(3, 4) * sp.sqrt(2) * d_sym**2).subs(d_sym, 11.7))
    results["class2_shifted_chan_lead_coeff_d11p7"] = float((sp.Rational(1, 2) * sp.sqrt(2) * d_sym**2).subs(d_sym, 11.7))
    # Check Virk empirical coefficients from A=11.7, B=-17.0:
    virk_slope_coeff = 11.7 * np.log(10) / np.sqrt(2)
    virk_intercept_nowake = (11.7 * (-np.log(np.sqrt(8)) - 1.5) - 17.0) / np.sqrt(2)
    virk_intercept_with_1mY = (11.7 * (-np.log(np.sqrt(8)) - 11.0 / 6.0) - 17.0) / np.sqrt(2)
    results["class2_pipe_chan_offset_pure_log"] = float(11.7 / (2 * np.sqrt(2)))
    results["class2_pipe_chan_offset_1mY"] = float(11.7 / (3 * np.sqrt(2)))
    results["class2_virk_slope_19"] = float(virk_slope_coeff)
    results["class2_virk_intercept_nowake"] = float(virk_intercept_nowake)
    results["class2_virk_intercept_with_1mY"] = float(virk_intercept_with_1mY)
    results["class2_shifted_virk_intercept"] = float(11.7 * (-np.log(np.sqrt(8.0)) - np.log(11.7) - 5.0 / 6.0) / np.sqrt(2.0))
    results["class2_sublayer_coeff_over_Ret"] = float(sub_corr_pipe)

    # 5. Exact Class 2b (loophole: 1 - Y - r = c_tr * Y^a, eta_p = c_p * Re_t * Y^(1+a) for general a > 0)
    #    Test a = 1, c_r = 1, c_p = 1/A and general a > 0:
    U_c2b = sp.simplify(sp.integrate(Re_t * Y / (1 + Re_t * Y**2 / A), (Y, 0, Y)))
    assert sp.simplify(U_c2b - (A / 2) * sp.log(1 + Re_t * Y**2 / A)) == 0
    assert sp.simplify(2 * sp.integrate((1 - Y) * A * sp.log(Y), (Y, 0, 1)) + sp.Rational(3, 2) * A) == 0
    a_exp, cp_s, ctr_s = sp.symbols("a_exp c_p c_tr", positive=True)
    A_gen = ctr_s / cp_s
    U_c2b_gen = (A_gen / (a_exp + 1)) * sp.log(1 + cp_s * Re_t * Y ** (a_exp + 1))
    assert sp.simplify(sp.diff(U_c2b_gen, Y) - Re_t * ctr_s * Y**a_exp / (1 + cp_s * Re_t * Y ** (a_exp + 1))) == 0
    assert sp.simplify(sp.limit(U_c2b_gen - (A_gen / (a_exp + 1)) * sp.log(cp_s * Re_t), Re_t, sp.oo) - A_gen * sp.log(Y)) == 0
    assert sp.simplify(sp.integrate(A_gen * sp.log(Y), (Y, 0, 1)) + A_gen) == 0
    results["class2b_a1_verified"] = True
    results["class2b_general_a_verified"] = True

    # 6. Exact Class 3 (Bos et al. 2025 power law U+ = (y+^G - 1)/(kap G) + U0)
    U_bos = (yp**G - 1) / (kap * G) + U0
    # Pipe (Eq. 3.3 of Bos 2025):
    Ub_pipe_bos = sp.simplify(2 * sp.integrate((1 - Y) * U_bos.subs(yp, Re_t * Y), (Y, 0, 1)))
    finv_pipe_bos = (2 * (Re_t**G - 1) / G - (G + 3)) / (sp.sqrt(2) * kap * (G + 1) * (G + 2)) + U0 / sp.sqrt(2)
    assert sp.simplify(Ub_pipe_bos / sp.sqrt(2) - finv_pipe_bos) == 0
    # Check Gamma -> 0 limit:
    assert sp.simplify(sp.limit(finv_pipe_bos, G, 0) - ((sp.log(Re_t) - sp.Rational(3, 2)) / kap + U0) / sp.sqrt(2)) == 0
    # Channel (Eq. 3.6 of Bos 2025):
    Ub_chan_bos = sp.simplify(sp.integrate(U_bos.subs(yp, Re_t * Y), (Y, 0, 1)))
    finv_chan_bos = ((Re_t**G - 1) / G - 1) / (sp.sqrt(2) * kap * (G + 1)) + U0 / sp.sqrt(2)
    assert sp.simplify(Ub_chan_bos / sp.sqrt(2) - finv_chan_bos) == 0
    assert sp.simplify(sp.limit(finv_chan_bos, G, 0) - ((sp.log(Re_t) - 1) / kap + U0) / sp.sqrt(2)) == 0
    # MMB-consistent (with 1-Y retained!) Bos viscosity eta_p = kap * y+^(1-G) - 1 (for r=0):
    U_bos_mmb = sp.simplify(sp.integrate(Re_t * (1 - Y) / (kap * (Re_t * Y) ** (1 - G)), (Y, 0, Y)))
    Ub_pipe_bos_mmb = sp.simplify(2 * sp.integrate((1 - Y) * U_bos_mmb, (Y, 0, 1)))
    Ub_chan_bos_mmb = sp.simplify(sp.integrate(U_bos_mmb, (Y, 0, 1)))
    pipe_ratio_mmb = sp.simplify(Ub_pipe_bos_mmb / (2 * Re_t**G / (kap * G * (G + 1) * (G + 2))))
    chan_ratio_mmb = sp.simplify(Ub_chan_bos_mmb / (Re_t**G / (kap * G * (G + 1))))
    assert sp.simplify(pipe_ratio_mmb - 3 / (G + 3)) == 0
    assert sp.simplify(chan_ratio_mmb - 2 / (G + 2)) == 0
    results["class3_pipe_mmb_factor"] = str(pipe_ratio_mmb)
    results["class3_chan_mmb_factor"] = str(chan_ratio_mmb)
    results["class3_pipe_mmb_factor_G0348"] = float(pipe_ratio_mmb.subs(G, 0.348))
    results["class3_chan_mmb_factor_G0348"] = float(chan_ratio_mmb.subs(G, 0.348))
    # Channel-to-pipe ratio at matched Re_tau for Class 3:
    # (G+2)/2 (without 1-Y) vs (G+2)(G+3)/(3(G+2)) = (G+3)/3 (with 1-Y)
    results["class3_chan_over_pipe_pure_G0348"] = (0.348 + 2.0) / 2.0
    results["class3_chan_over_pipe_mmb_G0348"] = (0.348 + 3.0) / 3.0
    # Power-law friction exponent f ~ Re_b^(-2G/(1+G)):
    results["class3_f_Reb_exp_G0348"] = -2.0 * 0.348 / (1.0 + 0.348)
    results["class3_Ret1000_finv_pipe_Bos"] = float(finv_pipe_bos.subs({Re_t: 1000, G: 0.348, kap: 0.4, U0: 5.55}))
    results["class3_Ret1000_finv_chan_Bos"] = float(finv_chan_bos.subs({Re_t: 1000, G: 0.348, kap: 0.4, U0: 5.55}))
    results["class3_Ret1000_finv_pipe_Virk_pure"] = float((11.7 * (np.log(1000.0) - 1.5) - 17.0) / np.sqrt(2.0))
    results["class3_Ret1000_finv_chan_Virk_pure"] = float((11.7 * (np.log(1000.0) - 1.0) - 17.0) / np.sqrt(2.0))

    # 7. Differential MMB & polymer-stress peak scaling (connection to White, Dubief & Klewicki 2018)
    #    Differentiating Eq. (1): d2U+/dy+2 + dr/dy+ + dp_s/dy+ + 1/Re_tau = 0
    #    Class 2 smooth (eta_p = ap*y+, r=0): dU+/dy+ = (1-Y)/(1+ap*y+), p_s = ap*y+*(1-Y)/(1+ap*y+)
    dU_c2_diff = (1 - yp / Re_t) / (1 + ap * yp)
    ps_c2_diff = sp.simplify(1 - yp / Re_t - dU_c2_diff)
    d2U_c2 = sp.simplify(sp.diff(dU_c2_diff, yp))
    dps_c2 = sp.simplify(sp.diff(ps_c2_diff, yp))
    assert sp.simplify(d2U_c2 + dps_c2 + 1 / Re_t) == 0
    ym_c2 = (sp.sqrt(1 + ap * Re_t) - 1) / ap
    assert sp.simplify(dps_c2.subs(yp, ym_c2)) == 0
    assert sp.simplify((-d2U_c2 * Re_t).subs(yp, ym_c2) - 1) == 0
    #    Shifted continuous Virk viscosity mu_eff/mu_0 = max(1, y+/A), r=0 (y+ > A):
    #    dU+/dy+ = A*(1-y+/Re_t)/y+ -> d2U+/dy+2 = -A/y+^2 -> dp_s/dy+ = A/y+^2 - 1/Re_t = 0 at y_m+ = sqrt(A*Re_t)
    dU_sh_diff = A * (1 - yp / Re_t) / yp
    d2U_sh = sp.diff(dU_sh_diff, yp)
    dps_sh = sp.simplify(-1 / Re_t - d2U_sh)
    assert sp.simplify(dps_sh.subs(yp, sp.sqrt(A * Re_t))) == 0
    #    Wei-Fife-Klewicki force-ratio boundary |VF/SG| = rho (above peak y+ > y_m+):
    #    |d2U+/dy+2| / |dp_s/dy+| = rho  <=>  y+(rho) = sqrt(A*Re_tau*(1 + 1/rho)) (shifted)
    #    or (sqrt((1 + ap*Re_tau)*(1 + 1/rho)) - 1)/ap (Class 2 smooth)
    rho_s = sp.Symbol("rho", positive=True)
    y_bnd_sh = sp.sqrt(A * Re_t * (1 + 1 / rho_s))
    y_bnd_c2 = (sp.sqrt((1 + ap * Re_t) * (1 + 1 / rho_s)) - 1) / ap
    assert sp.simplify((-d2U_sh / (-dps_sh)).subs(yp, y_bnd_sh) - rho_s) == 0
    assert sp.simplify((-d2U_c2 / (-dps_c2)).subs(yp, y_bnd_c2) - rho_s) == 0
    ym_table = {}
    for rt_v in [200, 310, 505, 1000, 3218, 12741]:
        ym_table[str(rt_v)] = {
            "y_m_plus_class2_smooth": float(ym_c2.subs({ap: 1.0 / 11.7, Re_t: rt_v})),
            "y_m_plus_shifted_Virk": float(np.sqrt(11.7 * rt_v)),
            "y_m_plus_Newtonian_ref": float(np.sqrt(2.5 * rt_v)),
            "y_III_IV_rho0p5_class2_smooth": float(y_bnd_c2.subs({ap: 1.0 / 11.7, Re_t: rt_v, rho_s: 0.5})),
            "y_III_IV_rho0p5_shifted_Virk": float(np.sqrt(3.0 * 11.7 * rt_v)),
            "y_III_IV_rho0p5_Newtonian_ref": float(np.sqrt(3.0 * 2.5 * rt_v)),
            "Y_III_IV_rho0p5_shifted_Virk": float(np.sqrt(3.0 * 11.7 / rt_v)),
            "Y_rho0p1_shifted_Virk": float(np.sqrt(11.0 * 11.7 / rt_v)),
        }
    results["diff_mmb_polymer_peak_verified"] = True
    results["diff_mmb_ym_plus_class2_smooth"] = "(sqrt(1 + alpha_plus*Re_tau) - 1)/alpha_plus"
    results["diff_mmb_ym_plus_shifted_Virk"] = "sqrt(A*Re_tau)"
    results["diff_mmb_force_ratio_boundary_shifted"] = "sqrt(A*Re_tau*(1 + 1/rho))"
    results["diff_mmb_Re_tau_for_rho0p1_at_Y0p2_Virk"] = float(11.0 * 11.7 / 0.04)
    results["diff_mmb_ym_table"] = ym_table

    # 8. Exact algebraic equivalence: Bos Eq. (3.3) with free (kappa, Gamma, U0)
    #    equals the 3-parameter Box-Cox shifted power law C*(x^Gamma - 1)/Gamma + D (for Gamma > 0)
    finv_pipe_bos_x = finv_pipe_bos.subs(Re_t, x / sp.sqrt(8))
    C_eq = 2 / (sp.sqrt(2) * kap * (G + 1) * (G + 2) * sp.Integer(8) ** (G / 2))
    D_eq = C_eq * (1 - sp.Integer(8) ** (G / 2)) / G - (G + 3) / (sp.sqrt(2) * kap * (G + 1) * (G + 2)) + U0 / sp.sqrt(2)
    assert sp.simplify(sp.powsimp(sp.expand_power_base(finv_pipe_bos_x - (C_eq * (x**G - 1) / G + D_eq), force=True))) == 0
    results["bos_eq33_free_kappa_equiv_boxcox_verified"] = True

    # 9. Minimum Re_tau for epsilon-plateau in Class 2 (inner-scaled linear eta_p = ap y+, r=0)
    #    Check exact inequality |Xi - A|/A <= eps:
    #    Lower edge: 1/(1+ap y+) <= eps (approx) -> y1+ >= (1-eps)/(ap eps)
    #    Upper edge: Y <= eps -> y2+ <= eps Re_t
    #    Exact: solve (1 - Y)/(1 + 1/(ap y+)) = 1 - eps -> (1-eps) + (1-eps)/(ap y+) = 1 - Y -> Y + (1-eps)/(ap y+) = eps
    #    Quadratic: Y^2 - eps Y + (1-eps)/(ap Re_t) = 0 -> real roots iff eps^2 >= 4(1-eps)/(ap Re_t)!
    #    Wait: for peak Xi_max >= (1-eps)/ap: (sqrt(1+Ra)+1)^2 <= Ra/(1-eps) -> verify numerically:
    ap_v = 1.0 / 11.7
    eps_table = {}
    for eps in [0.10, 0.05, 0.02, 0.01]:
        # Exact root ratio y2+/y1+ = D -> Y + (1-eps)/(ap Re_t Y) = eps
        # For y2+/y1+ = 10 (1 decade): Y1 + Y2 = eps, Y1*Y2 = (1-eps)/(ap Re_t), Y2/Y1 = 10 -> Y1=eps/11, Y2=10 eps/11
        ret_1dec = (1 - eps) * 121.0 / (10.0 * eps**2 * ap_v)
        ret_exists = 4.0 * (1 - eps) / (eps**2 * ap_v)
        eps_table[str(eps)] = {"Re_tau_exists": float(ret_exists), "Re_tau_1_decade": float(ret_1dec)}
    results["class2_plateau_Re_tau_reqs"] = eps_table

    print(json.dumps(results, indent=2))
    with open(os.path.join(OUT_DIR, "theory_verification.json"), "w") as f:
        json.dump(results, f, indent=2)


if __name__ == "__main__":
    verify_all_symbolic()
