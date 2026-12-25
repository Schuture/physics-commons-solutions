#!/usr/bin/env python3
"""Exact symbolic derivations and audits for PC-011046.

Covers:
  (iii) Nonspinning binary black hole horizon energy flux F_H(x; nu) through
        1.5PN relative order (5.5PN overall, O(x^{21/2})) from:
          - Taylor & Poisson (2008), PRD 78, 084016 [arXiv:0806.3052], Eqs. (7.37), (9.4)
          - Nagar & Akcay (2012), PRD 85, 044025 [arXiv:1112.2840], Eqs. (10)-(14), (35)-(40)
          - Chatziioannou, Poisson & Yunes (2016), PRD 94, 084043 [arXiv:1608.02899], Eqs. (40)-(45)
        Also audits Albertini et al. (2022) [arXiv:2208.01049], Eq. (31), and
        derives the fixed-(m1, Omega) epsilon-expansion F_2^H(y), plus the
        O(nu) derivative of the Nagar & Akcay (2012) 1PN factorized EOB horizon flux.
  (ii)  Exact 1PA evolving-primary-mass/spin coefficients from Mathews et al. (2026),
        PRD 113, 064034 [arXiv:2510.16113], Eqs. (108)-(109) and WaSABI 1PAT1ea.m.
  (i)   Exact 4PN pseudo-Schott term E_diss^circ(y; b0) from Trestini (2025),
        PRD 112, 024076 [arXiv:2504.13245], Eqs. (5.7a), (6.5)-(6.6), and proof of:
          - b0 cancellation in dy/dt = -F_E(y; b0) / (dE_bind(y; b0)/dy),
          - waveform-frequency equivalence E_bind(y(x)) = E_FL(x) and dPhi_22/dx match,
          - non-cancellation of b0 when E_FL(y) is paired with F_E(y; b0),
          - match of Trestini's S(y; b0) to Warburton et al. (2024/2026) [arXiv:2407.00366] Eq. (37)
            1.5PN tail frequency shift.
"""

import json
import pathlib
import sympy as sp


def part_iii_horizon_flux() -> dict:
    nu, x, y, eps = sp.symbols("nu x y eps", real=True)
    X1 = (1 + sp.sqrt(1 - 4 * nu)) / 2
    X2 = 1 - X1

    # 1. Taylor & Poisson (2008), Eq. (9.4): dm1/dtbar in harmonic coordinates (r = b).
    # Prefactor: (32/5) * (m1^6 m2^2 / M^8) * (M/r)^9 = (32/5) * nu^2 * X1^4 * (M/r)^9.
    c1_harm = sp.expand(5 * X1**2 + 12 * X1 * X2 + 6 * X2**2)
    X1_4_ser = sp.series(X1**4, nu, 0, 4).removeO()
    assert sp.simplify(c1_harm - (5 + 2 * nu + X2**2)) == 0
    assert sp.simplify(sp.series(c1_harm, nu, 0, 3).removeO() - (5 + 2 * nu + nu**2)) == 0
    assert sp.simplify(X1_4_ser - (1 - 4 * nu + 2 * nu**2)) == 0

    # Primary + secondary leading coefficient: X1^4 + X2^4 = 1 - 4 nu + 2 nu^2 (exact!)
    assert sp.simplify(X1**4 + X2**4 - (1 - 4 * nu + 2 * nu**2)) == 0

    # Harmonic radius to gauge-invariant orbital frequency parameter x = (M Omega)^(2/3):
    # M/r = x * [1 + (1 - nu/3) x + O(x^2)]  (e.g. Nagar & Akcay 2012, Eq. 12)
    Mr_of_x = x * (1 + (1 - nu / 3) * x)
    # Time dilation between primary local rest frame tbar and barycentric time t:
    # t = [1 + (1/2)*(2*X1 + 3*X2)*X2 * x + O(x^2)] * tbar  (CPY 2016 Eq. 41; TP 2008 Eq. 7.37)
    # Wait: check exact identification with primary redshift z1 = 1 - X2*x - (1/2)*X2^2*x + O(x^2)
    dtbar_dt = sp.series(1 / (1 + sp.Rational(1, 2) * (2 * X1 + 3 * X2) * X2 * x), x, 0, 2).removeO()
    z1_pn = sp.series(1 - X2 * x - sp.Rational(1, 2) * X2**2 * x, x, 0, 2).removeO()
    assert sp.simplify(sp.series(dtbar_dt - z1_pn, nu, 0, 3).removeO()) == 0
    dtbar_dt_nu = sp.series(dtbar_dt, nu, 0, 3).removeO()

    # Exact primary horizon flux in barycentric time t (TP08 Eq. 9.4 + M/r(x) + dtbar/dt):
    FH1_TP08_local_x = sp.series(
        sp.series(X1**4 * (Mr_of_x / x) ** 9 * (1 - c1_harm * Mr_of_x), x, 0, 2).removeO(),
        nu, 0, 3,
    ).removeO()
    FH1_TP08_bary_x = sp.series(
        sp.series(FH1_TP08_local_x * dtbar_dt, x, 0, 2).removeO(),
        nu, 0, 3,
    ).removeO()

    # 2. Nagar & Akcay (2012), Eqs. (13)+(14): F22^H + F21^H (local rest-frame time tbar).
    # Note: for total (primary + secondary) at 1PN, X2^4 = O(nu^4), so identical through O(nu^3).
    NA_F22 = (1 - 4 * nu + 2 * nu**2) + (3 - 17 * nu + 25 * nu**2 - 8 * nu**3) * x
    NA_F21 = (1 - 4 * nu + 2 * nu**2) * x
    NA_tot = sp.series(NA_F22 + NA_F21, nu, 0, 3).removeO()
    # Compare NA12 vs TP08 local (must be identically 0 through O(nu^2 x)!):
    assert sp.simplify(sp.expand(NA_tot - FH1_TP08_local_x)) == 0
    # Wait: check exact NA12 vs TP08 bary: differs by -nu*x - (3/2)*nu^2*x (primary redshift z1)!
    na_minus_bary = sp.expand(NA_tot - FH1_TP08_bary_x)
    assert sp.simplify(na_minus_bary - (nu * x - sp.Rational(5, 2) * nu**2 * x)) == 0

    # 3. Chatziioannou, Poisson & Yunes (2016), Eqs. (40)-(45) at chi = chi_ext = 0, sigma = 1:
    # In CPY16, v = (M Omega)^(1/3) = x^(1/2), f = X1, f_ext = X2, eta = nu.
    # dM1/dt = Omega * (Omega_H - Omega) * C_x = -Omega^2 * C_x (since Omega_H = 0).
    # Note: C_x = -(16/5) M1^2 f^2 eta^2 (2) v^12 [1 + (1/4)*(6 + 2f(2+3f)) v^2 + 0*v^3 + O(v^4)],
    #       Omega = (v^3 / M) * [1 - nu v^2 + 0*v^3 + O(v^4)].
    # Normalized by (32/5) nu^2 x^9:
    CPY_norm = sp.series(
        sp.series(X1**4 * (1 - nu * x) ** 2 * (1 + sp.Rational(1, 4) * (6 + 2 * X1 * (2 + 3 * X1)) * x), x, 0, 2).removeO(),
        nu, 0, 3,
    ).removeO()
    assert sp.simplify(sp.expand(CPY_norm - FH1_TP08_bary_x)) == 0
    # Note also: at chi = chi_ext = 0, the 1.5PN (v^3 = x^{3/2}) coefficient vanishes identically in CPY16 Eqs. (40), (41), (45)!

    # 4. Audit Albertini et al. (2022), Eq. (31):
    # (32/5) nu^2 x^9 { [1 - 5x] - 2 nu [2 - 9x] + O(nu^2) }
    Alb22_norm = 1 - 5 * x - 2 * nu * (2 - 9 * x)
    TP08_harm_direct_x = sp.series(X1**4 * (1 - c1_harm * x), nu, 0, 2).removeO()
    assert sp.simplify(sp.expand(Alb22_norm - TP08_harm_direct_x)) == 0

    # 5. Convert barycentric dm1/dt to fixed-(m1, Omega) epsilon-expansion:
    # F_H = eps^2 F_1^H(y) + eps^3 F_2^H(y) + O(eps^4), where y = (m1 Omega)^(2/3), eps = m2/m1.
    # Relations: nu = eps/(1+eps)^2, M = m1*(1+eps), x = (1+eps)^(2/3) * y.
    nu_of_eps = eps / (1 + eps) ** 2
    x_of_ey = (1 + eps) ** sp.Rational(2, 3) * y
    FH_full_ey = (32 / sp.Integer(5)) * nu_of_eps**2 * x_of_ey**9 * FH1_TP08_bary_x.subs({nu: nu_of_eps, x: x_of_ey})
    FH_ey_ser = sp.series(FH_full_ey, eps, 0, 4).removeO()
    F1H_eps = sp.series(sp.expand(FH_ey_ser).coeff(eps, 2), y, 0, 11).removeO()
    F2H_eps = sp.series(sp.expand(FH_ey_ser).coeff(eps, 3), y, 0, 11).removeO()
    assert sp.simplify(F1H_eps - sp.Rational(32, 5) * y**9 * (1 + 4 * y)) == 0
    # Check F2H_eps:
    F2H_eps_norm = sp.simplify(F2H_eps / (sp.Rational(32, 5) * y**9))
    assert sp.simplify(F2H_eps_norm - (-2 - sp.Rational(34, 3) * y)) == 0

    # 6. Ratio F_H^(2)(x) / F_H^(1)(x) at 1PN (nu-expansion at fixed M*Omega):
    FH1_0 = 1 + 4 * x
    FH1_1_bary = -4 - 22 * x
    FH1_1_local = -4 - 21 * x
    ratio_bary = sp.series(FH1_1_bary / FH1_0, x, 0, 2).removeO()
    ratio_local = sp.series(FH1_1_local / FH1_0, x, 0, 2).removeO()
    assert sp.simplify(ratio_bary - (-4 - 6 * x)) == 0
    assert sp.simplify(ratio_local - (-4 - 5 * x)) == 0

    # 7. Exact EOB 3PN circular H_eff^2(x; nu) and O(nu) derivative for Nagar & Akcay (2012) factorized horizon flux!
    # A(u) = 1 - 2u + 2 nu u^3 + (94/3 - 41 pi^2 / 32) nu u^4 + O(u^5)
    u = sp.Symbol("u", positive=True)
    a4 = sp.Rational(94, 3) - sp.Rational(41, 32) * sp.pi**2
    A_u = 1 - 2 * u + 2 * nu * u**3 + a4 * nu * u**4
    # j^2(u) = -A'(u) / (u^2 A(u))'
    j2_u = -sp.diff(A_u, u) / sp.diff(u**2 * A_u, u)
    Heff2_u = A_u * (1 + j2_u * u**2)
    # Check Newtonian + 1PN + 2PN + 3PN of Heff(x; nu):
    # M Omega = A(u) j(u) u^2 / (Hreal/M * Heff), where Hreal/M = sqrt(1 + 2 nu (Heff - 1)).
    Heff_u = sp.sqrt(Heff2_u)
    Hreal_u = sp.sqrt(1 + 2 * nu * (Heff_u - 1))
    MOm_sq = A_u**2 * j2_u * u**4 / (Hreal_u**2 * Heff2_u)
    # Expand MOm_sq = x^3 in u through u^6 (relative 3PN) and O(nu):
    x_of_u = sp.series(MOm_sq ** sp.Rational(1, 3), nu, 0, 2).removeO()
    x0_u = sp.simplify(x_of_u.subs(nu, 0))
    assert sp.simplify(x0_u - u) == 0  # Schwarzschild exact: x = u!
    dx_dnu_u = sp.series(sp.diff(x_of_u, nu).subs(nu, 0), u, 0, 5).removeO()
    # Invert: u(x) = x - nu * dx_dnu_u(x) + O(nu^2)
    u_of_x = x - nu * dx_dnu_u.subs(u, x)
    Heff2_x = sp.series(Heff2_u.subs(u, u_of_x), nu, 0, 2).removeO()
    Heff2_0 = sp.simplify(Heff2_x.subs(nu, 0))
    assert sp.simplify(Heff2_0 - (1 - 2 * x) ** 2 / (1 - 3 * x)) == 0
    dHeff2_dnu = sp.series(sp.diff(Heff2_x, nu).subs(nu, 0), x, 0, 5).removeO()

    return {
        "FH_primary_barycentric_x": str(FH1_TP08_bary_x),
        "FH_primary_local_tbar_x": str(FH1_TP08_local_x),
        "FH_CPY16_chi0_x": str(CPY_norm),
        "FH_NA12_minus_bary": str(na_minus_bary),
        "FH_Alb22_Eq31": str(Alb22_norm),
        "FH_Alb22_equals_TP08_harm_direct_x": True,
        "F1H_eps_y": str(F1H_eps),
        "F2H_eps_y": str(F2H_eps),
        "ratio_F2H_to_F1H_bary": str(ratio_bary),
        "ratio_F2H_to_F1H_local": str(ratio_local),
        "EOB_Heff2_nu0": str(Heff2_0),
        "EOB_dHeff2_dnu_3PN": str(dHeff2_dnu),
        "EOB_du_dnu_3PN": str(-dx_dnu_u.subs(u, x)),
    }


def part_ii_evolving_primary() -> dict:
    # Verify exact algebraic identities in Mathews et al. (2026) Eqs. (108)-(109) & WaSABI 1PAT1ea.m
    y = sp.Symbol("y", positive=True)
    # Test-mass circular orbit binding energy (per m2):
    E1 = (1 - 2 * y) / sp.sqrt(1 - 3 * y) - 1
    # Since E1 depends only on y = (m1 Omega)^(2/3), m1 dE1/dm1|_Omega = (2/3) y dE1/dy:
    E_dm1 = sp.simplify(sp.Rational(2, 3) * y * sp.diff(E1, y))
    E_dm1_mathews = -y * (1 - 6 * y) / (3 * (1 - 3 * y) ** sp.Rational(3, 2))
    assert sp.simplify(E_dm1 - E_dm1_mathews) == 0

    # Linear-in-a circular orbit binding energy for Kerr (a = chi1 * m1):
    # E_Kerr(r, a) = (1 - 2/r + a/r^(3/2)) / sqrt(1 - 3/r + 2a/r^(3/2)), with Omega = 1/(r^(3/2) + a)
    r, a = sp.symbols("r a", positive=True)
    E_kerr = (1 - 2 / r + a / r**sp.Rational(3, 2)) / sp.sqrt(1 - 3 / r + 2 * a / r**sp.Rational(3, 2)) - 1
    # At fixed Omega = y^(3/2): r^(3/2) = y^(-3/2) - a => r = y^(-1) * (1 - a y^(3/2))^(2/3)
    r_of_ya = (y**sp.Rational(-3, 2) - a) ** sp.Rational(2, 3)
    E_dchi1 = sp.simplify(sp.diff(E_kerr.subs(r, r_of_ya), a).subs(a, 0))
    E_dchi1_mathews = -2 * y**sp.Rational(5, 2) * (2 - 3 * y) / (3 * (1 - 3 * y) ** sp.Rational(3, 2))
    assert sp.simplify(E_dchi1 - E_dchi1_mathews) == 0

    # Verify F1ExtraTerm = -(dE1/dOmega)^-1 * (E_dm1 * F1H + E_dchi1 * L1H) with L1H = y^(-3/2) F1H, dOmega = (3/2) y^(1/2) dy:
    dE1_dOm = sp.simplify(sp.diff(E1, y) / (sp.Rational(3, 2) * y**sp.Rational(1, 2)))
    F1Extra_over_F1H = sp.simplify(-(1 / dE1_dOm) * (E_dm1 + E_dchi1 * y**sp.Rational(-3, 2)))
    F1Extra_mathews = -y**sp.Rational(3, 2) * (5 - 12 * y) / (1 - 6 * y)
    assert sp.simplify(F1Extra_over_F1H - F1Extra_mathews) == 0

    # Verify F1_deltaM coefficient of F1 in Mathews Eq. (109c) & 1PAT1ea.m:
    # From dOmega/dt = -(dE/dOmega)^-1 F with m1 -> m1(1 + eps*delta_m1):
    # F1(y; delta_m1) = F1(y) + delta_m1 * (2/3 y dF1/dy), a(y) = -(dE1/dOmega)^-1 = 3 y^(1/2) (1-3y)^(3/2)/(1-6y)
    # Term multiplying F1 is -a(y)^2 * dE_dm1/dOmega:
    dEdm1_dOm = sp.diff(E_dm1, y) / (sp.Rational(3, 2) * y**sp.Rational(1, 2))
    F1dM_F1_coeff = sp.simplify(-(1 / dE1_dOm) ** 2 * (-dEdm1_dOm))
    # Wait: E = E1 + eps*dm1*E_dm1 => -(dE/dOm)^-1 = a + eps*dm1*a^2*dEdm1_dOm (since a = -(dE1/dOm)^-1).
    F1dM_F1_coeff = sp.simplify((1 / dE1_dOm) ** 2 * dEdm1_dOm)
    F1dM_mathews = sp.sqrt(1 - 3 * y) * sp.sqrt(y) * (3 * (7 - 6 * y) * y - 2) / (1 - 6 * y) ** 2
    assert sp.simplify(F1dM_F1_coeff - F1dM_mathews) == 0

    # Verify F1_s1 coefficient of F1 in Mathews Eq. (109b) & 1PAT1ea.m:
    dEdchi1_dOm = sp.diff(E_dchi1, y) / (sp.Rational(3, 2) * y**sp.Rational(1, 2))
    F1s1_F1_coeff = sp.simplify((1 / dE1_dOm) ** 2 * dEdchi1_dOm)
    F1s1_mathews = -2 * sp.sqrt(1 - 3 * y) * y**2 * (36 * y**2 - 33 * y + 10) / (1 - 6 * y) ** 2
    assert sp.simplify(F1s1_F1_coeff - F1s1_mathews) == 0

    return {
        "E_dm1": str(E_dm1),
        "E_dchi1": str(E_dchi1),
        "F1Extra_over_F1H": str(F1Extra_over_F1H),
        "F1Extra_PN_ratio_to_F0": str(sp.series(F1Extra_over_F1H / (-1 / dE1_dOm), y, 0, 3).removeO()),
        "F1dM_F1_coeff": str(F1dM_F1_coeff),
        "F1s1_F1_coeff": str(F1s1_F1_coeff),
        "all_1PAT1ea_identities_verified": True,
    }


def part_i_schott_and_first_law() -> dict:
    y, x, nu, gamma_E, lnmb0, f2x = sp.symbols("y x nu gamma_E lnmb0 f2x", real=True)
    # Trestini (2025), arXiv:2504.13245, Eqs. (5.7a) and (6.5):
    S_expr = (
        sp.Rational(128, 5) * lnmb0
        - sp.Rational(192, 5) * sp.log(y)
        - sp.Rational(128, 5) * gamma_E
        - sp.Rational(256, 5) * sp.log(2)
        - sp.Rational(32, 15)
    )
    E0_y = -y / 2
    Ediss_y = -nu * y**5 / 2 * S_expr  # per mu*M
    E_bind_y = E0_y + Ediss_y

    # Waveform-frequency map x = y * (1 + nu * y^4 * S(y; b0)):
    x_of_y = y * (1 + nu * y**4 * S_expr)
    y_of_x = x * (1 - nu * x**4 * S_expr.subs(y, x))

    # 1. Exact equivalence E_bind(y(x)) = E_cons(x) + O(nu^2):
    E_bind_x = sp.series(E_bind_y.subs(y, y_of_x), nu, 0, 2).removeO()
    assert sp.simplify(E_bind_x - (-x / 2)) == 0

    # 2. Exact flux conversion F_E^inf(y; b0) from F_E^inf(x) (matches Trestini Eq. 7.1a vs Warburton+26 Eq. 21):
    F_x = sp.Rational(32, 5) * x**5 * (1 + nu * f2x)
    F_y = sp.series(F_x.subs(x, x_of_y), nu, 0, 2).removeO()
    delta_F_coeff = sp.expand(sp.simplify((F_y / (sp.Rational(32, 5) * y**5) - (1 + nu * f2x)) / (nu * y**4)))
    assert sp.simplify(delta_F_coeff - 5 * S_expr) == 0

    # Check exact term-by-term match to Trestini Eq. (7.1a) minus Warburton+26 Eq. (21):
    assert delta_F_coeff.coeff(lnmb0) == 128
    assert delta_F_coeff.coeff(sp.log(y)) == -192  # -26301/245 - 20739/245 = -47040/245 = -192
    assert delta_F_coeff.coeff(gamma_E) == -128    # 10118/245 - 41478/245 = -128
    assert delta_F_coeff.coeff(sp.log(2)) == -256  # -85418/2205 - 479062/2205 = -256
    assert delta_F_coeff.subs({lnmb0: 0, sp.log(y): 0, gamma_E: 0, sp.log(2): 0}) == sp.Rational(-32, 3)

    # 3. Exact b0 cancellation in dy/dt = -F_E(y; b0) / (dE_bind(y; b0)/dy):
    dydt_true = sp.series(-F_y / sp.diff(E_bind_y, y), nu, 0, 2).removeO()
    assert sp.simplify(sp.diff(dydt_true, lnmb0)) == 0

    # 4. Exact waveform-frequency evolution dx/dt = -F_E(x) / (dE_FL(x)/dx):
    dxdt_true = sp.series(-F_x / sp.diff(-x / 2, x), nu, 0, 2).removeO()
    dxdt_from_y = sp.series(sp.diff(x_of_y, y) * dydt_true, nu, 0, 2).removeO()
    dxdt_rhs = sp.series(dxdt_true.subs(x, x_of_y), nu, 0, 2).removeO()
    assert sp.simplify(dxdt_from_y - dxdt_rhs) == 0
    # Check exact dPhi_22/dy = 2*x^(3/2)/(dy/dt) == dPhi_22/dx * dx/dy!
    dPhi22_dy_true = sp.series(2 * x_of_y**sp.Rational(3, 2) / dydt_true, nu, 0, 2).removeO()
    dPhi22_dx_true = sp.series(2 * x**sp.Rational(3, 2) / dxdt_true, nu, 0, 2).removeO()
    dPhi22_dy_chain = sp.series(dPhi22_dx_true.subs(x, x_of_y) * sp.diff(x_of_y, y), nu, 0, 2).removeO()
    assert sp.simplify(dPhi22_dy_true - dPhi22_dy_chain) == 0

    # 5. Non-cancellation of b0 if E_FL(y) is paired with F_E(y; b0) (omitting E_diss and F_22^(2)V):
    dydt_mixed = sp.series(-F_y / sp.diff(E0_y, y), nu, 0, 2).removeO()
    assert sp.simplify(sp.diff(dydt_mixed, lnmb0)) != 0
    rel_err_dydt = sp.expand(sp.series(dydt_true / dydt_mixed - 1, nu, 0, 2).removeO())
    # Exact check: rel_err_dydt = -(dE_diss/dy)/(dE0/dy) = -5*nu*y^4*S - nu*y^5*S'
    expected_rel = sp.expand(-5 * nu * y**4 * S_expr - nu * y**5 * sp.diff(S_expr, y))
    assert sp.simplify(rel_err_dydt - expected_rel) == 0
    assert sp.simplify(rel_err_dydt.coeff(lnmb0) / (nu * y**4)) == -128

    # 6. Check exact 1.5PN tail origin of S_expr via Warburton et al. (2024/2026) Eq. (36)-(37):
    # In h_lm = |h_lm| e^{-i m psi_lm}, the 1.5PN tail factor e^{+2i M omega_22 (ln(2 b0 omega_22) + gamma_E - 11/12)}
    # gives arg(h_22) = +2 M omega_22 [ln(2 b0 omega_22 / M) + gamma_E - 11/12], omega_22 = 2 y^(3/2)/M.
    # Eq. (34)/(36): omega_22^(1) = -(F_0^Omega / (3 y^(1/2))) * d(arg h_22)/dy, with F_0^Omega = (96/5) y^(11/2).
    # Eq. (37): (x/y - 1)/nu = (2 / (3 y^(3/2))) * omega_22^(1).
    arg_h22 = 2 * (2 * y**sp.Rational(3, 2)) * (sp.log(4) - lnmb0 + sp.Rational(3, 2) * sp.log(y) + gamma_E - sp.Rational(11, 12))
    F0_Om = sp.Rational(96, 5) * y**sp.Rational(11, 2)
    omega22_1 = -(F0_Om / (3 * y**sp.Rational(1, 2))) * sp.diff(arg_h22, y)
    dx_rel_tail = sp.expand((sp.Rational(2, 3) * y**sp.Rational(-3, 2) * omega22_1) / y**4)
    assert sp.simplify(dx_rel_tail - S_expr) == 0

    return {
        "S_expr": str(S_expr),
        "Ediss_per_nu2My5": str(sp.expand(Ediss_y / (nu * y**5))),
        "delta_F_coeff_equals_5S": True,
        "E_bind_of_x_equals_E_FL_of_x": True,
        "dydt_true_b0_independent": True,
        "dPhi22_chain_rule_exact": True,
        "dydt_mixed_b0_coeff": str(rel_err_dydt.coeff(lnmb0)),
        "rel_err_dydt_mixed_vs_true": str(rel_err_dydt),
        "tail_shift_matches_Trestini_S": True,
        "all_4PN_Schott_identities_verified": True,
    }


def main():
    out = {
        "part_iii_horizon_flux": part_iii_horizon_flux(),
        "part_ii_evolving_primary": part_ii_evolving_primary(),
        "part_i_schott_and_first_law": part_i_schott_and_first_law(),
    }
    res_dir = pathlib.Path(__file__).resolve().parent / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    out_path = res_dir / "symbolic_audit.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    print(f"\nALL SYMBOLIC ASSERTIONS PASSED. Saved to {out_path}")


if __name__ == "__main__":
    main()
