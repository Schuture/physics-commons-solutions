#!/usr/bin/env python3
"""Symbolic checks of Sections 1, 2 and the clock estimate in Section 3.

The Schwarzschild reduction is spherical. We check the Reissner-Nordstrom
potential only to first order about extremality. The vacuum cavity identity
and the linearized energy balance with matter are separate calculations.
"""
import json
import sympy as sp


def check_4d_reduction():
    """Verify 4D EH -> 2D dilaton gravity -> Weyl-rescaled canonical frame."""
    t, r, th = sp.symbols("t r theta", positive=True, real=True)
    G4, M, r0 = sp.symbols("G_4 M r_0", positive=True, real=True)
    Phi, Phi0 = sp.symbols("Phi Phi_0", positive=True, real=True)

    coords = [t, r]

    def ricci_scalar(g, xs):
        n = len(xs)
        ginv = g.inv()
        # Christoffel symbols
        Gamma = [[[sp.Integer(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
        for lam in range(n):
            for mu in range(n):
                for nu in range(n):
                    s = 0
                    for sig in range(n):
                        s += sp.Rational(1, 2) * ginv[lam, sig] * (
                            sp.diff(g[sig, mu], xs[nu])
                            + sp.diff(g[sig, nu], xs[mu])
                            - sp.diff(g[mu, nu], xs[sig])
                        )
                    Gamma[lam][mu][nu] = sp.simplify(s)
        Ric = sp.zeros(n, n)
        for mu in range(n):
            for nu in range(n):
                val = 0
                for lam in range(n):
                    val += sp.diff(Gamma[lam][mu][nu], xs[lam]) - sp.diff(Gamma[lam][mu][lam], xs[nu])
                    for sig in range(n):
                        val += Gamma[lam][lam][sig] * Gamma[sig][mu][nu] - Gamma[lam][nu][sig] * Gamma[sig][mu][lam]
                Ric[mu, nu] = sp.simplify(val)
        R = sp.simplify(sum(ginv[mu, nu] * Ric[mu, nu] for mu in range(n) for nu in range(n)))
        return R, Ric, Gamma

    # Check the curvature identity for arbitrary static metric functions.
    A = sp.Function("A")(r)
    B = sp.Function("B")(r)
    g4 = sp.diag(-A, B, r**2, r**2 * sp.sin(th)**2)
    R4, _, _ = ricci_scalar(g4, [t, r, th, sp.Symbol("phi")])
    R2, _, _ = ricci_scalar(sp.diag(-A, B), [t, r])
    sqrt_g2 = sp.sqrt(A * B)
    lap_r = sp.simplify(sp.diff(sqrt_g2 * (1 / B), r) / sqrt_g2)  # nabla^2 r
    grad_r_sq = 1 / B
    R4_expected = R2 - (4 / r) * lap_r - (2 / r**2) * grad_r_sq + 2 / r**2
    diff_R4 = sp.simplify(R4 - R4_expected)
    assert diff_R4 == 0, f"R4 reduction mismatch: {diff_R4}"

    # 2. Verify Weyl rescaling g = (r0/r) * gbar eliminates (nabla Phi)^2
    # In 2D: sqrt(-g) R_2 = sqrt(-gbar) (Rbar_2 - box_bar ln(Omega)) for g = Omega * gbar.
    # For Phi = pi*r^2/G4, I = (1/4pi) int sqrt(-g) [Phi R_2 + (nabla Phi)^2/(2 Phi) + 2pi/G4]
    # Integrating by parts: int Phi (-box_bar ln Omega) = + int (d ln Omega / d Phi) (nabla_bar Phi)^2
    Omega = (Phi0 / Phi) ** sp.Rational(1, 2)
    coeff_kin = sp.simplify(1 / (2 * Phi) + sp.diff(sp.log(Omega), Phi))
    assert coeff_kin == 0, f"Kinetic cancellation failed: {coeff_kin}"
    W_schw = sp.simplify(Omega * (2 * sp.pi / G4))
    assert sp.simplify(W_schw - (2 * sp.pi / G4) * sp.sqrt(Phi0 / Phi)) == 0

    # 3. Verify 4D Schwarzschild solves the Weyl-rescaled 2D dilaton EOM:
    #    EOM_Phi: Rbar_2 + W'(Phi) = 0
    #    EOM_g:   nabla_mu nabla_nu Phi - gbar_{mu nu} box_bar Phi + (1/2) gbar_{mu nu} W(Phi) = 0
    f_schw = 1 - 2 * G4 * M / r
    Om_schw = r / r0  # since gbar = (r/r0) g
    gbar = sp.diag(-Om_schw * f_schw, Om_schw / f_schw)
    Rbar, _, Gamma_bar = ricci_scalar(gbar, [t, r])
    Phi_of_r = sp.pi * r**2 / G4
    Phi0_val = sp.pi * r0**2 / G4
    W_prime = sp.diff(W_schw, Phi).subs({Phi: Phi_of_r, Phi0: Phi0_val})
    eom_phi = sp.simplify(Rbar + W_prime)
    assert eom_phi == 0, f"Dilaton EOM failed: {eom_phi}"

    # Check metric EOM components
    nabla2_Phi = sp.zeros(2, 2)
    dPhi = [0, sp.diff(Phi_of_r, r)]
    for mu in range(2):
        for nu in range(2):
            val = sp.diff(dPhi[nu], coords[mu])
            for lam in range(2):
                val -= Gamma_bar[lam][mu][nu] * dPhi[lam]
            nabla2_Phi[mu, nu] = sp.simplify(val)
    gbar_inv = gbar.inv()
    box_Phi = sp.simplify(sum(gbar_inv[mu, nu] * nabla2_Phi[mu, nu] for mu in range(2) for nu in range(2)))
    W_of_r = W_schw.subs({Phi: Phi_of_r, Phi0: Phi0_val})
    # Sign convention check: delta/delta g^{mu nu} int sqrt(-g)(Phi R + W)
    # = sqrt(-g) [ -nabla_mu nabla_nu Phi + g_{mu nu} box Phi - (1/2) g_{mu nu} W ]
    eom_g = sp.zeros(2, 2)
    for mu in range(2):
        for nu in range(2):
            eom_g[mu, nu] = sp.simplify(nabla2_Phi[mu, nu] - gbar[mu, nu] * box_Phi + sp.Rational(1, 2) * gbar[mu, nu] * W_of_r)
            assert eom_g[mu, nu] == 0, f"Metric EOM ({mu},{nu}) failed: {eom_g[mu, nu]}"

    # 4. Exact Kodama / Misner-Sharp mass formula in general 2D dilaton gravity:
    #    J'(Phi) = W(Phi);  C(Phi) = J(Phi) - (nabla_bar Phi)^2 is constant in vacuum.
    J_schw = sp.integrate(W_schw, Phi)  # (4*pi/G4) * sqrt(Phi0 * Phi) = (4*pi^2 * r0 * r) / G4^2
    grad_bar_Phi_sq = sp.simplify(gbar_inv[1, 1] * sp.diff(Phi_of_r, r) ** 2)
    C_val = sp.simplify(J_schw.subs({Phi: Phi_of_r, Phi0: Phi0_val}) - grad_bar_Phi_sq)
    C_expected = 8 * sp.pi**2 * r0 * M / G4
    assert sp.simplify(C_val - C_expected) == 0, f"C_val mismatch: {C_val} vs {C_expected}"

    # Verify M_MS = sqrt(G4/(64 pi^3 Phi0)) * [J(Phi) - (nabla_bar Phi)^2] gives M identically!
    prefactor = sp.sqrt(G4 / (64 * sp.pi**3 * Phi0))
    M_MS_check = sp.simplify(prefactor.subs(Phi0, Phi0_val) * C_val)
    assert sp.simplify(M_MS_check - M) == 0, f"M_MS mismatch: {M_MS_check}"

    # Verify J(Phi) - (nabla_bar Phi)^2 = 4 pi^2 r0 / G4^2 * 2 G4 M = 8 pi^2 r0 M / G4
    # and in physical metric g: (nabla_bar Phi)^2 = Omega * (nabla Phi)^2 = (r0/r) * (4 pi^2 r^2 / G4^2) f(r)
    # So J(Phi) - (nabla_bar Phi)^2 = (4 pi^2 r0 r / G4^2) * (1 - f(r)) = (8 pi^2 r0 / G4) * M_MS!
    # Also check Rbar_2 at horizon r = r_s = 2 G4 M (equals 1/rs^2 when r0 = rs):
    Rbar_val = sp.simplify(Rbar.subs(r, 2 * G4 * M))
    R2_phys_val = sp.simplify(ricci_scalar(sp.diag(-f_schw, 1 / f_schw), [t, r])[0].subs(r, 2 * G4 * M))
    assert sp.simplify(Rbar_val - r0 / (8 * G4**3 * M**3)) == 0, f"Rbar at horizon: {Rbar_val}"
    assert sp.simplify(Rbar_val.subs(r0, 2 * G4 * M) - 1 / (4 * G4**2 * M**2)) == 0
    assert sp.simplify(R2_phys_val - 1 / (2 * G4**2 * M**2)) == 0, f"R2_phys at horizon: {R2_phys_val}"

    # Near-extremal fixed-charge potential in G4=1 units.
    Q = sp.symbols("Q", positive=True, real=True)  # in G4 = 1 units: f_RN = 1 - 2M/r + Q^2/r^2
    phi = sp.symbols("phi", real=True)
    W_RN = 2 * sp.pi * sp.sqrt(Phi0 / Phi) * (1 - Phi0 / Phi)
    W_RN_exp = sp.series(W_RN.subs(Phi, Phi0 + phi), phi, 0, 2).removeO()
    assert sp.simplify(W_RN_exp - 2 * sp.pi * phi / Phi0) == 0, f"RN->JT expansion: {W_RN_exp}"
    # Check AdS2 curvature: Rbar_2 = -W'(Phi0) = -2*pi/Phi0 = -2/Q^2 = -2/ell_2^2 with ell_2 = Q!
    Rbar_RN = sp.simplify(-sp.diff(W_RN, Phi).subs(Phi, Phi0).subs(Phi0, sp.pi * Q**2))
    assert sp.simplify(Rbar_RN + 2 / Q**2) == 0, f"RN AdS2 curvature: {Rbar_RN}"

    return {
        "R4_reduction_diff": str(diff_R4),
        "weyl_kinetic_coeff": str(coeff_kin),
        "W_schw": str(W_schw),
        "Rbar_horizon_schw": str(Rbar_val),
        "R2_phys_horizon_schw": str(R2_phys_val),
        "M_MS_check": str(M_MS_check),
        "RN_to_JT_W": str(W_RN_exp),
        "RN_AdS2_curvature": str(Rbar_RN),
    }


def check_brown_york_ttbar_and_thermodynamics():
    """Vacuum Brown-York square root, first law and York specific heat."""
    G4, M, rc = sp.symbols("G_4 M r_c", positive=True, real=True)
    x = sp.symbols("x", positive=True, real=True)  # x = r_c / r_s > 1
    rs = 2 * G4 * M
    fc = 1 - rs / rc

    E_BY = (rc / G4) * (1 - sp.sqrt(fc))
    lam = G4 / rc
    E_TTbar = (1 / lam) * (1 - sp.sqrt(1 - 2 * lam * M))
    assert sp.simplify(E_BY - E_TTbar) == 0

    # Along the vacuum Schwarzschild family at fixed radius only.
    beta_H = 8 * sp.pi * G4 * M
    beta_loc = beta_H * sp.sqrt(fc)
    T_loc = 1 / beta_loc
    dE_dM = sp.simplify(sp.diff(E_BY, M))
    assert sp.simplify(dE_dM - 1 / sp.sqrt(fc)) == 0
    S_BH = 4 * sp.pi * G4 * M**2
    dS_dE = sp.simplify(sp.diff(S_BH, M) / dE_dM)
    assert sp.simplify(dS_dE - beta_loc) == 0

    # York canonical specific heat at fixed r_c
    dT_dM = sp.simplify(sp.diff(T_loc, M))
    C_rc = sp.simplify(dE_dM / dT_dM)
    C_expected = 2 * S_BH * (x - 1) / (sp.Rational(3, 2) - x)
    assert sp.simplify(C_rc.subs(rc, x * rs) - C_expected) == 0

    # Verify weak-field limit rc -> oo: E_BY -> M + G4 M^2 / (2 rc) + ...
    E_exp = sp.series(E_BY, rc, sp.oo, 3).removeO()
    E_exp_expected = M + G4 * M**2 / (2 * rc) + G4**2 * M**3 / (2 * rc**2)
    assert sp.simplify(E_exp - E_exp_expected) == 0

    # Verify proper radial distance d_c(x) from horizon to r_c = x * r_s
    # d_c = r_s * [ sqrt(x(x-1)) + log(sqrt(x) + sqrt(x-1)) ]
    d_expr = sp.sqrt(x * (x - 1)) + sp.log(sp.sqrt(x) + sp.sqrt(x - 1))
    d_deriv = sp.simplify(sp.diff(d_expr, x))
    assert sp.simplify(d_deriv - 1 / sp.sqrt(1 - 1 / x)) == 0

    # If the energy spread fits beneath the available mass scale, Eq. (1.8).
    # delta E_clk = 1/(2*beta_loc) < (r_c/G4)*sqrt(f_c) => f_c > G4 / (2*r_c*beta_H) = 1/(8*S_BH*x)
    f_min_expr = sp.simplify(G4 / (2 * rc * beta_H)).subs(rc, x * rs)
    assert sp.simplify(f_min_expr - 1 / (8 * S_BH * x)) == 0, f"f_min: {f_min_expr}, 1/(8*S_BH*x)={1/(8*S_BH*x)}"

    return {
        "E_BY_equals_E_TTbar": True,
        "E_BY_large_rc_expansion": str(E_exp),
        "vacuum_dS_dE_equals_beta_loc": True,
        "York_specific_heat": str(C_expected),
        "proper_distance_deriv_ok": True,
        "spread_estimate_fmin": str(f_min_expr),
    }


def check_conformal_gauge_gauss_law_and_dressing():
    """Verify exact 2D dilaton-gravity constraints in conformal gauge and
    the spatial total derivative of a dilaton-dressed operator."""
    xp, xm = sp.symbols("x_p x_m", real=True)
    # Conformal gauge ds^2 = -exp(2*omega) dx^+ dx^-
    Phi = sp.Function("Phi")(xp, xm)
    omega = sp.Function("omega")(xp, xm)
    W = sp.Function("W")(Phi)
    J = sp.Function("J")(Phi)
    dJ = sp.diff(J, Phi)

    # C = J - (grad Phi)^2, in conformal coordinates.
    C_func = J + 4 * sp.exp(-2 * omega) * sp.diff(Phi, xp) * sp.diff(Phi, xm)

    # Constraints (with I = (1/4pi) int sqrt(-g)[Phi R + W] + I_m, T_{ab} = -2/sqrt(-g) dI_m/dg^{ab}):
    #   C_++ = -d_+^2 Phi + 2 d_+ omega d_+ Phi = 2*pi * T_++
    #   C_-- = -d_-^2 Phi + 2 d_- omega d_- Phi = 2*pi * T_--
    #   C_+- = d_+ d_- Phi + (1/4) exp(2*omega) W(Phi) = 2*pi * T_+-
    # Differentiate C_func with respect to x_p, substitute C_++ and C_+-:
    dC_p = sp.expand(sp.diff(C_func, xp))
    Tpp, Tpm = sp.symbols("T_pp T_pm")
    d2p_Phi = 2 * sp.diff(omega, xp) * sp.diff(Phi, xp) - 2 * sp.pi * Tpp
    dpm_Phi = -sp.Rational(1, 4) * sp.exp(2 * omega) * W + 2 * sp.pi * Tpm
    dC_p_on_shell = sp.simplify(
        dC_p.subs({
            sp.diff(Phi, xp, 2): d2p_Phi,
            sp.diff(Phi, xp, xm): dpm_Phi,
            dJ: W,
        })
    )
    expected_dC_p = 8 * sp.pi * sp.exp(-2 * omega) * (Tpm * sp.diff(Phi, xp) - Tpp * sp.diff(Phi, xm))
    assert sp.simplify(dC_p_on_shell - expected_dC_p) == 0, f"d_+ C mismatch: {dC_p_on_shell}"

    # Verify same for x_m
    Tmm = sp.symbols("T_mm")
    d2m_Phi = 2 * sp.diff(omega, xm) * sp.diff(Phi, xm) - 2 * sp.pi * Tmm
    dC_m = sp.expand(sp.diff(C_func, xm))
    dC_m_on_shell = sp.simplify(
        dC_m.subs({
            sp.diff(Phi, xm, 2): d2m_Phi,
            sp.diff(Phi, xp, xm): dpm_Phi,
            dJ: W,
        })
    )
    expected_dC_m = 8 * sp.pi * sp.exp(-2 * omega) * (Tpm * sp.diff(Phi, xm) - Tmm * sp.diff(Phi, xp))
    assert sp.simplify(dC_m_on_shell - expected_dC_m) == 0, f"d_- C mismatch: {dC_m_on_shell}"

    # Verify exact invariance of relational integral O = int dx chi(x) g(Phi(x)) Phi'(x)
    # under infinitesimal diffeomorphism delta_lam F = lam * F' (for scalar chi, Phi)
    x = sp.Symbol("x", real=True)
    lam = sp.Function("lambda")(x)
    chi = sp.Function("chi")(x)
    ph = sp.Function("phi")(x)
    gfn = sp.Function("g")(ph)
    integrand = chi * gfn * sp.diff(ph, x)
    # Lie derivative: delta chi = lam chi', delta phi = lam phi'
    delta_integrand = sp.simplify(
        lam * sp.diff(chi, x) * gfn * sp.diff(ph, x)
        + chi * sp.diff(gfn, ph) * lam * sp.diff(ph, x) * sp.diff(ph, x)
        + chi * gfn * sp.diff(lam * sp.diff(ph, x), x)
    )
    total_deriv = sp.simplify(sp.diff(lam * integrand, x))
    assert sp.simplify(delta_integrand - total_deriv) == 0, "Radial variation is not a total derivative"

    # Take the static or instantaneously resting shell on the ordinary
    # branch. The two normals point outward from their respective regions.
    G4, r_c, M_in, M_out = sp.symbols("G_4 r_c M_in M_out", positive=True, real=True)
    f_in = 1 - 2 * G4 * M_in / r_c
    f_out = 1 - 2 * G4 * M_out / r_c
    # n_bar(Phi) = +/- (2 pi / G4) sqrt(r0 r f).
    # The normal sum equals 2 pi sqrt(r0/r_c) times the BY jump.
    E_BY_in = (r_c / G4) * (1 - sp.sqrt(f_in))
    E_BY_out = (r_c / G4) * (1 - sp.sqrt(f_out))
    dE_BY = sp.simplify(E_BY_out - E_BY_in)
    jump_dnPhi = (2 * sp.pi / G4) * sp.sqrt(sp.Symbol("r_0", positive=True) * r_c) * (sp.sqrt(f_in) - sp.sqrt(f_out))
    ratio = sp.simplify(jump_dnPhi / dE_BY)
    assert sp.simplify(ratio - 2 * sp.pi * sp.sqrt(sp.Symbol("r_0", positive=True) / r_c)) == 0
    # Keep the positive lapse branch before squaring the junction equation.
    ms = sp.symbols("m_s", positive=True, real=True)
    M_out_sol = sp.solve(sp.Eq(E_BY_out - E_BY_in, ms), M_out)[0]
    M_out_exp = sp.series(M_out_sol, r_c, sp.oo, 3).removeO()
    M_out_simp = sp.simplify(M_out_sol)
    expected = M_in + ms * sp.sqrt(f_in) - G4 * ms**2 / (2 * r_c)
    assert sp.simplify(M_out_simp - expected) == 0
    assert sp.simplify(sp.diff(M_out_simp, ms).subs(ms, 0) - sp.sqrt(f_in)) == 0
    M_series = M_in + ms - G4*ms*(M_in+ms/2)/r_c - G4**2*ms*M_in**2/(2*r_c**2)
    assert sp.simplify(M_out_exp - M_series) == 0

    # Leading perturbation on Schwarzschild: x+/- = t +/- r_*. In Eq. (1.3)
    # T refers to the reduced two-dimensional stress tensor, and the
    # right side is evaluated using the background dilaton and conformal factor.
    f, r0, r, rho = sp.symbols("f r_0 r rho", positive=True)
    C_to_M = G4 / (8 * sp.pi**2 * r0)
    static_background = {
        sp.exp(-2*omega): r0/(r*f),
        sp.diff(Phi, xp): sp.pi*r*f/G4,
        sp.diff(Phi, xm): -sp.pi*r*f/G4,
    }
    dM_drstar = sp.simplify(C_to_M*(dC_p_on_shell - dC_m_on_shell).subs(static_background))
    T_tt = Tpp + 2*Tpm + Tmm
    assert sp.simplify(dM_drstar - T_tt) == 0
    # T_tt^(2) = 4 pi r^2 f rho and dr_*/dr=1/f.
    dM_dr = sp.simplify((dM_drstar / f).subs(Tpp, 4*sp.pi*r**2*f*rho - 2*Tpm - Tmm))
    N_dV_dr = sp.sqrt(f) * 4 * sp.pi * r**2 / sp.sqrt(f)
    assert sp.simplify(dM_dr - N_dV_dr*rho) == 0
    return {
        "d_plus_C_on_shell": str(dC_p_on_shell),
        "d_minus_C_on_shell": str(dC_m_on_shell),
        "radial_smearing_varies_by_total_derivative": True,
        "israel_junction_exact_E_BY_jump": True,
        "exact_M_out_from_shell": str(expected),
        "M_out_large_rc_expansion": str(M_series),
        "leading_dM_drstar": str(dM_drstar),
        "leading_dM_dr": str(dM_dr),
        "clock_jump_derivative": str(sp.sqrt(f_in)),
    }


def check_wedge_balance():
    """Differentiate Eq. (1.4) and M_MS at B with a nonempty annulus.

    Amplitude t varies the horizon radius, local clock mass, and two bulk
    source integrals independently. The fixed outer-energy case is obtained
    only after the variation. No field-entropy assumption is used here.
    """
    G, rs, rc = sp.symbols("G_4 r_s r_c", positive=True)
    t, dr, a, c, R = sp.symbols("t dr_B dE_A dH_c dE_R", real=True)
    grad = sp.symbols("grad_squared_coefficient")
    beta = 4*sp.pi*rs
    N = sp.sqrt(1-rs/rc)
    rB = rs + t*dr
    # The gradient of r vanishes at the background bifurcation surface.
    M_B = rB*(1 - t**2*grad)/(2*G)
    S_B = sp.pi*rB**2/G
    M_minus = M_B + t*a
    root = sp.sqrt(1-2*G*M_minus/rc)
    E_BY = rc/G*(1-root)
    M_inf = M_minus + root*t*c - G*(t*c)**2/(2*rc) + t*R

    def variation(expr):
        return sp.simplify(sp.diff(expr, t).subs(t, 0))

    assert sp.simplify(variation(S_B) - beta*variation(M_B)) == 0
    assert sp.simplify(beta*N*variation(E_BY) - variation(S_B) - beta*a) == 0
    assert sp.simplify(variation(M_inf) - variation(S_B)/beta - a - R - N*c) == 0
    fixed_dr = sp.solve(variation(M_inf), dr)[0]
    fixed_area = sp.simplify(variation(S_B).subs(dr, fixed_dr))
    assert sp.simplify(fixed_area + beta*(a + R + N*c)) == 0
    # Combine the mass variation with the assumed KMS relation. Keep
    # energy, marginal entropies and mutual information independent.
    sA, sR, mutual, defect = sp.symbols("dS_A dS_R dI D_cut", real=True)
    joint = sA + sR - mutual
    minus_rel_W = joint - beta*(a + R)
    minus_rel_R = sR - beta*R + defect
    # Clock profile entropy and width corrections cancel out of this check.
    wedge = minus_rel_W - beta*N*c
    assert sp.simplify(wedge - variation(S_B) - joint + beta*variation(M_inf)) == 0
    cut_error = sp.simplify(minus_rel_R - beta*N*c - fixed_area - sR)
    assert sp.simplify(cut_error - defect - beta*a) == 0
    return {
        "beta_c_dBY_interior_minus_dS_B": str(sp.simplify(beta*N*variation(E_BY)-variation(S_B))),
        "dS_B_fixed_outer_mass": str(fixed_area),
        "annulus_only_dS_B": str(sp.simplify(fixed_area.subs({c: 0, R: 0, a: 1/beta}))),
        "joint_entropy_change": str(joint),
        "signed_truncated_substitution_error": str(cut_error),
    }


def check_4d_static_gauss_law_and_clock_opt():
    """Verify exact Gauss law adjoint (D H^dagger N = 0) on Schwarzschild slice
    and the stationary point of the two-term clock model."""
    r, rs, f_c, dE = sp.symbols("r r_s f_c dE", positive=True, real=True)
    # Static 3D Schwarzschild spatial metric: ds_3^2 = dr^2 / f(r) + r^2 (dth^2 + sin^2 th dph^2)
    f = 1 - rs / r
    N = sp.sqrt(f)
    # Compute 3D Ricci tensor R_{ij} and (nabla_i nabla_j - g_{ij} nabla^2 - G_{ij}) N on t=const slice
    th = sp.Symbol("theta", positive=True, real=True)
    g3 = sp.diag(1 / f, r**2, r**2 * sp.sin(th)**2)
    xs = [r, th, sp.Symbol("phi")]
    ginv = g3.inv()
    Gamma = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for l in range(3):
        for m in range(3):
            for n in range(3):
                s = 0
                for k in range(3):
                    s += sp.Rational(1, 2) * ginv[l, k] * (
                        sp.diff(g3[k, m], xs[n]) + sp.diff(g3[k, n], xs[m]) - sp.diff(g3[m, n], xs[k])
                    )
                Gamma[l][m][n] = sp.simplify(s)
    Ric = sp.zeros(3, 3)
    for m in range(3):
        for n in range(3):
            v = 0
            for l in range(3):
                v += sp.diff(Gamma[l][m][n], xs[l]) - sp.diff(Gamma[l][m][l], xs[n])
                for k in range(3):
                    v += Gamma[l][l][k] * Gamma[k][m][n] - Gamma[l][n][k] * Gamma[k][m][l]
            Ric[m, n] = sp.simplify(v)
    R3 = sp.simplify(sum(ginv[m, n] * Ric[m, n] for m in range(3) for n in range(3)))
    assert R3 == 0, f"3D Ricci scalar of Schwarzschild slice should vanish, got {R3}"

    dN = [sp.diff(N, r), 0, 0]
    hessN = sp.zeros(3, 3)
    for m in range(3):
        for n in range(3):
            v = sp.diff(dN[n], xs[m])
            for l in range(3):
                v -= Gamma[l][m][n] * dN[l]
            hessN[m, n] = sp.simplify(v)
    lapN = sp.simplify(sum(ginv[m, n] * hessN[m, n] for m in range(3) for n in range(3)))
    for m in range(3):
        for n in range(3):
            adj = sp.simplify(hessN[m, n] - g3[m, n] * lapN - (Ric[m, n] - sp.Rational(1, 2) * g3[m, n] * R3) * N)
            assert adj == 0, f"DH^dagger N ({m},{n}) nonzero: {adj}"

    # Minimize the illustrative drift model in Eq. (3.1).
    # delta_t_tot^2 = 1 / (f_c * dE^2) + (rs^2 * sqrt(f_c) * dE)^2
    dt_sq = 1 / (f_c * dE**2) + (rs**2 * sp.sqrt(f_c) * dE) ** 2
    dE_opt = sp.solve(sp.diff(dt_sq, dE), dE)[0]
    dt_min = sp.simplify(sp.sqrt(dt_sq.subs(dE, dE_opt)))
    assert sp.simplify(dE_opt - 1 / (rs * sp.sqrt(f_c))) == 0
    assert sp.simplify(dt_min - sp.sqrt(2) * rs) == 0

    return {
        "schwarzschild_3d_R": str(R3),
        "DH_dagger_N_identically_zero": True,
        "clock_dE_opt": str(dE_opt),
        "clock_dt_min": str(dt_min),
    }


def main():
    res = {
        "reduction_4d_to_2d": check_4d_reduction(),
        "brown_york_ttbar_thermo": check_brown_york_ttbar_and_thermodynamics(),
        "conformal_gauss_and_dressing": check_conformal_gauge_gauss_law_and_dressing(),
        "wedge_first_variation": check_wedge_balance(),
        "static_gauss_law_and_clock": check_4d_static_gauss_law_and_clock_opt(),
    }
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
