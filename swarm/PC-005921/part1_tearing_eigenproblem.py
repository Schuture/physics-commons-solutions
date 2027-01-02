#!/usr/bin/env python3
"""
PC-005921 Part 1: Exact First-Principles Sub-Ion Collisionless Tearing Eigenproblem
with delta-B_parallel Electron Inertia (Unified KREHM-to-EMHD Theory),
Validity Boundaries, Full Ion-FLR Transition, and Hyper-Resistive Comparison.

Governing extended reduced system (Boltzmann ions k_perp rho_i >> 1, isothermal/cold
fluid electrons k_perp rho_e << 1 retaining BOTH parallel A_parallel and perpendicular
delta-B_parallel electron inertia):
  (1 / rho_eff^2) [ d_t (Phi_tilde - alpha_beta d_e^2 nabla_perp^2 Phi_tilde)
                    - alpha_beta d_e^2 {Phi_tilde, nabla_perp^2 Phi_tilde} ]
      + {Psi, nabla_perp^2 Psi} + v_A d_z nabla_perp^2 Psi = 0
  d_t (Psi - d_e^2 nabla_perp^2 Psi) + {Phi_tilde, Psi}
      - c_in d_e^2 {Phi_tilde, nabla_perp^2 Psi} = v_A d_z Phi_tilde

where:
  tau = T_0i / T_0e, beta_i = 8 pi n_0 T_0i / B_0^2, beta_e = beta_i / tau,
  sigma_beta = 1 + (beta_i / 2)(1 + tau^{-1}),
  rho_eff(beta_i, tau) = rho_i / sqrt(beta_i + 2 / (1 + tau^{-1}))
                       = d_i / sqrt(1 + 2 / (beta_i (1 + tau^{-1}))),
  alpha_beta(beta_i, tau) = rho_eff^2 / d_i^2 = (beta_i + beta_e) / (2 + beta_i + beta_e) in [0, 1).

Validity domains of the inner tearing layer (width delta_in = max(Lambda, alpha_beta^(1/4) Lambda^(1/2)) d_e):
  - KREHM limit (alpha_beta = 0, neglecting delta-B_par inertia):
      requires beta_i + beta_e << 2 Lambda^2  AND  beta_e << Lambda^2.
  - Extended compressible EMHD limit (arbitrary alpha_beta in [0, 1), keeping delta-B_par inertia):
      exact for arbitrary beta_i > 0 provided electrons remain cold in the inner layer:
      rho_e << delta_in  <=>  beta_e << max(Lambda^2, alpha_beta^(1/2) Lambda).
      For alpha_beta >> Lambda^2, beta_e << alpha_beta^(1/2) Lambda simultaneously guarantees
      k_par(delta_in) v_{th,e} << gamma (negligible electron Landau damping / thermal streaming).
  - For beta_e >= max(Lambda^2, alpha_beta^(1/2) Lambda) (including beta_i = beta_e ~ 1):
      electron FLR (rho_e >= delta_in) and kinetic parallel electron response enter the inner layer.

Outputs: <results_dir>/part1_results.json
"""

import os
import json
import time
import numpy as np
import numba
import sympy as sp
from scipy.linalg import eig
from scipy.optimize import minimize_scalar, brentq
from scipy.special import ive, gammaln, gamma as sp_gamma
from scipy.integrate import quad


# ---------------------------------------------------------------------------
# 1. SymPy symbolic verification of extended finite-beta dispersion & theorems
# ---------------------------------------------------------------------------
def verify_symbolic_theory():
    w, kp, kz, vA, rhoi, di, de, bi, tau, ab = sp.symbols(
        "omega k_perp k_z v_A rho_i d_i d_e beta_i tau alpha_beta", positive=True
    )
    sigma_b = 1 + bi * (1 + 1 / tau) / 2
    rho_eff_sq = rhoi**2 * (1 + 1 / tau) / (2 * sigma_b)
    rho_eff_sq_closed = rhoi**2 / (bi + 2 / (1 + 1 / tau))
    res_rho = sp.simplify(rho_eff_sq - rho_eff_sq_closed)

    alpha_b_expr = bi * (1 + 1 / tau) / (2 * sigma_b)
    res_alpha = sp.simplify(rho_eff_sq.subs(rhoi, sp.sqrt(bi) * di) / di**2 - alpha_b_expr)

    # Extended linear dispersion relation with delta-B_par electron inertia:
    w2_ext = sp.simplify(
        kz**2 * vA**2 * kp**2 * rho_eff_sq / ((1 + kp**2 * de**2) * (1 + alpha_b_expr * kp**2 * de**2))
    )
    w2_low_beta = sp.simplify(sp.limit(w2_ext, bi, 0))
    w2_high_beta = sp.cancel(sp.limit(w2_ext.subs(rhoi, sp.sqrt(bi) * di), bi, sp.oo))

    # Parabolic-cylinder identity for inner matching integral J(z) = -(pi/sqrt(2)) D_nu'(0)/D_nu(0):
    z = sp.symbols("z", positive=True)
    nu = -(1 + z) / 2
    D0 = 2 ** (nu / 2) * sp.sqrt(sp.pi) / sp.gamma((1 - nu) / 2)
    Dp0 = -(2 ** ((nu + 1) / 2)) * sp.sqrt(sp.pi) / sp.gamma(-nu / 2)
    J_exact = sp.simplify(-(sp.pi / sp.sqrt(2)) * Dp0 / D0)
    J_target = sp.pi * sp.gamma((3 + z) / 4) / sp.gamma((1 + z) / 4)
    res_J = sp.simplify(J_exact - J_target)

    # Numerical check of J(z) against Mehler quadrature at z in {0.1, 0.5, 1.0, 3.0}:
    mehler_errs = []
    for zv in [0.1, 0.5, 1.0, 3.0]:
        I_m, _ = quad(
            lambda s: 0.5
            * np.sqrt(np.pi / 2.0)
            * ((1.0 - s) ** ((zv - 1.0) / 4.0))
            * ((1.0 + s) ** (-(zv + 1.0) / 4.0))
            * (zv / np.sqrt(s) + 2.0 * np.sqrt(s)),
            0.0,
            1.0,
        )
        I_g = float(np.pi * np.exp(gammaln((3.0 + zv) / 4.0) - gammaln((1.0 + zv) / 4.0)))
        mehler_errs.append(abs(I_m - I_g) / I_g)

    # Exact KREHM (alpha_beta = 0) sub-ion sinusoidal cubic Fredholm dispersion:
    Lam, k_s, de_s = sp.symbols("Lambda k d_e", positive=True)
    k2_expr = 8 * de_s / (sp.pi**2 * Lam) - 2 * Lam**2
    g2_expr = sp.expand(k2_expr * Lam**2)
    Lam_max = sp.solve(sp.diff(g2_expr, Lam), Lam)[0]
    k_max = sp.simplify(sp.sqrt(k2_expr.subs(Lam, Lam_max)))
    g_max = sp.simplify(k_max * Lam_max)

    # Exact KREHM / small-mu sub-ion Harris adjoint Fredholm dispersion from Eq. (16)
    # retaining the mu/4 term of I(mu) = (pi/2)*(1 + mu/4 + O(mu^2)), mu = alpha_beta / Lambda^2:
    #   gamma = (2/pi)*d_e * [1 - C_alpha*k^2 - (2/pi^2)*d_e^2/k^4 + ...]
    #   C_alpha = 1 + (pi^2 / 16) * alpha_beta / d_e^2.
    # For alpha_beta = 0 or alpha_beta << d_e^2, C_alpha -> 1; for alpha_beta = d_e^2,
    # mu -> 0 as d_e^(2/3) yet C_alpha = 1 + pi^2/16 changes both peak coefficients at leading order.
    C_a_sym = 1 + sp.pi**2 * ab / (16 * de_s**2)
    delta_h_sym = C_a_sym * k_s**2 + (2 / sp.pi**2) * de_s**2 / k_s**4
    k_max_h_ca = sp.simplify(sp.solve(sp.diff(delta_h_sym, k_s), k_s)[0])
    corr_h_ca = sp.simplify(delta_h_sym.subs(k_s, k_max_h_ca))
    k_max_h = sp.simplify(k_max_h_ca.subs(ab, 0))
    corr_h = sp.simplify(corr_h_ca.subs(ab, 0))
    k_max_h_de2 = sp.simplify(k_max_h_ca.subs(ab, de_s**2))
    corr_h_de2 = sp.simplify(corr_h_ca.subs(ab, de_s**2))
    k_max_h_mid_pref = sp.simplify(sp.limit(k_max_h_ca / (ab ** (-sp.Rational(1, 6)) * de_s ** sp.Rational(2, 3)), ab, sp.oo))
    corr_h_mid_pref = sp.simplify(sp.limit(corr_h_ca / (ab / de_s) ** sp.Rational(2, 3), ab, sp.oo))
    res_h_ca_ab0 = sp.simplify(
        k_max_h - (4 / sp.pi**2) ** sp.Rational(1, 6) * de_s ** sp.Rational(1, 3)
    )

    # Exact EMHD (alpha_beta >> Lambda^2) sub-ion sinusoidal & Harris asymptotics:
    C0 = sp.pi * sp.gamma(sp.Rational(3, 4)) / sp.gamma(sp.Rational(1, 4))
    k2_emhd_s = 4 * de_s / (sp.pi * C0 * ab ** sp.Rational(1, 4) * Lam ** sp.Rational(1, 2)) - 2 * Lam**2
    g2_emhd_s = sp.expand(k2_emhd_s * Lam**2)
    Lam_max_es = sp.solve(sp.diff(g2_emhd_s, Lam), Lam)[0]
    k_max_es = sp.simplify(sp.sqrt(k2_emhd_s.subs(Lam, Lam_max_es)))
    g_max_es = sp.simplify(k_max_es * Lam_max_es)

    # Exact EMHD Harris using exact far-outer decay rate kappa = sqrt(k^2 + Lam^2):
    # C0 * ab^(1/4) * Lam^(1/2) * sqrt(k^2 + Lam^2) = de  (with g = k*Lam, u = Lam/k)
    # => C0 * ab^(1/4) * g^(3/4) * u^(-1/4) * sqrt(1 + u^2) = de
    u = sp.symbols("u", positive=True)
    H_u = u ** (-sp.Rational(1, 4)) * sp.sqrt(1 + u**2)
    u_opt = sp.solve(sp.diff(H_u, u), u)[0]
    H_min = sp.simplify(H_u.subs(u, u_opt))
    g_max_eh = sp.simplify((de_s / (C0 * ab ** sp.Rational(1, 4) * H_min)) ** sp.Rational(4, 3))
    k_max_eh = sp.simplify(sp.sqrt(g_max_eh / u_opt))
    Lam_max_eh = sp.simplify(sp.sqrt(g_max_eh * u_opt))
    large_dp_harris_emhd = sp.simplify((1 / C0) ** sp.Rational(2, 3))

    return {
        "rho_eff_identity_residual": str(res_rho),
        "alpha_beta_identity_residual": str(res_alpha),
        "parabolic_cylinder_J_residual": str(res_J),
        "mehler_vs_gamma_max_rel_err": float(max(mehler_errs)),
        "omega_KAW_ext_sq": str(w2_ext),
        "low_beta_limit": str(w2_low_beta),
        "high_beta_EMHD_limit": str(w2_high_beta),
        "C0_EMHD_inner_constant": float(sp.N(C0, 15)),
        "EMHD_small_Delta_prefactor": float(sp.N(1 / (4 * C0**2), 15)),
        "sin_krehm_exact": {
            "Lambda_max_over_de_1_3": float(sp.N(Lam_max / de_s ** sp.Rational(1, 3), 15)),
            "k_max_over_de_1_3": float(sp.N(k_max / de_s ** sp.Rational(1, 3), 15)),
            "g_max_over_de_2_3": float(sp.N(g_max / de_s ** sp.Rational(2, 3), 15)),
            "large_Delta_g_over_k_de_1_3": float(sp.N((4 / sp.pi**2) ** sp.Rational(1, 3), 15)),
            "k_max_formula": str(k_max),
            "g_max_formula": str(g_max),
        },
        "harris_krehm_exact": {
            "g_max_leading_over_de": float(sp.N(2 / sp.pi, 15)),
            "k_max_over_de_1_3": float(sp.N(k_max_h / de_s ** sp.Rational(1, 3), 15)),
            "Lambda_max_over_de_2_3": float(sp.N((2 / sp.pi) / (k_max_h / de_s ** sp.Rational(1, 3)), 15)),
            "subleading_coeff_de_2_3": float(sp.N(corr_h / de_s ** sp.Rational(2, 3), 15)),
            "k_max_formula_ab0": str(k_max_h),
            "k_max_formula_with_C_alpha": str(k_max_h_ca),
            "delta_formula_with_C_alpha": str(corr_h_ca),
            "C_alpha_at_ab_eq_de2": float(sp.N(1 + sp.pi**2 / 16, 15)),
            "k_max_over_de_1_3_at_ab_eq_de2": float(sp.N(k_max_h_de2 / de_s ** sp.Rational(1, 3), 15)),
            "subleading_coeff_de_2_3_at_ab_eq_de2": float(sp.N(corr_h_de2 / de_s ** sp.Rational(2, 3), 15)),
            "mu_over_de_2_3_at_ab_eq_de2": float(sp.N((k_max_h_de2 / de_s ** sp.Rational(1, 3)) ** 2 / (2 / sp.pi) ** 2, 15)),
            "intermediate_de2_ll_ab_ll_de_k_pref": float(sp.N(k_max_h_mid_pref, 15)),
            "intermediate_de2_ll_ab_ll_de_delta_pref": float(sp.N(corr_h_mid_pref, 15)),
            "harris_c_alpha_ab0_residual": str(res_h_ca_ab0),
        },
        "sin_emhd_exact": {
            "Lambda_max_pref": float(sp.N(Lam_max_es / (ab ** (-sp.Rational(1, 10)) * de_s ** sp.Rational(2, 5)), 15)),
            "k_max_pref": float(sp.N(k_max_es / (ab ** (-sp.Rational(1, 10)) * de_s ** sp.Rational(2, 5)), 15)),
            "g_max_pref": float(sp.N(g_max_es / (ab ** (-sp.Rational(1, 5)) * de_s ** sp.Rational(4, 5)), 15)),
        },
        "harris_emhd_exact": {
            "u_opt": str(u_opt),
            "Lambda_max_pref": float(sp.N(Lam_max_eh / (ab ** (-sp.Rational(1, 6)) * de_s ** sp.Rational(2, 3)), 15)),
            "k_max_pref": float(sp.N(k_max_eh / (ab ** (-sp.Rational(1, 6)) * de_s ** sp.Rational(2, 3)), 15)),
            "g_max_pref": float(sp.N(g_max_eh / (ab ** (-sp.Rational(1, 3)) * de_s ** sp.Rational(4, 3)), 15)),
            "large_Delta_Lam_over_de_2_3": float(sp.N(large_dp_harris_emhd, 15)),
        },
    }


# ---------------------------------------------------------------------------
# 2. Unified Analytical Inner Matching Function I(mu) & Dispersion Solvers
# ---------------------------------------------------------------------------
def I_inner_exact(mu):
    """Exact inner matching integral I(mu) = pi * mu^(1/4) * Gamma((3+z)/4) / Gamma((1+z)/4), z = mu^(-1/2)."""
    if mu <= 1e-12:
        return 0.5 * np.pi
    z = 1.0 / np.sqrt(mu)
    if z > 1e4:
        return 0.5 * np.pi * (1.0 + 0.25 * mu)
    return float(np.pi * (mu**0.25) * np.exp(gammaln((3.0 + z) / 4.0) - gammaln((1.0 + z) / 4.0)))


def solve_unified_asym(k, de, alpha_beta=0.0, profile="sin"):
    """
    Solve the unified closed-form matched-asymptotic dispersion relation:
      Sinusoidal: I(alpha_beta / Lam^2) * [(pi/2)*Lam^3 + (pi/4)*k^2*Lam] = de
      Harris:     I(alpha_beta / Lam^2) * Lam * sqrt(k^2 + Lam^2) / (1 - k^2 - Lam^2) = de
                  (exact outer decay kappa = sqrt(k^2 + Lam^2) from 1/tanh^2 x = 1 + 1/sinh^2 x)
    Returns gamma = k * Lambda.
    """
    if profile == "sin":
        def resid(Lam):
            return I_inner_exact(alpha_beta / (Lam * Lam)) * (0.5 * np.pi * Lam**3 + 0.25 * np.pi * (k**2) * Lam) - de
        Lam = brentq(resid, 1e-13, 20.0)
    elif profile == "harris":
        Lam_hi = np.sqrt(max(1.0 - k**2, 1e-12)) * 0.99999
        def resid(Lam):
            kap2 = k * k + Lam * Lam
            return I_inner_exact(alpha_beta / (Lam * Lam)) * Lam * np.sqrt(kap2) / (1.0 - kap2) - de
        Lam = brentq(resid, 1e-13, Lam_hi)
    else:
        raise ValueError(profile)
    return float(k * Lam)


def find_peak_unified_asym(de, alpha_beta=0.0, profile="sin"):
    k_lo = max(1e-4, 0.02 * (de ** (2.0 / 3.0)))
    res = minimize_scalar(
        lambda lk: -solve_unified_asym(np.exp(lk), de, alpha_beta=alpha_beta, profile=profile),
        bounds=(np.log(k_lo), np.log(0.96)),
        method="bounded",
        options={"xatol": 1e-6},
    )
    km = float(np.exp(res.x))
    gm = float(-res.fun)
    return {"k_max": km, "g_max": gm, "Lambda_max": gm / km}


# ---------------------------------------------------------------------------
# 3. Method A: Sinh-mapped Chebyshev Collocation (1-Field & 2-Field with alpha_beta)
# ---------------------------------------------------------------------------
def cheb_diff(N):
    j = np.arange(N + 1)
    x = np.cos(np.pi * j / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c *= (-1.0) ** j
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D -= np.diag(np.sum(D, axis=1))
    return x, D


def solve_subion_cheb(
    k,
    de,
    profile="harris",
    alpha_beta=0.0,
    N=160,
    Lx=18.0,
    tau=1.0,
    eq_inertia=False,
    c_in=None,
    delta_override=None,
):
    """
    Solve the exact 2-field sub-ion collisionless tearing eigenproblem:
      gamma * (1 - alpha_beta * de^2 * L) phi = k * [f(x) * L psi - f''(x) * psi]
      gamma * (1 - de^2 * L) psi              = k * f_eff(x) * phi
    where L = d_x^2 - k^2 and f_eff = f - c_in * de^2 * f'' (if eq_inertia=True),
    in normalized sub-ion units (lambda = 1, v_{A,lambda} * rho_eff / lambda^2 = 1).
    Reduces identically to the 1-field problem when alpha_beta = 0.
    """
    L_dom = 0.5 * np.pi if profile == "sin" else max(Lx, 16.0 / max(k, 1e-4))
    if delta_override is not None:
        delta = delta_override
    else:
        if alpha_beta == 0.0:
            if profile == "harris":
                delta = float(np.clip(0.5 * de * min(2.0 * de / max(k, 1e-5), 1.0), 1e-7, 0.25))
            else:
                delta = float(np.clip(0.5 * de, 1e-7, 0.25))
        else:
            if profile == "harris":
                Lam_est = min(0.25 * (de**2) / max((alpha_beta**0.5) * (k**2), 1e-12), 0.7 * (de ** (2.0 / 3.0)))
            else:
                Lam_est = 0.5 * (alpha_beta ** (-0.1)) * (de**0.4)
            delta_in = max(Lam_est * de, (alpha_beta**0.25) * np.sqrt(max(Lam_est, 1e-10)) * de)
            delta = float(np.clip(0.5 * delta_in, 1e-7, 0.25))

    alpha = np.arcsinh(L_dom / delta)
    xi, D_xi = cheb_diff(N)
    s = 0.5 * (1.0 - xi)
    D_s = -2.0 * D_xi
    D_ss = D_s @ D_s

    x = delta * np.sinh(alpha * s)
    dx_ds = delta * alpha * np.cosh(alpha * s)
    d2x_ds2 = delta * (alpha**2) * np.sinh(alpha * s)
    inv1 = 1.0 / dx_ds
    D1 = inv1[:, None] * D_s
    D2 = (inv1**2)[:, None] * D_ss - (d2x_ds2 * inv1**3)[:, None] * D_s

    if profile == "harris":
        f = np.tanh(x)
        sech = np.where(x > 300.0, 0.0, 1.0 / np.cosh(np.minimum(x, 300.0)))
        f2 = -2.0 * f * (sech**2)
        if k * L_dom >= 15.0:
            # Far outer decay exp(-sqrt(k^2+Lam^2)*L_dom) <= exp(-15) < 3e-7: Dirichlet is exact for any Lam/k
            M_psi = np.array([[D1[0, 0], D1[0, N]], [0.0, 1.0]])
            M_phi = np.array([[1.0, 0.0], [0.0, 1.0]])
            rN_psi = np.zeros(N - 1)
            rN_phi = np.zeros(N - 1)
        else:
            M_psi = np.array([[D1[0, 0], D1[0, N]], [D1[N, 0], D1[N, N] + k]])
            M_phi = np.array([[1.0, 0.0], [D1[N, 0], D1[N, N] + k]])
            rN_psi = D1[N, 1:N]
            rN_phi = D1[N, 1:N]
    elif profile == "sin":
        f = np.sin(x)
        f2 = -np.sin(x)
        M_psi = np.array([[D1[0, 0], D1[0, N]], [D1[N, 0], D1[N, N]]])
        M_phi = np.array([[1.0, 0.0], [D1[N, 0], D1[N, N]]])
        rN_psi = D1[N, 1:N]
        rN_phi = D1[N, 1:N]
    else:
        raise ValueError(f"Unknown profile {profile}")

    def build_P(M_bc, r0, rN):
        R_bc = -np.vstack([r0, rN])
        C_bc = np.linalg.solve(M_bc, R_bc)
        P = np.zeros((N + 1, N - 1))
        P[0, :] = C_bc[0, :]
        P[1:N, :] = np.eye(N - 1)
        P[N, :] = C_bc[1, :]
        return P

    P_psi = build_P(M_psi, D1[0, 1:N], rN_psi)
    L_lap = D2 - (k**2) * np.eye(N + 1)

    if eq_inertia:
        cin = (1.0 / (1.0 + 1.0 / tau)) if c_in is None else float(c_in)
        f_eff = f - cin * (de**2) * f2
    else:
        f_eff = f

    B_psi = (np.eye(N + 1) - (de**2) * L_lap)[1:N, :] @ P_psi
    if alpha_beta == 0.0:
        A_rhs = ((k**2) * (f_eff[:, None]) * (f[:, None] * L_lap - np.diag(f2)))[1:N, :] @ P_psi
        P_phi = None
        B_phi = None
        A_phi_psi = None
    else:
        P_phi = build_P(M_phi, np.zeros(N - 1), rN_phi)
        B_phi = (np.eye(N + 1) - alpha_beta * (de**2) * L_lap)[1:N, :] @ P_phi
        A_phi_psi = (k * (f[:, None] * L_lap - np.diag(f2)))[1:N, :] @ P_psi
        A_psi_phi = np.diag(k * f_eff)[1:N, :] @ P_phi
        A_rhs = A_psi_phi @ np.linalg.solve(B_phi, A_phi_psi)

    vals, vecs = eig(A_rhs, B_psi)
    best_g = 0.0
    best_tail = 1.0
    best_psi0 = 0.0
    best_x_peak_phi = 0.0
    for idx in range(len(vals)):
        v = vals[idx]
        if np.isfinite(v) and v.real > 0 and abs(v.imag) < 1e-6 * max(v.real, 1e-12):
            psi_i = vecs[:, idx].real
            psi_full = P_psi @ psi_i
            mx = np.max(np.abs(psi_full))
            if mx < 1e-14:
                continue
            psi_norm = psi_full / mx
            a_cheb = np.fft.rfft(np.concatenate([psi_norm, psi_norm[-2:0:-1]])).real / N
            tail = float(np.max(np.abs(a_cheb[-N // 6 :])) / max(np.max(np.abs(a_cheb[: N // 6])), 1e-30))
            if tail < 1e-3:
                g = float(np.sqrt(v.real))
                if g > best_g:
                    best_g = g
                    best_tail = tail
                    best_psi0 = float(abs(psi_norm[0]))
                    # Reconstruct |phi(x)| and locate its inner-layer peak x_peak(|phi|)
                    if alpha_beta == 0.0:
                        phi_full = (k / g) * (f * (L_lap @ psi_full) - f2 * psi_full)
                    else:
                        phi_i = np.linalg.solve(B_phi, A_phi_psi @ psi_i) / g
                        phi_full = P_phi @ phi_i
                    abs_phi = np.abs(phi_full)
                    m_in = x < 0.5
                    i_pk = int(np.argmax(abs_phi[m_in]))
                    dphi = D1 @ abs_phi
                    if 0 < i_pk < N - 1:
                        i0 = i_pk if dphi[i_pk] * dphi[i_pk + 1] <= 0 else i_pk - 1
                        denom = dphi[i0 + 1] - dphi[i0]
                        if abs(denom) > 1e-30:
                            best_x_peak_phi = float(x[i0] - dphi[i0] * (x[i0 + 1] - x[i0]) / denom)
                        else:
                            best_x_peak_phi = float(x[i_pk])
                    else:
                        best_x_peak_phi = float(x[i_pk])
    return best_g, best_tail, best_psi0, best_x_peak_phi


# ---------------------------------------------------------------------------
# 4. Method B: Exact O(M) Fourier-Galerkin Tridiagonal Sturm Solver
#    Supports exact Gamma_0/Gamma_1 ion-FLR, finite beta_i, delta-B_par
#    electron inertia (alpha_beta), electron inertia d_e, and hyper-resistivity!
# ---------------------------------------------------------------------------
@numba.njit
def _has_neg_eig_tridiag(diag, off):
    d = diag[0]
    if d <= 0.0:
        return True
    for i in range(1, len(diag)):
        d = diag[i] - (off[i - 1] * off[i - 1]) / d
        if d <= 0.0:
            return True
    return False


def gamma0_and_i01(b):
    omG0 = np.empty_like(b, dtype=float)
    I01 = np.empty_like(b, dtype=float)
    m_small = b < 1e-5
    m_big = b > 1e4
    m_mid = (~m_small) & (~m_big)
    bs = b[m_small]
    omG0[m_small] = bs * (1.0 - 0.75 * bs + (5.0 / 12.0) * bs**2)
    I01[m_small] = 1.0 - 1.5 * bs + 1.25 * (bs**2)
    bm = b[m_mid]
    g0m = ive(0, bm)
    g1m = ive(1, bm)
    omG0[m_mid] = 1.0 - g0m
    I01[m_mid] = g0m - g1m
    bb = b[m_big]
    omG0[m_big] = 1.0 - (1.0 / np.sqrt(2.0 * np.pi * bb)) * (1.0 + 1.0 / (8.0 * bb))
    I01[m_big] = 1.0 / (2.0 * bb * np.sqrt(2.0 * np.pi * bb))
    return omG0, I01


def w_flr_gk_exact(b, rhoi, tau=1.0, beta_i=0.0, pade=False):
    if pade:
        omG0 = b / (1.0 + b)
        I01 = 1.0 / ((1.0 + 0.75 * b) ** 2)
    else:
        omG0, I01 = gamma0_and_i01(b)
    if beta_i == 0.0:
        return (0.5 * rhoi**2) * (1.0 / omG0 + 1.0 / tau)
    r_B = (0.5 * beta_i * ((1.0 - I01) + omG0 / tau)) / (1.0 + 0.5 * beta_i * (2.0 + 1.0 / tau) * I01)
    N_e = omG0 - I01 * r_B
    N_tot = omG0 + (1.0 - I01) * r_B
    return (0.5 * rhoi**2) * (1.0 + N_e / tau) / N_tot


def solve_sin_tridiag_general(
    k,
    de=0.0,
    nu_H=0.0,
    alpha_H=1,
    rhoi=1e4,
    tau=1.0,
    beta_i=0.0,
    alpha_beta=None,
    include_dbpar_inertia=True,
    M=16384,
    pade=False,
    subion_units=False,
):
    """
    Exact O(M) Sturm-bisection solver for periodic sinusoidal sheet f(x)=sin(x).
    - In the sub-ion limit (rhoi >= 1e3):
        if alpha_beta is specified directly, uses W = rho_eff^2 / (1 + alpha_beta * de^2 * k_perp^2);
        else computes alpha_beta = beta_i*(1+1/tau) / (2 + beta_i*(1+1/tau)) if include_dbpar_inertia else 0.
    - At finite rho_i (full ion-FLR):
        uses exact fluid-ion GK W_FLR(b_i) and, when include_dbpar_inertia=True and beta_i > 0,
        restores perpendicular electron inertia 1/W_tot = 1/W_FLR + (d_e^2/d_i^2) k_perp^2.
    """
    m_ev = 2.0 * np.arange(M, dtype=np.float64)
    m_od = 2.0 * np.arange(M, dtype=np.float64) + 1.0
    kp2_ev = m_ev**2 + k**2
    kp2_od = m_od**2 + k**2

    if rhoi >= 1e3:
        rho_eff_sq = (rhoi**2) / (beta_i + 2.0 / (1.0 + 1.0 / tau))
        if alpha_beta is not None:
            ab = float(alpha_beta)
        elif include_dbpar_inertia and beta_i > 0.0:
            btot = beta_i * (1.0 + 1.0 / tau)
            ab = btot / (2.0 + btot)
        else:
            ab = 0.0
        W = rho_eff_sq / (1.0 + ab * (de**2) * kp2_od)
    else:
        b_od = 0.5 * kp2_od * (rhoi**2)
        W_flr = w_flr_gk_exact(b_od, rhoi, tau=tau, beta_i=beta_i, pade=pade)
        if include_dbpar_inertia and beta_i > 0.0 and de > 0.0:
            di_sq = (rhoi**2) / beta_i
            W = 1.0 / (1.0 / W_flr + ((de**2) / di_sq) * kp2_od)
        else:
            W = W_flr

    K_diag = np.empty(M, dtype=np.float64)
    K_diag[0] = 0.5 * W[0]
    K_diag[1:] = 0.25 * (W[:-1] + W[1:])
    K_off = np.empty(M - 1, dtype=np.float64)
    K_off[0] = -W[0] / (2.0 * np.sqrt(2.0))
    K_off[1:] = -0.25 * W[1:-1]

    D_psi = 1.0 - k**2 - m_ev**2
    k2_Kdiag = (k * k) * K_diag
    k2_Koff = (k * k) * K_off

    inertia_fac = 1.0 + (de**2) * kp2_ev
    if nu_H > 0.0:
        diss_fac = nu_H * (kp2_ev**alpha_H)
        rho_eff = rhoi / np.sqrt(beta_i + 2.0 / (1.0 + 1.0 / tau))
        if subion_units:
            diss_fac = diss_fac * rho_eff
    else:
        diss_fac = None

    def check_gamma(g):
        if diss_fac is None:
            lhs = (g * g) * inertia_fac
        else:
            lhs = (g * g) * inertia_fac + g * diss_fac
        diag = k2_Kdiag - lhs / D_psi
        return _has_neg_eig_tridiag(diag, k2_Koff)

    g_lo = 0.0
    rhs0 = k2_Kdiag[0] * (1.0 - k**2)
    g_hi = max(np.sqrt(rhs0 / inertia_fac[0]), 1e-12) * 1.1
    while not check_gamma(g_hi):
        g_hi *= 2.0
    for _ in range(62):
        mid = 0.5 * (g_lo + g_hi)
        if check_gamma(mid):
            g_hi = mid
        else:
            g_lo = mid
    g_out = 0.5 * (g_lo + g_hi)
    if subion_units:
        rho_eff = rhoi / np.sqrt(beta_i + 2.0 / (1.0 + 1.0 / tau))
        return g_out / rho_eff
    return g_out


def find_peak_cheb(de, profile="harris", alpha_beta=0.0, N=160, Lx=18.0, tau=1.0, eq_inertia=False, c_in=None):
    k_lo = max(0.03 * (de ** (2.0 / 3.0 if alpha_beta > 0 else 1.0 / 3.0)), 1e-4)
    k_hi = 0.96
    N_opt = N if de <= 0.0005 else min(N, 144)
    res = minimize_scalar(
        lambda lk: -solve_subion_cheb(
            np.exp(lk), de, profile=profile, alpha_beta=alpha_beta, N=N_opt,
            Lx=Lx, tau=tau, eq_inertia=eq_inertia, c_in=c_in,
        )[0],
        bounds=(np.log(k_lo), np.log(k_hi)),
        method="bounded",
        options={"xatol": 1e-5},
    )
    km = float(np.exp(res.x))
    gm, tail, psi0, x_pk_phi = solve_subion_cheb(
        km, de, profile=profile, alpha_beta=alpha_beta, N=N, Lx=Lx, tau=tau, eq_inertia=eq_inertia, c_in=c_in
    )
    return {
        "de": de, "alpha_beta": alpha_beta, "k_max": km, "g_max": gm,
        "cheb_tail": tail, "psi0_norm": psi0, "x_peak_phi": x_pk_phi,
    }


def find_peak_tridiag(
    de=0.0, nu_H=0.0, alpha_H=1, rhoi=1e4, tau=1.0, beta_i=0.0,
    alpha_beta=None, include_dbpar_inertia=True, M=32768, pade=False, subion_units=False,
):
    res = minimize_scalar(
        lambda lk: -solve_sin_tridiag_general(
            np.exp(lk), de=de, nu_H=nu_H, alpha_H=alpha_H, rhoi=rhoi, tau=tau, beta_i=beta_i,
            alpha_beta=alpha_beta, include_dbpar_inertia=include_dbpar_inertia,
            M=M, pade=pade, subion_units=subion_units,
        ),
        bounds=(np.log(0.005), np.log(0.96)),
        method="bounded",
        options={"xatol": 1e-5},
    )
    km = float(np.exp(res.x))
    gm = float(
        solve_sin_tridiag_general(
            km, de=de, nu_H=nu_H, alpha_H=alpha_H, rhoi=rhoi, tau=tau, beta_i=beta_i,
            alpha_beta=alpha_beta, include_dbpar_inertia=include_dbpar_inertia,
            M=M, pade=pade, subion_units=subion_units,
        )
    )
    return {"k_max": km, "g_max": gm}


# ---------------------------------------------------------------------------
# 5. Main computation driver
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    out_dir = os.environ.get(
        "PC005921_RESULTS_DIR",
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"),
    )
    os.makedirs(out_dir, exist_ok=True)
    results = {}

    print("[1/7] Symbolic verification of extended compressible EMHD dispersion & unified Fredholm theorems...")
    results["symbolic_verification"] = verify_symbolic_theory()
    sv = results["symbolic_verification"]
    sin_kr = sv["sin_krehm_exact"]
    har_kr = sv["harris_krehm_exact"]
    sin_em = sv["sin_emhd_exact"]
    har_em = sv["harris_emhd_exact"]
    print(f"      Residuals: rho_eff={sv['rho_eff_identity_residual']}, alpha_beta={sv['alpha_beta_identity_residual']}, J(z)={sv['parabolic_cylinder_J_residual']} (Mehler err={sv['mehler_vs_gamma_max_rel_err']:.2e})")
    print(f"      KREHM Sin: g_max/de^(2/3)={sin_kr['g_max_over_de_2_3']:.6f}, k_max/de^(1/3)={sin_kr['k_max_over_de_1_3']:.6f}")
    print(f"      EMHD  Sin: g_max/(ab^(-1/5) de^(4/5))={sin_em['g_max_pref']:.6f}, k_max/(ab^(-1/10) de^(2/5))={sin_em['k_max_pref']:.6f}")
    print(f"      EMHD  Har: g_max/(ab^(-1/3) de^(4/3))={har_em['g_max_pref']:.6f}, k_max/(ab^(-1/6) de^(2/3))={har_em['k_max_pref']:.6f}")

    # Warm up Numba
    _ = solve_sin_tridiag_general(0.2, de=0.01, rhoi=1e4, alpha_beta=0.0, M=512, subion_units=True)

    print("[2/7] 5-level convergence, cross-method validation (KREHM & EMHD), and reviewer beta_i=beta_e=1 check...")
    conv = {
        "cheb_harris_krehm_de001": [],
        "cheb_harris_Lx": [],
        "cheb_sin_krehm_de001": [],
        "cheb_harris_emhd_de001": [],
        "cheb_sin_emhd_de001": [],
        "cross_method_sin_krehm_k02_de001": [],
        "cross_method_sin_emhd_ab05_k02_de001": [],
        "cross_method_sin_emhd_ab10_k02_de001": [],
    }
    for N in [64, 96, 128, 192, 256]:
        g_h, t_h, _, _ = solve_subion_cheb(0.2, 0.01, "harris", alpha_beta=0.0, N=N, Lx=18.0)
        g_s, t_s, _, _ = solve_subion_cheb(0.2, 0.01, "sin", alpha_beta=0.0, N=N)
        g_he, t_he, _, _ = solve_subion_cheb(0.05, 0.01, "harris", alpha_beta=1.0, N=N, Lx=18.0)
        g_se, t_se, _, _ = solve_subion_cheb(0.15, 0.01, "sin", alpha_beta=1.0, N=N)
        conv["cheb_harris_krehm_de001"].append({"N": N, "gamma": g_h, "tail": t_h})
        conv["cheb_sin_krehm_de001"].append({"N": N, "gamma": g_s, "tail": t_s})
        conv["cheb_harris_emhd_de001"].append({"N": N, "gamma": g_he, "tail": t_he})
        conv["cheb_sin_emhd_de001"].append({"N": N, "gamma": g_se, "tail": t_se})
    for Lx in [10.0, 14.0, 18.0, 24.0, 32.0]:
        g_h, t_h, _, _ = solve_subion_cheb(0.2, 0.01, "harris", alpha_beta=0.0, N=160, Lx=Lx)
        conv["cheb_harris_Lx"].append({"Lx": Lx, "gamma": g_h, "tail": t_h})

    for ab, key in [
        (0.0, "cross_method_sin_krehm_k02_de001"),
        (0.5, "cross_method_sin_emhd_ab05_k02_de001"),
        (1.0, "cross_method_sin_emhd_ab10_k02_de001"),
    ]:
        g_c, t_c, _, _ = solve_subion_cheb(0.2, 0.001, "sin", alpha_beta=ab, N=192)
        conv[key].append({"method": "cheb_N192", "alpha_beta": ab, "gamma": g_c, "tail": t_c})
        for M in [16384, 65536, 131072, 262144, 524288]:
            g_f = solve_sin_tridiag_general(0.2, de=0.001, rhoi=1e4, alpha_beta=ab, M=M, subion_units=True)
            conv[key].append({
                "method": f"fourier_M{M}", "M": M, "gamma": g_f,
                "rel_diff_vs_cheb": abs(g_f - g_c) / g_c,
            })

    # Small-Delta' analytical benchmarks (KREHM: 1/pi; EMHD: 1/(4*C0^2) = Gamma(1/4)^4/(8*pi^4))
    small_dp_krehm, small_dp_emhd = [], []
    C0_val = sv["C0_EMHD_inner_constant"]
    emhd_pref = sv["EMHD_small_Delta_prefactor"]
    for de in [0.05, 0.01, 0.002, 0.0005]:
        k_b = 0.5
        Dp = 2.0 * (1.0 / k_b - k_b)
        g_b, t_b, _, _ = solve_subion_cheb(k_b, de, "harris", alpha_beta=0.0, N=160, Lx=18.0)
        ratio = g_b / (k_b * de * Dp)
        small_dp_krehm.append({
            "de": de, "gamma": g_b, "gamma_over_k_de_Dp": ratio,
            "exact_1_over_pi": float(1.0 / np.pi),
            "rel_err_vs_asymptotic": abs(ratio - 1.0 / np.pi) * np.pi,
            "tail": t_b,
        })
    for de in [0.03, 0.01, 0.003, 0.001]:
        k_b = 0.5
        Dp = 2.0 * (1.0 / k_b - k_b)
        g_b, t_b, _, _ = solve_subion_cheb(k_b, de, "harris", alpha_beta=1.0, N=160, Lx=18.0)
        ratio = g_b / (k_b * (de**2) * (Dp**2))
        small_dp_emhd.append({
            "de": de, "gamma": g_b, "gamma_over_k_de2_Dp2": ratio,
            "exact_1_over_4C0sq": emhd_pref,
            "rel_err_vs_asymptotic": abs(ratio - emhd_pref) / emhd_pref,
            "tail": t_b,
        })
    # Large-Delta' EMHD Harris branch check (k << k_max): Lam = g/k -> (de / C0)^(2/3)
    large_dp_harris_emhd = []
    pred_lam_ldp = (0.001 / C0_val) ** (2.0 / 3.0)
    for k_ldp in [0.003, 0.001, 0.0003]:
        g_l, t_l, _, _ = solve_subion_cheb(k_ldp, 0.001, "harris", alpha_beta=1.0, N=180, Lx=24.0)
        large_dp_harris_emhd.append({
            "k": k_ldp, "de": 0.001, "gamma": g_l, "Lambda_g_over_k": g_l / k_ldp,
            "exact_de_over_C0_2_3": pred_lam_ldp,
            "ratio_to_asymptotic": (g_l / k_ldp) / pred_lam_ldp,
            "tail": t_l,
        })
    # Global 3-decade dispersion curve verification at de = 0.001 (KREHM Harris, EMHD Harris, EMHD Sin exact-outer)
    global_curves = {"krehm_harris_de001": [], "emhd_harris_de001": [], "emhd_sin_de001": []}
    for k_g in [0.001, 0.003, 0.01, 0.03, 0.089, 0.2, 0.5, 0.8]:
        g_ex, t_ex, _, _ = solve_subion_cheb(k_g, 0.001, "harris", alpha_beta=0.0, N=180, Lx=24.0)
        g_u = solve_unified_asym(k_g, 0.001, alpha_beta=0.0, profile="harris")
        global_curves["krehm_harris_de001"].append({
            "k": k_g, "gamma_exact": g_ex, "gamma_unified": g_u,
            "rel_err": abs(g_u - g_ex) / g_ex, "tail": t_ex,
        })
    for k_g in [0.001, 0.003, 0.0105, 0.03, 0.1, 0.3, 0.5, 0.8]:
        g_ex, t_ex, _, _ = solve_subion_cheb(k_g, 0.001, "harris", alpha_beta=1.0, N=180, Lx=24.0)
        g_u = solve_unified_asym(k_g, 0.001, alpha_beta=1.0, profile="harris")
        global_curves["emhd_harris_de001"].append({
            "k": k_g, "gamma_exact": g_ex, "gamma_unified": g_u,
            "rel_err": abs(g_u - g_ex) / g_ex, "tail": t_ex,
        })
    for k_g in [0.005, 0.02, 0.0629, 0.15, 0.3, 0.5, 0.8]:
        g_ex, t_ex, _, _ = solve_subion_cheb(k_g, 0.001, "sin", alpha_beta=1.0, N=180)
        ks_g = np.sqrt(1.0 - k_g * k_g)
        inv_dp_g = 1.0 / (ks_g * np.tan(0.5 * np.pi * ks_g))
        Lam_g = brentq(
            lambda L: I_inner_exact(1.0 / (L * L)) * (0.5 * np.pi * (L**3) + inv_dp_g * L) - 0.001,
            1e-13, 20.0,
        )
        g_u = float(k_g * Lam_g)
        global_curves["emhd_sin_de001"].append({
            "k": k_g, "gamma_exact": g_ex, "gamma_unified_exact_outer": g_u,
            "rel_err": abs(g_u - g_ex) / g_ex, "tail": t_ex,
        })
    conv["global_3decade_dispersion_curves"] = global_curves
    conv["harris_small_Delta_prime_krehm"] = small_dp_krehm
    conv["harris_small_Delta_prime_emhd"] = small_dp_emhd
    conv["harris_large_Delta_prime_emhd"] = large_dp_harris_emhd

    # Reviewer exact diagnostic check: beta_i = beta_e = 1 (tau=1 => alpha_beta=0.5), d_e/lambda = 0.01
    pk_ab0 = find_peak_tridiag(de=0.01, rhoi=1e4, alpha_beta=0.0, M=65536, subion_units=True)
    pk_ab05 = find_peak_tridiag(de=0.01, rhoi=1e4, alpha_beta=0.5, M=65536, subion_units=True)
    k_asym_ab0 = sin_kr["k_max_over_de_1_3"] * (0.01 ** (1.0 / 3.0))
    g_ab0_at_kasym = solve_sin_tridiag_general(k_asym_ab0, de=0.01, rhoi=1e4, alpha_beta=0.0, M=65536, subion_units=True)
    g_ab05_at_kasym = solve_sin_tridiag_general(k_asym_ab0, de=0.01, rhoi=1e4, alpha_beta=0.5, M=65536, subion_units=True)
    g_ab05_at_knum = solve_sin_tridiag_general(pk_ab0["k_max"], de=0.01, rhoi=1e4, alpha_beta=0.5, M=65536, subion_units=True)
    _, _, _, x_pk_ab05 = solve_subion_cheb(pk_ab05["k_max"], 0.01, "sin", alpha_beta=0.5, N=180)
    conv["reviewer_beta1_de001_check"] = {
        "beta_i": 1.0, "beta_e": 1.0, "alpha_beta": 0.5, "de_over_lam": 0.01,
        "at_asym_kmax": {
            "k": float(k_asym_ab0), "g_ab0": float(g_ab0_at_kasym), "g_ab05": float(g_ab05_at_kasym),
            "ratio": float(g_ab05_at_kasym / g_ab0_at_kasym),
        },
        "at_num_kmax_ab0": {
            "k": float(pk_ab0["k_max"]), "g_ab0": float(pk_ab0["g_max"]), "g_ab05": float(g_ab05_at_knum),
            "ratio": float(g_ab05_at_knum / pk_ab0["g_max"]),
        },
        "reoptimized_peak_ab05": {
            "k_max": float(pk_ab05["k_max"]), "g_max": float(pk_ab05["g_max"]),
            "ratio_vs_ab0_peak": float(pk_ab05["g_max"] / pk_ab0["g_max"]),
            "Lambda_max": float(pk_ab05["g_max"] / pk_ab05["k_max"]),
            "beta_e_validity_limit_ab_half_Lam": float(np.sqrt(0.5) * pk_ab05["g_max"] / pk_ab05["k_max"]),
            "x_peak_phi_over_de": float(x_pk_ab05 / 0.01),
            "rho_e_over_x_peak_phi_at_beta_e_1": float(0.01 / x_pk_ab05),
        },
    }
    results["convergence_and_validation"] = conv
    print(f"      Cross-method rel diff (Cheb vs M=524k): KREHM={conv['cross_method_sin_krehm_k02_de001'][-1]['rel_diff_vs_cheb']:.2e}, ab=0.5={conv['cross_method_sin_emhd_ab05_k02_de001'][-1]['rel_diff_vs_cheb']:.2e}, ab=1.0={conv['cross_method_sin_emhd_ab10_k02_de001'][-1]['rel_diff_vs_cheb']:.2e}")
    rb = conv["reviewer_beta1_de001_check"]
    print(f"      Reviewer check (beta=1, ab=0.5, de=0.01): ratio={rb['at_asym_kmax']['ratio']:.4f} (at k_asym={rb['at_asym_kmax']['k']:.4f}), {rb['at_num_kmax_ab0']['ratio']:.4f} (at k_num={rb['at_num_kmax_ab0']['k']:.4f}), peak ratio={rb['reoptimized_peak_ab05']['ratio_vs_ab0_peak']:.4f} (at k_max={rb['reoptimized_peak_ab05']['k_max']:.4f})")

    print("[3/7] Asymptotic sweeps: KREHM (ab=0), EMHD (ab=1), and unified crossover across alpha_beta...")
    de_list = [0.3, 0.15, 0.1, 0.05, 0.03, 0.01, 0.003, 0.001, 0.0003]
    harris_krehm, sin_krehm = [], []
    for de in de_list:
        pk_h = find_peak_cheb(de, "harris", alpha_beta=0.0, N=160, Lx=18.0, eq_inertia=False)
        pk_h_eq = find_peak_cheb(de, "harris", alpha_beta=0.0, N=160, Lx=18.0, tau=1.0, eq_inertia=True)
        pk_h["g_max_over_de"] = pk_h["g_max"] / de
        pk_h["k_max_over_de_1_3"] = pk_h["k_max"] / (de ** (1.0 / 3.0))
        pk_h["fredholm_pred_g_over_de"] = (2.0 / np.pi) * (1.0 - har_kr["subleading_coeff_de_2_3"] * (de ** (2.0 / 3.0)))
        pk_h["g_max_with_eq_inertia_tau1"] = pk_h_eq["g_max"]
        pk_h["eq_inertia_rel_shift"] = (pk_h_eq["g_max"] - pk_h["g_max"]) / pk_h["g_max"]
        harris_krehm.append(pk_h)

        pk_s = find_peak_cheb(de, "sin", alpha_beta=0.0, N=160, eq_inertia=False)
        pk_s_eq = find_peak_cheb(de, "sin", alpha_beta=0.0, N=160, tau=1.0, eq_inertia=True)
        pk_s["g_max_over_de_2_3"] = pk_s["g_max"] / (de ** (2.0 / 3.0))
        pk_s["k_max_over_de_1_3"] = pk_s["k_max"] / (de ** (1.0 / 3.0))
        pk_s["g_max_with_eq_inertia_tau1"] = pk_s_eq["g_max"]
        pk_s["eq_inertia_rel_shift"] = (pk_s_eq["g_max"] - pk_s["g_max"]) / pk_s["g_max"]
        sin_krehm.append(pk_s)

    # Pure EMHD (alpha_beta = 1.0) sweeps down to de=1e-4 for BOTH Sinusoidal and Harris!
    sin_emhd, harris_emhd = [], []
    for de in [0.3, 0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001]:
        M_u = 524288 if de <= 0.0003 else (131072 if de <= 0.003 else 32768)
        pk_se = find_peak_tridiag(de=de, rhoi=1e4, alpha_beta=1.0, M=M_u, subion_units=True)
        g_eq, t_eq, _, x_pk = solve_subion_cheb(pk_se["k_max"], de, "sin", alpha_beta=1.0, N=160, eq_inertia=True, c_in=1.0)
        g_no, _, _, _ = solve_subion_cheb(pk_se["k_max"], de, "sin", alpha_beta=1.0, N=160, eq_inertia=False)
        sin_emhd.append({
            "de": de, "k_max": pk_se["k_max"], "g_max": pk_se["g_max"],
            "g_max_over_de_4_5": pk_se["g_max"] / (de**0.8),
            "k_max_over_de_2_5": pk_se["k_max"] / (de**0.4),
            "x_peak_phi_over_de": x_pk / de,
            "eq_inertia_cin1_rel_shift": (g_eq - g_no) / g_no,
            "cheb_tail": t_eq,
        })
    for de in [0.3, 0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001]:
        N_use = 180 if de <= 0.0003 else 160
        pk_he = find_peak_cheb(de, "harris", alpha_beta=1.0, N=N_use, Lx=20.0, eq_inertia=False)
        g_eq, _, _, _ = solve_subion_cheb(pk_he["k_max"], de, "harris", alpha_beta=1.0, N=N_use, Lx=20.0, eq_inertia=True, c_in=1.0)
        pk_he["g_max_over_de_4_3"] = pk_he["g_max"] / (de ** (4.0 / 3.0))
        pk_he["k_max_over_de_2_3"] = pk_he["k_max"] / (de ** (2.0 / 3.0))
        pk_he["x_peak_phi_over_de"] = pk_he["x_peak_phi"] / de
        pk_he["eq_inertia_cin1_rel_shift"] = (g_eq - pk_he["g_max"]) / pk_he["g_max"]
        harris_emhd.append(pk_he)

    # Exact canonical EMHD inner eigenfunction peak c_peak = argmax |g(y)| where -g'' + y^2 g = y:
    xi_c, D_c = cheb_diff(180)
    y_g = 6.0 * (1.0 - xi_c)
    D1_g = (-1.0 / 6.0) * D_c
    D2_g = D1_g @ D1_g
    g_em_in = np.zeros(181)
    g_em_in[-1] = 1.0 / 12.0
    g_em_in[1:-1] = np.linalg.solve(-D2_g[1:-1, 1:-1] + np.diag(y_g[1:-1] ** 2), y_g[1:-1] - (-D2_g[1:-1, -1]) * (1.0 / 12.0))
    ip_g = int(np.argmax(g_em_in))
    dg_in = D1_g @ g_em_in
    i0_g = ip_g if dg_in[ip_g] > 0 else ip_g - 1
    c_peak_emhd = float(y_g[i0_g] - dg_in[i0_g] * (y_g[i0_g + 1] - y_g[i0_g]) / (dg_in[i0_g + 1] - dg_in[i0_g]))

    # Unified crossover sweep across alpha_beta in [0, 1] at de=0.001 (Sin, with inner width x_peak_phi) & de=0.003 (Harris)
    crossover_sin, crossover_harris = [], []
    for ab in [0.0, 1e-4, 1e-3, 1e-2, 0.1, 0.5, 1.0]:
        pk_ex = find_peak_tridiag(de=0.001, rhoi=1e4, alpha_beta=ab, M=131072, subion_units=True)
        pk_un = find_peak_unified_asym(0.001, alpha_beta=ab, profile="sin")
        _, _, _, x_pk_s = solve_subion_cheb(pk_ex["k_max"], 0.001, "sin", alpha_beta=ab, N=180)
        Lam_ex = pk_ex["g_max"] / pk_ex["k_max"]
        Lam_u = pk_un["Lambda_max"]
        d_em_pred = c_peak_emhd * (ab**0.25) * np.sqrt(Lam_ex) if ab > 0.0 else 0.0
        crossover_sin.append({
            "alpha_beta": ab, "de": 0.001, "mu_ab_over_Lam2": ab / (Lam_u**2),
            "k_max_exact": pk_ex["k_max"], "g_max_exact": pk_ex["g_max"],
            "k_max_unified": pk_un["k_max"], "g_max_unified": pk_un["g_max"],
            "rel_err_g": abs(pk_ex["g_max"] - pk_un["g_max"]) / pk_ex["g_max"],
            "rel_err_k": abs(pk_ex["k_max"] - pk_un["k_max"]) / pk_ex["k_max"],
            "x_peak_phi_over_de": float(x_pk_s / 0.001),
            "Lambda_exact": float(Lam_ex),
            "emhd_width_pred_over_de": float(d_em_pred),
            "c_peak_emhd": c_peak_emhd,
        })
    for ab in [0.0, 1e-5, 1e-4, 1e-3, 1e-2, 0.1, 0.5, 1.0]:
        pk_ex = find_peak_cheb(0.003, "harris", alpha_beta=ab, N=150, Lx=18.0)
        pk_un = find_peak_unified_asym(0.003, alpha_beta=ab, profile="harris")
        Lam_u = pk_un["Lambda_max"]
        crossover_harris.append({
            "alpha_beta": ab, "de": 0.003, "mu_ab_over_Lam2": ab / (Lam_u**2),
            "k_max_exact": pk_ex["k_max"], "g_max_exact": pk_ex["g_max"],
            "k_max_unified": pk_un["k_max"], "g_max_unified": pk_un["g_max"],
            "rel_err_g": abs(pk_ex["g_max"] - pk_un["g_max"]) / pk_ex["g_max"],
            "rel_err_k": abs(pk_ex["k_max"] - pk_un["k_max"]) / pk_ex["k_max"],
            "x_peak_phi_over_de": float(pk_ex["x_peak_phi"] / 0.003),
            "cheb_tail": pk_ex["cheb_tail"],
        })

    # Dedicated verification of Eq. (17) with mu/4 retained: alpha_beta = c * d_hat^2 (c in {0, 1, 4})
    # where mu = alpha_beta / Lambda^2 -> 0 as d_hat^(2/3) yet C_alpha = 1 + pi^2*alpha_beta/(16*d_hat^2)
    # shifts both k_max and the first growth correction at O(d_hat^(2/3)).
    harris_small_mu_c_alpha = []
    for c_val in [0.0, 1.0, 4.0]:
        C_a = 1.0 + (np.pi**2) * c_val / 16.0
        k_pref_th = (4.0 / (np.pi**2 * C_a)) ** (1.0 / 6.0)
        c1_th = (3.0 / ((2.0 * np.pi**2) ** (1.0 / 3.0))) * (C_a ** (2.0 / 3.0))
        for de in [3e-3, 1e-3, 3e-4, 1e-4]:
            ab_v = c_val * (de**2)
            N_u = 192 if de <= 3e-4 else 160
            pk_ch = find_peak_cheb(de, "harris", alpha_beta=ab_v, N=N_u, Lx=20.0)
            pk_un = find_peak_unified_asym(de, alpha_beta=ab_v, profile="harris")
            Lam_ch = pk_ch["g_max"] / pk_ch["k_max"]
            mu_ch = ab_v / (Lam_ch**2)
            harris_small_mu_c_alpha.append({
                "regime": f"ab={c_val:g}*de^2",
                "c_ratio_ab_over_de2": c_val,
                "de": de,
                "alpha_beta": ab_v,
                "C_alpha": C_a,
                "mu_exact": float(mu_ch),
                "k_over_de_1_3_cheb": float(pk_ch["k_max"] / (de ** (1.0 / 3.0))),
                "k_over_de_1_3_unified_eq16": float(pk_un["k_max"] / (de ** (1.0 / 3.0))),
                "k_over_de_1_3_eq17_C_alpha": float(k_pref_th),
                "c1_cheb": float((1.0 - pk_ch["g_max"] / (2.0 * de / np.pi)) / (de ** (2.0 / 3.0))),
                "c1_unified_eq16": float((1.0 - pk_un["g_max"] / (2.0 * de / np.pi)) / (de ** (2.0 / 3.0))),
                "c1_eq17_C_alpha": float(c1_th),
                "cheb_tail": pk_ch["cheb_tail"],
            })

    results["subion_sweeps"] = {
        "harris_krehm": harris_krehm,
        "sinusoidal_krehm": sin_krehm,
        "sinusoidal_emhd": sin_emhd,
        "harris_emhd": harris_emhd,
        "unified_crossover_sin_de001": crossover_sin,
        "unified_crossover_harris_de003": crossover_harris,
        "harris_small_mu_c_alpha_check": harris_small_mu_c_alpha,
    }
    print(f"      EMHD Sin de=1e-4: g/de^(4/5)={sin_emhd[-1]['g_max_over_de_4_5']:.5f} (exact {sin_em['g_max_pref']:.5f}), k/de^(2/5)={sin_emhd[-1]['k_max_over_de_2_5']:.5f} (exact {sin_em['k_max_pref']:.5f})")
    print(f"      EMHD Har de=1e-4: g/de^(4/3)={harris_emhd[-1]['g_max_over_de_4_3']:.5f} (exact {har_em['g_max_pref']:.5f}), k/de^(2/3)={harris_emhd[-1]['k_max_over_de_2_3']:.5f} (exact {har_em['k_max_pref']:.5f})")

    print("[4/7] Full gyrokinetic ion-FLR transition (MHD Porcelli limit & cold-electron finite-beta_i with delta-B_par inertia)...")
    mhd_rho_scan = []
    for rhoi in [0.1, 0.05, 0.025, 0.0125]:
        pk = find_peak_tridiag(de=0.001, rhoi=rhoi, tau=1.0, beta_i=0.0, include_dbpar_inertia=False, M=131072, subion_units=False)
        gm_hi = solve_sin_tridiag_general(pk["k_max"], de=0.001, rhoi=rhoi, tau=1.0, beta_i=0.0, include_dbpar_inertia=False, M=262144, subion_units=False)
        mhd_rho_scan.append({
            "rhoi_over_lam": rhoi, "de_over_lam": 0.001,
            "k_max": pk["k_max"], "g_max_M131k": pk["g_max"], "g_max_M262k": gm_hi,
            "g_over_rhoi56_de23": gm_hi / ((rhoi ** (5.0 / 6.0)) * (0.001 ** (2.0 / 3.0))),
            "k_over_rhoi16_de13": pk["k_max"] / ((rhoi ** (1.0 / 6.0)) * (0.001 ** (1.0 / 3.0))),
        })

    # Cold-electron (tau -> inf, beta_e = 0) full ion-FLR transition at m_i/m_e = 1836 across beta_i in {0.05, 1.0, 10.0}
    flr_transition = []
    mi_me_real = 1836.0
    tau_cold = 1e6
    for beta_i in [0.05, 1.0, 10.0]:
        rhoi_over_de = np.sqrt(mi_me_real * beta_i)
        ab_cold = beta_i / (2.0 + beta_i)
        for lam_over_rhoi in [4.0, 1.0, 0.25, 0.0625]:
            rhoi_hat = 1.0 / lam_over_rhoi
            de_hat = rhoi_hat / rhoi_over_de
            if de_hat > 0.45:
                continue
            M_use = 131072 if de_hat < 0.005 else (32768 if de_hat < 0.02 else 8192)
            pk_ext = find_peak_tridiag(
                de=de_hat, rhoi=rhoi_hat, tau=tau_cold, beta_i=beta_i,
                include_dbpar_inertia=True, M=M_use, pade=False, subion_units=False,
            )
            pk_no = find_peak_tridiag(
                de=de_hat, rhoi=rhoi_hat, tau=tau_cold, beta_i=beta_i,
                include_dbpar_inertia=False, M=M_use, pade=False, subion_units=False,
            )
            g_pd = solve_sin_tridiag_general(
                pk_ext["k_max"], de=de_hat, rhoi=rhoi_hat, tau=tau_cold, beta_i=beta_i,
                include_dbpar_inertia=True, M=M_use, pade=True, subion_units=False,
            )
            rho_eff_hat = rhoi_hat / np.sqrt(beta_i + 2.0)
            g_uni_sub = solve_unified_asym(pk_ext["k_max"], de_hat, alpha_beta=ab_cold, profile="sin") * rho_eff_hat
            flr_transition.append({
                "beta_i": beta_i, "beta_e": 0.0, "alpha_beta": ab_cold,
                "lam_over_rhoi": lam_over_rhoi, "de_over_lam": de_hat, "rho_eff_over_lam": rho_eff_hat,
                "k_max_lam": pk_ext["k_max"],
                "g_max_with_dbpar_inertia": pk_ext["g_max"],
                "g_max_without_dbpar_inertia": pk_no["g_max"],
                "dbpar_inertia_suppression_ratio": pk_ext["g_max"] / pk_no["g_max"],
                "g_max_pade": g_pd, "pade_rel_diff": abs(g_pd - pk_ext["g_max"]) / pk_ext["g_max"],
                "g_over_subion_unified_asym": pk_ext["g_max"] / g_uni_sub,
            })
    results["full_flr_transition"] = {"mhd_rho_exponent_check": mhd_rho_scan, "cold_electron_scale_and_beta_scan": flr_transition}

    print("[5/7] Flux-unfreezing comparison (KREHM limit alpha_beta=0): d_e vs resistivity & hyper-resistivity...")
    hyper_results = {}
    for alpha_H, nu_vals in [
        (1, [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]),
        (2, [1e-4, 1e-6, 1e-8, 1e-10, 1e-12]),
        (3, [1e-6, 1e-9, 1e-12, 1e-15]),
    ]:
        rows = []
        for nu_H in nu_vals:
            M_u = 65536 if nu_H <= 1e-5 else 16384
            pk = find_peak_tridiag(de=0.0, nu_H=nu_H, alpha_H=alpha_H, rhoi=1e4, alpha_beta=0.0, M=M_u, subion_units=True)
            rows.append({"nu_H": nu_H, "k_max": pk["k_max"], "g_max": pk["g_max"]})
        nus = np.array([r["nu_H"] for r in rows[-2:]])
        gs = np.array([r["g_max"] for r in rows[-2:]])
        ks = np.array([r["k_max"] for r in rows[-2:]])
        p_g = float(np.polyfit(np.log(nus), np.log(gs), 1)[0])
        p_k = float(np.polyfit(np.log(nus), np.log(ks), 1)[0])
        p_g_exact = 1.0 / (4.0 * alpha_H)
        p_k_exact = 1.0 / (8.0 * alpha_H)
        s_B_fredholm_exact = (32.0 * alpha_H - 5.0) / (12.0 * alpha_H - 1.0)
        s_B_subion_emp = 1.0 + 2.0 * (2.0 + (2.0 * alpha_H - 2.0) * p_g) / (3.0 - p_g)
        alpha_deriv = 2 * alpha_H
        n_sin = 2
        s_B_zhou_eq19 = (7 * n_sin * alpha_deriv + 2 * alpha_deriv + 2) / (3 * n_sin * alpha_deriv + 2)
        hyper_results[f"alpha_{alpha_deriv}"] = {
            "alpha_H_laplacian_power": alpha_H,
            "alpha_spatial_deriv_order": alpha_deriv,
            "rows": rows,
            "empirical_p_gamma": p_g,
            "exact_fredholm_p_gamma": p_g_exact,
            "empirical_p_kmax": p_k,
            "exact_fredholm_p_kmax": p_k_exact,
            "implied_subion_EB_slope_empirical": -s_B_subion_emp,
            "exact_fredholm_subion_EB_slope": -s_B_fredholm_exact,
            "zhou2023_eq19_subion_heuristic_EB_slope": -s_B_zhou_eq19,
        }
    results["hyper_resistive_comparison"] = hyper_results

    print("[6/7] Rigorous validity-domain bounds and cold-electron (beta_e << alpha_beta^(1/2)*Lambda) A_crit table...")
    validity_bounds = []
    for de in [0.1, 0.03, 0.01, 0.003, 0.001]:
        pk_sk = find_peak_unified_asym(de, alpha_beta=0.0, profile="sin")
        pk_hk = find_peak_unified_asym(de, alpha_beta=0.0, profile="harris")
        pk_se = find_peak_unified_asym(de, alpha_beta=1.0, profile="sin")
        pk_he = find_peak_unified_asym(de, alpha_beta=1.0, profile="harris")
        validity_bounds.append({
            "de_over_lam": de,
            "krehm_sin_Lam_max": pk_sk["Lambda_max"],
            "krehm_sin_beta_e_bound_Lam2": pk_sk["Lambda_max"] ** 2,
            "krehm_sin_beta_tot_bound_2Lam2": 2.0 * (pk_sk["Lambda_max"] ** 2),
            "krehm_harris_Lam_max": pk_hk["Lambda_max"],
            "krehm_harris_beta_e_bound_Lam2": pk_hk["Lambda_max"] ** 2,
            "krehm_harris_beta_tot_bound_2Lam2": 2.0 * (pk_hk["Lambda_max"] ** 2),
            "emhd_ab1_sin_Lam_max": pk_se["Lambda_max"],
            "emhd_ab1_sin_beta_e_bound_Lam": pk_se["Lambda_max"],
            "emhd_ab1_harris_Lam_max": pk_he["Lambda_max"],
            "emhd_ab1_harris_beta_e_bound_Lam": pk_he["Lambda_max"],
        })

    # Cold-electron (beta_e -> 0, tau -> inf) exact critical aspect ratios inside fluid validity domain,
    # maximizing growth over modes that fit the sheet under periodic boundaries k_m * lambda = 2*pi*m / A < 1:
    #   gamma_fit^(per)(A) = max_{m >= 1, 2*pi*m/A < 1} gamma(2*pi*m / A),  solving A * gamma_fit^(per)(A) = 1.
    # Because Lambda(k) = gamma(k)/k is strictly decreasing on (0, 1), A*gamma(2*pi*m/A) = 2*pi*m*Lambda(2*pi*m/A)
    # is strictly increasing in A for each m, so A*gamma_fit^(per)(A) is strictly increasing for all A > 2*pi
    # and crosses 1 at a unique threshold A_crit^(per) >= A_crit^(cont) >= 1 / gamma_max (unconstrained lower bound).
    def _eval_mode(k, d_hat, ab, profile, M_u):
        if k <= 0.0 or k >= 1.0:
            return 0.0
        if profile == "sin":
            return solve_sin_tridiag_general(k, de=d_hat, rhoi=1e4, alpha_beta=ab, M=M_u, subion_units=True)
        g_h, _, _, _ = solve_subion_cheb(k, d_hat, "harris", alpha_beta=ab, N=144, Lx=18.0)
        return g_h

    def _g_fit_periodic(A, d_hat, ab, profile, k_max, M_u):
        if A <= 2.0 * np.pi:
            return 0.0, 0, 0.0
        m_max = int(np.floor(A / (2.0 * np.pi) - 1e-12))
        if m_max < 1:
            return 0.0, 0, 0.0
        # Since gamma(k) is strictly unimodal on (0, 1) with peak at k_max,
        # the maximizing integer harmonic m lies among the two integers bracketing A*k_max/(2*pi).
        m_est = A * k_max / (2.0 * np.pi)
        cands = sorted(set([
            max(1, min(m_max, int(np.floor(m_est)))),
            max(1, min(m_max, int(np.ceil(m_est)))),
        ]))
        best_g, best_m, best_k = 0.0, 0, 0.0
        for m in cands:
            km = 2.0 * np.pi * m / A
            if km >= 1.0:
                continue
            gm = _eval_mode(km, d_hat, ab, profile, M_u)
            if gm > best_g:
                best_g, best_m, best_k = gm, m, km
        return best_g, best_m, best_k

    def _solve_acrit_periodic(d_hat, ab, profile, pk, M_u):
        A_unc = 1.0 / pk["g_max"]
        lo = max(2.0 * np.pi + 1e-4, A_unc * 0.999)
        if lo * _g_fit_periodic(lo, d_hat, ab, profile, pk["k_max"], M_u)[0] >= 1.0:
            lo = 2.0 * np.pi + 1e-4
        hi = max(lo * 1.15, (2.0 * np.pi / pk["k_max"]) * 1.05, 10.0)
        while hi * _g_fit_periodic(hi, d_hat, ab, profile, pk["k_max"], M_u)[0] < 1.0:
            hi *= 1.4
        A_c = brentq(
            lambda A: A * _g_fit_periodic(A, d_hat, ab, profile, pk["k_max"], M_u)[0] - 1.0,
            lo, hi, xtol=1e-11, rtol=1e-11,
        )
        g_c, m_c, k_c = _g_fit_periodic(A_c, d_hat, ab, profile, pk["k_max"], M_u)
        return float(A_c), int(m_c), float(k_c), float(g_c)

    def _solve_acrit_cont(d_hat, ab, profile, pk, M_u):
        A_unc = 1.0 / pk["g_max"]
        if 2.0 * np.pi / A_unc <= pk["k_max"]:
            return float(A_unc), float(pk["k_max"]), float(pk["g_max"])
        lo = 2.0 * np.pi + 1e-4
        hi = 2.0 * np.pi / pk["k_max"]
        A_c = brentq(
            lambda A: A * _eval_mode(2.0 * np.pi / A, d_hat, ab, profile, M_u) - 1.0,
            lo, hi, xtol=1e-11, rtol=1e-11,
        )
        k_c = 2.0 * np.pi / A_c
        return float(A_c), float(k_c), float(_eval_mode(k_c, d_hat, ab, profile, M_u))

    # Explicit diagnostic check at beta_i = 0.1, m_i/m_e = 1836, sin, A = 8 (periodic k_1 = pi/4):
    ab_diag = 0.1 / 2.1
    d_hat_diag = 1.0 / (0.5 * np.sqrt(1836.0 * ab_diag))
    pk_diag = find_peak_tridiag(de=d_hat_diag, rhoi=1e4, alpha_beta=ab_diag, M=16384, subion_units=True)
    g_pi4_tr = solve_sin_tridiag_general(np.pi / 4.0, de=d_hat_diag, rhoi=1e4, alpha_beta=ab_diag, M=16384, subion_units=True)
    g_pi4_ch, tail_pi4, _, _ = solve_subion_cheb(np.pi / 4.0, d_hat_diag, "sin", alpha_beta=ab_diag, N=144)
    A_per_diag, m_diag, k_diag, g_diag = _solve_acrit_periodic(d_hat_diag, ab_diag, "sin", pk_diag, 16384)
    reviewer_beta01_A8_check = {
        "mi_me": 1836.0, "beta_i": 0.1, "alpha_beta": ab_diag, "de_over_lam": d_hat_diag,
        "unconstrained_k_max": pk_diag["k_max"],
        "unconstrained_g_max": pk_diag["g_max"],
        "unconstrained_A_lb_1_over_gmax": float(1.0 / pk_diag["g_max"]),
        "wavelength_fit_A_2pi_over_kmax": float(2.0 * np.pi / pk_diag["k_max"]),
        "A_test": 8.0, "only_unstable_periodic_k": float(np.pi / 4.0),
        "gamma_at_pi_over_4_tridiag": float(g_pi4_tr),
        "gamma_at_pi_over_4_cheb": float(g_pi4_ch),
        "cheb_tail": float(tail_pi4),
        "A_times_gamma_at_A8": float(8.0 * g_pi4_tr),
        "A_crit_periodic_exact": A_per_diag, "m_star": m_diag, "k_star": k_diag,
    }

    cold_electron_acrit = []
    for mi_me in [1836.0, 100.0, 25.0]:
        for bi in [0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 100.0]:
            if mi_me != 1836.0 and bi not in [0.1, 1.0, 10.0]:
                continue
            ab = bi / (2.0 + bi)
            rho_eff_over_de = np.sqrt(mi_me * ab)  # exact identity: rho_eff = sqrt(alpha_beta) * d_i
            lam_entry_over_de = 0.5 * rho_eff_over_de
            if lam_entry_over_de <= 2.2:
                cold_electron_acrit.append({
                    "mi_me": mi_me, "beta_i": bi, "alpha_beta": ab,
                    "rho_eff_over_de": rho_eff_over_de,
                    "A_crit_sin_periodic_ext": None,
                    "A_crit_sin_cont_ext": None,
                    "A_lb_sin_unconstrained_ext": None,
                    "A_crit_sin_periodic_no_dbpar": None,
                    "A_lb_sin_unconstrained_no_dbpar": None,
                    "A_crit_harris_periodic_ext": None,
                    "A_crit_harris_cont_ext": None,
                    "A_lb_harris_unconstrained_ext": None,
                    "max_valid_beta_e_sin_threshold": None,
                    "max_valid_beta_e_harris_threshold": None,
                })
                continue
            d_hat = 1.0 / lam_entry_over_de
            M_u = 65536 if d_hat < 0.02 else 16384
            pk_s_ext = find_peak_tridiag(de=d_hat, rhoi=1e4, alpha_beta=ab, M=M_u, subion_units=True)
            pk_s_no = find_peak_tridiag(de=d_hat, rhoi=1e4, alpha_beta=0.0, M=M_u, subion_units=True)
            pk_h_ext = find_peak_cheb(d_hat, "harris", alpha_beta=ab, N=144, Lx=18.0)

            As_per, ms_ext, ks_ext, gs_ext = _solve_acrit_periodic(d_hat, ab, "sin", pk_s_ext, M_u)
            As_cnt, _, _ = _solve_acrit_cont(d_hat, ab, "sin", pk_s_ext, M_u)
            As0_per, ms_no, ks_no, _ = _solve_acrit_periodic(d_hat, 0.0, "sin", pk_s_no, M_u)
            Ah_per, mh_ext, kh_ext, gh_ext = _solve_acrit_periodic(d_hat, ab, "harris", pk_h_ext, M_u)
            Ah_cnt, _, _ = _solve_acrit_cont(d_hat, ab, "harris", pk_h_ext, M_u)

            # Validity limits evaluated at the threshold fitted mode k* (where Lambda* = 1/(2*pi*m*))
            # AND at the unconstrained peak k_max:
            Lam_s_thr = gs_ext / ks_ext
            Lam_h_thr = gh_ext / kh_ext
            Lam_s_pk = pk_s_ext["g_max"] / pk_s_ext["k_max"]
            Lam_h_pk = pk_h_ext["g_max"] / pk_h_ext["k_max"]
            cold_electron_acrit.append({
                "mi_me": mi_me, "beta_i": bi, "alpha_beta": ab,
                "rho_eff_over_de": rho_eff_over_de, "de_over_lam_entry": d_hat,
                "A_crit_sin_periodic_ext": As_per,
                "m_star_sin_ext": ms_ext,
                "k_star_sin_ext": ks_ext,
                "A_crit_sin_cont_ext": As_cnt,
                "A_lb_sin_unconstrained_ext": float(1.0 / pk_s_ext["g_max"]),
                "k_max_sin_unconstrained_ext": float(pk_s_ext["k_max"]),
                "A_crit_sin_periodic_no_dbpar": As0_per,
                "m_star_sin_no_dbpar": ms_no,
                "A_lb_sin_unconstrained_no_dbpar": float(1.0 / pk_s_no["g_max"]),
                "A_crit_harris_periodic_ext": Ah_per,
                "m_star_harris_ext": mh_ext,
                "k_star_harris_ext": kh_ext,
                "A_crit_harris_cont_ext": Ah_cnt,
                "A_lb_harris_unconstrained_ext": float(1.0 / pk_h_ext["g_max"]),
                "k_max_harris_unconstrained_ext": float(pk_h_ext["k_max"]),
                "max_valid_beta_e_sin_threshold": float(max(Lam_s_thr**2, np.sqrt(ab) * Lam_s_thr)),
                "max_valid_beta_e_harris_threshold": float(max(Lam_h_thr**2, np.sqrt(ab) * Lam_h_thr)),
                "max_valid_beta_e_sin_at_kmax": float(max(Lam_s_pk**2, np.sqrt(ab) * Lam_s_pk)),
                "max_valid_beta_e_harris_at_kmax": float(max(Lam_h_pk**2, np.sqrt(ab) * Lam_h_pk)),
            })
    results["validity_domain_and_cold_electron_acrit"] = {
        "validity_bounds_vs_de": validity_bounds,
        "reviewer_beta01_A8_check": reviewer_beta01_A8_check,
        "cold_electron_acrit_table": cold_electron_acrit,
    }

    print("[7/7] Exact discrete-sheet benchmarks for Part 2 nonlinear code validation (KREHM & EMHD)...")
    p2_bench = []
    for ab in [0.0, 0.5, 1.0]:
        for de, ky in [(0.15, 0.50)]:
            g_ch_no, _, _, _ = solve_subion_cheb(ky, de, "sin", alpha_beta=ab, N=160, eq_inertia=False)
            g_ch_c05, _, _, _ = solve_subion_cheb(ky, de, "sin", alpha_beta=ab, N=160, eq_inertia=True, c_in=0.5)
            g_ch_c10, _, _, _ = solve_subion_cheb(ky, de, "sin", alpha_beta=ab, N=160, eq_inertia=True, c_in=1.0)
            g_tr = solve_sin_tridiag_general(ky, de=de, rhoi=1e4, alpha_beta=ab, M=16384, subion_units=True)
            p2_bench.append({
                "type": "electron_inertia", "alpha_beta": ab, "de": de, "ky": ky,
                "gamma_cheb_no_eqin": g_ch_no,
                "gamma_tridiag_no_eqin": g_tr,
                "gamma_cheb_eqin_c05": g_ch_c05,
                "gamma_cheb_eqin_c10": g_ch_c10,
                "rel_diff_cheb_tridiag": abs(g_ch_no - g_tr) / g_ch_no,
            })
    for nu_H in [1e-3, 3e-4]:
        for ky in [0.50]:
            g_hr = solve_sin_tridiag_general(ky, de=0.0, nu_H=nu_H, alpha_H=2, rhoi=1e4, alpha_beta=0.0, M=16384, subion_units=True)
            p2_bench.append({"type": "hyper_resistive_alpha2", "alpha_beta": 0.0, "nu_H": nu_H, "ky": ky, "gamma_tridiag": g_hr})
    results["part2_validation_benchmarks"] = p2_bench

    results["runtime_seconds"] = time.time() - t0
    out_path = os.path.join(out_dir, "part1_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"DONE Part 1 in {results['runtime_seconds']:.2f}s -> {out_path}")


if __name__ == "__main__":
    main()
