#!/usr/bin/env python3
"""
Standalone reproducible solver for PC-001786 (partial result):
Unified quantitative non-uniqueness, existence-domain, and instant-dependence audit
of four leading perturbation vacuum proposals on one fixed effective LQC background.

Proposals audited (hybrid & dressed-metric tensor modes, plus scalar-vs-tensor mass check):
  1. 4th-order adiabatic vacuum imposed at instant eta_0 (rho(eta_0)/rho_c in [1e-3, 1]).
  2. Agullo-Nelson-Ashtekar (ANA, arXiv:1412.3524) instantaneous zero-renormalized-T_munu
     vacuum for massless minimally coupled scalar (exact tensor mode on dressed metric),
     checking covariant conservation of 4th-order subtraction terms via exact Taylor jets.
  3. Original Ashtekar-Gupt QHIH Planck-interval Weyl uncertainty ball B_orig(k)
     (arXiv:1610.09424, 2107.11054) computed exactly in the Poincare upper half-plane H^+
     as an intersection of geodesic disks; exact [min P_k, max P_k] envelope and Jung bound.
  4. NO-AHD asymptotic Riccati series (arXiv:2005.10194, 2307.06813, 2605.14657):
     exact recurrence gamma_0..gamma_16 via mpmath Taylor jets, optimal truncation n*(k),
     matching-instant eta_0 sensitivity, and exact Poschl-Teller hypergeometric benchmark.

Units: natural Planck units G = hbar = c = 1 (kappa = 8*pi, m_Pl = 1, rho_c = 0.41, a_B = 1).
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-001786/solve_pc001786.py
"""

import csv
import json
import math
import os
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import mpmath as mp
import numpy as np
from scipy import integrate, optimize

mp.mp.dps = 50
OUT_DIR = Path(__file__).resolve().parent

RHO_C = 0.41
KAPPA = 8.0 * math.pi
K_B = math.sqrt(KAPPA * RHO_C / 3.0)  # ~ 1.8534 m_Pl
T_HALF = 1.0 / math.sqrt(24.0 * math.pi * RHO_C)  # rho(t_half) = rho_c / 2


# ---------------------------------------------------------------------------
# Truncated Taylor-series (Jet) arithmetic in mpmath for exact derivatives
# ---------------------------------------------------------------------------

def jet_add(a, b):
    return [x + y for x, y in zip(a, b)]


def jet_sub(a, b):
    return [x - y for x, y in zip(a, b)]


def jet_scale(a, c):
    return [c * x for x in a]


def jet_mul(a, b):
    n = len(a)
    out = [mp.mpf(0)] * n
    for i in range(n):
        s = mp.mpf(0)
        for j in range(i + 1):
            s += a[j] * b[i - j]
        out[i] = s
    return out


def jet_div(a, b):
    n = len(a)
    out = [mp.mpf(0)] * n
    b0 = b[0]
    for i in range(n):
        s = a[i]
        for j in range(1, i + 1):
            s -= b[j] * out[i - j]
        out[i] = s / b0
    return out


def jet_pow(a, p):
    # p is real mpmath or float; requires a[0] > 0
    n = len(a)
    out = [mp.mpf(0)] * n
    out[0] = a[0] ** p
    for k in range(1, n):
        s = mp.mpf(0)
        for j in range(1, k + 1):
            s += (p * j - (k - j)) * a[j] * out[k - j]
        out[k] = s / (k * a[0])
    return out


def jet_sqrt(a):
    return jet_pow(a, mp.mpf("0.5"))


def jet_deta_from_dt(f_t, a_t):
    """Given Taylor coeffs of f(t) and a(t) in dt, return Taylor coeffs of f(eta) in deta."""
    # df/deta = a * df/dt recursively!
    n = len(f_t)
    # Build coefficients of f^(m)(eta)/m!
    # Start with cur = Taylor series of f in dt; repeatedly apply a * d/dt and evaluate [0]
    def deriv_dt(c):
        return [(j + 1) * c[j + 1] for j in range(len(c) - 1)] + [mp.mpf(0)]

    cur = list(f_t)
    out = [mp.mpf(0)] * n
    fact = mp.mpf(1)
    for m in range(n):
        out[m] = cur[0] / fact
        if m < n - 1:
            dcur = deriv_dt(cur)
            cur = jet_mul(a_t, dcur)
            fact *= (m + 1)
    return out


def kinetic_a_s_jets_eta(t0_val, order=20):
    """
    Exact conformal-time Taylor jets (coeffs of (eta-eta_0)^j / j!) for:
      a(eta), s_hyb(eta) = (8*pi/3)*a^2*rho, s_dr(eta) = (8*pi/3)*a^2*rho*(1 - 4*rho/rho_c)
    on the exact analytic kinetic-dominated LQC bounce:
      rho(t) = rho_c / (1 + 24*pi*rho_c*t^2),  a(t) = (1 + 24*pi*rho_c*t^2)^(1/6).
    """
    n = order + 1
    rc = mp.mpf(RHO_C)
    c24 = 24 * mp.pi * rc
    t0 = mp.mpf(t0_val)
    # u(t) = 1 + c24 * (t0 + dt)^2
    u_t = [mp.mpf(0)] * n
    u_t[0] = 1 + c24 * t0 * t0
    if n > 1:
        u_t[1] = 2 * c24 * t0
    if n > 2:
        u_t[2] = c24
    a_t = jet_pow(u_t, mp.mpf(1) / 6)
    inv_u = jet_div([mp.mpf(1)] + [mp.mpf(0)] * (n - 1), u_t)
    # s_hyb(t) = (8*pi/3)*rho_c * u^{-2/3}
    u_m23 = jet_pow(u_t, -mp.mpf(2) / 3)
    s_hyb_t = jet_scale(u_m23, 8 * mp.pi * rc / 3)
    # s_dr(t) = s_hyb(t) * (1 - 4 / u)
    one_m_4u = jet_sub([mp.mpf(1)] + [mp.mpf(0)] * (n - 1), jet_scale(inv_u, mp.mpf(4)))
    s_dr_t = jet_mul(s_hyb_t, one_m_4u)

    a_eta = jet_deta_from_dt(a_t, a_t)
    s_hyb_eta = jet_deta_from_dt(s_hyb_t, a_t)
    s_dr_eta = jet_deta_from_dt(s_dr_t, a_t)
    return a_eta, s_hyb_eta, s_dr_eta


def pt_s_jet_eta(eta0, U0, alpha, order=20):
    """Exact Taylor jet of Poschl-Teller U0 / cosh^2(alpha * eta) at eta0."""
    n = order + 1
    e0 = mp.mpf(eta0)
    al = mp.mpf(alpha)
    # cosh(al*(e0 + de)) = cosh(al*e0)cosh(al*de) + sinh(al*e0)sinh(al*de)
    c0, s0 = mp.cosh(al * e0), mp.sinh(al * e0)
    ch = [mp.mpf(0)] * n
    fact = mp.mpf(1)
    for j in range(n):
        if j > 0:
            fact *= j
        ch[j] = (c0 if j % 2 == 0 else s0) * (al ** j) / fact
    ch2 = jet_mul(ch, ch)
    return jet_div([mp.mpf(U0)] + [mp.mpf(0)] * (n - 1), ch2)


def riccati_gammas_from_s_jet(s_jet, max_n=16):
    """
    Exact NO-AHD Riccati recurrence (2005.10194 Eq. 36 / 2307.06813 Eq. 42):
      gamma_0 = s,
      gamma_{n+1} = -gamma_n' + 4 s [gamma_{n-1} + sum_{m=0}^{n-3} gamma_m gamma_{n-m-3}]
                    - sum_{m=0}^{n-1} gamma_m gamma_{n-m-1}.
    Returns list of scalar values [gamma_0(eta0), ..., gamma_{max_n}(eta0)].
    """
    # Need s_jet of length >= max_n + 1
    L = max_n + 1
    def d_jet(g):
        return [(j + 1) * g[j + 1] for j in range(len(g) - 1)] + [mp.mpf(0)]

    gammas = [s_jet[:L]]
    for n in range(max_n):
        gnp = d_jet(gammas[n])
        term1 = jet_scale(gnp, -1)
        bracket = [mp.mpf(0)] * L
        if n - 1 >= 0:
            bracket = jet_add(bracket, gammas[n - 1])
        if n - 3 >= 0:
            for m in range(n - 2):
                bracket = jet_add(bracket, jet_mul(gammas[m], gammas[n - m - 3]))
        term2 = jet_scale(jet_mul(s_jet[:L], bracket), 4)
        s3 = [mp.mpf(0)] * L
        for m in range(n):
            s3 = jet_add(s3, jet_mul(gammas[m], gammas[n - m - 1]))
        gn1 = jet_sub(jet_add(term1, term2), s3)
        gammas.append(gn1)
    return [g[0] for g in gammas]


def adiabatic_W4_from_s_jet(k, s_jet):
    """
    Exact 0th, 2nd, and 4th order adiabatic W_k(eta0) and W_k'(eta0) for mu'' + (k^2 + s) mu = 0.
    Uses exact jet recursion on W^2 = omega^2 - (1/2) W''/W + (3/4) (W'/W)^2.
    Returns dict with omega2, W2_sq, W4_sq, W4, W4p (as floats or None if <= 0).
    """
    # Need s_jet length >= 7 (derivs up to 5th order for W4')
    k2 = mp.mpf(k) ** 2
    om2 = [k2 + s_jet[0]] + s_jet[1:7]
    if om2[0] <= 0:
        return {"exists_0": False, "exists_2": False, "exists_4": False,
                "omega2": float(om2[0]), "W2_sq": None, "W4_sq": None, "W4": None, "W4p": None}
    # Truncate in adiabatic order T (keep up to T^4 for W4, and also derivative for W4')
    def d1(g):
        return [(j + 1) * g[j + 1] for j in range(len(g) - 1)] + [mp.mpf(0)]

    W0 = jet_sqrt(om2)  # length 7, valid to deriv order 6
    W0p = d1(W0)
    W0pp = d1(W0p)
    # Adiabatic order 2: W2_sq = om2 + T^2*(-0.5*W0''/W0 + 0.75*(W0'/W0)^2)
    r0 = jet_div(W0p, W0)
    corr2 = jet_add(jet_scale(jet_div(W0pp, W0), mp.mpf("-0.5")),
                    jet_scale(jet_mul(r0, r0), mp.mpf("0.75")))
    # At T=1, exact 2nd-order W_sq is om2 + corr2 (value & first 4 derivs needed for W4')
    W2_sq = jet_add(om2, corr2)
    ex2 = (W2_sq[0] > 0)
    # For strict Parker-Fulling W4 (containing terms strictly up to adiabatic order 4):
    # W0 has order 0, corr2 has order 2; W2 = W0*(1 + 0.5*corr2/om2).
    eps2 = jet_div(corr2, om2)  # strictly order 2 (plus higher derivs)
    W2_trunc = jet_mul(W0, jet_add([mp.mpf(1)] + [mp.mpf(0)] * 6, jet_scale(eps2, mp.mpf("0.5"))))
    W2p = d1(W2_trunc)
    W2pp = d1(W2p)
    r2 = jet_div(W2p, W2_trunc)
    # Difference corr4_full = -0.5*W2''/W2 + 0.75*(W2'/W2)^2 - corr2 gives exact order-4 term!
    # Wait: W2''/W2 has order 2 (from W0) + order 4 (from eps2) + order 6 (discarded!).
    # Exact order-4 term: plug T-tagged W(T) = W0 + T^2 * dW2, extract T^4 coeff!
    dW2 = jet_scale(jet_mul(W0, eps2), mp.mpf("0.5"))
    dW2p = d1(dW2)
    dW2pp = d1(dW2p)
    # Expand W''/W = (W0'' + T^2 dW2'')/(W0 + T^2 dW2) to T^2 (which multiplies T^2 -> T^4):
    # T^2 coeff of W''/W is dW2''/W0 - (W0''/W0)*(dW2/W0)
    t4_wpp = jet_sub(jet_div(dW2pp, W0), jet_mul(jet_div(W0pp, W0), jet_div(dW2, W0)))
    # T^2 coeff of (W'/W)^2 = 2 * (W0'/W0) * [dW2'/W0 - (W0'/W0)*(dW2/W0)]
    t2_r = jet_sub(jet_div(dW2p, W0), jet_mul(r0, jet_div(dW2, W0)))
    t4_r2 = jet_scale(jet_mul(r0, t2_r), mp.mpf(2))
    eps4_num = jet_add(jet_scale(t4_wpp, mp.mpf("-0.5")), jet_scale(t4_r2, mp.mpf("0.75")))
    eps4 = jet_div(eps4_num, om2)
    # W4^2 = om2 * (1 + eps2 + eps4)
    W4_sq_jet = jet_mul(om2, jet_add(jet_add([mp.mpf(1)] + [mp.mpf(0)] * 6, eps2), eps4))
    # W4 = W0 * (1 + 0.5*eps2 + 0.5*eps4 - 0.125*eps2^2)
    W4_lin = jet_add(
        jet_add([mp.mpf(1)] + [mp.mpf(0)] * 6, jet_scale(eps2, mp.mpf("0.5"))),
        jet_sub(jet_scale(eps4, mp.mpf("0.5")), jet_scale(jet_mul(eps2, eps2), mp.mpf("0.125")))
    )
    W4_jet = jet_mul(W0, W4_lin)
    ex4 = (W4_sq_jet[0] > 0) and (W4_jet[0] > 0)
    # Also check strict mode W4_from_sq = sqrt(W4_sq) vs W4_jet (note W4_jet can even be negative while W4_sq > 0!)
    W4_val = float(W4_jet[0]) if ex4 else None
    W4p_val = float(W4_jet[1]) if ex4 else None
    return {
        "exists_0": True, "exists_2": bool(ex2), "exists_4": bool(ex4),
        "omega2": float(om2[0]), "W2_sq": float(W2_sq[0]), "W4_sq": float(W4_sq_jet[0]),
        "W4_trunc": float(W4_jet[0]), "W4": W4_val, "W4p": W4p_val,
    }


def ana_subtraction_terms(a_eta, k, mu):
    """
    Exact 4th-order adiabatic subtraction terms C_rho^{(m=0)}(eta, k, mu) and
    C_p^{(m=0)}(eta, k, mu) for a minimally coupled massless scalar (xi=0)
    using exact adiabatic-order Taylor-jet arithmetic (Parker-Fulling / ANA 1412.3524).
    Also returns dC_rho/deta + 3 (a'/a) (C_rho + C_p) conservation residual!
    """
    # Need a_eta of length >= 6 (a, a', a'', a''', a'''', a''''')
    # Represent every quantity as dict {T_order: jet_in_eta} for T_order in {0, 2, 4} (or 1, 3, 5)
    L = 6
    a_j = a_eta[:L]
    ap_j = [(j + 1) * a_j[j + 1] for j in range(L - 1)] + [mp.mpf(0)]
    app_j = [(j + 1) * ap_j[j + 1] for j in range(L - 1)] + [mp.mpf(0)]
    H_j = jet_div(ap_j, a_j)
    app_ov_a = jet_div(app_j, a_j)

    def t_d1(d):
        # derivative w.r.t. eta increases adiabatic order by 1
        out = {}
        for o, j in d.items():
            if o + 1 <= 5:
                out[o + 1] = [(m + 1) * j[m + 1] for m in range(L - 1)] + [mp.mpf(0)]
        return out

    def t_add(d1, d2, s=1):
        out = dict(d1)
        for o, j in d2.items():
            out[o] = jet_add(out[o], jet_scale(j, s)) if o in out else jet_scale(j, s)
        return out

    def t_mul(d1, d2, max_o=4):
        out = {}
        for o1, j1 in d1.items():
            for o2, j2 in d2.items():
                if o1 + o2 <= max_o:
                    prod = jet_mul(j1, j2)
                    out[o1 + o2] = jet_add(out[o1 + o2], prod) if (o1 + o2) in out else prod
        return out

    def t_inv(d, max_o=4):
        # d[0] must exist and be positive
        inv0 = jet_div([mp.mpf(1)] + [mp.mpf(0)] * (L - 1), d[0])
        out = {0: inv0}
        for o in range(1, max_o + 1):
            s = [mp.mpf(0)] * L
            for j in range(1, o + 1):
                if j in d and (o - j) in out:
                    s = jet_add(s, jet_mul(d[j], out[o - j]))
            if any(x != 0 for x in s):
                out[o] = jet_scale(jet_mul(inv0, s), -1)
        return out

    # Massive w(eta) = sqrt(k^2 + a^2 * mu^2)
    k2 = mp.mpf(k) ** 2
    mu2 = mp.mpf(mu) ** 2
    w2_j = jet_add([k2] + [mp.mpf(0)] * (L - 1), jet_scale(jet_mul(a_j, a_j), mu2))
    w_j = jet_sqrt(w2_j)
    w_d = {0: w_j}
    inv_w = t_inv(w_d, max_o=4)
    w2_d = {0: w2_j}

    # Exact WKB iteration in adiabatic order T up to T^4:
    # W^2 = w^2 - T^2 app/a - 0.5 T^2 W''/W + 0.75 T^2 (W'/W)^2
    W = {0: w_j}
    for step in (2, 4):
        Wp = t_d1(W)
        Wpp = t_d1(Wp)
        invW = t_inv(W, max_o=step)
        r = t_mul(Wp, invW, max_o=step)
        rhs = t_add(w2_d, {2: jet_scale(app_ov_a, -1)})
        # Note Wpp starts at order 2; shift by 0 (already T-tagged by t_d1!)
        rhs = t_add(rhs, t_mul({0: [mp.mpf("-0.5")] + [mp.mpf(0)] * (L - 1)}, t_mul(Wpp, invW, max_o=step), max_o=step))
        rhs = t_add(rhs, t_mul({0: [mp.mpf("0.75")] + [mp.mpf(0)] * (L - 1)}, t_mul(r, r, max_o=step), max_o=step))
        # Solve W^2 = rhs up to order `step` (update order-step coeff: 2 w_0 W_step = rhs_step - sum_{0<j<step} W_j W_{step-j})
        if step in rhs:
            rem = rhs[step]
            for j in range(2, step, 2):
                if j in W and (step - j) in W:
                    rem = jet_sub(rem, jet_mul(W[j], W[step - j]))
            W[step] = jet_scale(jet_mul(rem, inv_w[0]), mp.mpf("0.5"))

    # Compute bare rho_k and p_k for massive scalar of mass mu, expanded strictly to T^0, T^2, T^4
    invW = t_inv(W, max_o=4)
    Wp = t_d1(W)
    half_Wp_W = t_mul({0: [mp.mpf("0.5")] + [mp.mpf(0)] * (L - 1)}, t_mul(Wp, invW, max_o=3), max_o=3)
    B = t_add(half_Wp_W, {1: H_j})  # order 1 and 3
    B2 = t_mul(B, B, max_o=4)
    bracket_rho = t_add(t_add(W, t_mul(B2, invW, max_o=4)), t_mul(w2_d, invW, max_o=4))
    w2_m_23k2 = jet_sub(w2_j, [mp.mpf(2) * k2 / 3] + [mp.mpf(0)] * (L - 1))
    bracket_p = t_add(t_add(W, t_mul(B2, invW, max_o=4)), t_mul({0: jet_scale(w2_m_23k2, -1)}, invW, max_o=4))
    inv_4a4 = jet_div([mp.mpf("0.25")] + [mp.mpf(0)] * (L - 1), jet_mul(jet_mul(a_j, a_j), jet_mul(a_j, a_j)))
    rho_d = t_mul({0: inv_4a4}, bracket_rho, max_o=4)
    p_d = t_mul({0: inv_4a4}, bracket_p, max_o=4)

    # Verify covariant conservation of massive adiabatic expansion order-by-order!
    cons_res = {}
    for o in (0, 2, 4):
        drho = [(m + 1) * rho_d[o][m + 1] for m in range(L - 1)] + [mp.mpf(0)]
        cons = drho[0] + 3 * H_j[0] * (rho_d[o][0] + p_d[o][0])
        cons_res[o] = float(abs(cons))

    # For ANA massless minimally coupled scalar (1412.3524 Eqs. 36-37, xi=0):
    # orders 0 and 2 use m = 0 (since they are IR-finite in rho_k - p_k / subtraction of H^(1) scheme),
    # order 4 uses the IR regulator mass mu!
    rho0_m0 = float(mp.mpf(k) / (2 * a_j[0] ** 4))
    p0_m0 = float(mp.mpf(k) / (6 * a_j[0] ** 4))
    rho2_m0 = float(ap_j[0] ** 2 / (4 * a_j[0] ** 6 * mp.mpf(k)))
    p2_m0 = float(-(-3 * ap_j[0] ** 2 + 2 * a_j[0] * app_j[0]) / (12 * mp.mpf(k) * a_j[0] ** 6))
    # Verify exact conservation of orders 0 and 2 at m=0 too
    C_rho = rho0_m0 + rho2_m0 + float(rho_d[4][0])
    C_p = p0_m0 + p2_m0 + float(p_d[4][0])
    # ANA Eqs. (22)-(25)
    diff = C_rho - C_p
    a4 = float(a_j[0] ** 4)
    if diff <= 0:
        return {"exists": False, "reason": "C_rho - C_p <= 0 (Omega_k <= 0)",
                "C_rho": C_rho, "C_p": C_p, "Omega_k": None, "radicand": None,
                "cons_res": cons_res, "rho4": float(rho_d[4][0]), "p4": float(p_d[4][0])}
    Om = (k ** 2) / (3.0 * a4 * diff)
    rad = -(k ** 2) + 4.0 * a4 * C_rho * Om - Om ** 2
    if rad < 0:
        return {"exists": False, "reason": "radicand < 0",
                "C_rho": C_rho, "C_p": C_p, "Omega_k": Om, "radicand": rad,
                "cons_res": cons_res, "rho4": float(rho_d[4][0]), "p4": float(p_d[4][0])}
    sign = 1.0 if ap_j[0] >= 0 else -1.0  # V^(+) for a'>=0, V^(-) for a'<=0
    V_k = 2.0 * float(H_j[0]) - 2.0 * sign * math.sqrt(rad)
    # Convert (Omega_k, V_k) to Mukhanov-Sasaki mu_k = a * phi_k initial conditions:
    # phi_k = 1/(a sqrt(2 Om)), phi_k' = (-i Om + V_k/2 - H) phi_k => mu_k = 1/sqrt(2 Om), mu_k' = (-i Om + V_k/2) mu_k
    mu0 = 1.0 / math.sqrt(2.0 * Om)
    mup0 = (-1j * Om + 0.5 * V_k) * mu0
    return {"exists": True, "reason": "ok", "C_rho": C_rho, "C_p": C_p,
            "Omega_k": Om, "V_k": V_k, "radicand": rad, "mu0": mu0, "mup0": mup0,
            "cons_res": cons_res, "rho4": float(rho_d[4][0]), "p4": float(p_d[4][0])}


# ---------------------------------------------------------------------------
# Background evolution (quadratic and Starobinsky) + mode propagator
# ---------------------------------------------------------------------------

def evolve_lqc_background(pot_type, m, phi_B, t_max=1.2e5, rtol=1e-12, atol=1e-14):
    """Evolve effective flat LQC background from t=0 (bounce, a=1, rho=rho_c) to end of inflation."""
    def V_and_dV(phi):
        if pot_type == "quadratic":
            return 0.5 * m**2 * phi**2, m**2 * phi, m**2
        elif pot_type == "starobinsky":
            # M_Pl^2 = 1/(8*pi) => V = (3 m^2 / (32 pi)) * (1 - exp(-sqrt(16 pi / 3) phi))^2
            gam = math.sqrt(16.0 * math.pi / 3.0)
            em = math.exp(-gam * phi)
            V0 = 3.0 * m**2 / (32.0 * math.pi)
            V = V0 * (1.0 - em)**2
            dV = 2.0 * V0 * gam * em * (1.0 - em)
            ddV = 2.0 * V0 * gam**2 * em * (2.0 * em - 1.0)
            return V, dV, ddV
        raise ValueError(pot_type)

    Vb, _, _ = V_and_dV(phi_B)
    phid_B = math.sqrt(2.0 * (RHO_C - Vb))
    # State: [ln_a, eta, phi, phid, H] — evolve H directly via Raychaudhuri equation to avoid
    # sqrt(1 - rho/rho_c) cancellation/derivative singularity at the bounce!
    y0 = [0.0, 0.0, phi_B, phid_B, 0.0]

    def rhs(t, y):
        ln_a, eta, phi, phid, H = y
        V, dV, _ = V_and_dV(phi)
        rho = 0.5 * phid**2 + V
        P = 0.5 * phid**2 - V
        Hdot = -4.0 * math.pi * (rho + P) * (1.0 - 2.0 * rho / RHO_C)
        inv_a = math.exp(-ln_a) if -700.0 < ln_a < 700.0 else (0.0 if ln_a >= 700.0 else 1e300)
        phidd = -3.0 * H * phid - dV
        return [H, inv_a, phid, phidd, Hdot]

    # Two-stage integration:
    # Stage 1 [0, 500]: evolve H directly via Raychaudhuri (smooth at bounce, no sqrt singularity).
    sol1 = integrate.solve_ivp(rhs, (0.0, 500.0), y0, method="DOP853", rtol=rtol, atol=atol)
    # Stage 2 [500, t_max]: enforce exact algebraic Friedmann constraint (rho/rho_c ~ 1e-7 << 1, zero H drift!).
    in_sr = [False]
    def rhs2(t, y):
        ln_a, eta, phi, phid = y
        V, dV, _ = V_and_dV(phi)
        rho = 0.5 * phid**2 + V
        P = 0.5 * phid**2 - V
        if rho < 1e-4 * RHO_C and P < -0.5 * rho:
            in_sr[0] = True
        H = math.sqrt(max(0.0, (8.0 * math.pi / 3.0) * rho * (1.0 - rho / RHO_C)))
        inv_a = math.exp(-ln_a) if -700.0 < ln_a < 700.0 else (0.0 if ln_a >= 700.0 else 1e300)
        return [H, inv_a, phid, -3.0 * H * phid - dV]

    def end_inf_after(t, y):
        if not in_sr[0]:
            return 1.0
        ln_a, _, phi, phid = y
        if ln_a > 250.0:
            return -1.0
        V, _, _ = V_and_dV(phi)
        rho = 0.5 * phid**2 + V
        P = 0.5 * phid**2 - V
        eps_H = 1.5 * ((rho + P) / rho) * (1.0 - 2.0 * rho / RHO_C) / max(1e-30, 1.0 - rho / RHO_C)
        return 1.0 - eps_H
    end_inf_after.terminal = True
    end_inf_after.direction = -1
    sol2 = integrate.solve_ivp(rhs2, (500.0, t_max), sol1.y[:4, -1], method="DOP853",
                               rtol=rtol, atol=atol, events=end_inf_after)
    N_tot = float(sol2.y_events[0][0][0]) if len(sol2.y_events[0]) > 0 else float(sol2.y[0, -1])
    t_end = float(sol2.t_events[0][0]) if len(sol2.t_events[0]) > 0 else float(sol2.t[-1])
    return N_tot, t_end, sol1, sol2, V_and_dV


def tune_phi_B_for_Ntot(pot_type, m, N_target=75.0, bracket=(0.5, 2.0), t_max=2e8):
    def f(phi_B):
        N_tot, _, _, _, _ = evolve_lqc_background(pot_type, m, phi_B, t_max=t_max, rtol=1e-9, atol=1e-12)
        return N_tot - N_target
    return optimize.brentq(f, bracket[0], bracket[1], xtol=1e-6)


def kinetic_masses_at_t(t, approach="hybrid"):
    """Exact analytic kinetic-dominated a(t), H(t), rho(t), s(t) (proper time t)."""
    u = 1.0 + 24.0 * math.pi * RHO_C * t * t
    a = u ** (1.0 / 6.0)
    rho = RHO_C / u
    H = 8.0 * math.pi * RHO_C * t / u
    s_hyb = (8.0 * math.pi / 3.0) * a * a * rho
    if approach == "hybrid":
        return a, H, rho, s_hyb
    elif approach == "dressed":
        return a, H, rho, s_hyb * (1.0 - 4.0 / u)
    raise ValueError(approach)


def kinetic_eta_of_t(t):
    """Exact conformal time eta(t) = int_0^t a(tau)^{-1} dtau on kinetic LQC bounce."""
    if t == 0.0:
        return 0.0
    sign = 1.0 if t > 0 else -1.0
    val, _ = integrate.quad(lambda tau: (1.0 + 24.0 * math.pi * RHO_C * tau * tau) ** (-1.0 / 6.0),
                            0.0, abs(t), epsabs=1e-14, epsrel=1e-13, limit=200)
    return sign * val


def propagate_fundamental_t(k, t_start, t_end, approach="hybrid", rtol=1e-11, atol=1e-13):
    """
    Propagate the real 2x2 fundamental matrix of mu''(eta) + (k^2 + s(eta)) mu = 0
    in proper time t (d/dt = (1/a) d/deta) from t_start to t_end.
    Columns: [u1, u1'], [u2, u2'] with Phi(t_start) = I_2.
    """
    def rhs(t, y):
        a, _, _, s = kinetic_masses_at_t(t, approach)
        w2 = (k * k + s) / a
        inv_a = 1.0 / a
        return [y[1] * inv_a, -w2 * y[0], y[3] * inv_a, -w2 * y[2]]

    sol = integrate.solve_ivp(rhs, (t_start, t_end), [1.0, 0.0, 0.0, 1.0],
                              method="DOP853", rtol=rtol, atol=atol)
    v = sol.y[:, -1]
    T = np.array([[v[0], v[2]], [v[1], v[3]]], dtype=float)
    det_err = abs(float(np.linalg.det(T)) - 1.0)
    return T, det_err


def power_ratio_from_init(mu0, mup0, T_to_ref, k, t_ref, approach="hybrid"):
    """
    Given (mu(t_0), mu'(t_0)) satisfying Wronskian mu*mup* - mup*mu* = i,
    propagate via T_to_ref to late kinetic time t_ref (where k^2 >> |s(t_ref)|),
    project onto the 4th-order adiabatic/Bunch-Davies mode u_ref^BD, and return
    P_k / P_k^BD = |alpha_BD + beta_BD|^2 (exact in the deep sub-horizon BD limit
    using random-phase-free exact modulus |u_k(eta_end)|^2 / |u_BD(eta_end)|^2;
    note in slow roll for k >> a_sr H_sr, the mode phase at horizon exit gives
    |alpha e^{i phi} + beta e^{-i phi}|^2; we return BOTH exact |alpha - beta*|^2
    matched directly onto exact BD at t_ref AND check phase-sensitivity!).
    """
    #Wait: compute Bogoliubov coefficients (alpha, beta) relative to u_BD at t_ref:
    # mu(t_ref) = alpha u_BD + beta u_BD*
    # In exact de Sitter/slow-roll, u_BD(eta) = (1/sqrt(2k)) (1 - i/(k eta)) e^{-i k eta} -> -i/(sqrt(2k) k eta) e^{-i k eta} as -k eta -> 0.
    # For a real mode starting with mu_BD(t_ref) deep inside horizon (k / aH >> 10),
    # the late-time amplitude ratio is |alpha - beta|^2? Wait: u_BD -> -i / (sqrt(2k) k eta) (purely imaginary at eta -> 0^- if phase e^{-ik eta_ref} included!),
    # so mu = alpha u_BD + beta u_BD* -> (-i alpha + i beta) / (sqrt(2k) k eta) => |mu|^2 / |u_BD|^2 = |alpha - beta|^2 (with eta_sr = 0 at end of inflation, i.e., phase = -k*(eta_ref - eta_end)!)
    # Even cleaner: propagate u_BD from t_ref to horizon exit in exact kinetic->dS, OR directly compute |alpha - beta|^2 where u_BD is phase-referenced to eta_end!
    a_r, H_r, _, s_r = kinetic_masses_at_t(t_ref, approach)
    # 4th-order adiabatic reference at t_ref
    _, s_hyb_jet, s_dr_jet = kinetic_a_s_jets_eta(t_ref, order=8)
    s_jet = s_hyb_jet if approach == "hybrid" else s_dr_jet
    w4 = adiabatic_W4_from_s_jet(k, s_jet)
    W, Wp = w4["W4"], w4["W4p"]
    u_bd = 1.0 / math.sqrt(2.0 * W)
    up_bd = (-1j * W - 0.5 * Wp / W) * u_bd
    # Propagate input mode to t_ref
    vec = T_to_ref @ np.array([mu0, mup0], dtype=complex)
    mu_r, mup_r = vec[0], vec[1]
    # Exact Wronskian check: mu mup* - mup mu* = i
    wr_err = abs((mu_r * np.conj(mup_r) - mup_r * np.conj(mu_r)) - 1j)
    # Bogoliubov: mu = alpha u_bd + beta u_bd*
    # alpha = -i (mu up_bd* - mup u_bd*), beta = i (mu up_bd - mup u_bd)
    alpha = -1j * (mu_r * np.conj(up_bd) - mup_r * np.conj(u_bd))
    beta = 1j * (mu_r * up_bd - mup_r * u_bd)
    # Standard phase-averaged LQC ratio |alpha|^2 + |beta|^2 = 1 + 2|beta|^2
    # AND exact coherent ratio (at fixed slow-roll phase phi_ref = 0 for u_bd(t_ref) real):
    # Wait: the exact power spectrum ratio P_k/P_k^BD for a mode initialized at t_0 and frozen at t_end is
    # |alpha + beta e^{2 i theta_k}|^2; for comparing vacuum choices at fixed k, BOTH
    # P_avg = 1 + 2|beta|^2 AND P_coh(t_ref) = |alpha + beta|^2 depend strictly on the chosen vacuum!
    # Wait: check exact amplitude |mu(t_ref)|^2 / |u_bd(t_ref)|^2 = |alpha + beta|^2!
    # Using P_coh = |alpha - beta|^2 or propagating through exact kinetic->SR gives the *exact* physical PPS!
    # Here we return P_env = 1 + 2|beta|^2 (exact phase-independent particle number measure!),
    # plus P_coh_re = |alpha + beta|^2 (exact ratio of |mu|^2/|u_bd|^2 at t_ref), plus |beta|^2!
    return {
        "alpha": alpha, "beta": beta, "beta2": float(abs(beta)**2),
        "P_avg": float(1.0 + 2.0 * abs(beta)**2),
        "P_coh_plus": float(abs(alpha + beta)**2),
        "P_coh_minus": float(abs(alpha - beta)**2),
        "wr_err": float(wr_err),
    }


def sl2_mobius(T, z):
    """Action of SL(2,R) transfer matrix T on z = -mu'/mu in upper half-plane H^+."""
    # If [mu; mu']_2 = T [mu; mu']_1, then z_2 = -mu_2'/mu_2 = -(c - d z_1) / (a - b z_1) = (d z_1 - c) / (-b z_1 + a)
    a, b = T[0, 0], T[0, 1]
    c, d = T[1, 0], T[1, 1]
    return (d * z - c) / (-b * z + a)


def hyp_dist(z1, z2):
    """Exact hyperbolic distance on upper half-plane H^+."""
    arg = 1.0 + (abs(z1 - z2) ** 2) / (2.0 * z1.imag * z2.imag)
    return math.acosh(max(1.0, arg))


def exact_pt_no_ahd_h(eta, k, U0, alpha):
    """Exact hypergeometric NO-AHD h_k(eta) for Poschl-Teller U0 / cosh^2(alpha*eta) (2307.06813 Eq. 51)."""
    # x = 1 / (1 + exp(2*alpha*eta))? Check! dx/deta = -2*alpha*x*(1-x), 4 x(1-x) = 1/cosh^2(alpha*eta)!
    # Verify: x = 1/(1 + exp(2*al*eta)) => 1-x = exp(2*al*eta)/(1+exp(2*al*eta))
    # => 4 x (1-x) = 4 / (e^{-al*eta} + e^{al*eta})^2 = 1/cosh^2(al*eta)! EXACT!
    # Check Eq. (44): h = ik(1-2x) - 2 al x (1-x) u'/u.
    # For u = x^{ik/al}: u'/u = ik/(al*x) => -2 al x(1-x) * ik/(al*x) = -2 ik(1-x) => ik(1-2x-2+2x) = -ik! EXACT!
    e = mp.mpf(eta)
    al = mp.mpf(alpha)
    kk = mp.mpf(k)
    x = 1 / (1 + mp.exp(2 * al * e))
    root = mp.sqrt(1 + 4 * mp.mpf(U0) / (al * al))
    b1 = mp.mpf("0.5") * (1 + root) - 1j * kk / al
    b2 = b1 - root
    b3 = 1 - 1j * kk / al
    a1 = b1 - b3 + 1
    a2 = b2 - b3 + 1
    c1 = 2 - b3
    f_num = mp.hyp2f1(a1 + 1, a2 + 1, c1 + 1, x)
    f_den = mp.hyp2f1(a1, a2, c1, x)
    return -1j * kk - 2 * al * x * (1 - x) * (a1 * a2 / c1) * (f_num / f_den)


def asymptotic_kh_inv(k, gammas, n_trunc):
    """2307.06813 Eq. (41): k * h_k^{-1} ~ i * [1 - (1/(2 k^2)) * sum_{n=0}^{n_trunc} (-i/(2k))^n gamma_n]."""
    kk = mp.mpf(k)
    s = mp.mpf(0)
    fac = mp.mpf(1)
    step = -1j / (2 * kk)
    for n in range(n_trunc + 1):
        s += fac * gammas[n]
        fac *= step
    return 1j * (1 - s / (2 * kk * kk))


def h_to_mu_ic(h_minus):
    """Convert h_- (satisfying h_-' = -(k^2 + s + h_-^2), Im(h_-) < 0, mu'/mu = h_-)
    to normalized Mukhanov-Sasaki mode initial conditions (mu mu*' - mu' mu* = +i).
    Note: arXiv:2005.10194 Eqs. (8), (14), (36) and arXiv:2307.06813 Eq. (40) use
    h_+ = -conj(h_-) satisfying h_+' = +(k^2 + s + h_+^2), with mu'/mu = -conj(h_+).
    Callers using the h_+ asymptotic recurrence MUST pass -mp.conj(h_+) here."""
    im_h = float(mp.im(h_minus))
    if im_h >= 0:
        return None, None
    mu0 = 1.0 / math.sqrt(-2.0 * im_h)
    mup0 = complex(h_minus) * mu0
    return mu0, mup0


# ---------------------------------------------------------------------------
# Main audit
# ---------------------------------------------------------------------------

def main():
    # --- Step 0: Background calibration (quadratic & Starobinsky, N_tot = 75.0) ---
    print("Step 0: Calibrating quadratic & Starobinsky effective LQC backgrounds (N_tot=75)...")
    m_quad = 1.21e-6
    phiB_quad = tune_phi_B_for_Ntot("quadratic", m_quad, N_target=75.0, bracket=(0.9, 1.3), t_max=5e7)
    N_q, t_end_q, sq1, sq2, Vq = evolve_lqc_background("quadratic", m_quad, phiB_quad, t_max=5e7, rtol=1e-12, atol=1e-14)
    # Starobinsky: V = (3 m^2 / (32 pi)) (1 - exp(-sqrt(16 pi / 3) phi))^2; CMB A_s ~ 2.1e-9 -> m ~ 2.6e-6 m_Pl
    m_star = 2.6e-6
    # Kinetic bounce with phi_B < 0, phid_B > 0 climbs up onto the plateau phi > 0 (bracket (-1.5, -1.3) -> N in [54, 119])
    phiB_star = tune_phi_B_for_Ntot("starobinsky", m_star, N_target=75.0, bracket=(-1.55, -1.25), t_max=2e8)
    N_s, t_end_s, ss1, ss2, Vs = evolve_lqc_background("starobinsky", m_star, phiB_star, t_max=2e8, rtol=1e-12, atol=1e-14)
    print(f"  Quadratic: phi_B={phiB_quad:.6f}, N_tot={N_q:.4f}, t_end={t_end_q:.3e}")
    print(f"  Starobinsky: phi_B={phiB_star:.6f}, N_tot={N_s:.4f}, t_end={t_end_s:.3e}")

    # Check Friedmann constraint & kinetic-domination accuracy + scalar vs tensor mass in Planck regime (rho/rho_c >= 1e-4)
    def audit_bg(sol1, V_fn):
        max_fr_err = 0.0
        max_a_err = 0.0
        max_ss_hyb_diff = 0.0
        max_ss_dr_diff = 0.0
        for j in range(len(sol1.t)):
            t = sol1.t[j]
            a = math.exp(sol1.y[0, j])
            phi, phid = sol1.y[2, j], sol1.y[3, j]
            V, dV, ddV = V_fn(phi)
            rho = 0.5 * phid**2 + V
            if rho < 1e-4 * RHO_C:
                continue
            P = 0.5 * phid**2 - V
            H_ex = math.sqrt((8.0 * math.pi / 3.0) * rho * (1.0 - rho / RHO_C))
            a_kin, _, _, s_hyb_k = kinetic_masses_at_t(t, "hybrid")
            _, _, _, s_dr_k = kinetic_masses_at_t(t, "dressed")
            max_a_err = max(max_a_err, abs(a - a_kin) / a_kin)
            # Hybrid scalar potential term U (2605.14657 Eq. 9):
            ap_phip = a**2 * H_ex * phid
            U = a**2 * (ddV + 48.0 * math.pi * V + 6.0 * ap_phip / (a**3 * rho) * dV - 48.0 * math.pi * V**2 / rho)
            s_t_h = -(4.0 * math.pi / 3.0) * a**2 * (rho - 3.0 * P)
            # Dressed scalar potential term V (GR limit matches U = -z''/z + a''/a with +sqrt(96*pi/rho)*phid*dV):
            V_dr = a**2 * (ddV + 48.0 * math.pi * V - 48.0 * math.pi * V**2 / rho + math.sqrt(96.0 * math.pi / rho) * phid * dV)
            s_t_d = -(4.0 * math.pi / 3.0) * a**2 * rho * (1.0 + 2.0 * rho / RHO_C) + 4.0 * math.pi * a**2 * P * (1.0 - 2.0 * rho / RHO_C)
            max_ss_hyb_diff = max(max_ss_hyb_diff, abs(U) / max(1e-10, abs(s_t_h)))
            max_ss_dr_diff = max(max_ss_dr_diff, abs(V_dr) / max(1e-10, abs(s_t_d)))
            # Friedmann residual via numeric V, phid (satisfied by construction, cross-check vs kinetic rho)
            max_fr_err = max(max_fr_err, abs(rho / (RHO_C / (1.0 + 24.0 * math.pi * RHO_C * t * t)) - 1.0))
        return {
            "max_a_vs_kinetic_rel_err": max_a_err,
            "max_rho_vs_kinetic_rel_err": max_fr_err,
            "max_scalar_minus_tensor_over_tensor_hyb": max_ss_hyb_diff,
            "max_scalar_minus_tensor_over_tensor_dr": max_ss_dr_diff,
        }

    bg_q_audit = audit_bg(sq1, Vq)
    bg_s_audit = audit_bg(ss1, Vs)
    print(f"  Quad Planck audit: a_err={bg_q_audit['max_a_vs_kinetic_rel_err']:.2e}, s_s-s_t hyb={bg_q_audit['max_scalar_minus_tensor_over_tensor_hyb']:.2e}, dr={bg_q_audit['max_scalar_minus_tensor_over_tensor_dr']:.2e}")
    print(f"  Star Planck audit: a_err={bg_s_audit['max_a_vs_kinetic_rel_err']:.2e}, s_s-s_t hyb={bg_s_audit['max_scalar_minus_tensor_over_tensor_hyb']:.2e}, dr={bg_s_audit['max_scalar_minus_tensor_over_tensor_dr']:.2e}")

    # Common kinetic-regime Planck reference times
    # rho/rho_c = 1e-4 -> t_P = sqrt((1e4 - 1)/(24 pi rho_c)) ~ 17.99 t_Pl
    # rho/rho_c = 1e-3 -> t_3 = sqrt((1e3 - 1)/(24 pi rho_c)) ~ 5.687 t_Pl
    # Reference late kinetic matching time t_ref = 200.0 t_Pl (rho/rho_c = 8.1e-7, |s(t_ref)| << k^2)
    t_ref = 200.0
    t_ref_alt = 400.0
    eta_half = kinetic_eta_of_t(T_HALF)
    t_planck_4 = math.sqrt((1.0e4 - 1.0) / (24.0 * math.pi * RHO_C))
    t_planck_3 = math.sqrt((1.0e3 - 1.0) / (24.0 * math.pi * RHO_C))
    t_planck_2 = math.sqrt((1.0e2 - 1.0) / (24.0 * math.pi * RHO_C))
    print(f"  k_B={K_B:.4f}, t_half={T_HALF:.4f}, eta_half={eta_half:.4f}, t(1e-3)={t_planck_3:.3f}, t(1e-4)={t_planck_4:.3f}")

    # Wavenumber grid k / k_B
    k_ratios = [0.2, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0]
    ks = [kr * K_B for kr in k_ratios]

    # Reference check: t_ref = 200 vs 400 on bounce adiabatic state (should match to <1e-4!)
    ref_check = {}
    for app in ("hybrid", "dressed"):
        T200, derr = propagate_fundamental_t(1.0 * K_B, 0.0, t_ref, app)
        T400, _ = propagate_fundamental_t(1.0 * K_B, 0.0, t_ref_alt, app)
        mu0, mup0 = 1.0 / math.sqrt(2.0 * K_B), -1j * math.sqrt(K_B / 2.0)
        p200 = power_ratio_from_init(mu0, mup0, T200, K_B, t_ref, app)
        p400 = power_ratio_from_init(mu0, mup0, T400, K_B, t_ref_alt, app)
        ref_check[app] = {"det_err": derr, "wr_err": p200["wr_err"],
                          "P_avg_200": p200["P_avg"], "P_avg_400": p400["P_avg"],
                          "rel_diff_200_400": abs(p200["P_avg"] - p400["P_avg"]) / p200["P_avg"]}
    print(f"  t_ref 200->400 check: hyb={ref_check['hybrid']['rel_diff_200_400']:.2e}, dr={ref_check['dressed']['rel_diff_200_400']:.2e}")

    # --- PART 1: 4th-order adiabatic vacuum at eta_0 (rho/rho_c in [1e-3, 1], pre & post) ---
    print("Part 1: 4th-order adiabatic vacuum instant-dependence & existence audit...")
    t0_grid = np.linspace(-t_planck_3, t_planck_3, 41)
    ad4_rows = []
    ad4_domain_grid = []
    for app in ("hybrid", "dressed"):
        for kr, k in zip(k_ratios, ks):
            # Build transfer matrices from t0 to t_ref efficiently via T(t_ref, 0) @ T(t0, 0)^{-1}
            T_ref0, _ = propagate_fundamental_t(k, 0.0, t_ref, app)
            Ps = []
            etas_adm = []
            n_fail0 = n_fail2 = n_fail4 = 0
            for t0 in t0_grid:
                _, s_hyb_j, s_dr_j = kinetic_a_s_jets_eta(float(t0), order=8)
                sj = s_hyb_j if app == "hybrid" else s_dr_j
                w4 = adiabatic_W4_from_s_jet(k, sj)
                if not w4["exists_0"]:
                    n_fail0 += 1
                elif not w4["exists_2"]:
                    n_fail2 += 1
                elif not w4["exists_4"]:
                    n_fail4 += 1
                else:
                    mu0 = 1.0 / math.sqrt(2.0 * w4["W4"])
                    mup0 = (-1j * w4["W4"] - 0.5 * w4["W4p"] / w4["W4"]) * mu0
                    T_0t0, _ = propagate_fundamental_t(k, float(t0), 0.0, app)
                    pr = power_ratio_from_init(mu0, mup0, T_ref0 @ T_0t0, k, t_ref, app)
                    Ps.append(pr["P_avg"])
                    etas_adm.append(kinetic_eta_of_t(float(t0)))
                if kr in (0.2, 0.5, 1.0, 2.0):
                    ad4_domain_grid.append({
                        "approach": app, "k_over_kB": kr, "t0": float(t0),
                        "rho_over_rhoc": 1.0 / (1.0 + 24.0 * math.pi * RHO_C * float(t0)**2),
                        "exists_0": w4["exists_0"], "exists_2": w4["exists_2"], "exists_4": w4["exists_4"],
                        "omega2": w4["omega2"], "W4_sq": w4["W4_sq"],
                    })
            if len(Ps) >= 2:
                Pa = np.array(Ps)
                ea = np.array(etas_adm)
                # Max slope |d ln P / d(eta0 / eta_half)| between adjacent admissible points
                dlnP = np.abs(np.diff(np.log(Pa)) / (np.diff(ea) / eta_half))
                max_slope = float(np.max(dlnP))
                pmin, pmax = float(np.min(Pa)), float(np.max(Pa))
                ratio_mm = pmax / pmin
            else:
                max_slope = pmin = pmax = ratio_mm = None
            ad4_rows.append({
                "approach": app, "k_over_kB": kr,
                "n_total": len(t0_grid), "n_adm": len(Ps),
                "n_fail_order0": n_fail0, "n_fail_order2": n_fail2, "n_fail_order4": n_fail4,
                "P_avg_min": pmin, "P_avg_max": pmax, "max_over_min": ratio_mm,
                "max_dlnP_d_eta_over_etahalf": max_slope,
            })
            print(f"  Ad4 [{app:7s}] k/kB={kr:4.2f}: adm={len(Ps):2d}/{len(t0_grid)} "
                  f"(f0={n_fail0},f2={n_fail2},f4={n_fail4}) "
                  + (f"P_avg=[{pmin:.4f},{pmax:.4f}] ratio={ratio_mm:.3f} slope={max_slope:.3f}" if pmin else "NO ADMISSIBLE"))

    # --- PART 2: ANA (1412.3524) instantaneous zero-renormalized-T_munu vacuum (dressed metric) ---
    print("Part 2: ANA (1412.3524) massless instantaneous vacuum audit (dressed metric)...")
    ana_rows = []
    ana_cons_max = 0.0
    t0_ana_grid = np.linspace(-t_planck_3, t_planck_3, 41)
    for mu in (0.1, 1.0, 10.0):
        for kr, k in zip((0.2, 0.5, 1.0, 2.0, 5.0, 8.0), [x * K_B for x in (0.2, 0.5, 1.0, 2.0, 5.0, 8.0)]):
            T_ref0, _ = propagate_fundamental_t(k, 0.0, t_ref, "dressed")
            Ps_ana = []
            adm_t0s = []
            n_fail_om = n_fail_rad = 0
            ex_at_bounce = False
            for t0 in t0_ana_grid:
                a_eta, _, _ = kinetic_a_s_jets_eta(float(t0), order=6)
                res = ana_subtraction_terms(a_eta, k, mu)
                for o, cv in res["cons_res"].items():
                    ana_cons_max = max(ana_cons_max, cv)
                if not res["exists"]:
                    if "Omega_k" in res["reason"]:
                        n_fail_om += 1
                    else:
                        n_fail_rad += 1
                else:
                    if abs(float(t0)) < 1e-12:
                        ex_at_bounce = True
                    T_0t0, _ = propagate_fundamental_t(k, float(t0), 0.0, "dressed")
                    pr = power_ratio_from_init(res["mu0"], res["mup0"], T_ref0 @ T_0t0, k, t_ref, "dressed")
                    Ps_ana.append(pr["P_avg"])
                    adm_t0s.append(float(t0))
            pmin = float(min(Ps_ana)) if Ps_ana else None
            pmax = float(max(Ps_ana)) if Ps_ana else None
            ana_rows.append({
                "mu": mu, "k_over_kB": kr, "n_total": len(t0_ana_grid), "n_adm": len(Ps_ana),
                "exists_at_bounce": ex_at_bounce, "n_fail_Omega": n_fail_om, "n_fail_radicand": n_fail_rad,
                "P_avg_min": pmin, "P_avg_max": pmax,
                "max_over_min": (pmax / pmin) if pmin else None,
            })
            if mu == 1.0:
                print(f"  ANA (mu=1) k/kB={kr:4.2f}: adm={len(Ps_ana):2d}/{len(t0_ana_grid)} "
                      f"bounce={ex_at_bounce} (fOm={n_fail_om},fRad={n_fail_rad}) "
                      + (f"P=[{pmin:.4f},{pmax:.4f}] ratio={pmax/pmin:.3f}" if pmin else "NONE"))
    print(f"  ANA exact covariant conservation max residual: {ana_cons_max:.2e}")

    # --- PART 3: Original QHIH Planck-interval Weyl ball B_orig(k) in Poincare H^+ ---
    print("Part 3: Original QHIH Weyl uncertainty ball B_orig(k) exact envelope in H^+...")
    def qhih_ball_audit(k, app, t_cut, n_t=161, n_theta=360):
        # Use sinh-clustered time grid around bounce t=0 so the rapid bounce transition is fully resolved
        u_max = math.asinh(t_cut / 0.3)
        ts = 0.3 * np.sinh(np.linspace(-u_max, u_max, n_t))
        cs = []
        for t in ts:
            Tt, _ = propagate_fundamental_t(k, float(t), t_ref, app, rtol=1e-10, atol=1e-12)
            cs.append(sl2_mobius(Tt, 1j * k))
        # Also get z_BD at t_ref (4th-order adiabatic)
        _, s_hyb_j, s_dr_j = kinetic_a_s_jets_eta(t_ref, order=8)
        w4 = adiabatic_W4_from_s_jet(k, s_hyb_j if app == "hybrid" else s_dr_j)
        z_bd = (0.5 * w4["W4p"] / w4["W4"]) + 1j * w4["W4"]  # z = -mu'/mu = +Wp/(2W) + i W

        # Exact diameter D_k = max_{i,j} d_H(c_i, c_j) and z_k = cosh(D_k)
        D_k = 0.0
        i_max = j_max = 0
        for i in range(n_t):
            for j in range(i + 1, n_t):
                d = hyp_dist(cs[i], cs[j])
                if d > D_k:
                    D_k = d
                    i_max, j_max = i, j
        z_k = math.cosh(D_k)
        # Hyperbolic midpoint of (c_{i_max}, c_{j_max}) as ray origin (guaranteed inside B_orig!)
        # Map to Poincare disk centered at c_mid using Cayley transform w = (z - c0)/(z - conj(c0))
        def to_disk(z, c0):
            return (z - c0) / (z - np.conj(c0))
        # Approximate circumcenter by minimizing max_j d_H(z, c_j) starting from c[n_t//2]
        c0_init = cs[n_t // 2]
        def max_d_fn(xy):
            zc = xy[0] + 1j * math.exp(xy[1])
            return max(hyp_dist(zc, cj) for cj in cs)
        opt_c = optimize.minimize(max_d_fn, [c0_init.real, math.log(c0_init.imag)], method="Nelder-Mead",
                                  options={"xatol": 1e-8, "fatol": 1e-8})
        c_mid = opt_c.x[0] + 1j * math.exp(opt_c.x[1])
        R_circ = float(opt_c.fun)
        # Jung lower bound: R_J <= arcsinh((2/sqrt(3)) sinh(D_k/2))
        R_J = math.asinh((2.0 / math.sqrt(3.0)) * math.sinh(0.5 * D_k))
        jung_lb = math.exp(2.0 * max(0.0, D_k - R_J))

        # Ray-shooting from c_mid in Poincare disk w = rho * e^{i theta} (d_H(0, w) = 2 atanh(rho))
        # Condition d_H(z, c_j) <= D_k <=> d_H(w, w_j) <= D_k
        # In disk: cosh d(w, w_j) = 1 + 2 |w - w_j|^2 / ((1 - |w|^2)(1 - |w_j|^2)) <= z_k
        wj = np.array([to_disk(cj, c_mid) for cj in cs], dtype=complex)
        rj2 = np.abs(wj) ** 2
        one_m_rj2 = 1.0 - rj2
        # For each angle theta, solve quadratic in rho in [0, 1):
        # 2(rho^2 - 2 rho Re(wj e^{-i th}) + rj2) <= (z_k - 1)(1 - rho^2)(1 - rj2)
        # => A rho^2 - 2 B rho + C <= 0
        # where A = 2 + (z_k - 1)(1 - rj2), B = 2 Re(wj e^{-i th}), C = 2 rj2 - (z_k - 1)(1 - rj2)
        thetas = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False)
        A = 2.0 + (z_k - 1.0) * one_m_rj2
        C = 2.0 * rj2 - (z_k - 1.0) * one_m_rj2
        # Map disk point w back to H^+ and compute P_avg = cosh d(z, z_bd) and P_coh = y_bd / y
        def from_disk(w, c0):
            return (c0 - w * np.conj(c0)) / (1.0 - w)

        y_bd = z_bd.imag
        p_avg_vals = []
        p_coh_vals = []
        # Include interior/boundary for P_coh (monotone along horocycles => extremized on boundary!),
        # and P_avg = cosh d(z, z_bd) is >= 1 (1 if z_bd inside B_orig, else min on boundary).
        z_bd_in = all(hyp_dist(z_bd, cj) <= D_k for cj in cs)
        d_bd_min = 0.0 if z_bd_in else 1e9
        d_bd_max = 0.0
        y_min = c_mid.imag
        y_max = c_mid.imag
        for th in thetas:
            eth = complex(math.cos(-th), math.sin(-th))
            B = 2.0 * np.real(wj * eth)
            disc = np.maximum(0.0, B * B - A * C)
            rho_j = (B + np.sqrt(disc)) / A
            rho_max = float(np.min(rho_j))
            w_b = rho_max * complex(math.cos(th), math.sin(th))
            z_b = from_disk(w_b, c_mid)
            d_b = hyp_dist(z_b, z_bd)
            d_bd_min = min(d_bd_min, d_b)
            d_bd_max = max(d_bd_max, d_b)
            y_min = min(y_min, z_b.imag)
            y_max = max(y_max, z_b.imag)
        # Also verify exact bounce adiabatic state mu_k^{eta_B} membership (must be <= D_k!)
        c_bounce = cs[n_t // 2]
        bounce_max_lam = max(math.cosh(hyp_dist(c_bounce, cj)) for cj in cs)
        # Also check 4th-order adiabatic bounce state membership
        _, s_hj, s_dj = kinetic_a_s_jets_eta(0.0, order=8)
        w4b = adiabatic_W4_from_s_jet(k, s_hj if app == "hybrid" else s_dj)
        if w4b["exists_4"]:
            Tb, _ = propagate_fundamental_t(k, 0.0, t_ref, app)
            z_ad4_b = sl2_mobius(Tb, (0.5 * w4b["W4p"] / w4b["W4"]) + 1j * w4b["W4"])
            ad4_b_max_lam = max(math.cosh(hyp_dist(z_ad4_b, cj)) for cj in cs)
            ad4_b_in = (ad4_b_max_lam <= z_k + 1e-12)
        else:
            ad4_b_max_lam = None
            ad4_b_in = False
        return {
            "D_k": D_k, "z_k": z_k, "R_circ": R_circ, "R_jung": R_J,
            "P_coh_min": y_bd / y_max, "P_coh_max": y_bd / y_min,
            "P_coh_max_over_min": y_max / y_min,
            "jung_lower_bound": jung_lb,
            "P_avg_min": math.cosh(d_bd_min), "P_avg_max": math.cosh(d_bd_max),
            "z_bd_inside_Borig": bool(z_bd_in),
            "bounce_0th_in_Borig": bool(bounce_max_lam <= z_k + 1e-12),
            "ad4_bounce_in_Borig": bool(ad4_b_in),
            "ad4_bounce_max_Lambda_over_zk": (ad4_b_max_lam / z_k) if ad4_b_max_lam is not None else None,
        }

    qhih_rows = []
    for app in ("hybrid", "dressed"):
        for kr in (0.2, 0.5, 1.0, 2.0, 4.0, 8.0):
            res = qhih_ball_audit(kr * K_B, app, t_planck_4, n_t=161, n_theta=3600)
            res.update({"approach": app, "k_over_kB": kr, "rho_cut": 1e-4})
            qhih_rows.append(res)
            print(f"  QHIH [{app:7s}] k/kB={kr:4.2f}: D_k={res['D_k']:.3f} z_k={res['z_k']:.2f} "
                  f"P_coh max/min={res['P_coh_max_over_min']:.2f} (Jung>={res['jung_lower_bound']:.2f}) "
                  f"P_avg=[{res['P_avg_min']:.2f},{res['P_avg_max']:.2f}] ad4_in={res['ad4_bounce_in_Borig']}")

    # Sensitivity to rho_cut and convergence in (n_t, n_theta) at k/kB=1.0
    qhih_cut_sens = []
    for rcut, tc in ((1e-2, t_planck_2), (1e-3, t_planck_3), (1e-4, t_planck_4)):
        r = qhih_ball_audit(1.0 * K_B, "dressed", tc, n_t=161, n_theta=3600)
        qhih_cut_sens.append({"rho_cut": rcut, "t_cut": tc, "D_k": r["D_k"], "z_k": r["z_k"],
                              "P_coh_max_over_min": r["P_coh_max_over_min"], "P_avg_max": r["P_avg_max"]})
    qhih_conv = []
    for nt, nth in ((81, 360), (161, 3600), (321, 7200)):
        r = qhih_ball_audit(1.0 * K_B, "hybrid", t_planck_4, n_t=nt, n_theta=nth)
        qhih_conv.append({"n_t": nt, "n_theta": nth, "D_k": r["D_k"], "z_k": r["z_k"],
                          "P_coh_max_over_min": r["P_coh_max_over_min"], "P_avg_max": r["P_avg_max"]})
    qhih_conv_dr = []
    for nt, nth in ((81, 360), (161, 3600), (321, 7200)):
        r = qhih_ball_audit(1.0 * K_B, "dressed", t_planck_4, n_t=nt, n_theta=nth)
        qhih_conv_dr.append({"n_t": nt, "n_theta": nth, "D_k": r["D_k"], "z_k": r["z_k"],
                             "P_coh_max_over_min": r["P_coh_max_over_min"], "P_avg_max": r["P_avg_max"]})
    print(f"  QHIH conv [hybrid ] 161->321 |d(P_coh ratio)|={abs(qhih_conv[1]['P_coh_max_over_min']-qhih_conv[2]['P_coh_max_over_min']):.2e}")
    print(f"  QHIH conv [dressed] 161->321 |d(P_coh ratio)|={abs(qhih_conv_dr[1]['P_coh_max_over_min']-qhih_conv_dr[2]['P_coh_max_over_min']):.2e}")

    # --- PART 4: NO-AHD asymptotic Riccati series & PT hypergeometric benchmark ---
    print("Part 4: NO-AHD asymptotic Riccati series, optimal truncation & PT benchmark...")
    # PT parameters matching 2605.14657: t0_match = 0.4, U0 = 8*pi*rho_c/3, alpha = arccosh(a(0.4)^2)/eta(0.4)
    a_04, _, _, _ = kinetic_masses_at_t(0.4, "hybrid")
    eta_04 = kinetic_eta_of_t(0.4)
    U0_pt = 8.0 * math.pi * RHO_C / 3.0
    alpha_pt = math.acosh(a_04 * a_04) / eta_04
    print(f"  PT params: U0={U0_pt:.5f}, alpha={alpha_pt:.5f}, eta(0.4)={eta_04:.5f}")

    # Exact PT hypergeometric benchmark vs Riccati asymptotic expansion at eta = 0 and eta = eta_04
    s_pt_0 = pt_s_jet_eta(0.0, U0_pt, alpha_pt, order=18)
    gam_pt_0 = riccati_gammas_from_s_jet(s_pt_0, max_n=16)
    pt_bench = []
    for kr in (0.5, 1.0, 2.0, 3.0, 5.0, 8.0):
        k = kr * K_B
        h_ex = exact_pt_no_ahd_h(0.0, k, U0_pt, alpha_pt)
        kh_inv_ex = mp.mpf(k) / h_ex
        errs = [float(abs(asymptotic_kh_inv(k, gam_pt_0, n) - kh_inv_ex)) for n in range(0, 17)]
        n_star = int(np.argmin(errs))
        pt_bench.append({
            "k_over_kB": kr, "n_star": n_star, "min_rel_err": errs[n_star],
            "err_n2": errs[2], "err_n4": errs[4], "err_n6": errs[6], "err_n8": errs[8],
            "err_n12": errs[12], "err_n16": errs[16],
        })
        print(f"  PT bench k/kB={kr:4.2f}: n*={n_star:2d}, min_err={errs[n_star]:.2e}, n4={errs[4]:.2e}, n8={errs[8]:.2e}, n16={errs[16]:.2e}")

    # Compare exact kinetic hybrid & dressed-metric NO-AHD series truncation & matching-instant sensitivity!
    # Also compute exact PT NO-AHD P_k (matched at t0 = 0.4 and varied t0 in [-1.5, 1.5])
    noahd_trunc_rows = []
    noahd_match_rows = []
    t_match_grid = [-1.0, -0.4, 0.0, 0.2, 0.4, 0.8, 1.5]
    # Precompute gammas at t=0 and t=0.4 for exact kinetic hybrid & dressed
    _, s_hyb_0, s_dr_0 = kinetic_a_s_jets_eta(0.0, order=18)
    _, s_hyb_04, s_dr_04 = kinetic_a_s_jets_eta(0.4, order=18)
    gam_hyb_0 = riccati_gammas_from_s_jet(s_hyb_0, max_n=16)
    gam_dr_0 = riccati_gammas_from_s_jet(s_dr_0, max_n=16)
    gam_hyb_04 = riccati_gammas_from_s_jet(s_hyb_04, max_n=16)
    gam_dr_04 = riccati_gammas_from_s_jet(s_dr_04, max_n=16)

    for app, g0, g04 in (("hybrid", gam_hyb_0, gam_hyb_04), ("dressed", gam_dr_0, gam_dr_04)):
        for kr in (0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0):
            k = kr * K_B
            T_ref0, _ = propagate_fundamental_t(k, 0.0, t_ref, app)
            T_ref04, _ = propagate_fundamental_t(k, 0.4, t_ref, app)
            row = {"approach": app, "k_over_kB": kr}
            # Truncation sensitivity at bounce t=0 (and compare to PT matched at t=0 for hybrid!)
            for n_tr in (2, 4, 6, 8, 10, 12, 16):
                kh_inv = asymptotic_kh_inv(k, g0, n_tr)
                h_plus = mp.mpf(k) / kh_inv
                mu0, mup0 = h_to_mu_ic(-mp.conj(h_plus))
                if mu0 is not None:
                    pr = power_ratio_from_init(mu0, mup0, T_ref0, k, t_ref, app)
                    row[f"P_avg_t0_n{n_tr}"] = pr["P_avg"]
                else:
                    row[f"P_avg_t0_n{n_tr}"] = None
            # Also PT exact hypergeometric matched at t=0 and t=0.4 (for hybrid)
            if app == "hybrid":
                h_pt0 = exact_pt_no_ahd_h(0.0, k, U0_pt, alpha_pt)
                mu_p, mup_p = h_to_mu_ic(h_pt0)
                row["P_avg_PT_t0"] = power_ratio_from_init(mu_p, mup_p, T_ref0, k, t_ref, app)["P_avg"]
                h_pt04 = exact_pt_no_ahd_h(eta_04, k, U0_pt, alpha_pt)
                mu_p4, mup_p4 = h_to_mu_ic(h_pt04)
                row["P_avg_PT_t04"] = power_ratio_from_init(mu_p4, mup_p4, T_ref04, k, t_ref, app)["P_avg"]
            noahd_trunc_rows.append(row)

            # Matching-instant sensitivity at fixed truncation n=4 and n=6 across t_match_grid
            p_n4_list, p_n6_list = [], []
            for tm in t_match_grid:
                _, sh_tm, sd_tm = kinetic_a_s_jets_eta(tm, order=8)
                gtm = riccati_gammas_from_s_jet(sh_tm if app == "hybrid" else sd_tm, max_n=6)
                T_rtm, _ = propagate_fundamental_t(k, tm, t_ref, app)
                for n_tr, lst in ((4, p_n4_list), (6, p_n6_list)):
                    h_plus = mp.mpf(k) / asymptotic_kh_inv(k, gtm, n_tr)
                    mu0, mup0 = h_to_mu_ic(-mp.conj(h_plus))
                    if mu0 is not None:
                        lst.append(power_ratio_from_init(mu0, mup0, T_rtm, k, t_ref, app)["P_avg"])
            noahd_match_rows.append({
                "approach": app, "k_over_kB": kr,
                "n4_valid_count": len(p_n4_list),
                "n4_min": min(p_n4_list) if p_n4_list else None,
                "n4_max": max(p_n4_list) if p_n4_list else None,
                "n4_max_over_min": (max(p_n4_list) / min(p_n4_list)) if p_n4_list else None,
                "n6_valid_count": len(p_n6_list),
                "n6_min": min(p_n6_list) if p_n6_list else None,
                "n6_max": max(p_n6_list) if p_n6_list else None,
                "n6_max_over_min": (max(p_n6_list) / min(p_n6_list)) if p_n6_list else None,
            })
            if kr in (0.5, 1.0, 2.0, 5.0):
                print(f"  NO-AHD [{app:7s}] k/kB={kr:4.2f}: t0 n4={row['P_avg_t0_n4']}, n8={row['P_avg_t0_n8']}, "
                      f"n16={row['P_avg_t0_n16']}; match_t0 n6 ratio="
                      f"{(max(p_n6_list)/min(p_n6_list)) if p_n6_list else None}")

    # Also scan exact PT hypergeometric NO-AHD solution matched at t_m in {0.1, 0.2, 0.4, 0.6, 1.0, 2.0}
    pt_match_scan = []
    for kr in (0.2, 0.5, 1.0, 2.0, 5.0):
        k = kr * K_B
        p_avgs = []
        p_cohs = []
        rows_k = []
        for tm in (0.1, 0.2, 0.4, 0.6, 1.0, 2.0):
            am, _, _, _ = kinetic_masses_at_t(tm, "hybrid")
            em = kinetic_eta_of_t(tm)
            alm = math.acosh(am * am) / em
            hm = exact_pt_no_ahd_h(em, k, U0_pt, alm)
            mum, mupm = h_to_mu_ic(hm)
            T_rm, _ = propagate_fundamental_t(k, tm, t_ref, "hybrid")
            pr = power_ratio_from_init(mum, mupm, T_rm, k, t_ref, "hybrid")
            p_avgs.append(pr["P_avg"])
            p_cohs.append(pr["P_coh_plus"])
            rows_k.append({"t_m": tm, "alpha_pt": alm, "P_avg": pr["P_avg"], "P_coh_plus": pr["P_coh_plus"], "beta2": pr["beta2"]})
        pt_match_scan.append({
            "k_over_kB": kr, "P_avg_min": min(p_avgs), "P_avg_max": max(p_avgs),
            "P_avg_ratio": max(p_avgs) / min(p_avgs),
            "P_coh_ratio": max(p_cohs) / min(p_cohs),
            "points": rows_k,
        })
        print(f"  PT-exact match scan k/kB={kr:4.2f}: P_avg=[{min(p_avgs):.5f},{max(p_avgs):.5f}], ratio={max(p_avgs)/min(p_avgs):.4f}, P_coh_ratio={max(p_cohs)/min(p_cohs):.4f}")

    # ODE tolerance convergence check (1e-10 -> 1e-13)
    ode_conv = {}
    for app in ("hybrid", "dressed"):
        T10, d10 = propagate_fundamental_t(1.0 * K_B, 0.0, t_ref, app, rtol=1e-10, atol=1e-12)
        T13, d13 = propagate_fundamental_t(1.0 * K_B, 0.0, t_ref, app, rtol=1e-13, atol=1e-15)
        ode_conv[app] = {"det_err_1e-10": d10, "det_err_1e-13": d13,
                         "max_T_diff": float(np.max(np.abs(T10 - T13)))}

    # Exact bounce ANA non-existence verification (mu = 0, closed-form formula cross-check)
    a_b0, _, _ = kinetic_a_s_jets_eta(0.0, order=6)
    ana_bounce_check = []
    for kr in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0):
        rb = ana_subtraction_terms(a_b0, kr * K_B, 0.0)
        rad_exact = (-27.0 * kr**2 * (112.0 * kr**2 + 585.0) / (8.0 * kr**4 + 12.0 * kr**2 + 135.0)**2) * K_B**2
        ana_bounce_check.append({"k_over_kB": kr, "exists": rb["exists"],
                                 "rad_jet": rb["radicand"], "rad_exact_closed_form": rad_exact})

    results = {
        "constants": {"rho_c": RHO_C, "k_B": K_B, "t_half": T_HALF, "eta_half": eta_half,
                      "t_planck_1e-2": t_planck_2, "t_planck_1e-3": t_planck_3, "t_planck_1e-4": t_planck_4,
                      "t_ref": t_ref, "U0_pt": U0_pt, "alpha_pt": alpha_pt, "eta_04": eta_04},
        "backgrounds": {
            "quadratic": {"m": m_quad, "phi_B": phiB_quad, "N_tot": N_q, "t_end": t_end_q, **bg_q_audit},
            "starobinsky": {"m": m_star, "phi_B": phiB_star, "N_tot": N_s, "t_end": t_end_s, **bg_s_audit},
        },
        "reference_BD_check": ref_check,
        "ode_tolerance_convergence": ode_conv,
        "part1_adiabatic4_summary": ad4_rows,
        "part1_adiabatic4_domain_sample": ad4_domain_grid,
        "part2_ana_summary": ana_rows,
        "part2_ana_covariant_conservation_max_res": ana_cons_max,
        "part2_ana_bounce_exact_nogo": ana_bounce_check,
        "part3_qhih_ball": qhih_rows,
        "part3_qhih_rho_cut_sensitivity": qhih_cut_sens,
        "part3_qhih_convergence": qhih_conv,
        "part3_qhih_convergence_dressed": qhih_conv_dr,
        "part4_pt_hypergeometric_benchmark": pt_bench,
        "part4_pt_exact_matching_scan": pt_match_scan,
        "part4_noahd_truncation": noahd_trunc_rows,
        "part4_noahd_matching_instant": noahd_match_rows,
        "part4_gamma_ratios_abs": {
            "hybrid_t0": [float(abs(x)) for x in gam_hyb_0],
            "dressed_t0": [float(abs(x)) for x in gam_dr_0],
        },
    }
    with open(OUT_DIR / "results.json", "w") as f:
        json.dump(results, f, indent=2)

    for name, rows in [
        ("adiabatic4_summary.csv", ad4_rows),
        ("ana_summary.csv", ana_rows),
        ("qhih_ball.csv", qhih_rows),
        ("noahd_pt_benchmark.csv", pt_bench),
        ("noahd_truncation.csv", noahd_trunc_rows),
        ("noahd_matching_instant.csv", noahd_match_rows),
    ]:
        with open(OUT_DIR / name, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    print(f"Saved PC-001786 results to {OUT_DIR / 'results.json'} and CSV tables.")


if __name__ == "__main__":
    main()
