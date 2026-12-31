#!/usr/bin/env python3
"""
Standalone reproducible solver for PC-001786 (partial result, revised after review):
Unified quantitative non-uniqueness, existence-domain, and instant-dependence audit
of four leading perturbation vacuum proposals on one fixed effective LQC background.

Proposals audited (hybrid & dressed-metric tensor and scalar modes):
  1. 4th-order adiabatic vacuum imposed at instant eta_0 (rho(eta_0)/rho_c in [1e-3, 1]):
     exact continuous admissible set A_4(k) under the natural linear-truncation
     Parker-Fulling positivity conditions (omega_k^2 > 0, (W_k^(2))^2 > 0, W_k^(4) > 0,
     where W_k^(4) = omega_k(1 + eps_2/2 + eps_4/2 - eps_2^2/8) enters the initial data),
     plus direct comparison with (i) the minimal set A_4^min(k) (dropping (W_k^(2))^2 > 0),
     (ii) the restricted set A_4^rest(k) = A_4(k) cap {W_{4,sq} > 0} adding the extra
     squared-frequency cut W_{4,sq} = omega_k^2(1 + eps_2 + eps_4) > 0 that does not enter
     the linear-truncation initial data, and (iii) the square-root convention sqrt(W_{4,sq}).
     Computes exact root locations, binding constraints, continuous inf/sup of P_avg over
     both A_4(k) (unbounded +inf for hybrid k/k_B <= 1.00 and dressed k/k_B <= 3.00) and
     A_4^rest(k), exact Delta t^(-3) blow-up scaling at k/k_B = 0.20 and dressed 2.00,
     critical wavenumbers, cutoff sensitivity (rho_cut/rho_c in {1e-2, 1e-3, 1e-4}), and
     uniform-grid convergence on both A_4(k) and A_4^rest(k).
  2. Agullo-Nelson-Ashtekar (ANA, arXiv:1412.3524) instantaneous zero-renormalized-T_munu
     vacuum for massless minimally coupled scalar (exact tensor mode on dressed metric):
     exact closed-form bounce no-go theorem (mu -> 0), covariant conservation check, and
     both 41-point uniform scan and exact continuous admissible-set suprema.
  3. Original Ashtekar-Gupt QHIH Planck-interval Weyl uncertainty ball B_orig(k)
     (arXiv:1610.09424, 2107.11054) computed exactly in the Poincare upper half-plane H^+
     as an intersection of geodesic disks: phase-independent P_avg range, exact half-period
     phase-sweep envelope [R_coh^{min-phi}, R_coh^{max-phi}] with phase-invariant Jung and
     circumradius lower bounds, direct late-time half-period verification, grid convergence
     at both k/k_B = 0.20 and 1.00, arXiv:2107.11054 cutoff check, N_tot in {65,70,75,80}
     physical sweep, AND exact post-horizon-exit frozen tensor (P_T) and scalar Mukhanov-
     Sasaki (P_R) power spectrum ratios on calibrated N_tot = 75 quadratic and Starobinsky
     inflationary backgrounds (k/(aH) = 1e-2, verified against 1e-3).
  4. NO-AHD asymptotic Riccati series (arXiv:2005.10194, 2307.06813, 2605.14657):
     exact recurrence gamma_0..gamma_16 via mpmath Taylor jets, optimal truncation n*(k),
     matching-instant eta_0 sensitivity, exact Poschl-Teller hypergeometric benchmark, and
     phase-independent + post-horizon-exit PT matching-instant scan.

Units: natural Planck units G = hbar = c = 1 (kappa = 8*pi, m_Pl = 1, rho_c = 0.41, a_B = 1).
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u solve_pc001786.py
"""

import csv
import json
import math
import os
import time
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
K_B = math.sqrt(KAPPA * RHO_C / 3.0)  # ~ 1.8533 m_Pl
T_HALF = 1.0 / math.sqrt(24.0 * math.pi * RHO_C)  # rho(t_half) = rho_c / 2


# ---------------------------------------------------------------------------
# Truncated Taylor-series (Jet) arithmetic in mpmath (50 dps) and fast float64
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
    n = len(f_t)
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
    Exact 50-digit conformal-time Taylor jets (coeffs of (eta-eta_0)^j / j!) for:
      a(eta), s_hyb(eta) = (8*pi/3)*a^2*rho, s_dr(eta) = (8*pi/3)*a^2*rho*(1 - 4*rho/rho_c)
    on the exact analytic kinetic-dominated LQC bounce.
    """
    n = order + 1
    rc = mp.mpf(RHO_C)
    c24 = 24 * mp.pi * rc
    t0 = mp.mpf(t0_val)
    u_t = [mp.mpf(0)] * n
    u_t[0] = 1 + c24 * t0 * t0
    if n > 1:
        u_t[1] = 2 * c24 * t0
    if n > 2:
        u_t[2] = c24
    a_t = jet_pow(u_t, mp.mpf(1) / 6)
    inv_u = jet_div([mp.mpf(1)] + [mp.mpf(0)] * (n - 1), u_t)
    u_m23 = jet_pow(u_t, -mp.mpf(2) / 3)
    s_hyb_t = jet_scale(u_m23, 8 * mp.pi * rc / 3)
    one_m_4u = jet_sub([mp.mpf(1)] + [mp.mpf(0)] * (n - 1), jet_scale(inv_u, mp.mpf(4)))
    s_dr_t = jet_mul(s_hyb_t, one_m_4u)

    a_eta = jet_deta_from_dt(a_t, a_t)
    s_hyb_eta = jet_deta_from_dt(s_hyb_t, a_t)
    s_dr_eta = jet_deta_from_dt(s_dr_t, a_t)
    return a_eta, s_hyb_eta, s_dr_eta


# Fast float64 jet helpers (used strictly for dense root-bracketing & interior search;
# every boundary root and edge limit is refined and verified in 50-digit mpmath!)
def _f_mul(a, b):
    n = len(a)
    out = [0.0] * n
    for i in range(n):
        tot = 0.0
        for j in range(i + 1):
            tot += a[j] * b[i - j]
        out[i] = tot
    return out


def _f_div(a, b):
    n = len(a)
    out = [0.0] * n
    b0 = b[0]
    for i in range(n):
        tot = a[i]
        for j in range(1, i + 1):
            tot -= b[j] * out[i - j]
        out[i] = tot / b0
    return out


def _f_pow(a, p):
    n = len(a)
    out = [0.0] * n
    out[0] = a[0] ** p
    for k in range(1, n):
        tot = 0.0
        for j in range(1, k + 1):
            tot += (p * j - (k - j)) * a[j] * out[k - j]
        out[k] = tot / (k * a[0])
    return out


def _f_deta_from_dt(f_t, a_t):
    n = len(f_t)
    cur = list(f_t)
    out = [0.0] * n
    fact = 1.0
    for m in range(n):
        out[m] = cur[0] / fact
        if m < n - 1:
            dcur = [(j + 1) * cur[j + 1] for j in range(n - 1)] + [0.0]
            cur = _f_mul(a_t, dcur)
            fact *= (m + 1)
    return out


def fast_kinetic_s_jet_eta(t0_val, approach, order=8):
    n = order + 1
    c24 = 24.0 * math.pi * RHO_C
    u_t = [0.0] * n
    u_t[0] = 1.0 + c24 * t0_val * t0_val
    u_t[1] = 2.0 * c24 * t0_val
    u_t[2] = c24
    a_t = _f_pow(u_t, 1.0 / 6.0)
    u_m23 = _f_pow(u_t, -2.0 / 3.0)
    c83 = 8.0 * math.pi * RHO_C / 3.0
    s_hyb_t = [c83 * x for x in u_m23]
    if approach == "hybrid":
        return _f_deta_from_dt(s_hyb_t, a_t)
    inv_u = _f_div([1.0] + [0.0] * (n - 1), u_t)
    one_m_4u = [1.0 - 4.0 * inv_u[0]] + [-4.0 * x for x in inv_u[1:]]
    s_dr_t = _f_mul(s_hyb_t, one_m_4u)
    return _f_deta_from_dt(s_dr_t, a_t)


def fast_kinetic_a_jet_eta(t0_val):
    c24 = 24.0 * math.pi * RHO_C
    u_t = [1.0 + c24 * t0_val * t0_val, 2.0 * c24 * t0_val, c24, 0.0, 0.0, 0.0]
    a_t = _f_pow(u_t, 1.0 / 6.0)
    return _f_deta_from_dt(a_t, a_t)


def fast_adiabatic_W4(k, s_jet):
    om2 = [k * k + s_jet[0]] + s_jet[1:7]
    if om2[0] <= 0.0:
        return {"exists_0": False, "exists_2": False, "exists_4": False,
                "exists_4_lin": False, "exists_4_sq": False, "exists_4_rest": False,
                "omega2": om2[0], "W2_sq": None, "W4_sq": None,
                "W4_trunc": None, "W4": None, "W4p": None, "W4p_raw": None}
    def d1(g):
        return [(j + 1) * g[j + 1] for j in range(len(g) - 1)] + [0.0]
    W0 = _f_pow(om2, 0.5)
    W0p = d1(W0)
    W0pp = d1(W0p)
    r0 = _f_div(W0p, W0)
    corr2 = [-0.5 * x + 0.75 * y for x, y in zip(_f_div(W0pp, W0), _f_mul(r0, r0))]
    W2_sq = [x + y for x, y in zip(om2, corr2)]
    ex2 = (W2_sq[0] > 0.0)
    eps2 = _f_div(corr2, om2)
    dW2 = [0.5 * x for x in _f_mul(W0, eps2)]
    dW2p = d1(dW2)
    dW2pp = d1(dW2p)
    dW2_ov_W0 = _f_div(dW2, W0)
    W0pp_ov_W0 = _f_div(W0pp, W0)
    t4_wpp = [x - y for x, y in zip(_f_div(dW2pp, W0), _f_mul(W0pp_ov_W0, dW2_ov_W0))]
    t2_r = [x - y for x, y in zip(_f_div(dW2p, W0), _f_mul(r0, dW2_ov_W0))]
    t4_r2 = [2.0 * x for x in _f_mul(r0, t2_r)]
    eps4_num = [-0.5 * x + 0.75 * y for x, y in zip(t4_wpp, t4_r2)]
    eps4 = _f_div(eps4_num, om2)
    one_e2_e4 = [1.0 + eps2[0] + eps4[0]] + [eps2[i] + eps4[i] for i in range(1, 7)]
    W4_sq_jet = _f_mul(om2, one_e2_e4)
    eps2_sq = _f_mul(eps2, eps2)
    W4_lin = [1.0 + 0.5 * eps2[0] + 0.5 * eps4[0] - 0.125 * eps2_sq[0]] + [
        0.5 * eps2[i] + 0.5 * eps4[i] - 0.125 * eps2_sq[i] for i in range(1, 7)
    ]
    W4_jet = _f_mul(W0, W4_lin)
    ex4_lin = (W4_jet[0] > 0.0)
    ex4_sq = (W4_sq_jet[0] > 0.0)
    ex4_rest = ex4_lin and ex4_sq
    return {
        "exists_0": True, "exists_2": ex2,
        "exists_4": ex4_lin, "exists_4_lin": ex4_lin, "exists_4_sq": ex4_sq, "exists_4_rest": ex4_rest,
        "omega2": om2[0], "W2_sq": W2_sq[0], "W4_sq": W4_sq_jet[0],
        "W4_trunc": W4_jet[0], "W4": W4_jet[0] if ex4_lin else None,
        "W4p": W4_jet[1] if ex4_lin else None, "W4p_raw": W4_jet[1],
    }


def fast_ana_terms(a_j, k, mu):
    """Fast float64 version of ana_subtraction_terms (for dense root bracketing & interior search)."""
    L = 6
    ap_j = [(j + 1) * a_j[j + 1] for j in range(L - 1)] + [0.0]
    app_j = [(j + 1) * ap_j[j + 1] for j in range(L - 1)] + [0.0]
    H_j = _f_div(ap_j, a_j)
    app_ov_a = _f_div(app_j, a_j)
    def t_d1(d):
        return {o + 1: [(m + 1) * j[m + 1] for m in range(L - 1)] + [0.0] for o, j in d.items() if o + 1 <= 5}
    def t_add(d1, d2, sc=1.0):
        out = dict(d1)
        for o, j in d2.items():
            out[o] = [x + sc * y for x, y in zip(out[o], j)] if o in out else [sc * y for y in j]
        return out
    def t_mul(d1, d2, max_o=4):
        out = {}
        for o1, j1 in d1.items():
            for o2, j2 in d2.items():
                if o1 + o2 <= max_o:
                    prod = _f_mul(j1, j2)
                    out[o1 + o2] = [x + y for x, y in zip(out[o1 + o2], prod)] if (o1 + o2) in out else prod
        return out
    def t_inv(d, max_o=4):
        inv0 = _f_div([1.0] + [0.0] * (L - 1), d[0])
        out = {0: inv0}
        for o in range(1, max_o + 1):
            tot = [0.0] * L
            for j in range(1, o + 1):
                if j in d and (o - j) in out:
                    p = _f_mul(d[j], out[o - j])
                    tot = [x + y for x, y in zip(tot, p)]
            if any(x != 0.0 for x in tot):
                out[o] = [-x for x in _f_mul(inv0, tot)]
        return out
    k2, mu2 = k * k, mu * mu
    a2 = _f_mul(a_j, a_j)
    w2_j = [k2 + mu2 * a2[0]] + [mu2 * x for x in a2[1:]]
    w_j = _f_pow(w2_j, 0.5)
    inv_w = t_inv({0: w_j}, max_o=4)
    w2_d = {0: w2_j}
    W = {0: w_j}
    for step in (2, 4):
        Wp = t_d1(W); Wpp = t_d1(Wp)
        invW = t_inv(W, max_o=step)
        r = t_mul(Wp, invW, max_o=step)
        rhs = t_add(w2_d, {2: [-x for x in app_ov_a]})
        rhs = t_add(rhs, t_mul({0: [-0.5] + [0.0] * (L - 1)}, t_mul(Wpp, invW, max_o=step), max_o=step))
        rhs = t_add(rhs, t_mul({0: [0.75] + [0.0] * (L - 1)}, t_mul(r, r, max_o=step), max_o=step))
        if step in rhs:
            rem = rhs[step]
            for j in range(2, step, 2):
                if j in W and (step - j) in W:
                    p = _f_mul(W[j], W[step - j])
                    rem = [x - y for x, y in zip(rem, p)]
            W[step] = [0.5 * x for x in _f_mul(rem, inv_w[0])]
    invW = t_inv(W, max_o=4); Wp = t_d1(W)
    half_Wp_W = t_mul({0: [0.5] + [0.0] * (L - 1)}, t_mul(Wp, invW, max_o=3), max_o=3)
    B = t_add(half_Wp_W, {1: H_j}); B2 = t_mul(B, B, max_o=4)
    br_rho = t_add(t_add(W, t_mul(B2, invW, max_o=4)), t_mul(w2_d, invW, max_o=4))
    w2_m = [w2_j[0] - 2.0 * k2 / 3.0] + w2_j[1:]
    br_p = t_add(t_add(W, t_mul(B2, invW, max_o=4)), t_mul({0: [-x for x in w2_m]}, invW, max_o=4))
    inv_4a4 = _f_div([0.25] + [0.0] * (L - 1), _f_mul(a2, a2))
    rho_d = t_mul({0: inv_4a4}, br_rho, max_o=4)
    p_d = t_mul({0: inv_4a4}, br_p, max_o=4)
    a0 = a_j[0]; a4 = a0 ** 4
    C_rho = k / (2.0 * a4) + ap_j[0] ** 2 / (4.0 * a0 ** 6 * k) + rho_d[4][0]
    C_p = k / (6.0 * a4) - (-3.0 * ap_j[0] ** 2 + 2.0 * a0 * app_j[0]) / (12.0 * k * a0 ** 6) + p_d[4][0]
    diff = C_rho - C_p
    if diff <= 0.0:
        return {"exists": False, "Omega_k": None, "radicand": None, "mu0": None, "mup0": None}
    Om = k2 / (3.0 * a4 * diff)
    rad = -k2 + 4.0 * a4 * C_rho * Om - Om * Om
    if rad < 0.0:
        return {"exists": False, "Omega_k": Om, "radicand": rad, "mu0": None, "mup0": None}
    sgn = 1.0 if ap_j[0] >= 0 else -1.0
    Vk = 2.0 * H_j[0] - 2.0 * sgn * math.sqrt(rad)
    mu0 = 1.0 / math.sqrt(2.0 * Om)
    mup0 = (-1j * Om + 0.5 * Vk) * mu0
    return {"exists": True, "Omega_k": Om, "radicand": rad, "mu0": mu0, "mup0": mup0}


def pt_s_jet_eta(eta0, U0, alpha, order=20):
    """Exact Taylor jet of Poschl-Teller U0 / cosh^2(alpha * eta) at eta0."""
    n = order + 1
    e0 = mp.mpf(eta0)
    al = mp.mpf(alpha)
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
    """Exact NO-AHD Riccati recurrence (2005.10194 Eq. 36 / 2307.06813 Eq. 42)."""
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
    Exact 50-digit 0th, 2nd, and 4th order adiabatic W_k(eta0) and W_k'(eta0) for
    mu'' + (k^2 + s) mu = 0 using strict Parker-Fulling adiabatic-order truncation.
    Returns both linear-truncation positivity (exists_4_lin: W_k^(4) > 0, which enters
    initial data) and the extra squared-frequency cut (exists_4_sq: W_{4,sq} > 0;
    exists_4_rest = exists_4_lin and exists_4_sq).
    """
    k2 = mp.mpf(k) ** 2
    om2 = [k2 + s_jet[0]] + s_jet[1:7]
    if om2[0] <= 0:
        return {"exists_0": False, "exists_2": False, "exists_4": False,
                "exists_4_lin": False, "exists_4_sq": False, "exists_4_rest": False,
                "omega2": float(om2[0]), "W2_sq": None, "W4_sq": None,
                "W4_trunc": None, "W4": None, "W4p": None, "W4p_raw": None}
    def d1(g):
        return [(j + 1) * g[j + 1] for j in range(len(g) - 1)] + [mp.mpf(0)]

    W0 = jet_sqrt(om2)
    W0p = d1(W0)
    W0pp = d1(W0p)
    r0 = jet_div(W0p, W0)
    corr2 = jet_add(jet_scale(jet_div(W0pp, W0), mp.mpf("-0.5")),
                    jet_scale(jet_mul(r0, r0), mp.mpf("0.75")))
    W2_sq = jet_add(om2, corr2)
    ex2 = (W2_sq[0] > 0)
    eps2 = jet_div(corr2, om2)
    dW2 = jet_scale(jet_mul(W0, eps2), mp.mpf("0.5"))
    dW2p = d1(dW2)
    dW2pp = d1(dW2p)
    t4_wpp = jet_sub(jet_div(dW2pp, W0), jet_mul(jet_div(W0pp, W0), jet_div(dW2, W0)))
    t2_r = jet_sub(jet_div(dW2p, W0), jet_mul(r0, jet_div(dW2, W0)))
    t4_r2 = jet_scale(jet_mul(r0, t2_r), mp.mpf(2))
    eps4_num = jet_add(jet_scale(t4_wpp, mp.mpf("-0.5")), jet_scale(t4_r2, mp.mpf("0.75")))
    eps4 = jet_div(eps4_num, om2)
    W4_sq_jet = jet_mul(om2, jet_add(jet_add([mp.mpf(1)] + [mp.mpf(0)] * 6, eps2), eps4))
    W4_lin = jet_add(
        jet_add([mp.mpf(1)] + [mp.mpf(0)] * 6, jet_scale(eps2, mp.mpf("0.5"))),
        jet_sub(jet_scale(eps4, mp.mpf("0.5")), jet_scale(jet_mul(eps2, eps2), mp.mpf("0.125")))
    )
    W4_jet = jet_mul(W0, W4_lin)
    ex4_lin = bool(W4_jet[0] > 0)
    ex4_sq = bool(W4_sq_jet[0] > 0)
    ex4_rest = ex4_lin and ex4_sq
    W4_val = float(W4_jet[0]) if ex4_lin else None
    W4p_val = float(W4_jet[1]) if ex4_lin else None
    return {
        "exists_0": True, "exists_2": bool(ex2),
        "exists_4": ex4_lin, "exists_4_lin": ex4_lin, "exists_4_sq": ex4_sq, "exists_4_rest": ex4_rest,
        "omega2": float(om2[0]), "W2_sq": float(W2_sq[0]), "W4_sq": float(W4_sq_jet[0]),
        "W4_trunc": float(W4_jet[0]), "W4": W4_val, "W4p": W4p_val,
        "W4p_raw": float(W4_jet[1]),
    }


def ana_subtraction_terms(a_eta, k, mu):
    """Exact 50-digit 4th-order adiabatic subtraction terms for ANA (1412.3524, xi=0, m=0)."""
    L = 6
    a_j = a_eta[:L]
    ap_j = [(j + 1) * a_j[j + 1] for j in range(L - 1)] + [mp.mpf(0)]
    app_j = [(j + 1) * ap_j[j + 1] for j in range(L - 1)] + [mp.mpf(0)]
    H_j = jet_div(ap_j, a_j)
    app_ov_a = jet_div(app_j, a_j)

    def t_d1(d):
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

    k2 = mp.mpf(k) ** 2
    mu2 = mp.mpf(mu) ** 2
    w2_j = jet_add([k2] + [mp.mpf(0)] * (L - 1), jet_scale(jet_mul(a_j, a_j), mu2))
    w_j = jet_sqrt(w2_j)
    w_d = {0: w_j}
    inv_w = t_inv(w_d, max_o=4)
    w2_d = {0: w2_j}

    W = {0: w_j}
    for step in (2, 4):
        Wp = t_d1(W)
        Wpp = t_d1(Wp)
        invW = t_inv(W, max_o=step)
        r = t_mul(Wp, invW, max_o=step)
        rhs = t_add(w2_d, {2: jet_scale(app_ov_a, -1)})
        rhs = t_add(rhs, t_mul({0: [mp.mpf("-0.5")] + [mp.mpf(0)] * (L - 1)}, t_mul(Wpp, invW, max_o=step), max_o=step))
        rhs = t_add(rhs, t_mul({0: [mp.mpf("0.75")] + [mp.mpf(0)] * (L - 1)}, t_mul(r, r, max_o=step), max_o=step))
        if step in rhs:
            rem = rhs[step]
            for j in range(2, step, 2):
                if j in W and (step - j) in W:
                    rem = jet_sub(rem, jet_mul(W[j], W[step - j]))
            W[step] = jet_scale(jet_mul(rem, inv_w[0]), mp.mpf("0.5"))

    invW = t_inv(W, max_o=4)
    Wp = t_d1(W)
    half_Wp_W = t_mul({0: [mp.mpf("0.5")] + [mp.mpf(0)] * (L - 1)}, t_mul(Wp, invW, max_o=3), max_o=3)
    B = t_add(half_Wp_W, {1: H_j})
    B2 = t_mul(B, B, max_o=4)
    bracket_rho = t_add(t_add(W, t_mul(B2, invW, max_o=4)), t_mul(w2_d, invW, max_o=4))
    w2_m_23k2 = jet_sub(w2_j, [mp.mpf(2) * k2 / 3] + [mp.mpf(0)] * (L - 1))
    bracket_p = t_add(t_add(W, t_mul(B2, invW, max_o=4)), t_mul({0: jet_scale(w2_m_23k2, -1)}, invW, max_o=4))
    inv_4a4 = jet_div([mp.mpf("0.25")] + [mp.mpf(0)] * (L - 1), jet_mul(jet_mul(a_j, a_j), jet_mul(a_j, a_j)))
    rho_d = t_mul({0: inv_4a4}, bracket_rho, max_o=4)
    p_d = t_mul({0: inv_4a4}, bracket_p, max_o=4)

    cons_res = {}
    for o in (0, 2, 4):
        drho = [(m + 1) * rho_d[o][m + 1] for m in range(L - 1)] + [mp.mpf(0)]
        cons = drho[0] + 3 * H_j[0] * (rho_d[o][0] + p_d[o][0])
        cons_res[o] = float(abs(cons))

    rho0_m0 = float(mp.mpf(k) / (2 * a_j[0] ** 4))
    p0_m0 = float(mp.mpf(k) / (6 * a_j[0] ** 4))
    rho2_m0 = float(ap_j[0] ** 2 / (4 * a_j[0] ** 6 * mp.mpf(k)))
    p2_m0 = float(-(-3 * ap_j[0] ** 2 + 2 * a_j[0] * app_j[0]) / (12 * mp.mpf(k) * a_j[0] ** 6))
    C_rho = rho0_m0 + rho2_m0 + float(rho_d[4][0])
    C_p = p0_m0 + p2_m0 + float(p_d[4][0])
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
    sign = 1.0 if ap_j[0] >= 0 else -1.0
    V_k = 2.0 * float(H_j[0]) - 2.0 * sign * math.sqrt(rad)
    mu0 = 1.0 / math.sqrt(2.0 * Om)
    mup0 = (-1j * Om + 0.5 * V_k) * mu0
    return {"exists": True, "reason": "ok", "C_rho": C_rho, "C_p": C_p,
            "Omega_k": Om, "V_k": V_k, "radicand": rad, "mu0": mu0, "mup0": mup0,
            "cons_res": cons_res, "rho4": float(rho_d[4][0]), "p4": float(p_d[4][0])}


# ---------------------------------------------------------------------------
# Background evolution (quadratic and Starobinsky) + mode propagators
# ---------------------------------------------------------------------------

def evolve_lqc_background(pot_type, m, phi_B, t_max=1.2e5, rtol=1e-12, atol=1e-14):
    """Evolve effective flat LQC background from t=0 (bounce, a=1, rho=rho_c) to end of inflation."""
    def V_and_dV(phi):
        if pot_type == "quadratic":
            return 0.5 * m**2 * phi**2, m**2 * phi, m**2
        elif pot_type == "starobinsky":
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

    sol1 = integrate.solve_ivp(rhs, (0.0, 500.0), y0, method="DOP853", rtol=rtol, atol=atol)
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
    """Propagate real 2x2 fundamental matrix of mu''(eta) + (k^2 + s(eta)) mu = 0."""
    if t_start == t_end:
        return np.eye(2, dtype=float), 0.0
    def rhs(t, y):
        a, _, _, s = kinetic_masses_at_t(t, approach)
        inv_a = 1.0 / a
        w2 = (k * k + s) * inv_a
        return [y[1] * inv_a, -w2 * y[0], y[3] * inv_a, -w2 * y[2]]

    sol = integrate.solve_ivp(rhs, (t_start, t_end), [1.0, 0.0, 0.0, 1.0],
                              method="DOP853", rtol=rtol, atol=atol)
    v = sol.y[:, -1]
    T = np.array([[v[0], v[2]], [v[1], v[3]]], dtype=float)
    det_err = abs(float(np.linalg.det(T)) - 1.0)
    return T, det_err


def propagate_batch_to_zero(k, t_list, approach="hybrid", rtol=1e-11, atol=1e-13):
    """Compute T(t -> 0) for every t in t_list in at most two DOP853 calls."""
    def rhs(t, y):
        a, _, _, s = kinetic_masses_at_t(t, approach)
        inv_a = 1.0 / a
        w2 = (k * k + s) * inv_a
        return [y[1] * inv_a, -w2 * y[0], y[3] * inv_a, -w2 * y[2]]

    pos_ts = sorted(set(float(t) for t in t_list if t >= 0.0))
    neg_ts = sorted(set(float(t) for t in t_list if t < 0.0), reverse=True)
    T_map = {}
    if pos_ts:
        sol_p = integrate.solve_ivp(rhs, (0.0, max(pos_ts)), [1.0, 0.0, 0.0, 1.0],
                                    t_eval=pos_ts, method="DOP853", rtol=rtol, atol=atol)
        for idx, tv in enumerate(sol_p.t):
            v = sol_p.y[:, idx]
            T_map[float(tv)] = np.array([[v[3], -v[2]], [-v[1], v[0]]], dtype=float)
    if neg_ts:
        sol_n = integrate.solve_ivp(rhs, (0.0, min(neg_ts)), [1.0, 0.0, 0.0, 1.0],
                                    t_eval=neg_ts, method="DOP853", rtol=rtol, atol=atol)
        for idx, tv in enumerate(sol_n.t):
            v = sol_n.y[:, idx]
            T_map[float(tv)] = np.array([[v[3], -v[2]], [-v[1], v[0]]], dtype=float)
    return T_map


def get_infl_bg_at_tref(pot_type, m, phi_B, t_ref=200.0):
    """Evolve inflationary background smoothly from bounce t=0 to t_ref."""
    is_quad = (pot_type == "quadratic")
    m2 = m * m
    gam = math.sqrt(16.0 * math.pi / 3.0)
    V0 = 3.0 * m2 / (32.0 * math.pi)
    Vb = 0.5 * m2 * phi_B * phi_B if is_quad else V0 * (1.0 - math.exp(-gam * phi_B)) ** 2
    y0 = [0.0, 0.0, phi_B, math.sqrt(2.0 * (RHO_C - Vb)), 0.0]

    def rhs1(t, y):
        ln_a, eta, phi, phid, H = y
        if is_quad:
            V, dV = 0.5 * m2 * phi * phi, m2 * phi
        else:
            em = math.exp(-gam * phi)
            V, dV = V0 * (1.0 - em) ** 2, 2.0 * V0 * gam * em * (1.0 - em)
        rho = 0.5 * phid * phid + V
        P = 0.5 * phid * phid - V
        return [H, math.exp(-ln_a), phid, -3.0 * H * phid - dV,
                -4.0 * math.pi * (rho + P) * (1.0 - 2.0 * rho / RHO_C)]

    sol = integrate.solve_ivp(rhs1, (0.0, t_ref), y0, method="DOP853", rtol=1e-13, atol=1e-15)
    return sol.y[:, -1]


def propagate_u_bd_to_freeze(k, app, pot_type, m, y_bg_tref, t_ref=200.0,
                             k_over_aH_target=1e-2, switch_ratio=20.0,
                             direct_only=False, mode_type="tensor"):
    """
    Propagate the 4th-order adiabatic Bunch-Davies reference mode u_BD(t_ref) on the full
    effective inflationary background from t_ref to post-horizon-exit freezing k/(aH) = target,
    for either tensor (mode_type='tensor') or scalar Mukhanov-Sasaki (mode_type='scalar',
    using s_hyb^(s) = s_hyb^(t) + U or s_dr^(s) = s_dr^(t) + V_dr, both identically equal
    to -z''/z in GR and completely regular across the inflaton turnaround phid = 0).
    """
    ln_a0, _, phi0, phid0, _ = y_bg_tref
    _, sh, sd = kinetic_a_s_jets_eta(t_ref, order=8)
    w4 = adiabatic_W4_from_s_jet(k, sh if app == "hybrid" else sd)
    W0, Wp0 = w4["W4"], w4["W4p"]

    k2 = k * k
    is_quad = (pot_type == "quadratic")
    m2 = m * m
    gam = math.sqrt(16.0 * math.pi / 3.0)
    V0 = 3.0 * m2 / (32.0 * math.pi)
    c83 = 8.0 * math.pi / 3.0
    c43 = 4.0 * math.pi / 3.0
    c4 = 4.0 * math.pi
    c48 = 48.0 * math.pi
    c96 = 96.0 * math.pi
    is_hyb = (app == "hybrid")
    is_scalar = (mode_type == "scalar")

    def s_eff(a, phi, phid, H, rho, P, V, dV, ddV):
        a2 = a * a
        if is_hyb:
            s_val = -c43 * a2 * (rho - 3.0 * P)
            if is_scalar:
                s_val += a2 * (ddV + c48 * V + 6.0 * H * phid / rho * dV - c48 * V * V / rho)
            return s_val
        else:
            r_rc = rho / RHO_C
            s_val = -c43 * a2 * rho * (1.0 + 2.0 * r_rc) + c4 * a2 * P * (1.0 - 2.0 * r_rc)
            if is_scalar:
                s_val += a2 * (ddV + c48 * V - c48 * V * V / rho + math.sqrt(c96 / rho) * phid * dV)
            return s_val

    def pot_eval(phi):
        if is_quad:
            return 0.5 * m2 * phi * phi, m2 * phi, m2
        em = math.exp(-gam * phi)
        return V0 * (1.0 - em) ** 2, 2.0 * V0 * gam * em * (1.0 - em), 2.0 * V0 * gam * gam * em * (2.0 * em - 1.0)

    def rhs_m(t, y):
        ln_a, phi, phid, ur, ui, upr, upi = y
        a = math.exp(ln_a)
        inv_a = 1.0 / a
        V, dV, ddV = pot_eval(phi)
        ke = 0.5 * phid * phid
        rho = ke + V
        P = ke - V
        H = math.sqrt(max(0.0, c83 * rho * (1.0 - rho / RHO_C)))
        w2_inv_a = (k2 + s_eff(a, phi, phid, H, rho, P, V, dV, ddV)) * inv_a
        return [H, phid, -3.0 * H * phid - dV, upr * inv_a, upi * inv_a, -w2_inv_a * ur, -w2_inv_a * ui]

    target_aH = k / k_over_aH_target

    if direct_only:
        passed_min = [False]
        def rhs_m_chk(t, y):
            V, _, _ = pot_eval(y[1])
            ke = 0.5 * y[2] * y[2]
            if ke - V < -0.5 * (ke + V):
                passed_min[0] = True
            return rhs_m(t, y)

        def stop_fr_d(t, y):
            if not passed_min[0]:
                return -1.0
            V, _, _ = pot_eval(y[1])
            rho = 0.5 * y[2] ** 2 + V
            H = math.sqrt(max(0.0, c83 * rho * (1.0 - rho / RHO_C)))
            return math.exp(y[0]) * H - target_aH
        stop_fr_d.terminal = True
        stop_fr_d.direction = 1
        u0 = 1.0 / math.sqrt(2.0 * W0)
        up0 = (-1j * W0 - 0.5 * Wp0 / W0) * u0
        solB = integrate.solve_ivp(rhs_m_chk, (t_ref, 3e7),
                                   [ln_a0, phi0, phid0, u0.real, u0.imag, up0.real, up0.imag],
                                   method="DOP853", rtol=1e-11, atol=1e-13, events=stop_fr_d)
        yf = solB.y_events[0][0]
        tf = float(solB.t_events[0][0])
    else:
        sw_aH = k / switch_ratio
        passed_min = [False]
        def rhs_ep(t, y):
            ln_a, phi, phid, W, Wp, th = y
            a = math.exp(ln_a)
            inv_a = 1.0 / a
            V, dV, ddV = pot_eval(phi)
            ke = 0.5 * phid * phid
            rho = ke + V
            P = ke - V
            if P < -0.5 * rho:
                passed_min[0] = True
            H = math.sqrt(max(0.0, c83 * rho * (1.0 - rho / RHO_C)))
            s_val = s_eff(a, phi, phid, H, rho, P, V, dV, ddV)
            Wpp = 1.5 * Wp * Wp / W + 2.0 * W * (k2 + s_val - W * W)
            return [H, phid, -3.0 * H * phid - dV, Wp * inv_a, Wpp * inv_a, W * inv_a]

        def stop_sw(t, y):
            if not passed_min[0]:
                return -1.0
            V, _, _ = pot_eval(y[1])
            rho = 0.5 * y[2] ** 2 + V
            H = math.sqrt(max(0.0, c83 * rho * (1.0 - rho / RHO_C)))
            return math.exp(y[0]) * H - sw_aH
        stop_sw.terminal = True
        stop_sw.direction = 1

        solA = integrate.solve_ivp(rhs_ep, (t_ref, 3e7), [ln_a0, phi0, phid0, W0, Wp0, 0.0],
                                   method="DOP853", rtol=1e-11, atol=1e-13, events=stop_sw)
        ya = solA.y_events[0][0]
        ta = float(solA.t_events[0][0])
        Wa, Wpa, tha = ya[3], ya[4], ya[5]
        ua = (1.0 / math.sqrt(2.0 * Wa)) * complex(math.cos(-tha), math.sin(-tha))
        upa = (-1j * Wa - 0.5 * Wpa / Wa) * ua

        def stop_fr(t, y):
            V, _, _ = pot_eval(y[1])
            rho = 0.5 * y[2] ** 2 + V
            H = math.sqrt(max(0.0, c83 * rho * (1.0 - rho / RHO_C)))
            return math.exp(y[0]) * H - target_aH
        stop_fr.terminal = True
        stop_fr.direction = 1

        solB = integrate.solve_ivp(rhs_m, (ta, 3e7),
                                   [ya[0], ya[1], ya[2], ua.real, ua.imag, upa.real, upa.imag],
                                   method="DOP853", rtol=1e-11, atol=1e-13, events=stop_fr)
        yf = solB.y_events[0][0]
        tf = float(solB.t_events[0][0])

    uf = complex(yf[3], yf[4])
    upf = complex(yf[5], yf[6])
    wr_err = abs((uf * np.conj(upf) - upf * np.conj(uf)) - 1j)
    phi_f = (-2.0 * math.atan2(uf.imag, uf.real)) % (2.0 * math.pi)
    return {"u_f": uf, "up_f": upf, "phi_freeze": phi_f, "t_freeze": tf,
            "N_freeze": float(yf[0]), "wr_err": float(wr_err)}


def power_ratio_from_init(mu0, mup0, T_to_ref, k, t_ref, approach="hybrid", u_bd_cache=None):
    """Propagate normalized (mu0, mup0) via T_to_ref and project onto u_BD(t_ref)."""
    if u_bd_cache is not None:
        u_bd, up_bd = u_bd_cache
    else:
        _, s_hyb_jet, s_dr_jet = kinetic_a_s_jets_eta(t_ref, order=8)
        s_jet = s_hyb_jet if approach == "hybrid" else s_dr_jet
        w4 = adiabatic_W4_from_s_jet(k, s_jet)
        W, Wp = w4["W4"], w4["W4p"]
        u_bd = 1.0 / math.sqrt(2.0 * W)
        up_bd = (-1j * W - 0.5 * Wp / W) * u_bd
    vec = T_to_ref @ np.array([mu0, mup0], dtype=complex)
    mu_r, mup_r = vec[0], vec[1]
    wr_err = abs((mu_r * np.conj(mup_r) - mup_r * np.conj(mu_r)) - 1j)
    alpha = -1j * (mu_r * np.conj(up_bd) - mup_r * np.conj(u_bd))
    beta = 1j * (mu_r * up_bd - mup_r * u_bd)
    return {
        "alpha": alpha, "beta": beta, "beta2": float(abs(beta)**2),
        "P_avg": float(1.0 + 2.0 * abs(beta)**2),
        "P_coh_plus": float(abs(alpha + beta)**2),
        "P_coh_minus": float(abs(alpha - beta)**2),
        "wr_err": float(wr_err),
    }


def sl2_mobius(T, z):
    a, b = T[0, 0], T[0, 1]
    c, d = T[1, 0], T[1, 1]
    return (d * z - c) / (-b * z + a)


def hyp_dist(z1, z2):
    arg = 1.0 + (abs(z1 - z2) ** 2) / (2.0 * z1.imag * z2.imag)
    return math.acosh(max(1.0, arg))


def exact_pt_no_ahd_h(eta, k, U0, alpha):
    """Exact hypergeometric NO-AHD h_-(eta) for Poschl-Teller U0 / cosh^2(alpha*eta) (2307.06813 Eq. 51)."""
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
    kk = mp.mpf(k)
    s = mp.mpf(0)
    fac = mp.mpf(1)
    step = -1j / (2 * kk)
    for n in range(n_trunc + 1):
        s += fac * gammas[n]
        fac *= step
    return 1j * (1 - s / (2 * kk * kk))


def h_to_mu_ic(h_minus):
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
    t_wall_start = time.time()

    # --- Step 0: Background calibration (quadratic & Starobinsky, N_tot = 75.0) ---
    print("Step 0: Calibrating quadratic & Starobinsky effective LQC backgrounds (N_tot=75)...")
    m_quad = 1.21e-6
    phiB_quad = tune_phi_B_for_Ntot("quadratic", m_quad, N_target=75.0, bracket=(0.9, 1.3), t_max=5e7)
    N_q, t_end_q, sq1, sq2, Vq = evolve_lqc_background("quadratic", m_quad, phiB_quad, t_max=5e7, rtol=1e-12, atol=1e-14)
    m_star = 2.6e-6
    phiB_star = tune_phi_B_for_Ntot("starobinsky", m_star, N_target=75.0, bracket=(-1.55, -1.25), t_max=2e8)
    N_s, t_end_s, ss1, ss2, Vs = evolve_lqc_background("starobinsky", m_star, phiB_star, t_max=2e8, rtol=1e-12, atol=1e-14)
    print(f"  Quadratic:   phi_B={phiB_quad:.6f}, N_tot={N_q:.4f}, t_end={t_end_q:.3e}")
    print(f"  Starobinsky: phi_B={phiB_star:.6f}, N_tot={N_s:.4f}, t_end={t_end_s:.3e}")

    def audit_bg(sol1, V_fn):
        max_fr_err = max_a_err = max_ss_hyb_diff = max_ss_dr_diff = 0.0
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
            a_kin, _, _, _ = kinetic_masses_at_t(t, "hybrid")
            max_a_err = max(max_a_err, abs(a - a_kin) / a_kin)
            ap_phip = a**2 * H_ex * phid
            U = a**2 * (ddV + 48.0 * math.pi * V + 6.0 * ap_phip / (a**3 * rho) * dV - 48.0 * math.pi * V**2 / rho)
            s_t_h = -(4.0 * math.pi / 3.0) * a**2 * (rho - 3.0 * P)
            V_dr = a**2 * (ddV + 48.0 * math.pi * V - 48.0 * math.pi * V**2 / rho + math.sqrt(96.0 * math.pi / rho) * phid * dV)
            s_t_d = -(4.0 * math.pi / 3.0) * a**2 * rho * (1.0 + 2.0 * rho / RHO_C) + 4.0 * math.pi * a**2 * P * (1.0 - 2.0 * rho / RHO_C)
            max_ss_hyb_diff = max(max_ss_hyb_diff, abs(U) / max(1e-10, abs(s_t_h)))
            max_ss_dr_diff = max(max_ss_dr_diff, abs(V_dr) / max(1e-10, abs(s_t_d)))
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

    t_ref = 200.0
    t_ref_alt = 400.0
    eta_half = kinetic_eta_of_t(T_HALF)
    t_planck_4 = math.sqrt((1.0e4 - 1.0) / (24.0 * math.pi * RHO_C))
    t_planck_3 = math.sqrt((1.0e3 - 1.0) / (24.0 * math.pi * RHO_C))
    t_planck_2 = math.sqrt((1.0e2 - 1.0) / (24.0 * math.pi * RHO_C))
    t_planck_2107 = math.sqrt((RHO_C / 1.0e-4 - 1.0) / (24.0 * math.pi * RHO_C))  # rho = 1e-4 rho_Pl
    print(f"  k_B={K_B:.4f}, t_half={T_HALF:.4f}, eta_half={eta_half:.4f}, t(1e-3)={t_planck_3:.3f}, t(1e-4)={t_planck_4:.3f}, t(2107)={t_planck_2107:.3f}")

    k_ratios = [0.2, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0]
    ks = [kr * K_B for kr in k_ratios]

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

    # Cross-check fast float64 jets (adiabatic & ANA) vs 50-digit mpmath jets
    max_fast_jet_rel_err = 0.0
    for app in ("hybrid", "dressed"):
        for t0 in (0.0, 0.1, 0.148, 0.5, 2.5):
            a_mp, sh, sd = kinetic_a_s_jets_eta(t0, order=8)
            w_mp = adiabatic_W4_from_s_jet(0.2 * K_B, sh if app == "hybrid" else sd)
            w_f = fast_adiabatic_W4(0.2 * K_B, fast_kinetic_s_jet_eta(t0, app, order=8))
            if w_mp["exists_0"]:
                sc = max(1.0, abs(w_mp["W4_sq"]), abs(w_mp["W4_trunc"]))
                err = max(abs(w_mp["W4_sq"] - w_f["W4_sq"]), abs(w_mp["W4_trunc"] - w_f["W4_trunc"])) / sc
                max_fast_jet_rel_err = max(max_fast_jet_rel_err, err)
            if app == "dressed" and t0 in (0.1, 0.5, 2.5):
                ra_mp = ana_subtraction_terms(a_mp, 0.2 * K_B, 1.0)
                ra_f = fast_ana_terms(fast_kinetic_a_jet_eta(t0), 0.2 * K_B, 1.0)
                if ra_mp["exists"] and ra_f["exists"]:
                    err_a = abs(ra_mp["Omega_k"] - ra_f["Omega_k"]) / max(1.0, abs(ra_mp["Omega_k"]))
                    max_fast_jet_rel_err = max(max_fast_jet_rel_err, err_a)
    assert max_fast_jet_rel_err < 1e-12, f"Fast jet mismatch: {max_fast_jet_rel_err}"
    print(f"  Fast float64 vs 50-dps mpmath jet max rel err: {max_fast_jet_rel_err:.2e}")

    # --- PART 1: 4th-order adiabatic vacuum — natural A_4(k) & restricted A_4^rest(k) audit ---
    print("Part 1: 4th-order adiabatic vacuum natural A_4(k) vs restricted A_4^rest(k) (+W_{4,sq}>0) audit...")
    u_br_max = math.asinh(t_planck_3 / 0.005)
    t_bracket_pos = 0.005 * np.sinh(np.linspace(0.0, u_br_max, 10001))
    s_jets_bracket = {
        app: [fast_kinetic_s_jet_eta(float(t), app, order=8) for t in t_bracket_pos]
        for app in ("hybrid", "dressed")
    }

    ad4_rows = []
    ad4_edge_details = []
    ad4_divergence_checks = []
    ad4_dressed_k2_divergence = None
    ad4_criterion_diffs_nat = []
    ad4_criterion_diffs_rest = []

    def analyze_ad4_domain(app, kr, k, require_W4_sq, T_ref0, u_bd_cache, collect_div_scaling=False):
        def pred(w):
            if require_W4_sq:
                return w["exists_0"] and w["exists_2"] and w["exists_4_rest"]
            return w["exists_0"] and w["exists_2"] and w["exists_4_lin"]

        def pred_no2(w):
            if require_W4_sq:
                return w["exists_0"] and w["exists_4_rest"]
            return w["exists_0"] and w["exists_4_lin"]

        adms = []
        no2_diff_ts = []
        for tv_b, sj in zip(t_bracket_pos, s_jets_bracket[app]):
            w = fast_adiabatic_W4(k, sj)
            ok_full = pred(w)
            ok_no2 = pred_no2(w)
            adms.append(ok_full)
            if ok_full != ok_no2:
                no2_diff_ts.append(float(tv_b))

        def is_adm_mp(t_mp):
            _, sh, sd = kinetic_a_s_jets_eta(t_mp, order=8)
            w = adiabatic_W4_from_s_jet(k, sh if app == "hybrid" else sd)
            return pred(w), w

        def refine_edge_mp(t_a, t_b, a_is_in):
            lo, hi = mp.mpf(t_a), mp.mpf(t_b)
            for _ in range(52):
                mid = mp.mpf("0.5") * (lo + hi)
                ok, _ = is_adm_mp(mid)
                if ok == a_is_in:
                    lo = mid
                else:
                    hi = mid
            t_in = lo if a_is_in else hi
            t_out = hi if a_is_in else lo
            _, w_out = is_adm_mp(t_out)
            _, w_in = is_adm_mp(t_in)
            if not w_out["exists_0"]:
                binding = "omega2"
            elif not w_out["exists_2"]:
                binding = "W2_sq"
            elif not require_W4_sq:
                binding = "W4_trunc"
            elif w_out["W4_sq"] <= 0.0 and w_out["W4_trunc"] > 0.0:
                binding = "W4_sq"
            elif w_out["W4_trunc"] <= 0.0 and w_out["W4_sq"] > 0.0:
                binding = "W4_trunc"
            else:
                binding = "W4_sq" if abs(w_in["W4_sq"]) < abs(w_in["W4_trunc"]) else "W4_trunc"
            return float(mp.mpf("0.5") * (lo + hi)), binding, w_in

        intervals_pos = []
        in_seg = False
        seg_a = seg_bind_a = seg_w_a = None
        seg_a_open = False
        for i, ok in enumerate(adms):
            if ok and not in_seg:
                in_seg = True
                if i == 0:
                    seg_a, seg_a_open, seg_bind_a, seg_w_a = 0.0, False, "bounce", None
                else:
                    te, bnd, win = refine_edge_mp(t_bracket_pos[i - 1], t_bracket_pos[i], False)
                    seg_a, seg_a_open, seg_bind_a, seg_w_a = te, True, bnd, win
            elif not ok and in_seg:
                in_seg = False
                te, bnd, win = refine_edge_mp(t_bracket_pos[i - 1], t_bracket_pos[i], True)
                intervals_pos.append((seg_a, te, seg_a_open, True, seg_bind_a, bnd, seg_w_a, win))
        if in_seg:
            intervals_pos.append((seg_a, t_planck_3, seg_a_open, False, seg_bind_a, "cutoff", seg_w_a, None))

        full_intervals = []
        for a, b, ao, bo, ba, bb, _, _ in reversed(intervals_pos):
            if a == 0.0:
                full_intervals.append((-b, b, bo, bo, bb, bb))
            else:
                full_intervals.append((-b, -a, bo, ao, bb, ba))
        for a, b, ao, bo, ba, bb, _, _ in intervals_pos:
            if a > 0.0:
                full_intervals.append((a, b, ao, bo, ba, bb))

        adm_frac = sum(b - a for a, b, _, _, _, _ in full_intervals) / (2.0 * t_planck_3)

        is_unbounded = False
        unbounded_edges = []
        for a, b, ao, bo, ba, bb, wa, wb in intervals_pos:
            if ao and ba == "W4_trunc":
                is_unbounded = True
                unbounded_edges.append((a, +1.0, wa))
            if bo and bb == "W4_trunc":
                is_unbounded = True
                unbounded_edges.append((b, -1.0, wb))

        def eval_P_single(t0, use_mp=False, allow_boundary_W4=False):
            if use_mp:
                _, sh, sd = kinetic_a_s_jets_eta(t0, order=8)
                w = adiabatic_W4_from_s_jet(k, sh if app == "hybrid" else sd)
            else:
                w = fast_adiabatic_W4(k, fast_kinetic_s_jet_eta(t0, app, order=8))
            if allow_boundary_W4:
                if not w["exists_0"] or w["W4_trunc"] is None or w["W4_trunc"] <= 0.0:
                    return None
                W4v, W4pv = w["W4_trunc"], w["W4p_raw"]
            else:
                if not pred(w):
                    return None
                W4v, W4pv = w["W4"], w["W4p"]
            mu0 = 1.0 / math.sqrt(2.0 * W4v)
            mup0 = (-1j * W4v - 0.5 * W4pv / W4v) * mu0
            T0, _ = propagate_fundamental_t(k, float(t0), 0.0, app)
            return power_ratio_from_init(mu0, mup0, T_ref0 @ T0, k, t_ref, app, u_bd_cache)["P_avg"]

        sample_ts = []
        for a, b, ao, bo, ba, bb in full_intervals:
            span = b - a
            n_pts = max(81, int(80 * span))
            if span < 0.5:
                n_pts = 161
            eps_a = 1e-7 if (ao and ba == "W4_trunc") else (1e-9 if ao else 0.0)
            eps_b = 1e-7 if (bo and bb == "W4_trunc") else (1e-9 if bo else 0.0)
            if a + eps_a < b - eps_b:
                pts = np.linspace(a + eps_a, b - eps_b, n_pts)
                sample_ts.extend(float(x) for x in pts)
            for eps in (1e-3, 1e-5, 1e-7):
                if ao and a + eps < b - eps_b:
                    sample_ts.append(a + eps)
                if bo and b - eps > a + eps_a:
                    sample_ts.append(b - eps)

        sample_ts = sorted(set(sample_ts))
        T_map = propagate_batch_to_zero(k, sample_ts, app)

        P_grid = []
        t_grid_valid = []
        for tv in sample_ts:
            w = fast_adiabatic_W4(k, fast_kinetic_s_jet_eta(tv, app, order=8))
            if not pred(w):
                continue
            mu0 = 1.0 / math.sqrt(2.0 * w["W4"])
            mup0 = (-1j * w["W4"] - 0.5 * w["W4p"] / w["W4"]) * mu0
            p = power_ratio_from_init(mu0, mup0, T_ref0 @ T_map[tv], k, t_ref, app, u_bd_cache)["P_avg"]
            P_grid.append(p)
            t_grid_valid.append(tv)

        P_arr = np.array(P_grid)
        t_arr = np.array(t_grid_valid)

        idx_min = int(np.argmin(P_arr))
        t_min_c = float(t_arr[idx_min])
        p_inf = float(P_arr[idx_min])
        t_at_inf = t_min_c
        for a, b, ao, bo, ba, bb in full_intervals:
            if a <= t_min_c <= b:
                lo = max(a + (1e-8 if ao else 0.0), t_arr[max(0, idx_min - 2)])
                hi = min(b - (1e-8 if bo else 0.0), t_arr[min(len(t_arr) - 1, idx_min + 2)])
                if hi > lo + 1e-10:
                    res_min = optimize.minimize_scalar(
                        lambda x: eval_P_single(x) or 1e99, bounds=(lo, hi), method="bounded",
                        options={"xatol": 1e-10}
                    )
                    if res_min.fun < p_inf:
                        p_inf = float(res_min.fun)
                        t_at_inf = float(res_min.x)
                break

        cand_max = []
        idx_max = int(np.argmax(P_arr))
        t_max_g = float(t_arr[idx_max])
        cand_max.append((float(P_arr[idx_max]), t_max_g, "interior"))
        for a, b, ao, bo, ba, bb in full_intervals:
            if a <= t_max_g <= b:
                lo = max(a + (1e-7 if ao else 0.0), t_arr[max(0, idx_max - 2)])
                hi = min(b - (1e-7 if bo else 0.0), t_arr[min(len(t_arr) - 1, idx_max + 2)])
                if hi > lo + 1e-10:
                    res_max = optimize.minimize_scalar(
                        lambda x: -(eval_P_single(x) or -1e99), bounds=(lo, hi), method="bounded",
                        options={"xatol": 1e-10}
                    )
                    if -res_max.fun > cand_max[-1][0]:
                        cand_max.append((float(-res_max.fun), float(res_max.x), "interior"))
                break

        edge_records_k = []
        for a, b, ao, bo, ba, bb in full_intervals:
            for side, te, is_open, bnd, sgn_in in (("L", a, ao, ba, +1.0), ("R", b, bo, bb, -1.0)):
                if not is_open:
                    continue
                if bnd == "W4_trunc":
                    edge_records_k.append({
                        "t_edge": te, "binding": bnd, "P_avg_limit": "inf",
                        "note": "W_k^(4) -> 0+ transversely with W_k^(4)' != 0"
                    })
                    continue
                p_lim = eval_P_single(te, use_mp=True, allow_boundary_W4=True)
                p_near = eval_P_single(te + sgn_in * 1e-8, use_mp=True, allow_boundary_W4=False)
                assert p_lim is not None and p_near is not None
                rel_edge_conv = abs(p_lim - p_near) / p_lim
                assert rel_edge_conv < 1e-5
                edge_records_k.append({
                    "t_edge": te, "binding": bnd, "P_avg_limit": p_lim,
                    "P_avg_at_1e-8": p_near, "rel_diff_1e-8": rel_edge_conv,
                })
                cand_max.append((p_lim, te, f"edge_{bnd}"))

        div_scaling_records = []
        if is_unbounded:
            outer_a = intervals_pos[-1][0]
            outer_open_div = (intervals_pos[-1][2] and intervals_pos[-1][4] == "W4_trunc")
            if outer_open_div:
                outer_sup_ratio = "inf"
            else:
                p_outer_vals = [float(pv) for tv, pv in zip(t_arr, P_arr) if abs(tv) >= outer_a]
                for er in edge_records_k:
                    if abs(abs(er["t_edge"]) - outer_a) < 1e-9 and er["P_avg_limit"] != "inf":
                        p_outer_vals.append(float(er["P_avg_limit"]))
                outer_sup_ratio = float(max(p_outer_vals) / p_inf)

            if collect_div_scaling:
                for t_div, sgn_in_pos, _ in unbounded_edges:
                    for sign_branch in (+1.0, -1.0):
                        pts_div = []
                        for dt_eps in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8):
                            t_test = sign_branch * (t_div + sgn_in_pos * dt_eps)
                            _, sh, sd = kinetic_a_s_jets_eta(t_test, order=8)
                            w_t = adiabatic_W4_from_s_jet(k, sh if app == "hybrid" else sd)
                            p_t = eval_P_single(t_test, use_mp=True)
                            pts_div.append({
                                "t0": t_test, "delta_t": dt_eps, "W4": w_t["W4"],
                                "W4p": w_t["W4p"], "W4_sq": w_t["W4_sq"], "W2_sq": w_t["W2_sq"],
                                "P_avg": p_t, "P_avg_times_dt3": p_t * (dt_eps ** 3),
                            })
                        div_scaling_records.append({
                            "approach": app, "k_over_kB": kr,
                            "criterion": "restricted_W4sq" if require_W4_sq else "natural",
                            "t_edge_signed": sign_branch * t_div,
                            "t_edge_abs": t_div,
                            "approach_from_pos_side": bool(sgn_in_pos > 0),
                            "scaling_check": pts_div,
                        })
            p_sup_out = "inf"
            sup_over_inf_out = "inf"
            t_at_sup = unbounded_edges[0][0] if app == "hybrid" else -unbounded_edges[0][0]
            binding_at_sup = "W4_trunc"
            max_slope_out = "inf"
        else:
            p_sup_val, t_at_sup, binding_at_sup = max(cand_max, key=lambda x: x[0])
            p_sup_out = float(p_sup_val)
            sup_over_inf_out = float(p_sup_val / p_inf)
            outer_sup_ratio = sup_over_inf_out
            max_slope_val = 0.0
            for a, b, ao, bo, ba, bb in full_intervals:
                mask = (t_arr >= a) & (t_arr <= b)
                ts_seg = t_arr[mask]
                ps_seg = P_arr[mask]
                if len(ts_seg) >= 2:
                    a_mid = np.array([kinetic_masses_at_t(0.5 * (ts_seg[j] + ts_seg[j + 1]), app)[0]
                                      for j in range(len(ts_seg) - 1)])
                    d_eta = np.diff(ts_seg) / a_mid
                    slopes = np.abs(np.diff(np.log(ps_seg)) / (d_eta / eta_half))
                    max_slope_val = max(max_slope_val, float(np.max(slopes)))
            if binding_at_sup.startswith("edge_"):
                sgn_in = +1.0 if any(abs(t_at_sup - a) < 1e-9 for a, _, _, _, _, _ in full_intervals) else -1.0
                dt_s = 1e-6
                p1 = eval_P_single(t_at_sup + sgn_in * dt_s)
                p2 = eval_P_single(t_at_sup + sgn_in * 2.0 * dt_s)
                if p1 and p2:
                    a_m = kinetic_masses_at_t(t_at_sup + sgn_in * 1.5 * dt_s, app)[0]
                    sl_e = abs(math.log(p2) - math.log(p1)) / ((dt_s / a_m) / eta_half)
                    max_slope_val = max(max_slope_val, sl_e)
            max_slope_out = float(max_slope_val)

        intervals_str = "; ".join(f"[{a:.6f}, {b:.6f}]" for a, b, *_ in intervals_pos)
        div_edges_str = "; ".join(f"{e[0]:.6f}" for e in unbounded_edges)
        return {
            "adm_frac": float(adm_frac),
            "n_intervals_pos": len(intervals_pos),
            "intervals_pos": intervals_str,
            "intervals_pos_raw": [[float(a), float(b)] for a, b, *_ in intervals_pos],
            "divergence_edges_pos": div_edges_str,
            "divergence_edges_raw": [float(e[0]) for e in unbounded_edges],
            "binding_at_sup": binding_at_sup,
            "is_unbounded": bool(is_unbounded),
            "P_avg_inf": float(p_inf),
            "t_at_inf": float(t_at_inf),
            "P_avg_sup": p_sup_out,
            "t_at_sup": float(t_at_sup),
            "sup_over_inf": sup_over_inf_out,
            "outer_branch_sup_over_inf": outer_sup_ratio,
            "max_dlnP_d_eta_over_etahalf": max_slope_out,
            "edges": edge_records_k,
            "no2_diff_ts": no2_diff_ts,
            "div_scaling": div_scaling_records,
        }

    for app in ("hybrid", "dressed"):
        for kr, k in zip(k_ratios, ks):
            _, sh_r, sd_r = kinetic_a_s_jets_eta(t_ref, order=8)
            w4_r = adiabatic_W4_from_s_jet(k, sh_r if app == "hybrid" else sd_r)
            u_bd_r = 1.0 / math.sqrt(2.0 * w4_r["W4"])
            up_bd_r = (-1j * w4_r["W4"] - 0.5 * w4_r["W4p"] / w4_r["W4"]) * u_bd_r
            u_bd_cache = (u_bd_r, up_bd_r)
            T_ref0, _ = propagate_fundamental_t(k, 0.0, t_ref, app)

            want_div_nat = (kr == 0.2) or (app == "dressed" and kr == 2.0)
            nat = analyze_ad4_domain(app, kr, k, require_W4_sq=False, T_ref0=T_ref0,
                                     u_bd_cache=u_bd_cache, collect_div_scaling=want_div_nat)
            if nat["no2_diff_ts"]:
                ad4_criterion_diffs_nat.append({
                    "approach": app, "k_over_kB": kr, "n_diff_pts": len(nat["no2_diff_ts"]),
                    "t_range_pos": [min(nat["no2_diff_ts"]), max(nat["no2_diff_ts"])],
                })
            ad4_divergence_checks.extend(nat["div_scaling"])

            # Check if restricted set (+W_{4,sq} > 0) differs anywhere on the bracket grid
            rest_differs = any(
                (w["exists_0"] and w["exists_2"] and w["exists_4_lin"]) !=
                (w["exists_0"] and w["exists_2"] and w["exists_4_rest"])
                for w in (fast_adiabatic_W4(k, sj) for sj in s_jets_bracket[app])
            )
            if rest_differs:
                want_div_rest = (app == "dressed" and kr == 2.0)
                rest = analyze_ad4_domain(app, kr, k, require_W4_sq=True, T_ref0=T_ref0,
                                          u_bd_cache=u_bd_cache, collect_div_scaling=want_div_rest)
                if rest["no2_diff_ts"]:
                    ad4_criterion_diffs_rest.append({
                        "approach": app, "k_over_kB": kr, "n_diff_pts": len(rest["no2_diff_ts"]),
                        "t_range_pos": [min(rest["no2_diff_ts"]), max(rest["no2_diff_ts"])],
                    })
                if app == "dressed" and kr == 2.0 and rest["div_scaling"]:
                    # Keep the pre-bounce (-t_edge) scaling check for backward-compatible key
                    pre_rec = [x for x in rest["div_scaling"] if x["t_edge_signed"] < 0][0]
                    ad4_dressed_k2_divergence = {
                        "approach": app, "k_over_kB": kr, "t_edge_abs": pre_rec["t_edge_abs"],
                        "inner_island_pos": rest["intervals_pos_raw"][0],
                        "outer_branch_pos": rest["intervals_pos_raw"][-1],
                        "scaling_check": pre_rec["scaling_check"],
                    }
            else:
                rest = nat

            ad4_rows.append({
                "approach": app, "k_over_kB": kr,
                "adm_frac": nat["adm_frac"],
                "n_intervals_pos": nat["n_intervals_pos"],
                "intervals_pos": nat["intervals_pos"],
                "divergence_edges_pos": nat["divergence_edges_pos"],
                "binding_at_sup": nat["binding_at_sup"],
                "is_unbounded": nat["is_unbounded"],
                "P_avg_inf": nat["P_avg_inf"],
                "t_at_inf": nat["t_at_inf"],
                "P_avg_sup": nat["P_avg_sup"],
                "t_at_sup": nat["t_at_sup"],
                "sup_over_inf": nat["sup_over_inf"],
                "max_dlnP_d_eta_over_etahalf": nat["max_dlnP_d_eta_over_etahalf"],
                "rest_adm_frac": rest["adm_frac"],
                "rest_intervals_pos": rest["intervals_pos"],
                "rest_binding_at_sup": rest["binding_at_sup"],
                "rest_is_unbounded": rest["is_unbounded"],
                "rest_P_avg_inf": rest["P_avg_inf"],
                "rest_P_avg_sup": rest["P_avg_sup"],
                "rest_t_at_sup": rest["t_at_sup"],
                "rest_sup_over_inf": rest["sup_over_inf"],
                "rest_outer_branch_sup_over_inf": rest["outer_branch_sup_over_inf"],
            })
            ad4_edge_details.append({
                "approach": app, "k_over_kB": kr,
                "natural_intervals_pos": nat["intervals_pos_raw"],
                "natural_divergence_edges_pos": nat["divergence_edges_raw"],
                "natural_edges": nat["edges"],
                "restricted_intervals_pos": rest["intervals_pos_raw"],
                "restricted_edges": rest["edges"],
            })
            if nat["is_unbounded"]:
                rest_tag = "+inf (outer=" + f"{rest['outer_branch_sup_over_inf']:.2f})" if rest["is_unbounded"] else f"{rest['sup_over_inf']:.2f} at t={rest['t_at_sup']:+.6f}"
                print(f"  Ad4 [{app:7s}] k/kB={kr:4.2f}: NAT adm={nat['adm_frac']:.4f} UNBOUNDED (W4=0 at {nat['divergence_edges_pos']}) | REST(+W4sq)={rest_tag}")
            else:
                print(f"  Ad4 [{app:7s}] k/kB={kr:4.2f}: NAT=REST adm={nat['adm_frac']:.4f} | P_avg=[{nat['P_avg_inf']:.5f}, {nat['P_avg_sup']:.4f}] sup/inf={nat['sup_over_inf']:.4f}")

    print(f"  Part 1 criterion robustness (dropping (W_k^(2))^2>0): NAT differs on {len(ad4_criterion_diffs_nat)}/18 pairs, REST on {len(ad4_criterion_diffs_rest)}/18 pairs")

    # Critical wavenumbers separating unbounded vs fully-admissible finite regimes (continuous in t)
    t_crit_scan = 0.005 * np.sinh(np.linspace(0.0, u_br_max, 2001))
    ad4_crit_k = {}
    for app in ("hybrid", "dressed"):
        sj_c = [fast_kinetic_s_jet_eta(float(t), app, order=8) for t in t_crit_scan]
        for key, label in (("W4_trunc", "lin"), ("W4_sq", "sqrt")):
            lo_k = 0.5 if app == "hybrid" else 2.5
            hi_k = 2.0 if app == "hybrid" else 5.0
            def min_k_cont(kr_v):
                kk = kr_v * K_B
                vals_k = []
                for sj_i in sj_c:
                    w_i = fast_adiabatic_W4(kk, sj_i)
                    if not w_i["exists_0"]:
                        return -1e9, 0.0
                    vals_k.append(w_i[key])
                idx_m = int(np.argmin(vals_k))
                if idx_m == 0:
                    return float(vals_k[0]), 0.0
                t_lo_b = float(t_crit_scan[max(0, idx_m - 2)])
                t_hi_b = float(t_crit_scan[min(len(t_crit_scan) - 1, idx_m + 2)])
                res_m = optimize.minimize_scalar(
                    lambda tv: fast_adiabatic_W4(kk, fast_kinetic_s_jet_eta(tv, app, order=8))[key],
                    bounds=(t_lo_b, t_hi_b), method="bounded", options={"xatol": 1e-13}
                )
                return float(res_m.fun), float(res_m.x)
            kr_c = float(optimize.brentq(lambda kr_v: min_k_cont(kr_v)[0], lo_k, hi_k, xtol=1e-12))
            _, t_min_c = min_k_cont(kr_c)
            ad4_crit_k[f"{app}_{label}_k_crit_over_kB"] = kr_c
            ad4_crit_k[f"{app}_{label}_t_min"] = t_min_c
    # Narrow dressed off-grid band where (W_k^(2))^2 > 0 temporarily masks inner W_k^(4)=0 on A_4
    mask_dip = (t_crit_scan >= 0.1) & (t_crit_scan <= 0.3)
    ts_dr_dip = t_crit_scan[mask_dip]
    sj_dr_dip = [fast_kinetic_s_jet_eta(float(t), "dressed", order=8) for t in ts_dr_dip]
    def min_dip_cont(kr_v):
        kk = kr_v * K_B
        vals_d = [fast_adiabatic_W4(kk, sj_i)["W4_trunc"] for sj_i in sj_dr_dip]
        idx_d = int(np.argmin(vals_d))
        t_lo_d = float(ts_dr_dip[max(0, idx_d - 2)])
        t_hi_d = float(ts_dr_dip[min(len(ts_dr_dip) - 1, idx_d + 2)])
        res_d = optimize.minimize_scalar(
            lambda tv: fast_adiabatic_W4(kk, fast_kinetic_s_jet_eta(tv, "dressed", order=8))["W4_trunc"],
            bounds=(t_lo_d, t_hi_d), method="bounded", options={"xatol": 1e-13}
        )
        return float(res_d.fun)
    k_gap_lo = float(optimize.brentq(min_dip_cont, 2.15, 2.20, xtol=1e-12))
    def _w4_at_w2_root(kr_v):
        kk = kr_v * K_B
        t_w2 = optimize.brentq(lambda tv: fast_adiabatic_W4(kk, fast_kinetic_s_jet_eta(tv, "dressed", order=8))["W2_sq"], 0.01, 0.06, xtol=1e-13)
        return fast_adiabatic_W4(kk, fast_kinetic_s_jet_eta(t_w2, "dressed", order=8))["W4_trunc"]
    k_gap_hi = float(optimize.brentq(_w4_at_w2_root, 2.55, 2.70, xtol=1e-12))
    ad4_crit_k["dressed_nat_W2sq_masked_gap_over_kB"] = [k_gap_lo, k_gap_hi]
    print(f"  Part 1 critical k/k_B: hyb(lin={ad4_crit_k['hybrid_lin_k_crit_over_kB']:.6f}, sqrt={ad4_crit_k['hybrid_sqrt_k_crit_over_kB']:.6f}), "
          f"dr(lin={ad4_crit_k['dressed_lin_k_crit_over_kB']:.6f}, sqrt={ad4_crit_k['dressed_sqrt_k_crit_over_kB']:.6f}; NAT W2_sq-masked gap=[{k_gap_lo:.4f}, {k_gap_hi:.4f}])")

    # Uniform-grid convergence (k/k_B = 0.20) on BOTH natural A_4 and restricted A_4^rest, plus cutoff sensitivity
    ad4_grid_conv = []
    ad4_cutoff_sens = []
    for app in ("hybrid", "dressed"):
        k = 0.2 * K_B
        T_ref0, _ = propagate_fundamental_t(k, 0.0, t_ref, app)
        _, sh_r, sd_r = kinetic_a_s_jets_eta(t_ref, order=8)
        w4_r = adiabatic_W4_from_s_jet(k, sh_r if app == "hybrid" else sd_r)
        u_bd_cache = (1.0 / math.sqrt(2.0 * w4_r["W4"]),
                      (-1j * w4_r["W4"] - 0.5 * w4_r["W4p"] / w4_r["W4"]) / math.sqrt(2.0 * w4_r["W4"]))
        for crit_name, ns_list, use_rest in (("natural", (41, 81, 161, 401, 801), False),
                                             ("restricted_W4sq", (41, 81, 161, 401), True)):
            for N in ns_list:
                ts_u = np.linspace(-t_planck_3, t_planck_3, N)
                T_map_u = propagate_batch_to_zero(k, ts_u, app)
                Ps_u = []
                for tv in ts_u:
                    w = fast_adiabatic_W4(k, fast_kinetic_s_jet_eta(float(tv), app, order=8))
                    ok = w["exists_0"] and w["exists_2"] and (w["exists_4_rest"] if use_rest else w["exists_4_lin"])
                    if ok:
                        mu0 = 1.0 / math.sqrt(2.0 * w["W4"])
                        mup0 = (-1j * w["W4"] - 0.5 * w["W4p"] / w["W4"]) * mu0
                        p = power_ratio_from_init(mu0, mup0, T_ref0 @ T_map_u[float(tv)], k, t_ref, app, u_bd_cache)["P_avg"]
                        Ps_u.append((p, float(tv)))
                pmin_u, _ = min(Ps_u)
                pmax_u, tmax_u = max(Ps_u)
                ad4_grid_conv.append({
                    "criterion": crit_name, "approach": app, "k_over_kB": 0.2,
                    "n_grid": N, "n_adm": len(Ps_u),
                    "P_avg_min": pmin_u, "P_avg_max": pmax_u,
                    "max_over_min": pmax_u / pmin_u, "t_at_max": tmax_u,
                })

        # Cutoff sensitivity at k/k_B = 0.20 for BOTH natural A_4 and restricted A_4^rest
        r02 = [r for r in ad4_rows if r["approach"] == app and r["k_over_kB"] == 0.2][0]
        for crit_name, use_rest in (("natural", False), ("restricted_W4sq", True)):
            for rcut, tc in ((1e-2, t_planck_2), (1e-3, t_planck_3), (1e-4, t_planck_4)):
                if app == "dressed" and rcut == 1e-2:
                    ad4_cutoff_sens.append({"criterion": crit_name, "approach": app, "k_over_kB": 0.2,
                                            "rho_cut": rcut, "t_cut": tc, "has_admissible": False,
                                            "P_avg_inf": None, "P_avg_sup": None, "sup_over_inf": None})
                    continue
                if rcut == 1e-3:
                    ad4_cutoff_sens.append({
                        "criterion": crit_name, "approach": app, "k_over_kB": 0.2,
                        "rho_cut": rcut, "t_cut": tc, "has_admissible": True,
                        "P_avg_inf": r02["rest_P_avg_inf"] if use_rest else r02["P_avg_inf"],
                        "P_avg_sup": r02["rest_P_avg_sup"] if use_rest else r02["P_avg_sup"],
                        "sup_over_inf": r02["rest_sup_over_inf"] if use_rest else r02["sup_over_inf"],
                    })
                    continue
                ts_c = np.linspace(-tc, tc, 801)
                T_map_c = propagate_batch_to_zero(k, ts_c, app)
                ps_c = []
                for tv in ts_c:
                    w = fast_adiabatic_W4(k, fast_kinetic_s_jet_eta(float(tv), app, order=8))
                    ok = w["exists_0"] and w["exists_2"] and (w["exists_4_rest"] if use_rest else w["exists_4_lin"])
                    if ok:
                        mu0 = 1.0 / math.sqrt(2.0 * w["W4"])
                        mup0 = (-1j * w["W4"] - 0.5 * w["W4p"] / w["W4"]) * mu0
                        p = power_ratio_from_init(mu0, mup0, T_ref0 @ T_map_c[float(tv)], k, t_ref, app, u_bd_cache)["P_avg"]
                        ps_c.append(p)
                p_inf_c = float(min(ps_c))
                if not use_rest:
                    p_sup_c = "inf"
                    sup_inf_c = "inf"
                else:
                    p_sup_c = float(r02["rest_P_avg_sup"])
                    sup_inf_c = float(p_sup_c / p_inf_c)
                ad4_cutoff_sens.append({"criterion": crit_name, "approach": app, "k_over_kB": 0.2,
                                        "rho_cut": rcut, "t_cut": tc, "has_admissible": True,
                                        "P_avg_inf": p_inf_c, "P_avg_sup": p_sup_c, "sup_over_inf": sup_inf_c})

    # --- PART 2: ANA (1412.3524) — 41-point scan + exact continuous admissible-set suprema ---
    print("Part 2: ANA (1412.3524) massless instantaneous vacuum audit (41-pt + continuous suprema)...")
    ana_rows = []
    ana_cons_max = 0.0
    t0_ana_grid = np.linspace(-t_planck_3, t_planck_3, 41)
    u_ana_max = math.asinh(t_planck_3 / 0.01)
    t_ana_pos = 0.01 * np.sinh(np.linspace(0.0, u_ana_max, 2001))
    a_jets_ana_pos = [fast_kinetic_a_jet_eta(float(t)) for t in t_ana_pos]

    for mu in (0.1, 1.0, 10.0):
        for kr in (0.2, 0.5, 1.0, 2.0, 5.0, 8.0):
            k = kr * K_B
            T_ref0, _ = propagate_fundamental_t(k, 0.0, t_ref, "dressed")
            T_map_a = propagate_batch_to_zero(k, t0_ana_grid, "dressed")
            _, _, sd_r = kinetic_a_s_jets_eta(t_ref, order=8)
            w4_r = adiabatic_W4_from_s_jet(k, sd_r)
            u_bd_cache = (1.0 / math.sqrt(2.0 * w4_r["W4"]),
                          (-1j * w4_r["W4"] - 0.5 * w4_r["W4p"] / w4_r["W4"]) / math.sqrt(2.0 * w4_r["W4"]))
            Ps_ana = []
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
                    pr = power_ratio_from_init(res["mu0"], res["mup0"], T_ref0 @ T_map_a[float(t0)],
                                               k, t_ref, "dressed", u_bd_cache)
                    Ps_ana.append(pr["P_avg"])
            pmin_41 = float(min(Ps_ana)) if Ps_ana else None
            pmax_41 = float(max(Ps_ana)) if Ps_ana else None

            # Continuous admissible-set search for ANA
            adms_a = [fast_ana_terms(aj, k, mu)["exists"] for aj in a_jets_ana_pos]
            segs_a = []
            in_s = False; st_a = 0.0
            for i, ok in enumerate(adms_a):
                if ok and not in_s:
                    in_s = True
                    if i == 0:
                        st_a = 0.0
                    else:
                        lo, hi = float(t_ana_pos[i - 1]), float(t_ana_pos[i])
                        for _ in range(48):
                            mid = 0.5 * (lo + hi)
                            if fast_ana_terms(fast_kinetic_a_jet_eta(mid), k, mu)["exists"]:
                                hi = mid
                            else:
                                lo = mid
                        st_a = hi
                elif not ok and in_s:
                    in_s = False
                    lo, hi = float(t_ana_pos[i - 1]), float(t_ana_pos[i])
                    for _ in range(48):
                        mid = 0.5 * (lo + hi)
                        if fast_ana_terms(fast_kinetic_a_jet_eta(mid), k, mu)["exists"]:
                            lo = mid
                        else:
                            hi = mid
                    segs_a.append((st_a, lo))
            if in_s:
                segs_a.append((st_a, t_planck_3))
            adm_frac_a = sum(b - a for a, b in segs_a) / t_planck_3

            pts_a = []
            for a, b in segs_a:
                for sgn in (-1.0, +1.0):
                    pts_a.extend(float(sgn * x) for x in np.linspace(a + 1e-8, b - 1e-8, 81))
                    pts_a.extend([sgn * (a + 1e-10), sgn * (b - 1e-10)])
            pts_a = sorted(set(x for x in pts_a if abs(x) <= t_planck_3))
            T_map_ac = propagate_batch_to_zero(k, pts_a, "dressed")
            ps_c_a = []
            for tv in pts_a:
                ra = fast_ana_terms(fast_kinetic_a_jet_eta(tv), k, mu)
                if ra["exists"]:
                    p = power_ratio_from_init(ra["mu0"], ra["mup0"], T_ref0 @ T_map_ac[tv],
                                              k, t_ref, "dressed", u_bd_cache)["P_avg"]
                    ps_c_a.append((p, tv))
            pmin_c, tmin_c = min(ps_c_a)
            pmax_c, tmax_c = max(ps_c_a)
            # Refine interior maximum via Brent around tmax_c
            def eval_ana_single(tv):
                ra = fast_ana_terms(fast_kinetic_a_jet_eta(tv), k, mu)
                if not ra["exists"]:
                    return -1e99
                T0, _ = propagate_fundamental_t(k, tv, 0.0, "dressed")
                return power_ratio_from_init(ra["mu0"], ra["mup0"], T_ref0 @ T0, k, t_ref, "dressed", u_bd_cache)["P_avg"]
            for a, b in segs_a:
                for sgn in (-1.0, +1.0):
                    lo_s, hi_s = (a, b) if sgn > 0 else (-b, -a)
                    if lo_s <= tmax_c <= hi_s:
                        step_s = max(1e-4, (hi_s - lo_s) / 40.0)
                        b_lo = max(lo_s + 1e-9, tmax_c - step_s)
                        b_hi = min(hi_s - 1e-9, tmax_c + step_s)
                        if b_hi > b_lo + 1e-9:
                            opt_a = optimize.minimize_scalar(lambda x: -eval_ana_single(x),
                                                             bounds=(b_lo, b_hi), method="bounded",
                                                             options={"xatol": 1e-9})
                            if -opt_a.fun > pmax_c:
                                pmax_c = float(-opt_a.fun)
                                tmax_c = float(opt_a.x)
                        break

            # Verify peak in 50-digit mpmath!
            a_mp_pk, _, _ = kinetic_a_s_jets_eta(tmax_c, order=6)
            res_pk = ana_subtraction_terms(a_mp_pk, k, mu)
            if res_pk["exists"]:
                T_pk, _ = propagate_fundamental_t(k, tmax_c, 0.0, "dressed")
                pmax_c = power_ratio_from_init(res_pk["mu0"], res_pk["mup0"], T_ref0 @ T_pk,
                                               k, t_ref, "dressed", u_bd_cache)["P_avg"]

            ana_rows.append({
                "mu": mu, "k_over_kB": kr, "n_total": len(t0_ana_grid), "n_adm": len(Ps_ana),
                "exists_at_bounce": ex_at_bounce, "n_fail_Omega": n_fail_om, "n_fail_radicand": n_fail_rad,
                "P_avg_min": pmin_41, "P_avg_max": pmax_41,
                "max_over_min": (pmax_41 / pmin_41) if pmin_41 else None,
                "adm_frac_cont": float(adm_frac_a),
                "intervals_pos": "; ".join(f"[{a:.5f}, {b:.5f}]" for a, b in segs_a),
                "P_avg_inf_cont": float(pmin_c), "P_avg_sup_cont": float(pmax_c),
                "t_at_sup_cont": float(tmax_c), "sup_over_inf_cont": float(pmax_c / pmin_c),
            })
            if mu == 1.0:
                print(f"  ANA (mu=1) k/kB={kr:4.2f}: 41-pt={pmax_41/pmin_41:.3f} | cont adm_frac={adm_frac_a:.4f}, sup/inf={pmax_c/pmin_c:.3f} (at t={tmax_c:+.5f})")
    print(f"  ANA exact covariant conservation max residual: {ana_cons_max:.2e}")

    # --- PART 3: Original QHIH Planck-interval Weyl ball B_orig(k) + tensor & scalar post-horizon-exit ---
    print("Part 3: Original QHIH Weyl ball B_orig(k) — phase-independent, tensor & scalar post-horizon-exit...")
    y_bg_quad_tref = get_infl_bg_at_tref("quadratic", m_quad, phiB_quad, t_ref)
    y_bg_star_tref = get_infl_bg_at_tref("starobinsky", m_star, phiB_star, t_ref)

    qhih_k_ratios = (0.2, 0.5, 1.0, 2.0, 4.0, 8.0)

    print("  Propagating tensor & scalar Bunch-Davies modes through quadratic & Starobinsky horizon exit...")
    inf_phases = {"quadratic": {}, "starobinsky": {}}
    inf_phases_scalar = {"quadratic": {}, "starobinsky": {}}
    inf_validation = {}
    for pot_name, m_val, y_bg_tr in (("quadratic", m_quad, y_bg_quad_tref),
                                     ("starobinsky", m_star, y_bg_star_tref)):
        for kr in qhih_k_ratios:
            k = kr * K_B
            rt = propagate_u_bd_to_freeze(k, "hybrid", pot_name, m_val, y_bg_tr, t_ref,
                                          k_over_aH_target=1e-2, mode_type="tensor")
            rs = propagate_u_bd_to_freeze(k, "hybrid", pot_name, m_val, y_bg_tr, t_ref,
                                          k_over_aH_target=1e-2, mode_type="scalar")
            inf_phases[pot_name][kr] = rt
            inf_phases_scalar[pot_name][kr] = rs
            print(f"    {pot_name:11s} k/kB={kr:4.2f}: phi_T={rt['phi_freeze']:.6f}, phi_S={rs['phi_freeze']:.6f}, wr_S={rs['wr_err']:.1e}")

    # Inflationary validation checks (tensor & scalar freezing, EP vs Direct, hyb vs dr post-t_ref, direct 0->freeze splice, dS BD overlap)
    for pot_name, m_val, y_bg_tr in (("quadratic", m_quad, y_bg_quad_tref),
                                     ("starobinsky", m_star, y_bg_star_tref)):
        for kr in (0.2, 1.0):
            k = kr * K_B
            r3t = propagate_u_bd_to_freeze(k, "hybrid", pot_name, m_val, y_bg_tr, t_ref, k_over_aH_target=1e-3, mode_type="tensor")
            inf_validation[f"{pot_name}_k{kr}_tensor_freeze_1e-2_to_1e-3_dphi"] = float(
                abs((inf_phases[pot_name][kr]["phi_freeze"] - r3t["phi_freeze"] + math.pi) % (2.0 * math.pi) - math.pi)
            )
        r3s = propagate_u_bd_to_freeze(0.2 * K_B, "hybrid", pot_name, m_val, y_bg_tr, t_ref, k_over_aH_target=1e-3, mode_type="scalar")
        inf_validation[f"{pot_name}_k0.2_scalar_freeze_1e-2_to_1e-3_dphi"] = float(
            abs((inf_phases_scalar[pot_name][0.2]["phi_freeze"] - r3s["phi_freeze"] + math.pi) % (2.0 * math.pi) - math.pi)
        )
    for kr in (0.2, 1.0):
        r_dir = propagate_u_bd_to_freeze(kr * K_B, "hybrid", "quadratic", m_quad, y_bg_quad_tref, t_ref,
                                         k_over_aH_target=1e-2, direct_only=True, mode_type="tensor")
        inf_validation[f"quadratic_k{kr}_ep_vs_direct_dphi"] = float(
            abs((inf_phases["quadratic"][kr]["phi_freeze"] - r_dir["phi_freeze"] + math.pi) % (2.0 * math.pi) - math.pi)
        )
    r_dr_t = propagate_u_bd_to_freeze(0.2 * K_B, "dressed", "quadratic", m_quad, y_bg_quad_tref, t_ref, k_over_aH_target=1e-2, mode_type="tensor")
    r_dr_s = propagate_u_bd_to_freeze(0.2 * K_B, "dressed", "quadratic", m_quad, y_bg_quad_tref, t_ref, k_over_aH_target=1e-2, mode_type="scalar")
    inf_validation["quadratic_k0.2_tensor_hyb_vs_dr_post_tref_dphi"] = float(
        abs((inf_phases["quadratic"][0.2]["phi_freeze"] - r_dr_t["phi_freeze"] + math.pi) % (2.0 * math.pi) - math.pi)
    )
    inf_validation["quadratic_k0.2_scalar_hyb_vs_dr_post_tref_dphi"] = float(
        abs((inf_phases_scalar["quadratic"][0.2]["phi_freeze"] - r_dr_s["phi_freeze"] + math.pi) % (2.0 * math.pi) - math.pi)
    )

    # Direct t=0 -> t_freeze vs spliced check (both tensor and scalar at k/k_B = 0.2, quadratic)
    k02 = 0.2 * K_B
    mu_b0, mup_b0 = 1.0 / math.sqrt(2.0 * k02), -1j * math.sqrt(k02 / 2.0)
    Vb_q = 0.5 * m_quad**2 * phiB_quad**2
    T200_02, _ = propagate_fundamental_t(k02, 0.0, t_ref, "hybrid")
    pr_02 = power_ratio_from_init(mu_b0, mup_b0, T200_02, k02, t_ref, "hybrid")
    for mtype, ph_map in (("tensor", inf_phases), ("scalar", inf_phases_scalar)):
        is_sc = (mtype == "scalar")
        def rhs_spl1(t, y):
            ln_a, phi, phid, H, ur, ui, upr, upi = y
            a = math.exp(ln_a); inv_a = 1.0 / a; a2 = a * a
            V, dV, ddV = 0.5 * m_quad**2 * phi * phi, m_quad**2 * phi, m_quad**2
            rho = 0.5 * phid * phid + V; P = 0.5 * phid * phid - V
            Hdot = -4.0 * math.pi * (rho + P) * (1.0 - 2.0 * rho / RHO_C)
            s_v = -(4.0 * math.pi / 3.0) * a2 * (rho - 3.0 * P)
            if is_sc:
                s_v += a2 * (ddV + 48.0 * math.pi * V + 6.0 * H * phid / rho * dV - 48.0 * math.pi * V * V / rho)
            w2 = (k02 * k02 + s_v) * inv_a
            return [H, phid, -3.0 * H * phid - dV, Hdot, upr * inv_a, upi * inv_a, -w2 * ur, -w2 * ui]
        sol_spl1 = integrate.solve_ivp(rhs_spl1, (0.0, t_ref),
                                       [0.0, phiB_quad, math.sqrt(2.0 * (RHO_C - Vb_q)), 0.0, mu_b0, 0.0, 0.0, mup_b0.imag],
                                       method="DOP853", rtol=1e-12, atol=1e-14)
        y_s200 = sol_spl1.y[:, -1]
        passed_sp = [False]
        def rhs_spl2(t, y):
            ln_a, phi, phid, ur, ui, upr, upi = y
            a = math.exp(ln_a); inv_a = 1.0 / a; a2 = a * a
            V, dV, ddV = 0.5 * m_quad**2 * phi * phi, m_quad**2 * phi, m_quad**2
            rho = 0.5 * phid * phid + V; P = 0.5 * phid * phid - V
            if P < -0.5 * rho:
                passed_sp[0] = True
            H = math.sqrt(max(0.0, (8.0 * math.pi / 3.0) * rho * (1.0 - rho / RHO_C)))
            s_v = -(4.0 * math.pi / 3.0) * a2 * (rho - 3.0 * P)
            if is_sc:
                s_v += a2 * (ddV + 48.0 * math.pi * V + 6.0 * H * phid / rho * dV - 48.0 * math.pi * V * V / rho)
            w2 = (k02 * k02 + s_v) * inv_a
            return [H, phid, -3.0 * H * phid - dV, upr * inv_a, upi * inv_a, -w2 * ur, -w2 * ui]
        def ev_spl(t, y):
            if not passed_sp[0]:
                return -1.0
            rho = 0.5 * y[2]**2 + 0.5 * m_quad**2 * y[1]**2
            H = math.sqrt(max(0.0, (8.0 * math.pi / 3.0) * rho * (1.0 - rho / RHO_C)))
            return math.exp(y[0]) * H - k02 / 1e-2
        ev_spl.terminal = True; ev_spl.direction = 1
        sol_spl2 = integrate.solve_ivp(rhs_spl2, (t_ref, 1e7),
                                       [y_s200[0], y_s200[1], y_s200[2], y_s200[4], y_s200[5], y_s200[6], y_s200[7]],
                                       method="DOP853", rtol=1e-11, atol=1e-13, events=ev_spl)
        u_dir_f = complex(sol_spl2.y_events[0][0][3], sol_spl2.y_events[0][0][4])
        u_bd_f_q = ph_map["quadratic"][0.2]["u_f"]
        P_dir_full = float(abs(u_dir_f)**2 / abs(u_bd_f_q)**2)
        phi_q02 = ph_map["quadratic"][0.2]["phi_freeze"]
        P_spliced = float(abs(pr_02["alpha"] + pr_02["beta"] * complex(math.cos(phi_q02), math.sin(phi_q02)))**2)
        inf_validation[f"quadratic_k0.2_{mtype}_direct_0_to_freeze_vs_splice_rel_diff"] = abs(P_dir_full - P_spliced) / P_dir_full

    # Slow-roll de Sitter BD overlap check at k/(aH)=50
    _, sh_200, _ = kinetic_a_s_jets_eta(t_ref, order=8)
    w4_200 = adiabatic_W4_from_s_jet(k02, sh_200)
    u200_bd = 1.0 / math.sqrt(2.0 * w4_200["W4"])
    up200_bd = (-1j * w4_200["W4"] - 0.5 * w4_200["W4p"] / w4_200["W4"]) * u200_bd
    passed_sr = [False]
    def rhs_sr50(t, y):
        ln_a, phi, phid, ur, ui, upr, upi = y
        a = math.exp(ln_a); inv_a = 1.0 / a
        V, dV = 0.5 * m_quad**2 * phi * phi, m_quad**2 * phi
        rho = 0.5 * phid * phid + V; P = 0.5 * phid * phid - V
        if P < -0.5 * rho:
            passed_sr[0] = True
        H = math.sqrt(max(0.0, (8.0 * math.pi / 3.0) * rho * (1.0 - rho / RHO_C)))
        w2 = (k02 * k02 - (4.0 * math.pi / 3.0) * a * a * (rho - 3.0 * P)) * inv_a
        return [H, phid, -3.0 * H * phid - dV, upr * inv_a, upi * inv_a, -w2 * ur, -w2 * ui]
    def ev_sr50(t, y):
        if not passed_sr[0]:
            return -1.0
        rho = 0.5 * y[2]**2 + 0.5 * m_quad**2 * y[1]**2
        H = math.sqrt(max(0.0, (8.0 * math.pi / 3.0) * rho * (1.0 - rho / RHO_C)))
        return math.exp(y[0]) * H - k02 / 50.0
    ev_sr50.terminal = True; ev_sr50.direction = 1
    sol_sr50 = integrate.solve_ivp(rhs_sr50, (t_ref, 1e7),
                                   [y_bg_quad_tref[0], y_bg_quad_tref[2], y_bg_quad_tref[3],
                                    u200_bd.real, u200_bd.imag, up200_bd.real, up200_bd.imag],
                                   method="DOP853", rtol=1e-11, atol=1e-13, events=ev_sr50)
    y50 = sol_sr50.y_events[0][0]
    a50 = math.exp(y50[0]); rho50 = 0.5 * y50[2]**2 + 0.5 * m_quad**2 * y50[1]**2
    H50 = math.sqrt((8.0 * math.pi / 3.0) * rho50 * (1.0 - rho50 / RHO_C))
    x50 = a50 * H50 / k02
    u_ds50 = (1.0 / math.sqrt(2.0 * k02)) * (1.0 + 1j * x50)
    up_ds50 = (1.0 / math.sqrt(2.0 * k02)) * (-1j * k02 + 1j * k02 * x50 * x50 + k02 * x50)
    beta_sr = 1j * (complex(y50[3], y50[4]) * up_ds50 - complex(y50[5], y50[6]) * u_ds50)
    inf_validation["quadratic_k0.2_uBD200_vs_slowroll_dS_BD_beta2"] = float(abs(beta_sr)**2)
    print(f"  Infl validation: tensor_splice={inf_validation['quadratic_k0.2_tensor_direct_0_to_freeze_vs_splice_rel_diff']:.2e}, "
          f"scalar_splice={inf_validation['quadratic_k0.2_scalar_direct_0_to_freeze_vs_splice_rel_diff']:.2e}, "
          f"scalar_freeze={inf_validation['quadratic_k0.2_scalar_freeze_1e-2_to_1e-3_dphi']:.2e}")

    def qhih_ball_audit(k, app, t_cut, n_t=161, n_theta=3600, n_phi=720,
                        phi_quad_t=None, phi_star_t=None, phi_quad_s=None, phi_star_s=None,
                        return_ab=False):
        u_max = math.asinh(t_cut / 0.3)
        ts = 0.3 * np.sinh(np.linspace(-u_max, u_max, n_t))
        T_ref0, _ = propagate_fundamental_t(k, 0.0, t_ref, app, rtol=1e-11, atol=1e-13)
        T_map = propagate_batch_to_zero(k, ts, app, rtol=1e-11, atol=1e-13)
        cs = [sl2_mobius(T_ref0 @ T_map[float(t)], 1j * k) for t in ts]

        _, s_hyb_j, s_dr_j = kinetic_a_s_jets_eta(t_ref, order=8)
        w4 = adiabatic_W4_from_s_jet(k, s_hyb_j if app == "hybrid" else s_dr_j)
        z_bd = (0.5 * w4["W4p"] / w4["W4"]) + 1j * w4["W4"]

        D_k = 0.0
        for i in range(n_t):
            for j in range(i + 1, n_t):
                d = hyp_dist(cs[i], cs[j])
                if d > D_k:
                    D_k = d
        z_k = math.cosh(D_k)

        def to_disk(z, c0):
            return (z - c0) / (z - np.conj(c0))
        def from_disk(w, c0):
            return (c0 - w * np.conj(c0)) / (1.0 - w)

        c0_init = cs[n_t // 2]
        def max_d_fn(xy):
            zc = xy[0] + 1j * math.exp(xy[1])
            return max(hyp_dist(zc, cj) for cj in cs)
        opt_c = optimize.minimize(max_d_fn, [c0_init.real, math.log(c0_init.imag)], method="Nelder-Mead",
                                  options={"xatol": 1e-10, "fatol": 1e-10})
        c_mid = opt_c.x[0] + 1j * math.exp(opt_c.x[1])
        R_circ = float(opt_c.fun)
        R_J = math.asinh((2.0 / math.sqrt(3.0)) * math.sinh(0.5 * D_k))
        jung_lb = math.exp(2.0 * max(0.0, D_k - R_J))
        circ_lb = math.exp(2.0 * max(0.0, D_k - R_circ))

        wj = np.array([to_disk(cj, c_mid) for cj in cs], dtype=complex)
        rj2 = np.abs(wj) ** 2
        one_m_rj2 = 1.0 - rj2
        A = 2.0 + (z_k - 1.0) * one_m_rj2
        C = 2.0 * rj2 - (z_k - 1.0) * one_m_rj2
        thetas = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False)

        z_bd_in = all(hyp_dist(z_bd, cj) <= D_k for cj in cs)
        zb_list = []
        for th in thetas:
            eth = complex(math.cos(-th), math.sin(-th))
            B = 2.0 * np.real(wj * eth)
            disc = np.maximum(0.0, B * B - A * C)
            rho_max = float(np.min((B + np.sqrt(disc)) / A))
            zb_list.append(from_disk(rho_max * complex(math.cos(th), math.sin(th)), c_mid))
        zb = np.array(zb_list, dtype=complex)

        y_b = zb.imag
        mu_b = 1.0 / np.sqrt(2.0 * y_b)
        mup_b = -zb * mu_b
        Wr = z_bd.imag
        u_bd = 1.0 / math.sqrt(2.0 * Wr)
        up_bd = -z_bd * u_bd
        alpha_b = -1j * (mu_b * np.conj(up_bd) - mup_b * np.conj(u_bd))
        beta_b = 1j * (mu_b * up_bd - mup_b * u_bd)

        d_bd_vals = np.array([hyp_dist(complex(z), z_bd) for z in zb])
        d_bd_min = 0.0 if z_bd_in else float(np.min(d_bd_vals))
        d_bd_max = float(np.max(d_bd_vals))

        def coh_stats_at_phi(phi_val):
            ep = complex(math.cos(phi_val), math.sin(phi_val))
            pc = np.abs(alpha_b + beta_b * ep) ** 2
            pmin_v, pmax_v = float(np.min(pc)), float(np.max(pc))
            return pmin_v, pmax_v, pmax_v / pmin_v

        pc0_min, pc0_max, pc0_ratio = coh_stats_at_phi(0.0)
        phis = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
        phi_ratios = []
        pc_abs_min, pc_abs_max = 1e99, 0.0
        for phi in phis:
            pmi, pma, rat = coh_stats_at_phi(float(phi))
            phi_ratios.append(rat)
            pc_abs_min = min(pc_abs_min, pmi)
            pc_abs_max = max(pc_abs_max, pma)

        i_rmin = int(np.argmin(phi_ratios))
        i_rmax = int(np.argmax(phi_ratios))
        dphi_step = 2.0 * math.pi / n_phi
        res_rmin = optimize.minimize_scalar(lambda p: coh_stats_at_phi(p)[2],
                                            bounds=(phis[i_rmin] - 2 * dphi_step, phis[i_rmin] + 2 * dphi_step),
                                            method="bounded", options={"xatol": 1e-10})
        res_rmax = optimize.minimize_scalar(lambda p: -coh_stats_at_phi(p)[2],
                                            bounds=(phis[i_rmax] - 2 * dphi_step, phis[i_rmax] + 2 * dphi_step),
                                            method="bounded", options={"xatol": 1e-10})
        r_min_phi = float(res_rmin.fun)
        r_max_phi = float(-res_rmax.fun)

        q_min = q_max = q_ratio = None
        if phi_quad_t is not None:
            q_min, q_max, q_ratio = coh_stats_at_phi(phi_quad_t)
        s_min = s_max = s_ratio = None
        if phi_star_t is not None:
            s_min, s_max, s_ratio = coh_stats_at_phi(phi_star_t)
        qs_ratio = coh_stats_at_phi(phi_quad_s)[2] if phi_quad_s is not None else None
        ss_ratio = coh_stats_at_phi(phi_star_s)[2] if phi_star_s is not None else None

        c_bounce = cs[n_t // 2]
        bounce_max_lam = max(math.cosh(hyp_dist(c_bounce, cj)) for cj in cs)
        _, s_hj, s_dj = kinetic_a_s_jets_eta(0.0, order=8)
        w4b = adiabatic_W4_from_s_jet(k, s_hj if app == "hybrid" else s_dj)
        if w4b["exists_4"]:
            z_ad4_b = sl2_mobius(T_ref0, (0.5 * w4b["W4p"] / w4b["W4"]) + 1j * w4b["W4"])
            ad4_b_max_lam = max(math.cosh(hyp_dist(z_ad4_b, cj)) for cj in cs)
            ad4_b_in = (ad4_b_max_lam <= z_k + 1e-12)
        else:
            ad4_b_max_lam = None
            ad4_b_in = False

        out = {
            "D_k": D_k, "z_k": z_k, "R_circ": R_circ, "R_jung": R_J,
            "P_avg_min": math.cosh(d_bd_min), "P_avg_max": math.cosh(d_bd_max),
            "jung_lower_bound": jung_lb, "circ_lower_bound": circ_lb,
            "P_coh_ratio_min_over_phase": r_min_phi,
            "P_coh_ratio_max_over_phase": r_max_phi,
            "P_coh_abs_min_over_phase": float(pc_abs_min),
            "P_coh_abs_max_over_phase": float(pc_abs_max),
            "P_quad_post_min": q_min, "P_quad_post_max": q_max, "P_quad_post_max_over_min": q_ratio,
            "P_star_post_min": s_min, "P_star_post_max": s_max, "P_star_post_max_over_min": s_ratio,
            "P_quad_scalar_post_max_over_min": qs_ratio,
            "P_star_scalar_post_max_over_min": ss_ratio,
            "P_coh_tref200_min": pc0_min, "P_coh_tref200_max": pc0_max, "P_coh_tref200_max_over_min": pc0_ratio,
            "z_bd_inside_Borig": bool(z_bd_in),
            "bounce_0th_in_Borig": bool(bounce_max_lam <= z_k + 1e-12),
            "ad4_bounce_in_Borig": bool(ad4_b_in),
            "ad4_bounce_max_Lambda_over_zk": (ad4_b_max_lam / z_k) if ad4_b_max_lam is not None else None,
        }
        if return_ab:
            return out, alpha_b, beta_b
        return out

    qhih_rows = []
    qhih_ab_k02 = {}
    for app in ("hybrid", "dressed"):
        for kr in qhih_k_ratios:
            pqt = inf_phases["quadratic"][kr]["phi_freeze"]
            pst = inf_phases["starobinsky"][kr]["phi_freeze"]
            pqs = inf_phases_scalar["quadratic"][kr]["phi_freeze"]
            pss = inf_phases_scalar["starobinsky"][kr]["phi_freeze"]
            if kr == 0.2:
                res, al02, be02 = qhih_ball_audit(kr * K_B, app, t_planck_4, n_t=161, n_theta=3600,
                                                  phi_quad_t=pqt, phi_star_t=pst, phi_quad_s=pqs, phi_star_s=pss,
                                                  return_ab=True)
                qhih_ab_k02[app] = (al02, be02)
            else:
                res = qhih_ball_audit(kr * K_B, app, t_planck_4, n_t=161, n_theta=3600,
                                      phi_quad_t=pqt, phi_star_t=pst, phi_quad_s=pqs, phi_star_s=pss)
            res.update({"approach": app, "k_over_kB": kr, "rho_cut": 1e-4})
            qhih_rows.append(res)
            print(f"  QHIH [{app:7s}] k/kB={kr:4.2f}: P_avg=[1,{res['P_avg_max']:.3f}] | "
                  f"sweep=[{res['P_coh_ratio_min_over_phase']:.2f},{res['P_coh_ratio_max_over_phase']:.2f}] | "
                  f"quad T={res['P_quad_post_max_over_min']:.2f} S={res['P_quad_scalar_post_max_over_min']:.2f} | "
                  f"star T={res['P_star_post_max_over_min']:.2f} S={res['P_star_scalar_post_max_over_min']:.2f}")

    # Physical N_tot in {65, 70, 75, 80} sweep on quadratic inflation at k/k_B = 0.20 (tensor & scalar)
    print("  Physical N_tot sweep (quadratic, k/k_B = 0.20, N_tot in {65, 70, 75, 80})...")
    qhih_ntot_sweep = []
    for Nt in (65.0, 70.0, 75.0, 80.0):
        if Nt == 75.0:
            phiB_n = phiB_quad
            y_bg_n = y_bg_quad_tref
            rt_n = inf_phases["quadratic"][0.2]
            rs_n = inf_phases_scalar["quadratic"][0.2]
        else:
            phiB_n = tune_phi_B_for_Ntot("quadratic", m_quad, N_target=Nt, bracket=(0.8, 1.5), t_max=8e7)
            y_bg_n = get_infl_bg_at_tref("quadratic", m_quad, phiB_n, t_ref)
            rt_n = propagate_u_bd_to_freeze(0.2 * K_B, "hybrid", "quadratic", m_quad, y_bg_n, t_ref, mode_type="tensor")
            rs_n = propagate_u_bd_to_freeze(0.2 * K_B, "hybrid", "quadratic", m_quad, y_bg_n, t_ref, mode_type="scalar")
        rec_n = {"N_tot": Nt, "phi_B": float(phiB_n),
                 "phi_freeze_tensor": rt_n["phi_freeze"], "phi_freeze_scalar": rs_n["phi_freeze"]}
        for app in ("hybrid", "dressed"):
            al, be = qhih_ab_k02[app]
            for tag, ph in (("tensor", rt_n["phi_freeze"]), ("scalar", rs_n["phi_freeze"])):
                pc = np.abs(al + be * complex(math.cos(ph), math.sin(ph))) ** 2
                rec_n[f"{app}_{tag}_max_over_min"] = float(np.max(pc) / np.min(pc))
        qhih_ntot_sweep.append(rec_n)
        print(f"    N_tot={Nt:4.1f}: hyb(T={rec_n['hybrid_tensor_max_over_min']:.2f}, S={rec_n['hybrid_scalar_max_over_min']:.2f}), "
              f"dr(T={rec_n['dressed_tensor_max_over_min']:.2f}, S={rec_n['dressed_scalar_max_over_min']:.2f})")

    # Direct late-time half-period verification at k/k_B = 0.20
    qhih_tref_sweep = {}
    eta_200 = kinetic_eta_of_t(t_ref)
    half_period_eta = math.pi / (0.2 * K_B)
    for app in ("hybrid", "dressed"):
        k = 0.2 * K_B
        t_evals = []
        for f_frac in np.linspace(0.0, 1.0, 13):
            eta_targ = eta_200 + f_frac * half_period_eta
            t_lo, t_hi = t_ref, 350.0
            for _ in range(40):
                tm = 0.5 * (t_lo + t_hi)
                if kinetic_eta_of_t(tm) < eta_targ:
                    t_lo = tm
                else:
                    t_hi = tm
            t_evals.append(0.5 * (t_lo + t_hi))
        u_max = math.asinh(t_planck_4 / 0.3)
        ts = 0.3 * np.sinh(np.linspace(-u_max, u_max, 161))
        T_ref0, _ = propagate_fundamental_t(k, 0.0, t_ref, app, rtol=1e-11, atol=1e-13)
        T_map = propagate_batch_to_zero(k, ts, app, rtol=1e-11, atol=1e-13)
        cs = [sl2_mobius(T_ref0 @ T_map[float(t)], 1j * k) for t in ts]
        D_k = max(hyp_dist(cs[i], cs[j]) for i in range(len(cs)) for j in range(i + 1, len(cs)))
        z_k = math.cosh(D_k)
        opt_c = optimize.minimize(lambda xy: max(hyp_dist(xy[0] + 1j * math.exp(xy[1]), cj) for cj in cs),
                                  [cs[80].real, math.log(cs[80].imag)], method="Nelder-Mead",
                                  options={"xatol": 1e-10, "fatol": 1e-10})
        c_mid = opt_c.x[0] + 1j * math.exp(opt_c.x[1])
        wj = np.array([(cj - c_mid) / (cj - np.conj(c_mid)) for cj in cs], dtype=complex)
        rj2 = np.abs(wj)**2
        A = 2.0 + (z_k - 1.0) * (1.0 - rj2)
        C = 2.0 * rj2 - (z_k - 1.0) * (1.0 - rj2)
        zb = []
        for th in np.linspace(0.0, 2.0 * math.pi, 1800, endpoint=False):
            B = 2.0 * np.real(wj * complex(math.cos(-th), math.sin(-th)))
            rho_max = float(np.min((B + np.sqrt(np.maximum(0.0, B * B - A * C))) / A))
            w_b = rho_max * complex(math.cos(th), math.sin(th))
            zb.append((c_mid - w_b * np.conj(c_mid)) / (1.0 - w_b))
        zb = np.array(zb, dtype=complex)

        sweep_pts = []
        for te in t_evals:
            T_ext, _ = propagate_fundamental_t(k, t_ref, te, app, rtol=1e-11, atol=1e-13)
            z_te = sl2_mobius(T_ext, zb)
            r_te = float(np.max(z_te.imag) / np.min(z_te.imag))
            sweep_pts.append({"t_eval": float(te), "P_coh_max_over_min": r_te})
        qhih_tref_sweep[app] = {
            "t_min_eval": float(t_evals[0]), "t_max_eval": float(t_evals[-1]),
            "min_ratio_direct_t": min(x["P_coh_max_over_min"] for x in sweep_pts),
            "max_ratio_direct_t": max(x["P_coh_max_over_min"] for x in sweep_pts),
            "points": sweep_pts,
        }

    # Sensitivity to rho_cut (including 2107.11054 rho = 1e-4 rho_Pl) and grid convergence at k/k_B = 1.0 and 0.2
    qhih_cut_sens = []
    for label, rcut, tc in (("1e-2 rho_c", 1e-2, t_planck_2),
                            ("1e-3 rho_c", 1e-3, t_planck_3),
                            ("1e-4 rho_Pl (2107.11054)", 1e-4 / RHO_C, t_planck_2107),
                            ("1e-4 rho_c", 1e-4, t_planck_4)):
        r = qhih_ball_audit(1.0 * K_B, "dressed", tc, n_t=161, n_theta=3600)
        qhih_cut_sens.append({
            "label": label, "rho_cut_over_rhoc": rcut, "t_cut": tc, "D_k": r["D_k"], "z_k": r["z_k"],
            "P_avg_max": r["P_avg_max"],
            "P_coh_ratio_min_over_phase": r["P_coh_ratio_min_over_phase"],
            "P_coh_ratio_max_over_phase": r["P_coh_ratio_max_over_phase"],
        })
    qhih_conv = []
    qhih_conv_dr = []
    for nt, nth in ((81, 360), (161, 3600), (321, 7200)):
        rh = qhih_ball_audit(1.0 * K_B, "hybrid", t_planck_4, n_t=nt, n_theta=nth)
        qhih_conv.append({"n_t": nt, "n_theta": nth, "D_k": rh["D_k"], "z_k": rh["z_k"],
                          "P_avg_max": rh["P_avg_max"],
                          "P_coh_ratio_min_over_phase": rh["P_coh_ratio_min_over_phase"],
                          "P_coh_ratio_max_over_phase": rh["P_coh_ratio_max_over_phase"]})
        rd = qhih_ball_audit(1.0 * K_B, "dressed", t_planck_4, n_t=nt, n_theta=nth)
        qhih_conv_dr.append({"n_t": nt, "n_theta": nth, "D_k": rd["D_k"], "z_k": rd["z_k"],
                             "P_avg_max": rd["P_avg_max"],
                             "P_coh_ratio_min_over_phase": rd["P_coh_ratio_min_over_phase"],
                             "P_coh_ratio_max_over_phase": rd["P_coh_ratio_max_over_phase"]})
    # Direct convergence & 2107.11054 cutoff check at headline mode k/k_B = 0.20
    qhih_conv_k02 = {}
    for app in ("hybrid", "dressed"):
        r161 = [x for x in qhih_rows if x["approach"] == app and x["k_over_kB"] == 0.2][0]
        r321 = qhih_ball_audit(0.2 * K_B, app, t_planck_4, n_t=321, n_theta=7200)
        r2107 = qhih_ball_audit(0.2 * K_B, app, t_planck_2107, n_t=161, n_theta=3600)
        qhih_conv_k02[app] = {
            "grid_161_3600": {"D_k": r161["D_k"], "P_avg_max": r161["P_avg_max"],
                              "R_min_phi": r161["P_coh_ratio_min_over_phase"], "R_max_phi": r161["P_coh_ratio_max_over_phase"]},
            "grid_321_7200": {"D_k": r321["D_k"], "P_avg_max": r321["P_avg_max"],
                              "R_min_phi": r321["P_coh_ratio_min_over_phase"], "R_max_phi": r321["P_coh_ratio_max_over_phase"]},
            "cutoff_2107_11054": {"D_k": r2107["D_k"], "P_avg_max": r2107["P_avg_max"],
                                  "R_min_phi": r2107["P_coh_ratio_min_over_phase"], "R_max_phi": r2107["P_coh_ratio_max_over_phase"]},
            "rel_diff_161_to_321_P_avg": abs(r161["P_avg_max"] - r321["P_avg_max"]) / r321["P_avg_max"],
            "rel_diff_161_to_321_R_max": abs(r161["P_coh_ratio_max_over_phase"] - r321["P_coh_ratio_max_over_phase"]) / r321["P_coh_ratio_max_over_phase"],
        }
        print(f"  QHIH k=0.20 conv [{app:7s}] 161->321: rel_Pavg={qhih_conv_k02[app]['rel_diff_161_to_321_P_avg']:.2e}, "
              f"rel_Rmax={qhih_conv_k02[app]['rel_diff_161_to_321_R_max']:.2e}")

    # --- PART 4: NO-AHD asymptotic Riccati series & PT hypergeometric benchmark ---
    print("Part 4: NO-AHD asymptotic Riccati series, optimal truncation & PT benchmark...")
    a_04, _, _, _ = kinetic_masses_at_t(0.4, "hybrid")
    eta_04 = kinetic_eta_of_t(0.4)
    U0_pt = 8.0 * math.pi * RHO_C / 3.0
    alpha_pt = math.acosh(a_04 * a_04) / eta_04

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

    noahd_trunc_rows = []
    noahd_match_rows = []
    t_match_grid = [-1.0, -0.4, 0.0, 0.2, 0.4, 0.8, 1.5]
    _, s_hyb_0, s_dr_0 = kinetic_a_s_jets_eta(0.0, order=18)
    gam_hyb_0 = riccati_gammas_from_s_jet(s_hyb_0, max_n=16)
    gam_dr_0 = riccati_gammas_from_s_jet(s_dr_0, max_n=16)

    for app, g0 in (("hybrid", gam_hyb_0), ("dressed", gam_dr_0)):
        for kr in (0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0):
            k = kr * K_B
            T_ref0, _ = propagate_fundamental_t(k, 0.0, t_ref, app)
            T_ref04, _ = propagate_fundamental_t(k, 0.4, t_ref, app)
            _, sh_r, sd_r = kinetic_a_s_jets_eta(t_ref, order=8)
            w4_r = adiabatic_W4_from_s_jet(k, sh_r if app == "hybrid" else sd_r)
            u_bd_cache = (1.0 / math.sqrt(2.0 * w4_r["W4"]),
                          (-1j * w4_r["W4"] - 0.5 * w4_r["W4p"] / w4_r["W4"]) / math.sqrt(2.0 * w4_r["W4"]))

            row = {"approach": app, "k_over_kB": kr}
            for n_tr in (2, 4, 6, 8, 10, 12, 16):
                kh_inv = asymptotic_kh_inv(k, g0, n_tr)
                h_plus = mp.mpf(k) / kh_inv
                mu0, mup0 = h_to_mu_ic(-mp.conj(h_plus))
                if mu0 is not None:
                    pr = power_ratio_from_init(mu0, mup0, T_ref0, k, t_ref, app, u_bd_cache)
                    row[f"P_avg_t0_n{n_tr}"] = pr["P_avg"]
                else:
                    row[f"P_avg_t0_n{n_tr}"] = None
            if app == "hybrid":
                h_pt0 = exact_pt_no_ahd_h(0.0, k, U0_pt, alpha_pt)
                mu_p, mup_p = h_to_mu_ic(h_pt0)
                row["P_avg_PT_t0"] = power_ratio_from_init(mu_p, mup_p, T_ref0, k, t_ref, app, u_bd_cache)["P_avg"]
                h_pt04 = exact_pt_no_ahd_h(eta_04, k, U0_pt, alpha_pt)
                mu_p4, mup_p4 = h_to_mu_ic(h_pt04)
                row["P_avg_PT_t04"] = power_ratio_from_init(mu_p4, mup_p4, T_ref04, k, t_ref, app, u_bd_cache)["P_avg"]
            noahd_trunc_rows.append(row)

            T_map_m = propagate_batch_to_zero(k, t_match_grid, app)
            p_n4_list, p_n6_list = [], []
            for tm in t_match_grid:
                _, sh_tm, sd_tm = kinetic_a_s_jets_eta(tm, order=8)
                gtm = riccati_gammas_from_s_jet(sh_tm if app == "hybrid" else sd_tm, max_n=6)
                T_rtm = T_ref0 @ T_map_m[float(tm)]
                for n_tr, lst in ((4, p_n4_list), (6, p_n6_list)):
                    h_plus = mp.mpf(k) / asymptotic_kh_inv(k, gtm, n_tr)
                    mu0, mup0 = h_to_mu_ic(-mp.conj(h_plus))
                    if mu0 is not None:
                        lst.append(power_ratio_from_init(mu0, mup0, T_rtm, k, t_ref, app, u_bd_cache)["P_avg"])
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

    # Exact PT hypergeometric NO-AHD matching-instant scan
    pt_match_scan = []
    for kr in (0.2, 0.5, 1.0, 2.0, 5.0):
        k = kr * K_B
        ab_list = []
        rows_k = []
        T_ref0, _ = propagate_fundamental_t(k, 0.0, t_ref, "hybrid")
        tm_list = (0.1, 0.2, 0.4, 0.6, 1.0, 2.0)
        T_map_pt = propagate_batch_to_zero(k, tm_list, "hybrid")
        _, sh_r, _ = kinetic_a_s_jets_eta(t_ref, order=8)
        w4_r = adiabatic_W4_from_s_jet(k, sh_r)
        u_bd_cache = (1.0 / math.sqrt(2.0 * w4_r["W4"]),
                      (-1j * w4_r["W4"] - 0.5 * w4_r["W4p"] / w4_r["W4"]) / math.sqrt(2.0 * w4_r["W4"]))
        for tm in tm_list:
            am, _, _, _ = kinetic_masses_at_t(tm, "hybrid")
            em = kinetic_eta_of_t(tm)
            alm = math.acosh(am * am) / em
            hm = exact_pt_no_ahd_h(em, k, U0_pt, alm)
            mum, mupm = h_to_mu_ic(hm)
            pr = power_ratio_from_init(mum, mupm, T_ref0 @ T_map_pt[float(tm)], k, t_ref, "hybrid", u_bd_cache)
            ab_list.append((pr["alpha"], pr["beta"]))
            rows_k.append({"t_m": tm, "alpha_pt": alm, "P_avg": pr["P_avg"],
                           "P_coh_tref200": pr["P_coh_plus"], "beta2": pr["beta2"]})
        p_avgs = [x["P_avg"] for x in rows_k]
        p_cohs0 = [x["P_coh_tref200"] for x in rows_k]
        phis_pt = np.linspace(0.0, 2.0 * math.pi, 720, endpoint=False)
        phi_rats_pt = [max(abs(a + b * complex(math.cos(phi), math.sin(phi))) ** 2 for a, b in ab_list) /
                       min(abs(a + b * complex(math.cos(phi), math.sin(phi))) ** 2 for a, b in ab_list)
                       for phi in phis_pt]
        q_rat_pt = s_rat_pt = qs_rat_pt = ss_rat_pt = None
        if kr in inf_phases["quadratic"]:
            for tag, pmap in (("t", inf_phases), ("s", inf_phases_scalar)):
                pq = pmap["quadratic"][kr]["phi_freeze"]
                ps = pmap["starobinsky"][kr]["phi_freeze"]
                vq = [abs(a + b * complex(math.cos(pq), math.sin(pq))) ** 2 for a, b in ab_list]
                vs = [abs(a + b * complex(math.cos(ps), math.sin(ps))) ** 2 for a, b in ab_list]
                if tag == "t":
                    q_rat_pt, s_rat_pt = max(vq) / min(vq), max(vs) / min(vs)
                else:
                    qs_rat_pt, ss_rat_pt = max(vq) / min(vq), max(vs) / min(vs)
        pt_match_scan.append({
            "k_over_kB": kr, "P_avg_min": min(p_avgs), "P_avg_max": max(p_avgs),
            "P_avg_ratio": max(p_avgs) / min(p_avgs),
            "P_coh_tref200_ratio": max(p_cohs0) / min(p_cohs0),
            "P_coh_ratio_min_over_phase": float(min(phi_rats_pt)),
            "P_coh_ratio_max_over_phase": float(max(phi_rats_pt)),
            "P_quad_post_ratio": q_rat_pt, "P_star_post_ratio": s_rat_pt,
            "P_quad_scalar_post_ratio": qs_rat_pt, "P_star_scalar_post_ratio": ss_rat_pt,
            "points": rows_k,
        })

    # ODE tolerance convergence check (1e-10 -> 1e-13)
    ode_conv = {}
    for app in ("hybrid", "dressed"):
        T10, d10 = propagate_fundamental_t(1.0 * K_B, 0.0, t_ref, app, rtol=1e-10, atol=1e-12)
        T13, d13 = propagate_fundamental_t(1.0 * K_B, 0.0, t_ref, app, rtol=1e-13, atol=1e-15)
        ode_conv[app] = {"det_err_1e-10": d10, "det_err_1e-13": d13,
                         "max_T_diff": float(np.max(np.abs(T10 - T13)))}

    # Exact bounce ANA non-existence verification (mu = 0)
    a_b0, _, _ = kinetic_a_s_jets_eta(0.0, order=6)
    ana_bounce_check = []
    for kr in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0):
        rb = ana_subtraction_terms(a_b0, kr * K_B, 0.0)
        rad_exact = (-27.0 * kr**2 * (112.0 * kr**2 + 585.0) / (8.0 * kr**4 + 12.0 * kr**2 + 135.0)**2) * K_B**2
        ana_bounce_check.append({"k_over_kB": kr, "exists": rb["exists"],
                                 "rad_jet": rb["radicand"], "rad_exact_closed_form": rad_exact})

    results = {
        "constants": {"rho_c": RHO_C, "k_B": K_B, "t_half": T_HALF, "eta_half": eta_half,
                      "t_planck_1e-2": t_planck_2, "t_planck_1e-3": t_planck_3,
                      "t_planck_2107_11054": t_planck_2107, "t_planck_1e-4": t_planck_4,
                      "t_ref": t_ref, "U0_pt": U0_pt, "alpha_pt": alpha_pt, "eta_04": eta_04},
        "backgrounds": {
            "quadratic": {"m": m_quad, "phi_B": phiB_quad, "N_tot": N_q, "t_end": t_end_q, **bg_q_audit},
            "starobinsky": {"m": m_star, "phi_B": phiB_star, "N_tot": N_s, "t_end": t_end_s, **bg_s_audit},
        },
        "reference_BD_check": ref_check,
        "ode_tolerance_convergence": ode_conv,
        "fast_jet_vs_mpmath_max_rel_err": max_fast_jet_rel_err,
        "inflationary_post_exit_validation": inf_validation,
        "inflationary_post_exit_phases_tensor": {
            pot: {str(kr): {"phi_freeze": r["phi_freeze"], "t_freeze": r["t_freeze"],
                            "N_freeze": r["N_freeze"], "wr_err": r["wr_err"]}
                  for kr, r in d.items()}
            for pot, d in inf_phases.items()
        },
        "inflationary_post_exit_phases_scalar": {
            pot: {str(kr): {"phi_freeze": r["phi_freeze"], "t_freeze": r["t_freeze"],
                            "N_freeze": r["N_freeze"], "wr_err": r["wr_err"]}
                  for kr, r in d.items()}
            for pot, d in inf_phases_scalar.items()
        },
        "part1_adiabatic4_criterion": (
            "Natural linear-truncation Parker-Fulling 4th-order adiabatic admissible set A_4(k): "
            "omega_k^2 > 0, (W_k^(2))^2 > 0, and W_k^(4) = omega_k(1 + eps_2/2 + eps_4/2 - eps_2^2/8) > 0 "
            "on t_0 in [-t(1e-3), +t(1e-3)]. Restricted set A_4^rest(k) = A_4(k) cap {W_{4,sq} > 0} adds "
            "the extra squared-frequency cut W_{4,sq} = omega_k^2(1 + eps_2 + eps_4) > 0 that does not enter "
            "the linear-truncation initial data."
        ),
        "part1_adiabatic4_criterion_robustness_no_W2sq": {
            "natural": ad4_criterion_diffs_nat,
            "restricted_W4sq": ad4_criterion_diffs_rest,
        },
        "part1_adiabatic4_critical_wavenumbers": ad4_crit_k,
        "part1_adiabatic4_summary": ad4_rows,
        "part1_adiabatic4_edge_details": ad4_edge_details,
        "part1_adiabatic4_divergence_checks": ad4_divergence_checks,
        "part1_adiabatic4_dressed_k2_divergence": ad4_dressed_k2_divergence,
        "part1_adiabatic4_grid_convergence_k02": ad4_grid_conv,
        "part1_adiabatic4_cutoff_sensitivity_k02": ad4_cutoff_sens,
        "part2_ana_summary": ana_rows,
        "part2_ana_covariant_conservation_max_res": ana_cons_max,
        "part2_ana_bounce_exact_nogo": ana_bounce_check,
        "part3_qhih_ball": qhih_rows,
        "part3_qhih_ntot_sweep_k02": qhih_ntot_sweep,
        "part3_qhih_direct_tref_half_period_sweep_k02": qhih_tref_sweep,
        "part3_qhih_rho_cut_sensitivity": qhih_cut_sens,
        "part3_qhih_convergence": qhih_conv,
        "part3_qhih_convergence_dressed": qhih_conv_dr,
        "part3_qhih_convergence_k02": qhih_conv_k02,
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
        json.dump(results, f, indent=2, allow_nan=False)

    for name, rows in [
        ("adiabatic4_summary.csv", ad4_rows),
        ("adiabatic4_grid_convergence.csv", ad4_grid_conv),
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

    print(f"Saved PC-001786 revised results in {time.time() - t_wall_start:.1f}s to {OUT_DIR}.")


if __name__ == "__main__":
    main()
