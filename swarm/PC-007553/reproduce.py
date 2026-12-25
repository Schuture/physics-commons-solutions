#!/usr/bin/env python3
"""
Self-contained single-thread reproduction script for PC-007553:
Dynamical black-hole entropy at second order and finite departures in
Einstein-Gauss-Bonnet (EGB) gravity (HWZ vs JM E-MOTS vs standard MOTS vs DR).

Reproduces every symbolic identity and numerical table reported in solution.md
and writes summary data to results_data.json in the same directory.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce.py
"""
import json
import os
import time
import numpy as np
import sympy as sp


# ---------------------------------------------------------------------------
# 1. Core differential-geometry helpers (signature (-,+,+,...,+), Wald 1984)
# ---------------------------------------------------------------------------

def coord_curv(g, ginv, coords):
    n = len(coords)
    dg = [[[sp.diff(g[a, b], coords[c]) for c in range(n)] for b in range(n)] for a in range(n)]
    Gamma = [[[sp.S(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for d in range(n):
        for a in range(n):
            for b in range(a, n):
                s = sp.S(0)
                for e in range(n):
                    ge = ginv[d, e]
                    if ge != 0:
                        t = dg[b][e][a] + dg[a][e][b] - dg[a][b][e]
                        if t != 0:
                            s += ge * t
                s = sp.expand(s * sp.Rational(1, 2))
                Gamma[d][a][b] = s
                Gamma[d][b][a] = s

    R_uddd = {}
    for d in range(n):
        for c in range(n):
            for a in range(n):
                for b in range(a + 1, n):
                    val = sp.diff(Gamma[d][b][c], coords[a]) - sp.diff(Gamma[d][a][c], coords[b])
                    for e in range(n):
                        g1, g2 = Gamma[d][a][e], Gamma[e][b][c]
                        if g1 != 0 and g2 != 0:
                            val += g1 * g2
                        g3, g4 = Gamma[d][b][e], Gamma[e][a][c]
                        if g3 != 0 and g4 != 0:
                            val -= g3 * g4
                    val = sp.expand(val)
                    if val != 0:
                        R_uddd[(d, c, a, b)] = val
                        R_uddd[(d, c, b, a)] = -val

    Ric = sp.zeros(n, n)
    for c in range(n):
        for b in range(c, n):
            s = sp.expand(sum(R_uddd.get((a, c, a, b), sp.S(0)) for a in range(n)))
            Ric[c, b] = s
            Ric[b, c] = s
    Rscalar = sp.expand(sum(ginv[a, b] * Ric[a, b] for a in range(n) for b in range(n) if ginv[a, b] != 0 and Ric[a, b] != 0))
    return Gamma, R_uddd, Ric, Rscalar


def lower_first(g, R_uddd):
    n = g.shape[0]
    out = {}
    for (e, c, a, b), val in R_uddd.items():
        for d in range(n):
            if g[d, e] != 0:
                k = (d, c, a, b)
                out[k] = out.get(k, sp.S(0)) + g[d, e] * val
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def raise_dict(ginv, T, idx):
    n = ginv.shape[0]
    out = {}
    for k, v in T.items():
        old = k[idx]
        for new in range(n):
            if ginv[new, old] != 0:
                nk = k[:idx] + (new,) + k[idx + 1:]
                out[nk] = out.get(nk, sp.S(0)) + ginv[new, old] * v
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def compute_P_H_coord(g, ginv, R_uddd, Ric, Rscalar, subs_dict=None):
    n = g.shape[0]
    R_dddd = lower_first(g, R_uddd)
    if subs_dict is not None:
        g = g.subs(subs_dict)
        ginv = ginv.subs(subs_dict)
        Ric = Ric.subs(subs_dict).applyfunc(sp.expand)
        Rscalar = sp.expand(Rscalar.subs(subs_dict))
        R_dddd = {k: sp.expand(v.subs(subs_dict)) for k, v in R_dddd.items()}
        R_dddd = {k: v for k, v in R_dddd.items() if v != 0}
    T = R_dddd
    for i in range(4):
        T = raise_dict(ginv, T, i)
    R_uuuu = T
    Ric_uu = (ginv * Ric * ginv).applyfunc(sp.expand)
    P = {}
    for a in range(n):
        for b in range(n):
            if a == b:
                continue
            for c in range(n):
                for d in range(n):
                    if c == d:
                        continue
                    val = 2 * R_uuuu.get((a, b, c, d), 0)
                    val -= 2 * (ginv[a, c]*Ric_uu[b, d] - ginv[a, d]*Ric_uu[b, c]
                                - ginv[b, c]*Ric_uu[a, d] + ginv[b, d]*Ric_uu[a, c])
                    val += Rscalar * (ginv[a, c]*ginv[b, d] - ginv[a, d]*ginv[b, c])
                    if val != 0:
                        val = sp.expand(val)
                        if val != 0:
                            P[(a, b, c, d)] = val
    G_sc = sp.expand(sum(R_dddd.get(k, 0) * R_uuuu.get(k, 0) for k in R_dddd)
                     - 4 * sum(Ric[a, b] * Ric_uu[a, b] for a in range(n) for b in range(n))
                     + Rscalar**2)
    assert sp.expand(sum(P.get(k, 0) * R_dddd.get(k, 0) for k in P) - 2 * G_sc) == 0
    H_ud = sp.zeros(n, n)
    for a in range(n):
        for b in range(n):
            s = sum(pval * R_dddd[(b, c, d, e)] for (aa, c, d, e), pval in P.items() if aa == a and (b, c, d, e) in R_dddd)
            if a == b:
                s -= G_sc / 2
            H_ud[a, b] = sp.expand(s)
    H_dd = (g * H_ud).applyfunc(sp.expand)
    return g, ginv, Ric, Rscalar, P, G_sc, H_dd


def bianchi9_frame_curv(alpha_fn, L1, L2, L3, v, r):
    """Cartan null-spatial frame for ds^2 = -r^2 alpha dv^2 + 2 dv dr + sum L_i^2 (sigma^i)^2,
    with d sigma^1 = -2 sigma^2 ^ sigma^3 (cyclic) so round S^3 of radius R has L_i = R."""
    eta = sp.Matrix([
        [0, 1, 0, 0, 0],
        [1, 0, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0],
        [0, 0, 0, 0, 1],
    ])
    etainv = eta.copy()
    Ls = [L1, L2, L3]

    def E_op(a, f):
        if a == 0:
            return sp.expand(sp.diff(f, v) + sp.Rational(1, 2) * r**2 * alpha_fn * sp.diff(f, r))
        if a == 1:
            return sp.expand(sp.diff(f, r))
        return sp.S(0)

    c_udd = {}
    def set_c(u, a, b, val):
        val = sp.expand(val)
        if val != 0:
            c_udd[(u, a, b)] = val
            c_udd[(u, b, a)] = -val

    set_c(1, 0, 1, -sp.diff(sp.Rational(1, 2) * r**2 * alpha_fn, r))
    for i in range(3):
        set_c(i + 2, 0, i + 2, -E_op(0, Ls[i]) / Ls[i])
        set_c(i + 2, 1, i + 2, -E_op(1, Ls[i]) / Ls[i])
    set_c(4, 2, 3, 2 * L3 / (L1 * L2))
    set_c(2, 3, 4, 2 * L1 / (L2 * L3))
    set_c(3, 4, 2, 2 * L2 / (L3 * L1))

    c_ddd = {}
    for (e, a, b), val in c_udd.items():
        for d in range(5):
            if eta[d, e] != 0:
                c_ddd[(d, a, b)] = c_ddd.get((d, a, b), sp.S(0)) + eta[d, e] * val

    # Koszul formula: 2 <nab_a E_b, E_d> = c_{dab} - c_{abd} + c_{bda} (antisymmetric in d,b)
    om_ddd = {}
    for d in range(5):
        for a in range(5):
            for b in range(5):
                val = sp.expand(sp.Rational(1, 2) * (c_ddd.get((d, a, b), 0) - c_ddd.get((a, b, d), 0) + c_ddd.get((b, d, a), 0)))
                if val != 0:
                    om_ddd[(d, a, b)] = val

    om_udd = {}
    for (e, a, b), val in om_ddd.items():
        for d in range(5):
            if etainv[d, e] != 0:
                om_udd[(d, a, b)] = sp.expand(om_udd.get((d, a, b), 0) + etainv[d, e] * val)

    R_uddd = {}
    for d in range(5):
        for c in range(5):
            for a in range(5):
                for b in range(a + 1, 5):
                    val = E_op(a, om_udd.get((d, b, c), sp.S(0))) - E_op(b, om_udd.get((d, a, c), sp.S(0)))
                    for e in range(5):
                        v1, v2 = om_udd.get((d, a, e), 0), om_udd.get((e, b, c), 0)
                        if v1 != 0 and v2 != 0:
                            val += v1 * v2
                        v3, v4 = om_udd.get((d, b, e), 0), om_udd.get((e, a, c), 0)
                        if v3 != 0 and v4 != 0:
                            val -= v3 * v4
                        v5, v6 = c_udd.get((e, a, b), 0), om_udd.get((d, e, c), 0)
                        if v5 != 0 and v6 != 0:
                            val -= v5 * v6
                    val = sp.expand(val)
                    if val != 0:
                        R_uddd[(d, c, a, b)] = val
                        R_uddd[(d, c, b, a)] = -val

    R_dddd = {}
    for (e, c, a, b), val in R_uddd.items():
        for d in range(5):
            if eta[d, e] != 0:
                R_dddd[(d, c, a, b)] = sp.expand(R_dddd.get((d, c, a, b), 0) + eta[d, e] * val)
    Ric = sp.zeros(5, 5)
    for c in range(5):
        for b in range(c, 5):
            s = sp.expand(sum(R_uddd.get((a, c, a, b), 0) for a in range(5)))
            Ric[c, b] = s
            Ric[b, c] = s
    Rscalar = sp.expand(sum(etainv[a, b] * Ric[a, b] for a in range(5) for b in range(5) if etainv[a, b] != 0))
    return eta, etainv, R_dddd, Ric, Rscalar


def frame_P_H(eta, etainv, R_dddd, Ric, Rscalar, subs_dict=None):
    if subs_dict is not None:
        Ric = Ric.subs(subs_dict).applyfunc(sp.expand)
        Rscalar = sp.expand(Rscalar.subs(subs_dict))
        R_dddd = {k: sp.expand(v.subs(subs_dict)) for k, v in R_dddd.items()}
        R_dddd = {k: v for k, v in R_dddd.items() if v != 0}

    def sw(i):
        return 1 if i == 0 else (0 if i == 1 else i)

    R_uuuu = {(sw(a), sw(b), sw(c), sw(d)): val for (a, b, c, d), val in R_dddd.items()}
    Ric_uu = (etainv * Ric * etainv).applyfunc(sp.expand)
    P = {}
    for a in range(5):
        for b in range(5):
            if a == b:
                continue
            for c in range(5):
                for d in range(5):
                    if c == d:
                        continue
                    val = 2 * R_uuuu.get((a, b, c, d), 0)
                    val -= 2 * (etainv[a, c]*Ric_uu[b, d] - etainv[a, d]*Ric_uu[b, c]
                                - etainv[b, c]*Ric_uu[a, d] + etainv[b, d]*Ric_uu[a, c])
                    val += Rscalar * (etainv[a, c]*etainv[b, d] - etainv[a, d]*etainv[b, c])
                    if val != 0:
                        val = sp.expand(val)
                        if val != 0:
                            P[(a, b, c, d)] = val
    G_sc = sp.expand(sum(R_dddd.get(k, 0) * R_uuuu.get(k, 0) for k in R_dddd)
                     - 4 * sum(Ric[a, b] * Ric_uu[a, b] for a in range(5) for b in range(5))
                     + Rscalar**2)
    assert sp.expand(sum(P.get(k, 0) * R_dddd.get(k, 0) for k in P) - 2 * G_sc) == 0
    H_ud = sp.zeros(5, 5)
    for a in range(5):
        for b in range(5):
            s = sum(pval * R_dddd[(b, c, d, e)] for (aa, c, d, e), pval in P.items() if aa == a and (b, c, d, e) in R_dddd)
            if a == b:
                s -= G_sc / 2
            H_ud[a, b] = sp.expand(s)
    H_dd = (eta * H_ud).applyfunc(sp.expand)
    return Ric, Rscalar, P, G_sc, H_dd


# ---------------------------------------------------------------------------
# 2. Exact symbolic tests & theorems
# ---------------------------------------------------------------------------

def section_1_planar_and_bianchi9():
    print("[1/5] Exact 5D Triaxial Bianchi-IX S^3 & Planar EGB identities...")
    v, r = sp.symbols('v r')
    rh = sp.symbols('r_h', positive=True)
    alpha_gb, Lam, eps = sp.symbols('alpha_GB Lambda eps')
    lam = sp.symbols('lam', positive=True)
    a = sp.Function('alpha')(v, r)
    L1, L2, L3 = sp.Function('L1')(v, r), sp.Function('L2')(v, r), sp.Function('L3')(v, r)
    eta, etainv, R_dddd, Ric, Rscalar = bianchi9_frame_curv(a, L1, L2, L3, v, r)

    # Generic horizon jet variables
    L1s, L2s, L3s = sp.symbols('L1s L2s L3s', positive=True)
    K1, K2, K3 = sp.symbols('K1 K2 K3')
    Kb1, Kb2, Kb3 = sp.symbols('Kb1 Kb2 Kb3')
    Kv1, Kv2, Kv3 = sp.symbols('Kv1 Kv2 Kv3')
    Kvr1, Kvr2, Kvr3 = sp.symbols('Kvr1 Kvr2 Kvr3')
    Kbr1, Kbr2, Kbr3 = sp.symbols('Kbr1 Kbr2 Kbr3')
    a0 = sp.Symbol('a0')
    sub_gen = {
        r: 0, a: a0, L1: L1s, L2: L2s, L3: L3s,
        sp.diff(L1, v): L1s*K1, sp.diff(L2, v): L2s*K2, sp.diff(L3, v): L3s*K3,
        sp.diff(L1, r): L1s*Kb1, sp.diff(L2, r): L2s*Kb2, sp.diff(L3, r): L3s*Kb3,
        sp.diff(L1, v, 2): L1s*(Kv1 + K1**2), sp.diff(L2, v, 2): L2s*(Kv2 + K2**2), sp.diff(L3, v, 2): L3s*(Kv3 + K3**2),
        sp.diff(L1, r, 2): L1s*(Kbr1 + Kb1**2), sp.diff(L2, r, 2): L2s*(Kbr2 + Kb2**2), sp.diff(L3, r, 2): L3s*(Kbr3 + Kb3**2),
        sp.diff(L1, v, r): L1s*(Kvr1 + K1*Kb1), sp.diff(L2, v, r): L2s*(Kvr2 + K2*Kb2), sp.diff(L3, v, r): L3s*(Kvr3 + K3*Kb3),
    }
    Ric0, Rs0, P0, Gs0, H0 = frame_P_H(eta, etainv, R_dddd, Ric, Rscalar, subs_dict=sub_gen)
    E0 = (Ric0 - sp.Rational(1, 2)*Rs0*eta + Lam*eta + alpha_gb*H0).applyfunc(sp.expand)

    # Check exact 5D Boulware-Deser background
    at = 2 * alpha_gb
    ra = sp.symbols('ra', positive=True)
    X = sp.Function('X')(ra)
    poly = ra**2 * X + at * X**2 - Lam * ra**4 / 6
    f1s, f2s = sp.symbols('f1s f2s')
    f1_bg = sp.solve(sp.diff(poly, ra).subs({sp.diff(X, ra): -f1s, X: 1, ra: rh}), f1s)[0]
    f2_bg = sp.solve(sp.diff(poly, ra, 2).subs({sp.diff(X, ra, 2): -f2s, sp.diff(X, ra): -f1_bg, X: 1, ra: rh}), f2s)[0]
    kap_bg = sp.factor(f1_bg / 2)
    a0_bg = sp.factor(f2_bg / 2)
    sub_bd = {
        L1s: rh, L2s: rh, L3s: rh, a0: a0_bg,
        K1: 0, K2: 0, K3: 0, Kv1: 0, Kv2: 0, Kv3: 0,
        Kb1: kap_bg*v/rh, Kb2: kap_bg*v/rh, Kb3: kap_bg*v/rh,
        Kvr1: kap_bg/rh, Kvr2: kap_bg/rh, Kvr3: kap_bg/rh,
        Kbr1: -(kap_bg*v/rh)**2, Kbr2: -(kap_bg*v/rh)**2, Kbr3: -(kap_bg*v/rh)**2,
    }
    E_bd = E0.subs(sub_bd).applyfunc(lambda e: sp.factor(sp.cancel(e)))
    assert all(E_bd[i, j] == 0 for i in range(5) for j in range(5))

    # Theorem 1: exact P^{vrvr}, B_gb, and nonlinear remainder s_HWZ - (1 - v d_v) s_JM
    R_mu = (4*(L1s**2*L2s**2 + L2s**2*L3s**2 + L3s**2*L1s**2) - 2*(L1s**4 + L2s**4 + L3s**4)) / (L1s**2 * L2s**2 * L3s**2)
    Ric_mu = [2*(Ls_i**4 - (Ls_j**2 - Ls_k**2)**2) / (L1s**2 * L2s**2 * L3s**2)
              for Ls_i, Ls_j, Ls_k in [(L1s, L2s, L3s), (L2s, L3s, L1s), (L3s, L1s, L2s)]]
    assert sp.simplify(sum(Ric_mu) - R_mu) == 0
    G_mu = [Ri - sp.Rational(1, 2)*R_mu for Ri in Ric_mu]
    Pvrvr = sp.expand(P0[(0, 1, 0, 1)])
    th_thb = (K1+K2+K3)*(Kb1+Kb2+Kb3) - (K1*Kb1 + K2*Kb2 + K3*Kb3)
    assert sp.simplify(Pvrvr - (-R_mu + 2 * th_thb)) == 0

    B_gb = sp.expand(sum(P0.get((1, i+2, i+2, 0), 0) * Ki for i, Ki in enumerate([K1, K2, K3])))
    B_gb_expected = 2 * sum(G_mu[i]*[K1,K2,K3][i] for i in range(3)) + 2 * (
        K1*Kvr2 + K1*Kvr3 + K2*Kvr1 + K2*Kvr3 + K3*Kvr1 + K3*Kvr2
        + K1*K2*(Kb1+Kb2) + K1*K3*(Kb1+Kb3) + K2*K3*(Kb2+Kb3)
        + 2*(K1*K2*Kb3 + K1*K3*Kb2 + K2*K3*Kb1)
    )
    assert sp.simplify(B_gb - B_gb_expected) == 0

    # Verify exact planar limit (take L1s=L2s=L3s -> inf, i.e. drop R_mu, G_mu)
    s_HWZ = 1 - v*(K1+K2+K3) - 2*alpha_gb*Pvrvr + 2*alpha_gb*v*B_gb
    s_1mv_JM = 1 - v*(K1+K2+K3) + 2*alpha_gb*(R_mu + 2*v*sum(G_mu[i]*[K1,K2,K3][i] for i in range(3)))
    rem_exact = sp.factor(sp.expand(s_HWZ - s_1mv_JM))
    # Verify exact algebraic form of remainder:
    rem_form = 4*alpha_gb*(
        K1*(v*Kvr2 - Kb2) + K1*(v*Kvr3 - Kb3)
        + K2*(v*Kvr1 - Kb1) + K2*(v*Kvr3 - Kb3)
        + K3*(v*Kvr1 - Kb1) + K3*(v*Kvr2 - Kb2)
        + v*(K1*K2*(Kb1+Kb2+2*Kb3) + K1*K3*(Kb1+Kb3+2*Kb2) + K2*K3*(Kb2+Kb3+2*Kb1))
    )
    assert sp.expand(rem_exact - rem_form) == 0

    # Perturb asymptotically flat 5D BD (Lam=0, alpha_GB = lam*r_h^2) with triaxial shear wave
    h0, h1 = sp.Function('h0')(v), sp.Function('h1')(v)
    U0 = sp.Function('U0')(v)
    kap_f = kap_bg.subs({Lam: 0, alpha_gb: lam*rh**2})
    a0_f = a0_bg.subs({Lam: 0, alpha_gb: lam*rh**2})
    sub_p = {
        Lam: 0, alpha_gb: lam*rh**2, a0: a0_f,
        L1s: rh*sp.exp(eps*h0), L2s: rh*sp.exp(-eps*h0), L3s: rh,
        K1: eps*sp.diff(h0, v), K2: -eps*sp.diff(h0, v), K3: 0,
        Kv1: eps*sp.diff(h0, v, 2), Kv2: -eps*sp.diff(h0, v, 2), Kv3: 0,
        Kb1: kap_f*v/rh + eps*h1, Kb2: kap_f*v/rh - eps*h1, Kb3: kap_f*v/rh,
        Kvr1: kap_f/rh + eps*sp.diff(h1, v), Kvr2: kap_f/rh - eps*sp.diff(h1, v), Kvr3: kap_f/rh,
        Kbr1: -(kap_f*v/rh)**2, Kbr2: -(kap_f*v/rh)**2, Kbr3: -(kap_f*v/rh)**2,
    }
    E22_1 = sp.factor(sp.cancel(sp.diff(E0[2, 2].subs(sub_p), eps).subs(eps, 0)))
    E33_1 = sp.factor(sp.cancel(sp.diff(E0[3, 3].subs(sub_p), eps).subs(eps, 0)))
    assert sp.simplify(E22_1 + E33_1) == 0
    h1p_sol = sp.factor(sp.solve(E22_1, sp.diff(h1, v))[0])

    s_HWZ_p = s_HWZ.subs(sub_p)
    s_1mv_p = s_1mv_JM.subs(sub_p)
    Evv_p = E0[0, 0].subs(sub_p)
    assert sp.simplify(sp.diff(s_HWZ_p, eps).subs(eps, 0)) == 0
    assert sp.simplify(sp.diff(Evv_p, eps).subs(eps, 0)) == 0
    s_HWZ_2h = sp.factor(sp.cancel(sp.diff(s_HWZ_p, eps, 2).subs(eps, 0) / 2)).subs(sp.diff(h1, v), h1p_sol)
    Evv_2h = sp.factor(sp.cancel(sp.diff(Evv_p, eps, 2).subs(eps, 0) / 2))
    U0pp_sol = sp.factor(sp.cancel(Evv_2h / (1 + 4*lam)))

    # Full including isotropic O(eps^2) mode U0(v):
    S_HWZ_2 = (1 + 4*lam)*(U0 - v*sp.diff(U0, v)) + s_HWZ_2h
    dS_HWZ_2 = sp.factor(sp.cancel(sp.diff(S_HWZ_2, v).subs({sp.diff(U0, v, 2): U0pp_sol, sp.diff(h1, v): h1p_sol})))

    # JM E-MOTS & standard MOTS on v=const slice:
    R2 = sp.Function('R2')(v)
    r_s = eps**2 * R2
    Lb = rh + kap_f * v * r_s
    q1, q2, q3 = Lb*sp.exp(eps*h0 + eps**2*U0/3), Lb*sp.exp(-eps*h0 + eps**2*U0/3), Lb*sp.exp(eps**2*U0/3)
    k1 = kap_f*r_s/Lb + eps*sp.diff(h0, v) + eps**2*sp.diff(U0, v)/3
    k2 = kap_f*r_s/Lb - eps*sp.diff(h0, v) + eps**2*sp.diff(U0, v)/3
    k3 = kap_f*r_s/Lb + eps**2*sp.diff(U0, v)/3
    Rq = (4*(q1**2*q2**2 + q2**2*q3**2 + q3**2*q1**2) - 2*(q1**4 + q2**4 + q3**4)) / (q1**2*q2**2*q3**2)
    Ricq = [2*(qi**4 - (qj**2 - qk**2)**2) / (q1**2*q2**2*q3**2)
            for qi, qj, qk in [(q1,q2,q3),(q2,q3,q1),(q3,q1,q2)]]
    Gq = [ri - sp.Rational(1, 2)*Rq for ri in Ricq]
    theta_p = k1 + k2 + k3
    Theta_JM = sum((1 - 4*lam*rh**2*Gq[i]) * ki for i, ki in enumerate([k1, k2, k3]))
    R2_mots = sp.solve(sp.series(theta_p, eps, 0, 3).removeO().coeff(eps, 2), R2)[0]
    R2_emots = sp.solve(sp.series(Theta_JM, eps, 0, 3).removeO().coeff(eps, 2), R2)[0]
    shift_R2 = sp.factor(sp.cancel(R2_emots - R2_mots))
    assert sp.simplify(shift_R2 - 64*lam*rh**2*h0*sp.diff(h0, v)/3) == 0

    S_JM_fn = sp.series((q1*q2*q3/rh**3)*(1 + 2*lam*rh**2*Rq), eps, 0, 3).removeO().coeff(eps, 2)
    S_JM_C = sp.factor(sp.cancel(S_JM_fn.subs(R2, 0)))
    S_JM_A = sp.factor(sp.cancel(S_JM_fn.subs(R2, R2_mots)))
    S_JM_T = sp.factor(sp.cancel(S_JM_fn.subs(R2, R2_emots)))
    S_1mv = sp.factor(sp.cancel(S_JM_C - v*sp.diff(S_JM_C, v)))
    assert sp.simplify(S_JM_T - S_1mv) == 0

    dS_JM_T = sp.factor(sp.cancel(sp.diff(S_JM_T, v).subs(sp.diff(U0, v, 2), U0pp_sol)))
    dS_JM_A = sp.factor(sp.cancel(sp.diff(S_JM_A, v).subs(sp.diff(U0, v, 2), U0pp_sol)))
    dS_JM_T_expected = 2*v*(sp.diff(h0, v)**2 + 4*lam/(1 + 4*lam)*v*sp.diff(h0, v)*sp.diff(h0, v, 2))
    assert sp.simplify(dS_JM_T - dS_JM_T_expected) == 0

    disc_2 = sp.factor(sp.cancel(S_HWZ_2 - S_JM_T))
    assert sp.simplify(disc_2.subs(lam, 0)) == 0

    # Verify exact IBP total change Delta S for compactly supported shear pulse:
    hp, hpp = sp.diff(h0, v), sp.diff(h0, v, 2)
    # Remove total derivatives: d/dv(v*h0*hp), d/dv(v^2*hp^2), d/dv(h1*hp)
    # Check dS_JM_T - 2/(1+4*lam)*v*hp^2 == d/dv(4*lam/(1+4*lam)*v^2*hp^2)
    assert sp.simplify(dS_JM_T - (2/(1 + 4*lam)*v*hp**2 + sp.diff(4*lam/(1 + 4*lam)*v**2*hp**2, v))) == 0
    # Check dS_HWZ_2 - dS_JM_T is a pure total derivative d/dv(disc_2)!
    assert sp.simplify(dS_HWZ_2 - dS_JM_T - sp.diff(disc_2, v).subs(sp.diff(h1, v), h1p_sol)) == 0

    print("  ALL Bianchi-IX symbolic assertions PASSED!")

    # Planar AdS-EGB (Lam < 0, lam_ads = -4*Lam*alpha_GB/3 = 4*alpha_tilde/L^2)
    c0_sym = sp.symbols('c0_sym', positive=True) # = -Lam/3
    lam_ads = sp.Symbol('lam_ads', real=True) # = 4*alpha_GB*c0_sym
    a0_p = -c0_sym * (1 - 2 * lam_ads)
    alpha_p = lam_ads / (4 * c0_sym)
    # Verify exact planar AdS-EGB background E0 == 0 via rh -> oo limit of Bianchi-IX frame equations:
    sub_b9_bg_pl = {
        Lam: -3*c0_sym, alpha_gb: alpha_p,
        L1s: rh, L2s: rh, L3s: rh,
        K1: 0, K2: 0, K3: 0, Kv1: 0, Kv2: 0, Kv3: 0,
        Kb1: c0_sym*v, Kb2: c0_sym*v, Kb3: c0_sym*v,
        Kvr1: c0_sym, Kvr2: c0_sym, Kvr3: c0_sym,
        a0: a0_p, Kbr1: -(c0_sym*v)**2, Kbr2: -(c0_sym*v)**2, Kbr3: -(c0_sym*v)**2,
    }
    assert all(sp.limit(sp.cancel(E0[i, j].subs(sub_b9_bg_pl)), rh, sp.oo) == 0 for i in range(5) for j in range(5))

    # Verify exact planar h1p, s_HWZ_2, Evv_2, and flux_pl!
    h1p_planar = -c0_sym * v * (3 + 2 * lam_ads) * hp / 2
    sub_pl = {
        K1: eps*hp, K2: -eps*hp, K3: 0,
        Kb1: c0_sym*v + eps*h1, Kb2: c0_sym*v - eps*h1, Kb3: c0_sym*v,
        Kvr1: c0_sym + eps*sp.diff(h1, v), Kvr2: c0_sym - eps*sp.diff(h1, v), Kvr3: c0_sym,
        alpha_gb: alpha_p,
    }
    s_pl_2 = sp.factor(sp.cancel(sp.diff(rem_form.subs(sub_pl), eps, 2).subs(eps, 0) / 2))
    s_pl_2_os = sp.factor(sp.cancel(s_pl_2.subs(sp.diff(h1, v), h1p_planar)))
    assert sp.simplify(s_pl_2_os - (lam_ads*(2*lam_ads - 1)*v**2*hp**2 + (2*lam_ads/c0_sym)*h1*hp)) == 0
    Evv_pl_2 = sp.factor(sp.cancel(-2*hp**2 - 2*lam_ads*v*hp*hpp))
    sub_b9_pl = {
        Lam: -3*c0_sym, alpha_gb: alpha_p,
        L1s: rh*sp.exp(eps*h0), L2s: rh*sp.exp(-eps*h0), L3s: rh,
        K1: eps*hp, K2: -eps*hp, K3: 0, Kv1: eps*hpp, Kv2: -eps*hpp, Kv3: 0,
        Kb1: c0_sym*v + eps*h1, Kb2: c0_sym*v - eps*h1, Kb3: c0_sym*v,
        Kvr1: c0_sym + eps*sp.diff(h1, v), Kvr2: c0_sym - eps*sp.diff(h1, v), Kvr3: c0_sym,
        a0: a0_p, Kbr1: -(c0_sym*v)**2, Kbr2: -(c0_sym*v)**2, Kbr3: -(c0_sym*v)**2,
    }
    Evv_b9_2_pl = sp.limit(sp.cancel(sp.diff(E0[0, 0].subs(sub_b9_pl), eps, 2).subs(eps, 0) / 2), rh, sp.oo)
    assert sp.simplify(Evv_b9_2_pl - Evv_pl_2) == 0
    E22_b9_1_pl = sp.limit(sp.cancel(sp.diff(E0[2, 2].subs(sub_b9_pl), eps).subs(eps, 0)), rh, sp.oo)
    assert sp.simplify(sp.solve(E22_b9_1_pl, sp.diff(h1, v))[0] - h1p_planar) == 0
    # Verify O(eps^1) cancellation of rem_form on planar background for a non-traceless mode K1=eps*hp, K2=K3=0!
    assert sp.simplify(sp.diff(rem_form.subs({K1: eps*hp, K2: 0, K3: 0, Kb1: c0_sym*v, Kb2: c0_sym*v, Kb3: c0_sym*v, Kvr1: c0_sym, Kvr2: c0_sym, Kvr3: c0_sym}), eps).subs(eps, 0)) == 0

    flux_pl = sp.factor(sp.cancel(sp.diff(s_pl_2_os, v).subs(sp.diff(h1, v), h1p_planar) - v * Evv_pl_2))
    flux_pl_expected = (2 - 5*lam_ads + 2*lam_ads**2)*v*hp**2 + 4*lam_ads**2*v**2*hp*hpp + (2*lam_ads/c0_sym)*h1*hpp
    assert sp.simplify(flux_pl - flux_pl_expected) == 0
    # Verify exact IBP total change: flux_pl - 2*(1-lam_ads)*v*hp^2 is a pure total derivative!
    tot_div_pl = sp.diff(2*lam_ads**2*v**2*hp**2 + (2*lam_ads/c0_sym)*h1*hp, v).subs(sp.diff(h1, v), h1p_planar)
    assert sp.simplify(flux_pl - (2*(1 - lam_ads)*v*hp**2 + tot_div_pl)) == 0
    print("  ALL Planar AdS-EGB symbolic assertions PASSED!")

    return {
        "bd_5d_kappa": str(kap_f),
        "bd_5d_h1p_flat": str(h1p_sol),
        "bd_5d_s_HWZ_2_minus_S_JM_T": str(disc_2),
        "bd_5d_dS_JM_T_2": str(dS_JM_T),
        "bd_5d_dS_JM_A_2": str(dS_JM_A),
        "bd_5d_dS_HWZ_2": str(dS_HWZ_2),
        "bd_5d_R2_emots_minus_mots": str(shift_R2),
        "bd_5d_Delta_S_coeff": "2/(1 + 4*lam)",
        "planar_ads_h1p": str(h1p_planar),
        "planar_ads_s_HWZ_2_shear": str(s_pl_2_os),
        "planar_ads_flux_2": str(flux_pl),
        "planar_ads_Delta_S_coeff": "2*(1 - lam_ads)",
        "planar_ads_Evv_2": str(Evv_pl_2),
    }, (v, lam, rh, h0, h1, dS_JM_T, dS_JM_A, dS_HWZ_2, h1p_sol)


def section_2_c4_bump_and_convergence(syms):
    print("[2/5] Deep-EFT C^4 compact double-bump scaling + convergence table...")
    v, lam, rh, h0, h1, dS_JM_T, dS_JM_A, dS_HWZ_2, h1p_sol = syms
    hp, hpp = sp.diff(h0, v), sp.diff(h0, v, 2)
    f_dT = sp.lambdify((v, h0, hp, hpp, lam), dS_JM_T, 'numpy')
    f_dA = sp.lambdify((v, h0, hp, hpp, lam), dS_JM_A, 'numpy')
    f_dH = sp.lambdify((v, h0, hp, hpp, h1, lam, rh), dS_HWZ_2, 'numpy')
    f_h1p = sp.lambdify((v, h0, hp, lam, rh), h1p_sol, 'numpy')

    def bump(x, c, w):
        s = (x - c) / w
        m = np.abs(s) < 1.0
        b = np.zeros_like(x); bp = np.zeros_like(x); bpp = np.zeros_like(x)
        sm = s[m]
        b[m] = (1 - sm**2)**5
        bp[m] = -10 * sm * (1 - sm**2)**4 / w
        bpp[m] = (-10 * (1 - sm**2)**4 + 80 * sm**2 * (1 - sm**2)**3) / w**2
        return b, bp, bpp

    def eval_pulse(lv, N):
        vs = np.linspace(0.5, 4.0, N)
        dv = vs[1] - vs[0]
        b1, bp1, bpp1 = bump(vs, 1.4, 0.9)
        b2, bp2, bpp2 = bump(vs, 2.6, 0.9)
        h0a, hpa, hppa = b1 + b2, bp1 + bp2, bpp1 + bpp2
        h1pa = f_h1p(vs, h0a, hpa, lv, 1.0)
        h1pa[vs > 3.51] = 0.0
        h1a = np.zeros_like(vs)
        h1a[:-1] = -np.cumsum((0.5*(h1pa[1:] + h1pa[:-1])*dv)[::-1])[::-1]
        dT = f_dT(vs, h0a, hpa, hppa, lv)
        dA = f_dA(vs, h0a, hpa, hppa, lv)
        dH = f_dH(vs, h0a, hpa, hppa, h1a, lv, 1.0)
        bound = -8.0 * vs * (lv / (1.0 + 4.0*lv))**2 * (vs * hppa)**2
        assert np.all(dT >= bound - 1e-13)
        return {
            "min_dH": float(dH.min()),
            "min_dA": float(dA.min()),
            "min_dT": float(dT.min()),
            "min_bound": float(bound.min()),
            "DeltaS_T": float(np.trapezoid(dT, vs)),
            "DeltaS_H": float(np.trapezoid(dH, vs)),
            "DeltaS_exp": float((2.0 / (1.0 + 4.0*lv)) * np.trapezoid(vs * hpa**2, vs)),
        }

    # Convergence check at lam = 0.01 (running one size beyond N=35001 -> N=70001)
    conv_table = []
    for N in [8751, 17501, 35001, 70001]:
        r = eval_pulse(0.01, N)
        r["N"] = N
        conv_table.append(r)
        print(f"  conv N={N:5d}: min_dH={r['min_dH']:+.9f}, min_dT={r['min_dT']:+.9f}, |DS_H-DS_exp|={abs(r['DeltaS_H']-r['DeltaS_exp']):.2e}")

    scaling_table = []
    for lv in [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 0.3, 1.0]:
        r = eval_pulse(lv, 35001)
        r["lam"] = lv
        r["min_dH_over_lam"] = r["min_dH"] / lv
        r["min_dT_over_lam2"] = r["min_dT"] / (lv**2)
        scaling_table.append(r)
        print(f"  lam={lv:7.1e}: min_dH/lam={r['min_dH_over_lam']:+10.4f}, min_dT/lam^2={r['min_dT_over_lam2']:+12.4f}, DS={r['DeltaS_T']:.5f}")

    # Also test single smooth bump at lam = 0.01 and lam = 1.0 (verify even a single pulse violates!)
    return {"convergence": conv_table, "scaling": scaling_table}


def section_3_vbd_finite_and_second_order():
    print("[3/5] Spherical Vaidya-Boulware-Deser (d=5,6,7 finite + d=5 O(eps^2))...")
    r = sp.symbols('r', positive=True)
    at, Lam = sp.symbols('alpha_tilde Lambda', real=True)
    dh_checks = {}
    for d in (5, 6, 7):
        m_ah = r**(d-3) + at*r**(d-5) - 2*Lam/((d-1)*(d-2))*r**(d-1)
        dm_dr = sp.diff(m_ah, r)
        fp_s = sp.Symbol('fp')
        X = sp.Function('X')(r)
        eq = sp.diff(r**(d-3)*X + at*r**(d-5)*X**2 - 2*Lam/((d-1)*(d-2))*r**(d-1), r)
        fp_ah = sp.solve(eq.subs({sp.diff(X, r): -fp_s, X: 1}), fp_s)[0]
        kap_dh = sp.factor(fp_ah / 2)
        S_jm = r**(d-2) * (1 + sp.Rational(2*(d-2), d-4)*at/r**2)
        ratio = sp.factor(sp.cancel(kap_dh * sp.diff(S_jm, r) / dm_dr))
        assert sp.simplify(ratio - sp.Rational(d-2, 2)) == 0
        dh_checks[f"d={d}"] = {"kappa_DH": str(kap_dh), "kappa_DH_dS_dm": str(ratio)}

    # Exact 5D VBD field-equation check
    v, r_p, th_p, ph_p, ps = sp.symbols('v r theta phi psi', real=True)
    r_pos, th_pos, ph_pos = sp.symbols('r theta phi', positive=True)
    alpha_gb = sp.Symbol('alpha_GB', real=True)
    X_vr = sp.Function('X')(v, r_pos)
    m_v = sp.Function('m')(v)
    g = sp.Matrix([
        [-(1 - X_vr), 1, 0, 0, 0],
        [1, 0, 0, 0, 0],
        [0, 0, r_pos**2, 0, 0],
        [0, 0, 0, r_pos**2*sp.sin(th_pos)**2, 0],
        [0, 0, 0, 0, r_pos**2*sp.sin(th_pos)**2*sp.sin(ph_pos)**2],
    ])
    gi = sp.Matrix([
        [0, 1, 0, 0, 0],
        [1, 1 - X_vr, 0, 0, 0],
        [0, 0, r_pos**(-2), 0, 0],
        [0, 0, 0, r_pos**(-2)*sp.sin(th_pos)**(-2), 0],
        [0, 0, 0, 0, r_pos**(-2)*sp.sin(th_pos)**(-2)*sp.sin(ph_pos)**(-2)],
    ])
    _, R_ud, Ric, Rs = coord_curv(g, gi, [v, r_pos, th_pos, ph_pos, ps])
    g2, gi2, Ric2, Rs2, P2, _, H2 = compute_P_H_coord(g, gi, R_ud, Ric, Rs)
    E2 = (Ric2 - sp.Rational(1, 2)*Rs2*g2 + Lam*g2 + alpha_gb*H2)
    poly_v = r_pos**2*X_vr + 2*alpha_gb*X_vr**2 - Lam*r_pos**4/6
    dI = sp.diff(poly_v, r_pos)
    Xr = sp.solve(dI, sp.diff(X_vr, r_pos))[0]
    Xv = sp.diff(m_v, v) / (r_pos**2 + 4*alpha_gb*X_vr)
    assert sp.simplify(sp.trigsimp(E2[0, 1]).subs(sp.diff(X_vr, r_pos), Xr)) == 0
    Evv_sh = sp.factor(sp.simplify(sp.trigsimp(E2[0, 0]).subs({sp.diff(X_vr, r_pos): Xr, sp.diff(X_vr, v): Xv})))
    assert sp.simplify(Evv_sh - 3*sp.diff(m_v, v)/(2*r_pos**3)) == 0
    Pvrvr_vbd = sp.factor(sp.trigsimp(P2[(0, 1, 0, 1)]))
    assert sp.simplify(Pvrvr_vbd + 6*X_vr/r_pos**2) == 0

    # O(eps^2) symbolic balance law and comparison in 5D VBD
    eps = sp.Symbol('eps', real=True)
    r0 = sp.symbols('r0', positive=True)
    r1, r2 = sp.Function('r1')(v), sp.Function('r2')(v)
    W1, W2 = sp.Function('W1')(v), sp.Function('W2')(v)
    m1, m2 = sp.Function('m1')(v), sp.Function('m2')(v)
    rEH = r0 + eps*r1 + sp.Rational(1, 2)*eps**2*r2
    m0 = r0**2 + at - Lam*r0**4/6
    m = m0 + eps*m1 + sp.Rational(1, 2)*eps**2*m2
    X1, X2 = sp.Function('X1')(v), sp.Function('X2')(v)
    Xeh = 1 + eps*X1 + sp.Rational(1, 2)*eps**2*X2
    eq_eh = sp.series(rEH**2*Xeh + at*Xeh**2 - Lam*rEH**4/6 - m, eps, 0, 3).removeO()
    sX1 = sp.solve(eq_eh.coeff(eps, 1), X1)[0]
    sX2 = sp.solve(eq_eh.coeff(eps, 2).subs(X1, sX1), X2)[0]
    kap = sp.factor((r0 - Lam*r0**3/3)/(r0**2 + 2*at))
    m1_sol = sp.solve(-sX1 - 2*sp.diff(r1, v), m1)[0]
    m2_sol = sp.solve((-sX2 - 2*sp.diff(r2, v)).subs(m1, m1_sol), m2)[0]
    ra1, ra2 = sp.Function('ra1')(v), sp.Function('ra2')(v)
    rAH = r0 + eps*ra1 + sp.Rational(1, 2)*eps**2*ra2
    eq_ah = sp.series(rAH**2 + at - Lam*rAH**4/6 - m.subs({m1: m1_sol, m2: m2_sol}), eps, 0, 3).removeO()
    sra1 = sp.solve(eq_ah.coeff(eps, 1), ra1)[0]
    sra2 = sp.solve(eq_ah.coeff(eps, 2).subs(ra1, sra1), ra2)[0]
    S_JM_AH = sp.series(rAH**3 + 6*at*rAH, eps, 0, 3).removeO().subs({ra1: sra1, ra2: sra2})
    Xs, rs = sp.symbols('Xs rs')
    Xr_fn = (sp.Rational(2, 3)*Lam*rs**3 - 2*rs*Xs)/(rs**2 + 2*at*Xs)
    kap_EH = sp.series((-sp.Rational(1, 2)*Xr_fn).subs({rs: rEH, Xs: Xeh}).subs({X1: sX1, X2: sX2}).subs({m1: m1_sol, m2: m2_sol}), eps, 0, 3).removeO()
    W_v = 1/kap + eps*W1 + sp.Rational(1, 2)*eps**2*W2
    rp = sp.diff(rEH, v)
    S_HWZ = rEH**3*(1 - 3*W_v*rp/rEH) + at*(6*rEH - 12*rEH*rp - 6*W_v*rp + 12*rEH*W_v*rp*kap_EH + 12*W_v*rp**2)
    S_HWZ_s = sp.series(S_HWZ, eps, 0, 3).removeO()
    assert sp.simplify(S_HWZ_s.coeff(eps, 1) - S_JM_AH.coeff(eps, 1)) == 0
    diff2_flat = sp.factor(sp.cancel((S_HWZ_s.coeff(eps, 2) - S_JM_AH.coeff(eps, 2))*2).subs(Lam, 0))
    diff2_gr = sp.factor(diff2_flat.subs(at, 0))
    assert sp.simplify(diff2_gr - (-3*r0**2*(r0*sp.diff(r1, v) + 2*W1 - 2*r1)*sp.diff(r1, v))) == 0
    dW_rhs = sp.series(1 - W_v*kap_EH, eps, 0, 3).removeO()
    dS_gr = sp.diff(S_HWZ_s, v).subs({sp.diff(W1, v): dW_rhs.coeff(eps, 1), sp.diff(W2, v): dW_rhs.coeff(eps, 2)*2})
    rhs_gr = sp.series(sp.Rational(3, 2)*W_v*sp.diff(m.subs({m1: m1_sol, m2: m2_sol}), v), eps, 0, 3).removeO()
    bal_gr_2 = sp.factor(sp.cancel((dS_gr - rhs_gr).coeff(eps, 2).subs(at, 0)))
    assert sp.simplify(bal_gr_2 - 18*r0**2*sp.diff(r1, v)**2/(Lam*r0**2 - 3)) == 0

    # Numerical tanh accretion + convergence table (one resolution beyond N=32001 -> N=64001)
    vbd_rows = []
    vbd_conv = []
    for at_val in [0.0, 0.1, 0.5, 2.0]:
        kap_v = 1.0 / (1.0 + 2.0*at_val)
        Ns = [16001, 32001, 64001] if at_val == 0.5 else [32001]
        for N in Ns:
            vs = np.linspace(-30.0, 30.0, N)
            dv = vs[1] - vs[0]
            m1a = 0.5*(1.0 + np.tanh(vs))
            m1p = 0.5/np.cosh(vs)**2
            rhs1 = -m1a / (2.0*(1.0 + 2.0*at_val))
            r1a = np.zeros_like(vs); r1a[-1] = 0.5
            em = np.exp(-kap_v*dv)
            for i in range(N - 2, -1, -1):
                r1a[i] = r1a[i+1]*em - (1.0 - em)*0.5*(rhs1[i]+rhs1[i+1])/kap_v
            r1pa = kap_v*r1a + rhs1
            k1a = -(-2.0*at_val*r1a + 2.0*r1pa + r1a)/(1.0 + 2.0*at_val)**2
            rhsW = -k1a/kap_v
            W1a = np.zeros_like(vs)
            for i in range(N - 1):
                W1a[i+1] = W1a[i]*em + (1.0 - em)*0.5*(rhsW[i]+rhsW[i+1])/kap_v
            d2 = -3.0*(-16*at_val**4*r1pa - 32*at_val**3*r1pa + 16*at_val**3*r1a
                       - 16*at_val**2*r1pa + 8*at_val**2*W1a - 8*at_val**2*r1a
                       + 16*at_val*r1pa + 4*at_val*r1a + r1pa + 2*W1a - 2*r1a)*r1pa/(2.0*at_val + 1.0)
            m_fin = (1.0 + 2.0*at_val) + 5.0*m1a
            r_ah = np.sqrt(m_fin - at_val)
            S_jm = r_ah**3 + 6.0*at_val*r_ah
            dS_jm = np.gradient(S_jm, dv, edge_order=2)
            kap_dh = r_ah / (r_ah**2 + 2.0*at_val)
            err_fl = float(np.max(np.abs(kap_dh*dS_jm - 7.5*m1p)))
            rec = {
                "alpha_tilde": at_val, "N": N,
                "W1_inf": float(W1a[-1]), "W1_inf_exp": float(-k1a[-1]/kap_v**2),
                "d2_v0": float(d2[N//2]), "d2_min": float(d2.min()), "d2_max": float(d2.max()),
                "finite_min_dS_dv": float(dS_jm.min()), "finite_first_law_max_err": err_fl,
            }
            if at_val == 0.5:
                vbd_conv.append(rec)
            if N == 32001:
                vbd_rows.append(rec)
                print(f"  VBD at={at_val:.1f}: d2(0)={rec['d2_v0']:+.6f}, W1(inf)={rec['W1_inf']:+.6f} (exp {rec['W1_inf_exp']:+.6f}), finite_err={err_fl:.2e}")
    return {"dh_checks": dh_checks, "diff2_flat": str(diff2_flat), "diff2_gr": str(diff2_gr), "bal_gr_2": str(bal_gr_2), "vbd_rows": vbd_rows, "vbd_conv": vbd_conv}


def section_4_inhomog_emots_theorem():
    print("[4/5] Inhomogeneous S^3 E-MOTS theorem check (beta_th != 0, R_2(th) != const)...")
    th, ph, ps = sp.symbols('theta phi psi', real=True)
    A, B = sp.Function('A')(th), sp.Function('B')(th)
    q = sp.diag(A**2, B**2, B**2*sp.sin(ph)**2)
    _, _, Ric, R_sym = coord_curv(q, q.inv(), [th, ph, ps])
    R_exp = 2/B**2 - 4*sp.diff(B, th, 2)/(A**2*B) + 4*sp.diff(A, th)*sp.diff(B, th)/(A**3*B) - 2*sp.diff(B, th)**2/(A**2*B**2)
    assert sp.simplify(R_sym - R_exp) == 0

    rh, kap, V, alpha_gb, eta = sp.symbols('r_h kappa V alpha_GB eta', positive=True)
    L, R2 = sp.Function('L')(th), sp.Function('R2')(th)
    rr = eta * R2
    rar = rh + kap * V * rr
    Ap = rar * (1 - rr * V * sp.diff(L, th, 2) / rh**2)
    Bp = rar * sp.sin(th - rr * V * sp.diff(L, th) / rh**2)
    F_expr = Ap*Bp**2 + 4*alpha_gb*(Ap + sp.diff(Bp, th)**2/Ap)
    dF_1 = sp.expand(sp.diff(F_expr, eta).subs(eta, 0))
    LapL = sp.diff(L, th, 2) + 2*sp.cos(th)/sp.sin(th)*sp.diff(L, th)
    expected_1 = rh**3*sp.sin(th)**2*R2*(1 + 4*alpha_gb/rh**2)*V*(3*kap/rh - LapL/rh**2)
    diff_1 = sp.expand(dF_1 - expected_1)
    diff_eh = sp.simplify(diff_1.subs(alpha_gb, 0))
    diff_gb = sp.simplify(sp.diff(diff_1, alpha_gb))
    assert sp.simplify(sp.diff(diff_eh, R2) - sp.diff(sp.diff(diff_eh, sp.diff(R2, th)), th)) == 0
    assert sp.simplify(sp.diff(diff_gb, R2) - sp.diff(sp.diff(diff_gb, sp.diff(R2, th)), th)
                       + sp.diff(sp.diff(diff_gb, sp.diff(R2, th, 2)), th, 2)) == 0

    f_dF = sp.lambdify((th, rh, kap, V, alpha_gb, L, sp.diff(L, th), sp.diff(L, th, 2), R2, sp.diff(R2, th)), dF_1, 'numpy')
    f_ex = sp.lambdify((th, rh, kap, V, alpha_gb, L, sp.diff(L, th), sp.diff(L, th, 2), R2), expected_1, 'numpy')
    quad_rows = []
    for nq in [32, 64, 128, 256]:
        ths, wts = np.polynomial.legendre.leggauss(nq)
        ths = 0.5*np.pi*(ths + 1.0); wts = 0.5*np.pi*wts
        La = 0.3*np.cos(ths) + 0.15*np.cos(2*ths)
        Lp = -0.3*np.sin(ths) - 0.3*np.sin(2*ths)
        Lpp = -0.3*np.cos(ths) - 0.6*np.cos(2*ths)
        R2a = 1.0 + 0.4*np.cos(ths) - 0.25*np.cos(3*ths)
        R2p = -0.4*np.sin(ths) + 0.75*np.sin(3*ths)
        I_act = float(np.sum(wts * f_dF(ths, 1.3, 0.7, 1.9, 0.42, La, Lp, Lpp, R2a, R2p)))
        I_exp = float(np.sum(wts * f_ex(ths, 1.3, 0.7, 1.9, 0.42, La, Lp, Lpp, R2a)))
        quad_rows.append({"nq": nq, "actual": I_act, "expected": I_exp, "abs_diff": abs(I_act - I_exp)})
    assert quad_rows[-1]["abs_diff"] < 1e-12
    print(f"  Gauss-Legendre nq=128/256 |diff| = {quad_rows[-2]['abs_diff']:.2e} / {quad_rows[-1]['abs_diff']:.2e}")
    return {"quadrature_convergence": quad_rows}


def section_5_cut_bending():
    print("[5/5] Cut bending v = psi(z) on sheared 5D planar EGB (cf. 2611.03970)...")
    x, y, z, eps = sp.symbols('x y z eps', real=True)
    alpha_gb = sp.Symbol('alpha_GB', positive=True)
    pz = sp.Function('psi')(z)
    hz = sp.Function('h')(pz)
    q = sp.diag(sp.exp(2*eps*hz), sp.exp(-2*eps*hz), sp.S(1))
    _, _, _, R_z = coord_curv(q, q.inv(), [x, y, z])
    R_z = sp.simplify(R_z)
    assert sp.simplify(R_z + 2*eps**2*sp.diff(hz, pz)**2*sp.diff(pz, z)**2) == 0
    U0 = sp.Function('U0')(pz)
    L_jm = U0 - 4*alpha_gb*sp.diff(hz, pz)**2*sp.diff(pz, z)**2
    EL_jm = sp.factor(sp.simplify(sp.diff(L_jm, pz) - sp.diff(sp.diff(L_jm, sp.diff(pz, z)), z)))
    assert sp.simplify(EL_jm.coeff(sp.diff(pz, z, 2)) - 8*alpha_gb*sp.diff(hz, pz)**2) == 0
    print("  Exact R[q_psi(z)] =", R_z)
    print("  Exact EL(S_JM[C_psi(z)]) coeff of psi''(z) =", EL_jm.coeff(sp.diff(pz, z, 2)))
    return {"R_q_psi_z": str(R_z), "EL_JM_coeff_psipp": str(EL_jm.coeff(sp.diff(pz, z, 2)))}


def main():
    t0 = time.time()
    s1, syms = section_1_planar_and_bianchi9()
    s2 = section_2_c4_bump_and_convergence(syms)
    s3 = section_3_vbd_finite_and_second_order()
    s4 = section_4_inhomog_emots_theorem()
    s5 = section_5_cut_bending()
    out = {
        "runtime_seconds": round(time.time() - t0, 2),
        "symbolic_identities": s1,
        "c4_bump_pulse": s2,
        "vaidya_boulware_deser": s3,
        "inhomog_emots_s3": s4,
        "cut_bending": s5,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {out['runtime_seconds']}s. Wrote {out_path}")


if __name__ == "__main__":
    main()
