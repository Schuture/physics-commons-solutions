"""Exact deterministic 2-loop (O(1/M^2), O(eps^2)) Bethe M-layer calculations in D = 8 - eps.

Self-contained script reproducing:
  1. Exact SymPy 1-loop check against Angelini-Palazzi-Parisi-Rizzo (arXiv:2502.21089v2),
     exact 2-loop tau(m^2) inversion and MS-bar counterterms (u_bar = u_eff * exp(-gamma_E*eps/2)),
     all four zero-free-parameter 1/eps^2 pole conditions (a2=-1/120, p2=7/120, g2=47/480, t2=-2/75),
     exact MS-bar scheme-shift invariance of b_3, and exponent formulas in terms of (a1, p1, g1, t1).
  2. Exhaustive brute-force enumeration of all connected 1PI bridgeless loopless cubic diagrams at
     2 loops for 2-point (degs=[2,2,3,3], I=5) and 3-point (degs=[2,2,2,3,3], I=6) functions.
  3. Exact Gauss-Legendre evaluation of G_{2,a} (nested bubble) at (40,40,80) and (60,60,160),
     with finite-eps checks (eps = 0.05, 0.02, 0.01, 0.005, 0.001) and Richardson 1/eps poles.
  4. Direct MC unit test of G_4 ([S66]) against exact_C3_from_E, and exact Gauss-Legendre evaluation
     of G_{3,a} (triangle with bubble on edge) at (16,16,60), (24,24,100), and (28,28,140),
     plus finite-eps checks and Richardson 1/eps poles.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
    python3 submission/PC-004480/mlayer_2loop_exact.py [--outdir DIR]
"""
import argparse
import itertools
import json
import os
from collections import Counter
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import gamma as Gm
import sympy as sp


def gl01(n):
    x, w = leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def beta_fn(a, b):
    return Gm(a) * Gm(b) / Gm(a + b)


def sympy_msbar_algebra():
    """Exact SymPy derivation of 1-loop check, 2-loop tau(m^2) inversion, MS-bar poles, and exponents."""
    eps, u, um, lam, gE, alpha = sp.symbols('eps u um lam gE alpha')
    a2, a1, a0, p2, p1, p0, g2, g1, g0, t2, t1, t0 = sp.symbols('a2 a1 a0 p2 p1 p0 g2 g1 g0 t2 t1 t0')
    f4, f2, f3, ft = sp.symbols('f4 f2 f3 ft')

    # Verify 1-loop integrals in MS-bar convention u_bar = u_eff * exp(-gamma_E * eps / 2)
    I1_s = sp.expand(sp.series(sp.Rational(1, 6) * sp.gamma(eps/2 - 1) * sp.exp(gE*eps/2), eps, 0, 1).removeO().subs(sp.EulerGamma, gE))
    I2_s = sp.expand(sp.series(sp.Rational(1, 12) * sp.gamma(eps/2) * sp.exp(gE*eps/2), eps, 0, 1).removeO().subs(sp.EulerGamma, gE))
    I3_s = sp.expand(sp.series(sp.Rational(1, 8) * sp.gamma(eps/2) * sp.exp(gE*eps/2), eps, 0, 1).removeO().subs(sp.EulerGamma, gE))
    I4_s = sp.expand(sp.series(sp.Rational(1, 30) * sp.gamma(eps/2) * sp.exp(gE*eps/2), eps, 0, 1).removeO().subs(sp.EulerGamma, gE))
    dt1_s = sp.expand(sp.series(sp.Rational(1, 120) * (8 + eps) * sp.gamma(eps/2) * sp.exp(gE*eps/2), eps, 0, 1).removeO().subs(sp.EulerGamma, gE))
    assert I1_s == -1/(3*eps) - sp.Rational(1, 6)
    assert I2_s == 1/(6*eps)
    assert I3_s == 1/(4*eps)
    assert I4_s == 1/(15*eps)
    assert dt1_s == 2/(15*eps) + sp.Rational(1, 60)

    # Exact 2-loop tau(m^2) inversion
    s1_sym, s1p_sym, s2_sym, s2p_sym = sp.symbols('s1 s1p s2 s2p')
    m2_over_tau = sp.series((1 + u*s1_sym + u**2*s2_sym) / (1 + u*s1p_sym + u**2*s2p_sym), u, 0, 3).removeO()
    c1_sym, c2_sym = sp.symbols('c1 c2')
    ut = um * (1 - sp.Rational(1, 2)*eps*um*c1_sym)
    inv_eq = sp.expand(sp.series((1 + um*c1_sym + um**2*c2_sym) * m2_over_tau.subs(u, ut) - 1, um, 0, 3).removeO())
    c1_sol = sp.solve(inv_eq.coeff(um, 1), c1_sym)[0]
    c2_sol = sp.simplify(sp.solve(inv_eq.coeff(um, 2).subs(c1_sym, c1_sol), c2_sym)[0])

    s1 = I1_s / 2
    s1p = -I4_s / 2
    p1_1l = -I2_s
    g1_1l = -I3_s
    c1_val = c1_sol.subs({s1_sym: s1, s1p_sym: s1p})
    ct_chi2 = sp.expand(sp.series((s1p**2 + sp.Rational(1, 2)*eps*c1_val*s1p), eps, 0, 0).removeO())
    ct_pid  = sp.expand(sp.series((-sp.Rational(1, 2)*eps*c1_val*p1_1l), eps, 0, 0).removeO())
    ct_g3   = sp.expand(sp.series((-sp.Rational(1, 2)*eps*c1_val*g1_1l), eps, 0, 0).removeO())
    ct_dt   = sp.expand(sp.series((1 - eps)*(c2_sol + s2_sym - s2p_sym).subs({s1_sym: s1, s1p_sym: s1p}), eps, 0, 0).removeO())
    assert ct_chi2 == -1/(450*eps) + 1/(900*eps**2)
    assert ct_pid == 1/(90*eps)
    assert ct_g3 == 1/(60*eps)
    assert ct_dt == -11/(1800*eps) + 1/(45*eps**2)

    # Renormalized beta function & effective exponents in MS-bar (u_bar)
    c2m2 = 1 + u*(1/(30*eps) + f4) + u**2*(a2/eps**2 + a1/eps + a0)
    pid  = 1 + u*(-1/(6*eps) + f2) + u**2*(p2/eps**2 + p1/eps + p0)
    gam3 = 1 + u*(-1/(4*eps) + f3) + u**2*(g2/eps**2 + g1/eps + g0)
    dtdm = 1 + u*(2/(15*eps) + ft) + u**2*(t2/eps**2 + t1/eps + t0)

    lam_u = sp.series(u * c2m2**4 * pid * gam3**2, u, 0, 4).removeO()
    L1 = sp.collect(lam_u, u).coeff(u, 2)
    L2 = sp.collect(lam_u, u).coeff(u, 3)
    u_lam = lam - L1*lam**2 + (2*L1**2 - L2)*lam**3
    beta_lam = sp.expand(sp.series((-sp.Rational(1, 2)*eps*u*sp.diff(lam_u, u)).subs(u, u_lam), lam, 0, 4).removeO())
    b3_eps = sp.series(sp.collect(beta_lam, lam).coeff(lam, 3), eps, 0, 1).removeO()
    g2_req = sp.solve(sp.expand(b3_eps).coeff(eps, -1).subs({a2: sp.Rational(-1, 120), p2: sp.Rational(7, 120)}), g2)[0]
    assert g2_req == sp.Rational(47, 480)

    # Verify MS-bar scheme-shift invariance of b_3 under u_bar -> u_bar * (1 + alpha*eps)
    b3_shift = sp.expand(sp.expand(b3_eps).coeff(eps, 0).subs({
        a2: sp.Rational(-1, 120), p2: sp.Rational(7, 120), g2: sp.Rational(47, 480),
        f4: alpha/30, f2: -alpha/6, f3: -alpha/4,
        a1: a1 + 2*alpha*sp.Rational(-1, 120), p1: p1 + 2*alpha*sp.Rational(7, 120), g1: g1 + 2*alpha*sp.Rational(47, 480),
    }))
    assert sp.simplify(sp.diff(b3_shift, alpha)) == 0

    def eff_exp(expr_u):
        q_u = sp.series(-sp.Rational(1, 2)*eps*u*sp.diff(expr_u, u)/expr_u, u, 0, 3).removeO()
        return sp.expand(sp.series(q_u.subs(u, u_lam), lam, 0, 3).removeO())

    poles = {a2: sp.Rational(-1, 120), p2: sp.Rational(7, 120), g2: sp.Rational(47, 480), t2: sp.Rational(-2, 75),
             f4: 0, f2: 0, f3: 0, ft: sp.Rational(1, 60)}
    eta_l = sp.expand(2 * eff_exp(c2m2).subs(poles))
    etab_l = sp.expand(2 * eff_exp(c2m2**2 * pid).subs(poles))
    c2_l = sp.expand(eff_exp(dtdm).subs(poles))
    assert sp.expand(sp.series(eta_l.coeff(lam, 2), eps, 0, 0).removeO()).coeff(eps, -1) == 0
    assert sp.expand(sp.series(etab_l.coeff(lam, 2), eps, 0, 0).removeO()).coeff(eps, -1) == 0
    assert sp.expand(sp.series(c2_l.coeff(lam, 2), eps, 0, 0).removeO()).coeff(eps, -1) == 0

    b3_0 = sp.expand(sp.expand(b3_eps).coeff(eps, 0).subs(poles))
    lc2 = sp.solve(sp.series((-sp.Rational(1, 2)*eps*lam + sp.Rational(4, 15)*lam**2 + b3_0*lam**3).subs(
        lam, sp.Rational(15, 8)*eps + sp.symbols('x')*eps**2), eps, 0, 4).removeO().coeff(eps, 3), sp.symbols('x'))[0]
    lam_c = sp.Rational(15, 8)*eps + lc2*eps**2
    omega_c = sp.expand(sp.series(-2*(-sp.Rational(1, 2)*eps + sp.Rational(8, 15)*lam + 3*b3_0*lam**2).subs(lam, lam_c), eps, 0, 3).removeO())
    eta_c = sp.expand(sp.series(eta_l.subs(lam, lam_c), eps, 0, 3).removeO())
    etab_c = sp.expand(sp.series(etab_l.subs(lam, lam_c), eps, 0, 3).removeO())
    c2_c = sp.expand(sp.series(c2_l.subs(lam, lam_c), eps, 0, 3).removeO())
    nu_c = sp.expand(sp.series(1 / (2*(1 + c2_c)), eps, 0, 3).removeO())
    theta_c = sp.expand(2 + eta_c - etab_c)

    return {
        "I1_msbar": str(I1_s), "I2_msbar": str(I2_s), "I3_msbar": str(I3_s), "I4_msbar": str(I4_s),
        "dt1_msbar": str(dt1_s),
        "CT_chi2": str(ct_chi2), "CT_pid": str(ct_pid), "CT_G3": str(ct_g3), "CT_dt": str(ct_dt),
        "poles_1e2": {"a2": "-1/120", "p2": "7/120", "g2": "47/480", "t2": "-2/75"},
        "b3": str(b3_0), "lc2": str(sp.expand(lc2)),
        "omega": str(omega_c), "eta": str(eta_c), "eta_bar": str(etab_c),
        "theta": str(theta_c), "nu": str(nu_c),
        "inv_etab_plus_3eta": str(sp.simplify(etab_c + 3*eta_c)),
        "inv_nu_plus_eta_minus_half": str(sp.simplify(nu_c + eta_c - sp.Rational(1, 2))),
        "b3_shift_alpha_deriv": 0,
    }


def graph_census_2loop():
    """Brute-force enumerate all connected 1PI bridgeless loopless 2-loop cubic graphs."""
    def is_connected(n, edges):
        adj = [set() for _ in range(n)]
        for u, v in edges:
            adj[u].add(v); adj[v].add(u)
        seen = {0}; stack = [0]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y); stack.append(y)
        return len(seen) == n

    def is_bridgeless(n, edges):
        return all(is_connected(n, edges[:i] + edges[i+1:]) for i in range(len(edges)))

    def canonical(n, edges, n_ext):
        best = None
        for pe in itertools.permutations(range(n_ext)):
            for pi in itertools.permutations(range(n_ext, n)):
                p = pe + pi
                ce = tuple(sorted(tuple(sorted((p[u], p[v]))) for u, v in edges))
                if best is None or ce < best:
                    best = ce
        return best

    def aut_int_times_par(n, edges, n_ext):
        es = Counter(tuple(sorted(e)) for e in edges)
        cnt = 0
        for pi in itertools.permutations(range(n_ext, n)):
            p = tuple(range(n_ext)) + pi
            if Counter(tuple(sorted((p[u], p[v]))) for u, v in edges) == es:
                cnt += 1
        par = 1
        for k in es.values():
            for j in range(1, k + 1):
                par *= j
        return cnt * par

    def enum_case(n_ext, n_int, degs):
        n = n_ext + n_int
        n_edges = sum(degs) // 2
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rem = list(degs); cur = []; res = {}
        def bt(idx):
            if len(cur) == n_edges:
                if all(r == 0 for r in rem) and is_connected(n, cur) and is_bridgeless(n, cur):
                    can = canonical(n, cur, n_ext)
                    if can not in res:
                        pl = set()
                        for pe in itertools.permutations(range(n_ext)):
                            bi = None
                            for pi in itertools.permutations(range(n_ext, n)):
                                p = pe + pi
                                ce = tuple(sorted(tuple(sorted((p[u], p[v]))) for u, v in cur))
                                if bi is None or ce < bi:
                                    bi = ce
                            pl.add(bi)
                        aut = aut_int_times_par(n, cur, n_ext)
                        res[can] = {"edges": [list(e) for e in can], "placements": len(pl),
                                    "aut_int_par": aut, "weight": len(pl) / aut}
                return
            if idx == len(pairs):
                return
            u, v = pairs[idx]
            for m in range(min(rem[u], rem[v], 2) + 1):
                rem[u] -= m; rem[v] -= m
                cur.extend([(u, v)] * m)
                bt(idx + 1)
                for _ in range(m):
                    cur.pop()
                rem[u] += m; rem[v] += m
        bt(0)
        return list(res.values())

    g2 = enum_case(2, 2, [2, 2, 3, 3])
    g3 = enum_case(3, 2, [2, 2, 2, 3, 3])
    assert len(g2) == 2 and len(g3) == 3
    return {"two_point_L2": g2, "three_point_L2": g3}


def G2a_amp_smooth(LA, La, Lb, LB):
    """Smooth (zero La-Lb cancellation) exact C2_amp, D2_amp for nested bubble G_{2,a} (S=1/2)."""
    S = LA + LB; s = La + Lb; p = La * Lb
    num_div = LA*LA*S + 2.0*LA*(S*s + p) + S*(s*s - p) + p*s
    frac = num_div / ((S + La) * (S + Lb))
    dA = 4.0 * p * (LA + s) / s
    return 0.5 * (dA - 4.0 * p / s * frac), 0.5 * (-2.0 * p * LB * (LA + s) / s)


def compute_G2a(nu, nv, nw, eps):
    """Exact Gauss-Legendre integration of G_{2,a} with w->0 and w->oo smooth Beta subtractions."""
    ug, wu = gl01(nu); vg, wv = gl01(nv)
    U, V = np.meshgrid(ug, vg, indexing='ij'); Wuv = np.outer(wu, wv)
    yg, wy = gl01(nw); w_y = yg / (1.0 - yg)
    def terms(ww):
        La = ww * U; Lb = ww * (1.0 - U); U_n = 1.0 + ww * U * (1.0 - U)
        fk_n = (1.0 - V) * (V + ww * U * (1.0 - U)) / U_n
        c_n, d_n = G2a_amp_smooth(V, La, Lb, 1.0 - V)
        p = U * (1.0 - U)
        rS  = -c_n * V / (ww * U_n**(4.0 - 0.5*eps))
        rSp = +c_n * fk_n * V / (ww * U_n**(4.0 - 0.5*eps))
        rPi = -d_n * V / (ww * U_n**(4.0 - 0.5*eps))
        aS0  = -2.0 * p * V**2 * (1.0 - V)
        aS1  = -2.0 * p * V * (1.0 - V) * ((1.0 - V) - (4.0 - 0.5*eps) * V * p)
        aSp0 = +2.0 * p * V**3 * (1.0 - V)**2
        aSp1 = +2.0 * p * V**2 * (1.0 - V)**2 * ((1.0 - V) * (1.0 + p) - (4.0 - 0.5*eps) * V * p)
        aPi0 = +p * V**2 * (1.0 - V)
        aPi1 = +p * V * (1.0 - V) * (1.0 - (4.0 - 0.5*eps) * V * p)
        return rS, rSp, rPi, aS0, aS1, aSp0, aSp1, aPi0, aPi1
    subS = subSp = subPi = 0.0
    for iw in range(nw):
        ww = w_y[iw]; y = yg[iw]; wy_i = wy[iw]
        f0 = 1.0 / (1.0 + ww)**2; f1 = ww / (1.0 + ww)**2
        rS, rSp, rPi, aS0, aS1, aSp0, aSp1, aPi0, aPi1 = terms(ww)
        subS  += wy_i * y**(-2.0 + 0.5*eps) * (1.0 - y)**(0.5*eps - 1.0) * (Wuv*(rS  - aS0*f0  - (aS1 + 2*aS0)*f1)).sum()
        subSp += wy_i * y**(-2.0 + 0.5*eps) * (1.0 - y)**(0.5*eps)       * (Wuv*(rSp - aSp0*f0 - (aSp1 + 2*aSp0)*f1)).sum()
        subPi += wy_i * y**(-2.0 + 0.5*eps) * (1.0 - y)**(0.5*eps)       * (Wuv*(rPi - aPi0*f0 - (aPi1 + 2*aPi0)*f1)).sum()
    _, _, _, aS0, aS1, aSp0, aSp1, aPi0, aPi1 = terms(1e-8)
    IS0, IS1 = (Wuv*aS0).sum(), (Wuv*aS1).sum()
    ISp0, ISp1 = (Wuv*aSp0).sum(), (Wuv*aSp1).sum()
    IPi0, IPi1 = (Wuv*aPi0).sum(), (Wuv*aPi1).sum()
    ems = np.exp(np.euler_gamma * eps)
    S  = 0.25 * ems * Gm(eps - 1.0) * (IS0*beta_fn(-1+0.5*eps, 2+0.5*eps) + (IS1+2*IS0)*beta_fn(0.5*eps, 1+0.5*eps) + subS)
    Sp = 0.25 * ems * Gm(eps)       * (ISp0*beta_fn(-1+0.5*eps, 3+0.5*eps) + (ISp1+2*ISp0)*beta_fn(0.5*eps, 2+0.5*eps) + subSp)
    Pi = 0.50 * ems * Gm(eps)       * (IPi0*beta_fn(-1+0.5*eps, 3+0.5*eps) + (IPi1+2*IPi0)*beta_fn(0.5*eps, 2+0.5*eps) + subPi)
    return float(S), float(Sp), float(Pi)


def G3a_amp_smooth(LA, La, Lb, LB, LC):
    """Smooth exact C3_lc(G_{3,a}^{amp}) for inner bubble (La, Lb) on edge LA of triangle (LA, LB, LC)."""
    S = LA + LB + LC; Q = LB * LC; s = La + Lb; p = La * Lb
    num = S * (s*s - p) + p * s + 2.0 * LA * (S * s + p) + (LA*LA - Q) * S
    return 2.0 * p / s * ((LA + s) - num / ((S + La) * (S + Lb)))


def compute_G3a(nr, nt, eps):
    """Exact Gauss-Legendre integration of G_{3,a} (3 edges * 1/2 symm * 1/2 norm = 0.75)."""
    ug, wu = gl01(nr); v1g, wv1 = gl01(nr); v2g, wv2 = gl01(nr)
    U, V1, V2 = np.meshgrid(ug, v1g, v2g, indexing='ij')
    W = wu[:, None, None] * wv1[None, :, None] * wv2[None, None, :]
    LA = V1; LB = (1.0 - V1) * V2; LC = (1.0 - V1) * (1.0 - V2)
    Q = LB * LC; p = U * (1.0 - U); jac_v = V1 * (1.0 - V1)
    a0 = 2.0 * p * jac_v * (LA * LB + LB * LC + LC * LA)
    a1 = 2.0 * p * jac_v * (((1.0 - LA)**2 - Q) - (4.0 - 0.5*eps) * p * (LA * LB + LB * LC + LC * LA))
    yg, wy = gl01(nt); w_y = yg / (1.0 - yg)
    sub = 0.0
    for iw in range(nt):
        ww = w_y[iw]; y = yg[iw]; wy_i = wy[iw]
        f0 = 1.0 / (1.0 + ww)**2; f1 = ww / (1.0 + ww)**2
        U_n = 1.0 + ww * p
        raw = G3a_amp_smooth(LA, ww * U, ww * (1.0 - U), LB, LC) * jac_v / (ww * U_n**(4.0 - 0.5*eps))
        sub += wy_i * y**(-2.0 + 0.5*eps) * (1.0 - y)**(0.5*eps) * (W * (raw - a0*f0 - (a1 + 2*a0)*f1)).sum()
    I0 = (W * a0).sum(); I1 = (W * a1).sum()
    ems = np.exp(np.euler_gamma * eps)
    return float(0.75 * ems * Gm(eps) * (I0 * beta_fn(-1+0.5*eps, 3+0.5*eps) + (I1 + 2*I0) * beta_fn(0.5*eps, 2+0.5*eps) + sub))


def unit_test_G4_and_Pbub():
    """Verify [S51] P_bub integral==0 and [S66] G_4 triangle formula against exact box3_conv MC."""
    LA, La, Lb, LB = 3.1, 1.2, 2.7, 4.9
    denom = La*La - Lb*Lb
    d = 4.0 * La * Lb * (LA + La + Lb) / (La + Lb)
    c1 = -2.0 * La * Lb * La * (LA + La)**2 / denom
    c2 = +2.0 * La * Lb * Lb * (LA + Lb)**2 / denom
    assert abs(d + 2.0*(c1/(LA+La) + c2/(LA+Lb))) < 1e-12
    C_sm, D_sm = G2a_amp_smooth(LA, La, Lb, LB)
    C_ref = 0.5 * (d + 2.0*(c1/(LA+La+LB) + c2/(LA+Lb+LB)))
    D_ref = 0.5 * (0.25 * d * (-2.0*LB))
    assert abs(C_sm - C_ref) < 1e-12 and abs(D_sm - D_ref) < 1e-12

    rng = np.random.default_rng(7); N = 400000
    r, b, c = 1.2, 0.8, 1.5
    J1 = rng.choice([-1.0, 1.0], N) * rng.exponential(1.0/r, N)
    J2 = rng.choice([-1.0, 1.0], N) * rng.exponential(1.0/b, N)
    J3 = rng.choice([-1.0, 1.0], N) * rng.exponential(1.0/c, N)
    def c3_tri(j1, j2, j3):
        E0 = -(j3+j1+j2); E1 = -(-j3+j1-j2); E2 = -(-j3-j1+j2); E3 = -(j3-j1-j2)
        out = np.zeros_like(j1)
        for Es, E1f, E2f, E3f in [(E0,E1,E2,E3), (E1,E0,E3,E2), (E2,E3,E0,E1), (E3,E2,E1,E0)]:
            a1 = 0.5*(E1f-Es); a2 = 0.5*(E2f-Es); a3 = 0.5*(E3f-Es)
            m = (a1 > 0) & (a2 > 0) & (a3 > 0)
            if not np.any(m):
                continue
            x1, x2, x3 = a1[m], a2[m], a3[m]; acc = np.zeros_like(x1)
            for e1 in (-1.0, 1.0):
                for e2 in (-1.0, 1.0):
                    for e3 in (-1.0, 1.0):
                        v = e1*x1 + e2*x2 + e3*x3; pos = v > 0
                        acc[pos] += e1*e2*e3*v[pos]*v[pos]
            out[m] += 0.5 * acc
        return out
    z = np.zeros(N)
    t3 = 8*r*b*c * c3_tri(J1, J2, J3).mean()
    td1 = -8*r*b*c * c3_tri(z, J2, J3).mean()
    td2 = -8*r*b*c * c3_tri(J1, z, J3).mean()
    td3 = -8*r*b*c * c3_tri(J1, J2, z).mean()
    g4_mc = (t3 + td1 + td2 + td3) / 32.0
    g4_ex = -(r*b + b*c + c*r) / (r + b + c)
    assert abs(g4_mc - g4_ex) < 0.03
    return {"G4_mc": float(g4_mc), "G4_exact": float(g4_ex), "delta1_mc": float(td1/32.0), "delta1_exact": float(-r)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=os.path.dirname(os.path.abspath(__file__)))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    print("=== 1. SYMPY MS-BAR ALGEBRA & 1/eps^2 POLE VERIFICATION ===")
    alg = sympy_msbar_algebra()
    for k in ["CT_chi2", "CT_pid", "CT_G3", "CT_dt", "b3", "lc2", "omega", "eta", "eta_bar", "theta", "nu",
              "inv_etab_plus_3eta", "inv_nu_plus_eta_minus_half"]:
        print(f"  {k:28s} = {alg[k]}")

    print("\n=== 2. EXHAUSTIVE 2-LOOP 1PI CUBIC GRAPH CENSUS ===")
    census = graph_census_2loop()
    print("  2-pt L=2:", census["two_point_L2"])
    print("  3-pt L=2:", census["three_point_L2"])

    print("\n=== 3. UNIT TESTS ([S51] P_bub & [S66] G_4) ===")
    ut = unit_test_G4_and_Pbub()
    print(f"  G4 MC = {ut['G4_mc']:+.5f} vs exact [S66] = {ut['G4_exact']:+.5f}")

    print("\n=== 4. EXACT G_{2,a} GL CONVERGENCE & FINITE-eps CHECK ===")
    g2a_out = {}
    for cfg in [(40, 40, 80), (60, 60, 160)]:
        S1, Sp1, Pi1 = compute_G2a(*cfg, 0.002)
        S2, Sp2, Pi2 = compute_G2a(*cfg, 0.001)
        dS = 2*(0.001*(-(1-0.001)*S2 + 1/(60*0.001**2))) - (0.002*(-(1-0.002)*S1 + 1/(60*0.002**2)))
        mSp = 2*(0.001*(-Sp2 + 1/(900*0.001**2))) - (0.002*(-Sp1 + 1/(900*0.002**2)))
        Pi = 2*(0.001*(Pi2 - 1/(60*0.001**2))) - (0.002*(Pi1 - 1/(60*0.002**2)))
        Sp_dt = 2*(0.001*((1-0.001)*Sp2 - 1/(900*0.001**2))) - (0.002*((1-0.002)*Sp1 - 1/(900*0.002**2)))
        print(f"  GL {cfg}: d(-S2a)/dm2={dS:+.8f}, -S2a'={mSp:+.8f}, Pi2a/2={Pi:+.8f}, (1-e)S2a'={Sp_dt:+.8f}")
        g2a_out[str(cfg)] = {"dS_pole": dS, "mSp_pole": mSp, "Pi_pole": Pi, "Sp_dt_pole": Sp_dt}
    g2a_eps = []
    for e in [0.05, 0.02, 0.01, 0.005, 0.001]:
        S, Sp, Pi = compute_G2a(60, 60, 160, e)
        g2a_eps.append({"eps": e, "dS_res": e*(-(1-e)*S + 1/(60*e**2)),
                        "mSp_res": e*(-Sp + 1/(900*e**2)), "Pi_res": e*(Pi - 1/(60*e**2))})

    print("\n=== 5. EXACT G_{3,a} GL CONVERGENCE & FINITE-eps CHECK ===")
    g3a_out = {}
    for nr, nt in [(16, 60), (24, 100), (28, 140)]:
        v1 = compute_G3a(nr, nt, 0.002)
        v2 = compute_G3a(nr, nt, 0.001)
        p = 2*(0.001*(v2 - 1/(240*0.001**2))) - (0.002*(v1 - 1/(240*0.002**2)))
        print(f"  GL ({nr}, {nr}, {nt}): G3a={p:+.8f}, +CT(+1/60)={p + 1/60:+.8f}")
        g3a_out[f"({nr}, {nr}, {nt})"] = {"g3a_pole": p, "g3a_plus_ct": p + 1.0/60.0}
    g3a_eps = []
    for e in [0.05, 0.02, 0.01, 0.005, 0.001]:
        v = compute_G3a(28, 140, e)
        g3a_eps.append({"eps": e, "eps2_G3a": e*e*v, "g3a_res": e*(v - 1/(240*e**2))})

    out_path = os.path.join(args.outdir, "results_exact.json")
    with open(out_path, "w") as f:
        json.dump({"algebra": alg, "census": census, "unit_tests": ut,
                   "G2a": g2a_out, "G2a_finite_eps": g2a_eps,
                   "G3a": g3a_out, "G3a_finite_eps": g3a_eps}, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
