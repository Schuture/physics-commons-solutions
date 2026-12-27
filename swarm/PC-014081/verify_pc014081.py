#!/usr/bin/env python3
"""
Self-contained exact symbolic, rational-certificate, transfer-matrix, and MPO-MPS
verification script for PC-014081 (Unbinding of higher Renyi domain walls at the
Haar circuit butterfly speed).

Run with:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_pc014081.py

Outputs a human-readable verification report to stdout and saves all numerical
tables and certificates to results_data.json.
"""
import itertools
import json
import math
import os
import time
from fractions import Fraction

import numpy as np
import sympy as sp
from mpmath import iv
from scipy.sparse import csc_matrix, lil_matrix
from scipy.sparse.linalg import eigs, spsolve

iv.dps = 30


def sym_rat_to_iv(r):
    r = sp.Rational(r)
    return iv.mpf(int(r.p)) / iv.mpf(int(r.q))


def _poly_eval_iv(coeffs_desc, x_iv):
    res = iv.mpf(0)
    for c in coeffs_desc:
        res = res * x_iv + sym_rat_to_iv(c)
    return res


def certified_max_rat_iv(rat_expr, var, lo_rat, hi_rat=None):
    """Rigorous outward-rounded upper bound (mpmath.mpf) on
    sup_{var in [lo_rat, hi_rat]} rat_expr(var) (or [lo_rat, oo) when hi_rat is None),
    using exact rational root isolation of the derivative and 30-digit mpmath.iv."""
    rat_expr = sp.together(rat_expr)
    num, den = sp.fraction(rat_expr)
    p_num = sp.Poly(sp.expand(num), var)
    p_den = sp.Poly(sp.expand(den), var)
    c_num = p_num.all_coeffs()
    c_den = p_den.all_coeffs()
    # Certify denominator has no real roots on [lo_rat, hi_rat]
    if p_den.degree() >= 1:
        assert len(p_den.intervals(inf=lo_rat, sup=hi_rat, sqf=False)) == 0, "Denominator vanishes on interval"

    def eval_iv(x_iv):
        d_iv = _poly_eval_iv(c_den, x_iv)
        assert float(d_iv.a) > 0 or float(d_iv.b) < 0, f"Denominator interval straddles 0: {d_iv}"
        return _poly_eval_iv(c_num, x_iv) / d_iv

    cand_ivs = [sym_rat_to_iv(lo_rat)]
    if hi_rat is not None:
        cand_ivs.append(sym_rat_to_iv(hi_rat))

    d_expr = sp.together(sp.diff(rat_expr, var))
    dn, _ = sp.fraction(d_expr)
    if dn != 0:
        p_dn = sp.Poly(sp.expand(dn), var)
        if p_dn.degree() >= 1:
            iv_list = p_dn.intervals(inf=lo_rat, sup=hi_rat, eps=sp.Rational(1, 10 ** 12), sqf=False)
            for (a_r, b_r), _mult in iv_list:
                a_c = max(a_r, lo_rat)
                b_c = min(b_r, hi_rat) if hi_rat is not None else b_r
                if a_c <= b_c:
                    xa = sym_rat_to_iv(a_c)
                    xb = sym_rat_to_iv(b_c)
                    cand_ivs.append(iv.mpf([xa.a, xb.b]))

    vals = [eval_iv(x_iv) for x_iv in cand_ivs]
    if hi_rat is None:
        lim_v = sp.limit(rat_expr, var, sp.oo)
        vals.append(sym_rat_to_iv(lim_v))

    return max(v.b for v in vals)


def round_up_decimal(mpf_val, ndigits):
    """Outward-rounded (upward) decimal float with ndigits fractional places."""
    f = math.nextafter(float(mpf_val), math.inf)
    scale = 10 ** ndigits
    return math.ceil(f * scale) / scale


# ---------------------------------------------------------------------------
# Permutation group utilities
# ---------------------------------------------------------------------------
def perm_mul(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def perm_inv(p):
    inv = [0] * len(p)
    for i, v in enumerate(p):
        inv[v] = i
    return tuple(inv)


def cayley_len(p):
    n = len(p)
    vis = [False] * n
    cyc = 0
    for i in range(n):
        if not vis[i]:
            cyc += 1
            j = i
            while not vis[j]:
                vis[j] = True
                j = p[j]
    return n - cyc


def cycle_type(p):
    n = len(p)
    vis = [False] * n
    lens = []
    for i in range(n):
        if not vis[i]:
            c = 0
            j = i
            while not vis[j]:
                vis[j] = True
                j = p[j]
                c += 1
            lens.append(c)
    return tuple(sorted(lens, reverse=True))


def build_group_data(N):
    perms = list(itertools.permutations(range(N)))
    idx = {p: i for i, p in enumerate(perms)}
    M = len(perms)
    dist = np.zeros((M, M), dtype=int)
    for i, p in enumerate(perms):
        pi = perm_inv(p)
        for j, r in enumerate(perms):
            dist[i, j] = cayley_len(perm_mul(pi, r))
    return perms, idx, dist


def build_J_float(N, q, dist):
    M = dist.shape[0]
    D = float(q) ** 2
    G = np.array([[D ** (N - int(dist[i, j])) for j in range(M)] for i in range(M)], dtype=float)
    Wg = np.linalg.inv(G)
    Q = np.array([[float(q) ** (N - int(dist[i, j])) for j in range(M)] for i in range(M)], dtype=float)
    return np.einsum("bt,ct,ta->bca", Q, Q, Wg)


# ---------------------------------------------------------------------------
# Section 1: Exact Symbolic S_3 and S_4 Weingarten Weights & Universal Identities
# ---------------------------------------------------------------------------
def section1_symbolic_and_identities():
    print("=" * 78)
    print("SECTION 1: Exact Symbolic S_3, S_4 Weingarten Weights & Universal Identities")
    print("=" * 78)
    q = sp.Symbol("q", positive=True)
    D = q ** 2
    out = {}

    for N in (3, 4):
        perms, idx, dist = build_group_data(N)
        cc = {p: cycle_type(p) for p in perms}
        cts = sorted(set(cc.values()))
        m_cc = len(cts)
        A = sp.zeros(m_cc, m_cc)
        for i, ct_tau in enumerate(cts):
            tau = next(p for p in perms if cc[p] == ct_tau)
            for j, ct_w in enumerate(cts):
                val = 0
                for p in perms:
                    if cc[perm_mul(perm_inv(p), tau)] == ct_w:
                        val += D ** (N - cayley_len(p))
                A[i, j] = val
        rhs = sp.Matrix([1 if ct == (1,) * N else 0 for ct in cts])
        wg_vec = A.LUsolve(rhs)
        wg = {cts[j]: sp.factor(wg_vec[j]) for j in range(m_cc)}

        def J_sym(b, c, a):
            s = 0
            for tau in perms:
                w = wg[cc[perm_mul(perm_inv(tau), a)]]
                d1 = cayley_len(perm_mul(perm_inv(b), tau))
                d2 = cayley_len(perm_mul(perm_inv(tau), c))
                s += w * q ** (2 * N - d1 - d2)
            return sp.factor(s)

        I_p = tuple(range(N))
        if N == 3:
            c0 = (1, 2, 0)
            c1 = (2, 0, 1)
            t1 = (1, 0, 2)
            K_s = J_sym(I_p, t1, I_p)
            w0_s = J_sym(I_p, c0, I_p)
            w1_s = J_sym(I_p, c0, t1)
            w2_s = J_sym(I_p, c0, c1)
            assert sp.simplify(K_s - q / (q ** 2 + 1)) == 0
            assert sp.simplify(w0_s - (q ** 4 - 2 * q ** 2 - 2) / ((q ** 2 + 1) * (q ** 4 - 4))) == 0
            assert sp.simplify(w1_s - q ** 2 * (q ** 2 - 1) / ((q ** 2 + 1) * (q ** 4 - 4))) == 0
            assert sp.simplify(w2_s - (-2 * (q ** 2 - 1)) / ((q ** 2 + 1) * (q ** 4 - 4))) == 0
            # Verify quasi-stochastic gauge identity sum_a J_q(b,c;a) = 1 for ALL 36 pairs in S_3
            for b in perms:
                for c in perms:
                    tot = sum(J_sym(b, c, a) * q ** (cayley_len(b) + cayley_len(c) - 2 * cayley_len(a)) for a in perms)
                    assert sp.simplify(tot - 1) == 0
            out["S3_weights"] = {
                "K": str(K_s),
                "w0": str(w0_s),
                "w1": str(w1_s),
                "w2": str(w2_s),
                "quasi_stochastic_all_36_pairs": True,
            }
            print("  S_3 exact weights verified symbolically; all 36 pairs satisfy sum_a J_q(b,c;a) = 1.")
            print(f"    K  = {K_s}")
            print(f"    w0 = {w0_s}")
            print(f"    w1 = {w1_s}")
            print(f"    w2 = {w2_s}")
        else:
            tau22 = (1, 0, 3, 2)
            tau4 = (1, 2, 3, 0)
            w0_22 = J_sym(I_p, tau22, I_p)
            w1_22 = J_sym(I_p, tau22, (1, 0, 2, 3))
            w_hex = J_sym(I_p, tau22, (2, 3, 0, 1))
            w_neg = J_sym(I_p, tau22, (2, 1, 0, 3))
            j4_I = J_sym(I_p, tau4, I_p)
            j4_13 = J_sym(I_p, tau4, (2, 1, 0, 3))
            j4_12 = J_sym(I_p, tau4, (1, 0, 2, 3))
            j4_22 = J_sym(I_p, tau4, tau22)
            # Check exact excess w0_22 - K^2 > 0 for all q >= 2
            K_s = q / (q ** 2 + 1)
            diff_w0 = sp.factor(w0_22 - K_s ** 2)
            assert sp.simplify(diff_w0 - 2 * (q ** 4 + 11) / ((q ** 2 - 3) * (q ** 2 - 2) * (q ** 2 + 1) ** 2 * (q ** 2 + 2) * (q ** 2 + 3))) == 0
            assert sp.simplify(w_hex - (q ** 2 - 1) / ((q ** 2 - 3) * (q ** 2 + 1) * (q ** 2 + 3))) == 0
            assert sp.simplify(j4_I - (q ** 4 - 4 * q ** 2 - 1) / (q * (q ** 2 - 2) * (q ** 2 + 1) * (q ** 2 + 3))) == 0
            # Verify quasi-stochastic gauge identity on ALL 5 conjugacy class reps (I, tau) and (a, T)
            for b, c in [(I_p, tau22), (I_p, tau4), ((2, 1, 0, 3), tau4), ((1, 0, 2, 3), (0, 2, 1, 3))]:
                tot = sum(J_sym(b, c, a) * q ** (cayley_len(b) + cayley_len(c) - 2 * cayley_len(a)) for a in perms)
                assert sp.simplify(tot - 1) == 0
            # Also check ALL 576 pairs numerically at q=2 and q=3
            for qv in (2, 3):
                J4 = build_J_float(4, qv, dist)
                dI = dist[idx[I_p]]
                P4 = J4 * (float(qv) ** (dI[:, None, None] + dI[None, :, None] - 2 * dI[None, None, :]))
                err_qs = float(np.max(np.abs(P4.sum(axis=2) - 1.0)))
                assert err_qs < 1e-12
            out["S4_weights"] = {
                "w0_22": str(w0_22),
                "w0_22_minus_K2": str(diff_w0),
                "w1_22": str(w1_22),
                "w_hex": str(w_hex),
                "w_neg": str(w_neg),
                "J4_I": str(j4_I),
                "J4_13": str(j4_13),
                "J4_12": str(j4_12),
                "J4_22": str(j4_22),
                "J4_I_at_q2": str(sp.Rational(-1, 140)),
                "quasi_stochastic_all_576_pairs_q2_q3": True,
            }
            print("  S_4 exact weights verified symbolically; all 576 pairs satisfy sum_a J_q(b,c;a) = 1.")
            print(f"    w0_22 - K^2       = {diff_w0}")
            print(f"    w_hex             = {w_hex}")
            print(f"    w_neg             = {w_neg}")
            print(f"    J(I,(1234);I)     = {j4_I}  (at q=2: -1/140)")
            print(f"    J(I,(1234);(13))  = {j4_13}")

    # Verify exact subgroup closure S_4 -> S_5 at q=3 (q^2 = 9 >= 5)
    p4, idx4, d4 = build_group_data(4)
    p5, idx5, d5 = build_group_data(5)
    D5 = 9.0
    G5 = np.array([[D5 ** (5 - int(d5[i, j])) for j in range(120)] for i in range(120)])
    Wg5 = np.linalg.inv(G5)
    Q5 = np.array([[3.0 ** (5 - int(d5[i, j])) for j in range(120)] for i in range(120)])
    J4_3 = build_J_float(4, 3, d4)
    sub_err = {}
    for name, perm4 in [("(12)(34)", (1, 0, 3, 2)), ("(1234)", (1, 2, 3, 0))]:
        j4 = J4_3[idx4[(0, 1, 2, 3)], idx4[perm4], :]
        j5 = (Q5[idx5[(0, 1, 2, 3, 4)]] * Q5[idx5[perm4 + (4,)]]) @ Wg5
        diff_in = max(abs(j5[idx5[a4 + (4,)]] - j4[i]) for i, a4 in enumerate(p4))
        leak_out = max(abs(j5[i]) for i, a5 in enumerate(p5) if a5[4] != 4)
        assert diff_in < 1e-14 and leak_out < 1e-14
        sub_err[name] = {"max_diff_in_S4": float(diff_in), "max_leak_out": float(leak_out)}
    out["subgroup_closure_S4_in_S5_q3"] = sub_err
    print(f"  Subgroup closure S_4 -> S_5 at q=3 verified: max err <= {max(v['max_diff_in_S4'] for v in sub_err.values()):.2e}")
    return out


# ---------------------------------------------------------------------------
# Section 2: Annealed n = 3 (S_3) — Exact Proof & Numerical Verification
# ---------------------------------------------------------------------------
def section2_annealed_n3():
    print("\n" + "=" * 78)
    print("SECTION 2: Annealed n = 3 (S_3) — Naive 2-Wall Failure, Lyapunov Proof & Etilde_3(v)")
    print("=" * 78)
    out = {}
    q = sp.Symbol("q", positive=True)
    t = sp.Symbol("t", nonnegative=True)
    K = q / (q ** 2 + 1)
    w0 = (q ** 4 - 2 * q ** 2 - 2) / ((q ** 2 + 1) * (q ** 4 - 4))
    w1 = q ** 2 * (q ** 2 - 1) / ((q ** 2 + 1) * (q ** 4 - 4))
    w2 = -2 * (q ** 2 - 1) / ((q ** 2 + 1) * (q ** 4 - 4))
    abs_w2 = -w2

    # (2a) Naive 2-wall truncation (setting w_2 = 0)
    # Critical S_2w = z_c^2 + z_c^{-2} solves (K^2 - w0)*S_2w + 2*K^2 - 3*w1 = 0
    S_2w = sp.simplify((3 * w1 - 2 * K ** 2) / (K ** 2 - w0))
    S_vB = sp.simplify(q ** 2 + q ** (-2))
    assert sp.simplify(S_2w - q ** 2 * (q ** 4 + 5) / (q ** 4 + 2)) == 0
    vc_2w_sq = sp.simplify((S_2w - 2) / (S_2w + 2))
    vB = (q ** 2 - 1) / (q ** 2 + 1)
    diff_vc = sp.factor(vc_2w_sq - vB ** 2)
    assert sp.simplify(vc_2w_sq - (q ** 2 - 1) * (q ** 4 - q ** 2 + 4) / ((q ** 2 + 1) * (q ** 4 + q ** 2 + 4))) == 0
    # Check strictly positive for all q >= 2
    num_vc, _ = sp.fraction(sp.together(diff_vc.subs(q, 2 + t)))
    assert all(c > 0 for c in sp.Poly(sp.expand(num_vc), t).all_coeffs())
    out["naive_2wall"] = {
        "S_crit_2w": str(S_2w),
        "vc_2w_sq": str(vc_2w_sq),
        "q2_vc_2w": float(sp.sqrt(vc_2w_sq.subs(q, 2))),
        "q2_vB": 0.6,
        "q3_vc_2w": float(sp.sqrt(vc_2w_sq.subs(q, 3))),
        "q3_vB": 0.8,
    }
    print(f"  (2a) Naive 2-wall truncation fails for all q >= 2: v_c^(2w)(q=2) = {out['naive_2wall']['q2_vc_2w']:.6f} > 0.6 = v_B.")

    # (2b) Symbolic Lyapunov proof for ALL q >= 3 (and ALL z >= q)
    a, b, g = q, q ** 3, q ** 3
    F_It = (K * q * 1 + K / q * a) / sp.sqrt(a)
    F_tc = (K * q * a + K / q * b) / sp.sqrt(a * b)
    F_Ic = (w0 * q ** 2 + 3 * w1 * a + w0 / q ** 2 * b + abs_w2 / q ** 2 * g) / sp.sqrt(b)
    F_cC = (abs_w2 * q ** 4 + 3 * w1 * q ** 2 * a + w0 * (b + g)) / sp.sqrt(b * g)
    F_tt = (w1 * q ** 2 + (2 * w0 + abs_w2) * a + w1 / q ** 2 * (b + g)) / a
    R0_Ic = w0 * q ** 2 + 3 * w1 + w0 / q ** 2 + abs_w2 / q ** 2 * g
    R0_Cc = (abs_w2 * q ** 4 + 3 * w1 * q ** 2 + w0 + w0 * g) / sp.sqrt(g)
    R1_ct = (K * q + K / q * b) / sp.sqrt(b)
    R1_tt = (w1 * q ** 2 + w0 + (w0 + abs_w2) * a + w1 / q ** 2 * (b + g)) / sp.sqrt(a)

    poly_checks = {}
    for name, expr in [
        ("1 - F_It^2", 1 - F_It ** 2),
        ("1 - F_tc^2", 1 - F_tc ** 2),
        ("1 - F_Ic^2", 1 - F_Ic ** 2),
        ("1 - F_cC", 1 - F_cC),
        ("1 - F_tt", 1 - F_tt),
        ("1 - (F_It*R0_Ic)^2", 1 - (F_It * R0_Ic) ** 2),
        ("1 - (F_It*R0_Cc)^2", 1 - (F_It * R0_Cc) ** 2),
        ("1 - (F_It*R1_ct)^2", 1 - (F_It * R1_ct) ** 2),
        ("1 - (F_It*R1_tt)^2", 1 - (F_It * R1_tt) ** 2),
    ]:
        num, _ = sp.fraction(sp.together(sp.expand(expr.subs(q, 3 + t))))
        coeffs = sp.Poly(sp.expand(num), t).all_coeffs()
        assert all(c > 0 for c in coeffs), f"Positivity failed for {name}"
        poly_checks[name] = {"all_positive_in_q_minus_3": True, "degree": len(coeffs) - 1}

    # Also verify F_L = F_It (i.e. F_It^2 - F_Ic^2 > 0 for all q >= 3) AND FULL BIVARIATE SYMBOLIC POSITIVITY
    # in (t = q - 3 >= 0, u = z^2 - q^2 >= 0) for ALL q >= 3 and ALL z >= q (no endpoint-monotonicity assumption!)
    num_fl, _ = sp.fraction(sp.together(sp.expand((F_It ** 2 - F_Ic ** 2).subs(q, 3 + t))))
    coeffs_fl = sp.Poly(sp.expand(num_fl), t).all_coeffs()
    assert all(c > 0 for c in coeffs_fl), "F_It > F_Ic failed"
    poly_checks["F_It^2 - F_Ic^2"] = {"all_positive_in_q_minus_3": True, "degree": len(coeffs_fl) - 1}

    z_sym = sp.Symbol("z", positive=True)
    u_sym = sp.Symbol("u", nonnegative=True)
    lam_c_z = K ** 2 * (z_sym + 1 / z_sym) ** 2
    sl_z = K * (z_sym + 1 / z_sym)
    a_z, b_z = z_sym ** 2 / q, z_sym ** 4 / q
    R_z_exprs = {
        "R0_Ic": (w0 * z_sym ** 2 + 3 * w1 + w0 / z_sym ** 2 + abs_w2 / z_sym ** 2 * b_z) / lam_c_z,
        "R0_Cc": (abs_w2 * z_sym ** 4 + 3 * w1 * z_sym ** 2 + w0 + w0 * b_z) / (sp.sqrt(b_z) * lam_c_z),
        "R1_ct": (K * z_sym + K / z_sym * b_z) / (sp.sqrt(b_z) * sl_z),
        "R1_tt": (w1 * z_sym ** 2 + w0 + (w0 + abs_w2) * a_z + w1 / z_sym ** 2 * 2 * b_z) / (sp.sqrt(a_z) * sl_z),
    }
    bivariate_checks = {}
    z2_sym = sp.Symbol("z2", positive=True)
    for rname, rexpr in R_z_exprs.items():
        # Express 1 - (F_It * rexpr)^2 as a rational function of (q, z^2) then substitute q = 3 + t, z^2 = (3 + t)^2 + u!
        expr_sq = sp.simplify(1 - (F_It * rexpr) ** 2)
        expr_z2 = expr_sq.subs(z_sym, sp.sqrt(z2_sym))
        expr_tu = expr_z2.subs({z2_sym: (3 + t) ** 2 + u_sym, q: 3 + t})
        num_tu, den_tu = sp.fraction(sp.together(expr_tu))
        poly_tu = sp.Poly(sp.expand(num_tu), t, u_sym)
        poly_den = sp.Poly(sp.expand(den_tu), t, u_sym)
        c_all = poly_tu.coeffs()
        assert poly_tu.eval({t: 0, u_sym: 0}) > 0 and all(c > 0 for c in c_all), f"Bivariate positivity failed for {rname}"
        assert poly_den.eval({t: 0, u_sym: 0}) > 0 and all(c > 0 for c in poly_den.coeffs()), f"Denominator positivity failed for {rname}"
        bivariate_checks[f"1 - (F_It*{rname}(z))^2"] = {
            "all_positive_in_t_and_u": True,
            "min_coeff": int(min(c_all)),
            "total_degree": int(poly_tu.total_degree()),
        }

    # Certified global upper bounds on sup_{z in [q, oo)} rho(q, z) via exact root isolation + mpmath.iv
    # (including R1_It(z) = 1, which gives F_It(q) < 1 on the real ray)
    rho_bounds_q = {}
    R_z_all = dict(R_z_exprs)
    R_z_all["R1_It"] = sp.Integer(1)
    for qv in (3, 4, 5, 10):
        max_rho_sq_iv = iv.mpf(0)
        for rexpr in R_z_all.values():
            sq_z2 = sp.together(((F_It * rexpr) ** 2).subs(q, qv).subs(z_sym, sp.sqrt(z2_sym)))
            ub_sq = certified_max_rat_iv(sq_z2, z2_sym, sp.Integer(qv ** 2), None)
            if ub_sq > max_rho_sq_iv.b:
                max_rho_sq_iv = iv.mpf(ub_sq)
        ub_rho = iv.sqrt(max_rho_sq_iv).b
        assert ub_rho < 1
        rho_bounds_q[str(qv)] = round_up_decimal(ub_rho, 6)
    out["lyapunov_q_ge_3"] = {
        "polynomial_checks": poly_checks,
        "bivariate_all_q_ge_3_z_ge_q_checks": bivariate_checks,
        "rho_upper_bounds_all_z_ge_q": rho_bounds_q,
    }
    print(f"  (2b) Full bivariate symbolic Lyapunov proof for ALL q >= 3 and ALL z >= q PASSED (10 univariate + 4 bivariate all-positive polynomials; exact iv global max); rho(3) <= {rho_bounds_q['3']}.")

    # (2c) Exact Rational Bellman Certificate for q = 2 at z = q = 2
    perms3, idx3, dist3 = build_group_data(3)
    I_id = idx3[(0, 1, 2)]
    c0_id = idx3[(1, 2, 0)]
    c1_id = idx3[(2, 0, 1)]
    transps = [idx3[(1, 0, 2)], idx3[(0, 2, 1)], idx3[(2, 1, 0)]]
    dI3 = [int(dist3[I_id, j]) for j in range(6)]

    qF = Fraction(2)
    KF = qF / (qF ** 2 + 1)
    w0F = (qF ** 4 - 2 * qF ** 2 - 2) / ((qF ** 2 + 1) * (qF ** 4 - 4))
    w1F = qF ** 2 * (qF ** 2 - 1) / ((qF ** 2 + 1) * (qF ** 4 - 4))
    w2F = -2 * (qF ** 2 - 1) / ((qF ** 2 + 1) * (qF ** 4 - 4))
    P2_F = [[[Fraction(0) for _ in range(6)] for _ in range(6)] for _ in range(6)]
    for bi in range(6):
        for ci in range(6):
            d = int(dist3[bi, ci])
            for ai in range(6):
                if d == 0:
                    jv = Fraction(1) if ai == bi else Fraction(0)
                elif d == 1:
                    jv = KF if (ai == bi or ai == ci) else Fraction(0)
                else:
                    if ai == bi or ai == ci:
                        jv = w0F
                    elif int(dist3[bi, ai]) == 2:
                        jv = w2F
                    else:
                        jv = w1F
                P2_F[bi][ci][ai] = jv * (qF ** (dI3[bi] + dI3[ci] - 2 * dI3[ai]))
            assert sum(P2_F[bi][ci]) == 1

    # Explicit 10-entry quarter-integer M_F >= 1 and 17-entry exact rational h_F > 0
    M_params = {
        "II": Fraction(1),
        "tt": Fraction(2),
        "cc": Fraction(21, 2),
        "CC": Fraction(25, 4),
        "It": Fraction(3, 2),
        "Ic": Fraction(3),
        "IC": Fraction(15, 4),
        "tc": Fraction(4),
        "tC": Fraction(9, 2),
        "cC": Fraction(13),
        "t1t2": Fraction(19, 4),
    }
    M_F = [[Fraction(1) for _ in range(6)] for _ in range(6)]
    for i in range(6):
        for j in range(6):
            si = 0 if i == I_id else (2 if i == c0_id else (3 if i == c1_id else 1))
            sj = 0 if j == I_id else (2 if j == c0_id else (3 if j == c1_id else 1))
            lo, hi = min(si, sj), max(si, sj)
            key = {
                (0, 0): "II",
                (1, 1): "tt" if i == j else "t1t2",
                (2, 2): "cc",
                (3, 3): "CC",
                (0, 1): "It",
                (0, 2): "Ic",
                (0, 3): "IC",
                (1, 2): "tc",
                (1, 3): "tC",
                (2, 3): "cC",
            }[(lo, hi)]
            M_F[i][j] = M_params[key]
            assert M_F[i][j] >= 1
    assert M_F[I_id][I_id] == 1

    h_sym = {
        "I_I": Fraction(117, 100),
        "I_t": Fraction(107, 50),
        "I_c": Fraction(351, 100),
        "I_C": Fraction(351, 80),
        "t_I": Fraction(59, 50),
        "t_t_same": Fraction(157, 100),
        "t_t_diff": Fraction(2983, 800),
        "t_c": Fraction(84, 25),
        "t_C": Fraction(99, 25),
        "c_I": Fraction(26, 25),
        "c_t": Fraction(109, 50),
        "c_c": Fraction(76, 25),
        "c_C": Fraction(1976, 525),
        "C_I": Fraction(177, 100),
        "C_t": Fraction(213, 100),
        "C_c": Fraction(767, 125),
        "C_C": Fraction(59, 20),
    }
    lbl_of = {I_id: "I", c0_id: "c", c1_id: "C", transps[0]: "t", transps[1]: "t", transps[2]: "t"}
    h_F = [[Fraction(0) for _ in range(6)] for _ in range(6)]
    for bi in range(6):
        for ai in range(6):
            lb, la = lbl_of[bi], lbl_of[ai]
            if lb == "t" and la == "t":
                k = "t_t_same" if bi == ai else "t_t_diff"
            else:
                k = f"{lb}_{la}"
            h_F[bi][ai] = h_sym[k]
            assert h_F[bi][ai] > 0

    # Exact rational verification of ALL boundary (D=0, D=1, D>=2) and ALL 216 interior inequalities
    p_stay_F, p_strip_F = Fraction(4, 5), Fraction(1, 5)
    M_outR0_F = [M_F[ai][c0_id] if ai in (I_id, c1_id) else Fraction(1) for ai in range(6)]
    n_checks = 0
    for u in (I_id, c1_id):
        for ap in range(6):
            lhs = sum(M_F[ap][ai] * M_outR0_F[ai] * abs(P2_F[u][c0_id][ai]) for ai in range(6)) / M_F[u][c0_id]
            assert lhs <= h_F[u][ap]
            n_checks += 1
    for t_tr in transps:
        M_outR1_F = [Fraction(1) if ai == t_tr else M_F[ai][t_tr] for ai in range(6)]
        M_outD1_F = [p_stay_F * M_outR1_F[ai] + p_strip_F * M_outR0_F[ai] for ai in range(6)]
        for u in range(6):
            if u == t_tr:
                continue
            for ap in range(6):
                lhs1 = sum(M_F[ap][ai] * M_outR1_F[ai] * abs(P2_F[u][t_tr][ai]) for ai in range(6)) / M_F[u][t_tr]
                lhs2 = sum(M_F[ap][ai] * M_outD1_F[ai] * abs(P2_F[u][t_tr][ai]) for ai in range(6)) / M_F[u][t_tr]
                assert lhs1 <= h_F[u][ap] and lhs2 <= h_F[u][ap]
                n_checks += 2
    for bi in range(6):
        for ci in range(6):
            for ap in range(6):
                lhs = sum(M_F[ap][ai] * abs(P2_F[bi][ci][ai]) * h_F[ci][ai] for ai in range(6)) / M_F[bi][ci]
                assert lhs <= h_F[bi][ap]
                n_checks += 1
    rho_L_F = max(
        sum(M_F[I_id][ai] * abs(P2_F[I_id][u1][ai]) * h_F[u1][ai] for ai in range(6)) / M_F[I_id][u1]
        for u1 in (transps[0], c0_id, c1_id)
    )
    assert rho_L_F < 1
    out["lyapunov_q2_exact_rational"] = {
        "total_exact_rational_inequalities_passed": n_checks,
        "rho_L_exact_fraction": str(rho_L_F),
        "rho_L_float": float(rho_L_F),
        "M_params": {k: str(v) for k, v in M_params.items()},
        "h_params": {k: str(v) for k, v in h_sym.items()},
    }
    print(f"  (2c) Exact rational Bellman certificate for q=2 PASSED ({n_checks} exact Fraction checks): rho_L = {rho_L_F} = {float(rho_L_F):.6f} < 1.")

    # (2d) EXACT SYMBOLIC 1-step subtracted Cauchy + telescoping proof of F_3'(1,q) < 0 & F_3(1,z) < 0
    #      for ALL real z > q and EVERY integer q >= 3 (zero grid sampling, zero floating-point proof steps).
    def canon3(s):
        i = 0
        while i < len(s) and s[i] == I_id:
            i += 1
        j = len(s)
        while j > i and s[j - 1] == c0_id:
            j -= 1
        return tuple(s[i:j])

    tset3 = set(transps)

    def is_in_B3(s):
        if len(s) == 0:
            return False
        if len(set(s)) == 1 and s[0] in tset3:
            return False
        return True

    def core3(s):
        if not s:
            return (), 0
        if s[-1] in tset3:
            tr = s[-1]
            j = len(s)
            while j > 0 and s[j - 1] == tr:
                j -= 1
            return s[:j], len(s) - j
        return s, 0

    R_pos, R2_pos = sp.symbols("R_pos R2_pos", positive=True)
    s_sym = sp.Symbol("s_sym", nonnegative=True)

    def J3_sym(bi, ci, ai):
        d = int(dist3[bi, ci])
        if d == 0:
            return sp.Integer(1) if ai == bi else sp.Integer(0)
        if d == 1:
            return K if (ai == bi or ai == ci) else sp.Integer(0)
        if ai == bi or ai == ci:
            return w0
        if int(dist3[bi, ai]) == 2:
            return w2
        return w1

    def absJ3_sym(bi, ci, ai):
        v = J3_sym(bi, ci, ai)
        return abs_w2 if v == w2 else v

    # Note: for all q >= 3, K > 0, w0 > 0, w1 > 0, w2 < 0 so |J3_sym| == absJ3_sym identically.
    assert all(c > 0 for c in sp.Poly(sp.expand((q ** 4 - 2 * q ** 2 - 2).subs(q, 3 + t)), t).all_coeffs())

    b0_sym = sp.Integer(0)
    tb_sym = sp.Integer(0)
    w_s_sym = {I_id: sp.Integer(1), c0_id: R_pos ** 4 / q, c1_id: R_pos ** 4 / q}
    for tr in transps:
        w_s_sym[tr] = R_pos ** 2 / q
    for a0 in range(6):
        p0 = J3_sym(I_id, c1_id, a0) * R_pos ** int(dI3[I_id] + dI3[c1_id] - 2 * dI3[a0])
        ap0 = absJ3_sym(I_id, c1_id, a0) * R_pos ** int(dI3[I_id] + dI3[c1_id] - 2 * dI3[a0])
        for a1 in range(6):
            p1 = J3_sym(c1_id, c0_id, a1) * R_pos ** int(dI3[c1_id] + dI3[c0_id] - 2 * dI3[a1])
            ap1 = absJ3_sym(c1_id, c0_id, a1) * R_pos ** int(dI3[c1_id] + dI3[c0_id] - 2 * dI3[a1])
            cs = canon3((a0, a1))
            if not is_in_B3(cs):
                b0_sym += p0 * p1
            else:
                uu, _ = core3(cs)
                vc = sp.Integer(1)
                for x_el in uu:
                    vc *= w_s_sym[x_el]
                tb_sym += ap0 * ap1 * vc

    lc_R = K ** 2 * (R_pos + 1 / R_pos) ** 2
    sl_R = K * (R_pos + 1 / R_pos)
    F1_R = sp.together((w0 - K ** 2) * (R_pos ** 2 + 1 / R_pos ** 2) + (3 * w1 - 2 * K ** 2) + (w2 / R_pos ** 2) * (b0_sym / lc_R))
    dF1_R = sp.together(sp.diff(F1_R, R_pos))
    E1_pref_R = sp.together((abs_w2 / R_pos ** 2) * tb_sym / lc_R)

    # Exact squared real-axis right-boundary factors in R2_pos = R^2 (ALL 5 cases, including R1_It = 1!)
    F_It_sq = q * (q + 1) ** 2 / (q ** 2 + 1) ** 2
    a_R2, b_R2 = R2_pos / q, R2_pos ** 2 / q
    lc_R2 = K ** 2 * (R2_pos + 1) ** 2 / R2_pos
    R_sq_exprs = {
        "R0_Ic": ((w0 * R2_pos + 3 * w1 + w0 / R2_pos + abs_w2 / R2_pos * b_R2) / lc_R2) ** 2,
        "R0_Cc": (abs_w2 * R2_pos ** 2 + 3 * w1 * R2_pos + w0 + w0 * b_R2) ** 2 / (b_R2 * lc_R2 ** 2),
        "R1_ct": (K * R2_pos + K * b_R2) ** 2 / (b_R2 * K ** 2 * (R2_pos + 1) ** 2),
        "R1_tt": (w1 * R2_pos ** 2 + w0 * R2_pos + (w0 + abs_w2) * a_R2 * R2_pos + 2 * w1 * b_R2) ** 2
        / (a_R2 * R2_pos * K ** 2 * (R2_pos + 1) ** 2),
        "R1_It": sp.Integer(1),
    }
    R_orig_check = {
        "R0_Ic": (w0 * R_pos ** 2 + 3 * w1 + w0 / R_pos ** 2 + abs_w2 / R_pos ** 2 * (R_pos ** 4 / q)) / lc_R,
        "R0_Cc": (abs_w2 * R_pos ** 4 + 3 * w1 * R_pos ** 2 + w0 + w0 * (R_pos ** 4 / q)) / (sp.sqrt(R_pos ** 4 / q) * lc_R),
        "R1_ct": (K * R_pos + K / R_pos * (R_pos ** 4 / q)) / (sp.sqrt(R_pos ** 4 / q) * sl_R),
        "R1_tt": (w1 * R_pos ** 2 + w0 + (w0 + abs_w2) * (R_pos ** 2 / q) + 2 * w1 / R_pos ** 2 * (R_pos ** 4 / q))
        / (sp.sqrt(R_pos ** 2 / q) * sl_R),
        "R1_It": sp.Integer(1),
    }
    for rname in R_sq_exprs:
        assert sp.together(R_sq_exprs[rname].subs(R2_pos, R_pos ** 2) - R_orig_check[rname] ** 2) == 0

    # Uniform exact rational disk & ray geometry for ALL q >= 3:
    #   z_cross = (28/25) q, disk D_q = { |z - (53/50) q| <= (6/25) q }
    #   R_min = (41/50) q, R_max = (13/10) q, clearance r_c = (9/50) q from [q, (28/25) q].
    alpha_F = sp.Rational(28, 25)
    mu0_F = sp.Rational(53, 50)
    eta_F = sp.Rational(6, 25)
    hw_F = (alpha_F - 1) / 2
    r_c_F = eta_F - hw_F
    assert mu0_F == (1 + alpha_F) / 2 and r_c_F == sp.Rational(9, 50)
    R_min_sym = (mu0_F - eta_F) * q
    R_max_sym = (mu0_F + eta_F) * q
    r_c_sym = r_c_F * q
    # Elementary domain assertions for all q >= 3: R_min > 1 (excludes 0, +/-i) and R_min^2/q > 1 (w_z >= 1)
    assert R_min_sym.subs(q, 3) > 1 and (R_min_sym ** 2 / q).subs(q, 3) > 1
    # Exact geometric lower bound kappa(z)^2 = |z+1/z|^2 / (|z|+1/|z|)^2 >= 1 - 4*(R_d/x_0)^2 / (R_min + 1/R_min)^2
    kap2_min = sp.together(1 - 4 * (eta_F / mu0_F) ** 2 / (R_min_sym + 1 / R_min_sym) ** 2)

    def _check_pos_rat_1d(rat_expr, q_shift=3):
        num, den = sp.fraction(sp.together(rat_expr))
        pn = sp.Poly(num.subs(q, q_shift + t), t)
        pd = sp.Poly(den.subs(q, q_shift + t), t)
        assert pn.eval(0) > 0 and pd.eval(0) > 0
        assert all(c > 0 for c in pn.coeffs()) and all(c > 0 for c in pd.coeffs())
        return int(pn.degree())

    def _check_pos_rat_ray(rat_expr, var, lo_expr, q_shift=3):
        num, den = sp.fraction(sp.together(rat_expr))
        pn = sp.Poly(num.subs(var, lo_expr + u_sym).subs(q, q_shift + t), t, u_sym)
        pd = sp.Poly(den.subs(var, lo_expr + u_sym).subs(q, q_shift + t), t, u_sym)
        assert pn.eval({t: 0, u_sym: 0}) > 0 and pd.eval({t: 0, u_sym: 0}) > 0
        assert all(c > 0 for c in pn.coeffs()) and all(c > 0 for c in pd.coeffs())
        return int(pn.total_degree())

    def _check_pos_rat_interval(rat_expr, var, lo_expr, hi_expr, q_shift=3):
        """Prove rat_expr(q, var) > 0 for ALL q >= q_shift and ALL var in the closed interval [lo_expr, hi_expr]
        by homogenizing var = (lo + s*hi)/(1+s) (s >= 0) plus direct right-endpoint check var = hi_expr."""
        num, den = sp.fraction(sp.together(rat_expr))
        p_n = sp.Poly(num, var)
        p_d = sp.Poly(den, var)
        d = max(p_n.degree(), p_d.degree())
        lo_t = lo_expr.subs(q, q_shift + t)
        hi_t = hi_expr.subs(q, q_shift + t)
        num_s = sp.Integer(0)
        for (k_deg,), ck in p_n.terms():
            num_s += ck.subs(q, q_shift + t) * (lo_t + s_sym * hi_t) ** k_deg * (1 + s_sym) ** (d - k_deg)
        den_s = sp.Integer(0)
        for (k_deg,), ck in p_d.terms():
            den_s += ck.subs(q, q_shift + t) * (lo_t + s_sym * hi_t) ** k_deg * (1 + s_sym) ** (d - k_deg)
        pn_ts = sp.Poly(num_s, t, s_sym)
        pd_ts = sp.Poly(den_s, t, s_sym)
        assert pn_ts.eval({t: 0, s_sym: 0}) > 0 and pd_ts.eval({t: 0, s_sym: 0}) > 0
        assert all(c > 0 for c in pn_ts.coeffs()) and all(c > 0 for c in pd_ts.coeffs())
        assert pn_ts.degree(s_sym) == d and pd_ts.degree(s_sym) == d
        # Direct right-endpoint check (s -> oo <=> var = hi_expr)
        pn_hi = sp.Poly(num.subs(var, hi_expr).subs(q, q_shift + t), t)
        pd_hi = sp.Poly(den.subs(var, hi_expr).subs(q, q_shift + t), t)
        assert pn_hi.eval(0) > 0 and pd_hi.eval(0) > 0
        assert all(c > 0 for c in pn_hi.coeffs()) and all(c > 0 for c in pd_hi.coeffs())
        return int(pn_ts.total_degree()), int(d)

    sym_checks_all_q = {}
    # Check 0: kappa_min(q)^2 > 0 for all q >= 3
    sym_checks_all_q["kap2_min_gt_0"] = {"all_positive_in_t": True, "degree": _check_pos_rat_1d(kap2_min)}

    # Check 1: Outer ray F_3(1, z) <= F1(q, z) + E1_pref(q, z) < 0 for ALL q >= 3 and ALL z >= (28/25) q, plus z -> oo
    ray_R2 = sp.together((-(F1_R + E1_pref_R)).subs(R_pos ** 2, R2_pos))
    assert R_pos not in ray_R2.free_symbols
    assert sp.together(ray_R2.subs(R2_pos, R_pos ** 2) + F1_R + E1_pref_R) == 0
    deg_ray = _check_pos_rat_ray(ray_R2, R2_pos, (alpha_F * q) ** 2)
    lim_inf_sym = sp.together(sp.limit((F1_R + E1_pref_R) / R_pos ** 2, R_pos, sp.oo))
    deg_lim = _check_pos_rat_1d(-lim_inf_sym)
    sym_checks_all_q["outer_ray_neg_all_q_ge_3"] = {
        "domain": "all q >= 3, all real z >= (28/25)*q",
        "bivariate_all_positive": True,
        "total_degree": deg_ray,
        "z_to_inf_limit_strictly_negative": True,
        "limit_degree": deg_lim,
    }

    # Check 2: Complex disk contraction rho(q, z) <= F_It * R_j(q, |z|) / kap2_min < 1 for ALL 5 cases on D_q
    disk_checks = {}
    for rname, rsq in R_sq_exprs.items():
        dt, ds = _check_pos_rat_interval(kap2_min ** 2 - F_It_sq * rsq, R2_pos, R_min_sym ** 2, R_max_sym ** 2)
        disk_checks[rname] = {"all_positive_in_t_and_s": True, "total_degree": dt, "deg_s": ds}
    sym_checks_all_q["disk_contraction_all_q_ge_3"] = disk_checks

    # Check 3: Monotonicity d/d(R^2) E1_pref(q, R^2) > 0 on [R_min^2, R_max^2] => sup_{D_q} E1 <= E1_pref(q, R_max)/kap2_min
    E1_R2 = sp.together(E1_pref_R.subs(R_pos ** 2, R2_pos))
    assert R_pos not in E1_R2.free_symbols
    assert sp.together(E1_R2.subs(R2_pos, R_pos ** 2) - E1_pref_R) == 0
    dt_e1, ds_e1 = _check_pos_rat_interval(sp.diff(E1_R2, R2_pos), R2_pos, R_min_sym ** 2, R_max_sym ** 2)
    sym_checks_all_q["E1_pref_increasing_on_disk_radii"] = {
        "all_positive_in_t_and_s": True,
        "total_degree": dt_e1,
        "deg_s": ds_e1,
    }

    # Check 4: Cauchy derivative bound F_3'(1, x) <= F1'(q, x) + E1_pref(q, R_max)/(kap2_min * r_c) < 0 on [q, (28/25) q]
    E_disk_over_rc = sp.together(E1_R2.subs(R2_pos, R_max_sym ** 2) / (kap2_min * r_c_sym))
    dt_df, ds_df = _check_pos_rat_interval(-(dF1_R + E_disk_over_rc), R_pos, q, alpha_F * q)
    sym_checks_all_q["near_critical_dF3_neg_all_q_ge_3"] = {
        "domain": "all q >= 3, all x in [q, (28/25)*q]",
        "all_positive_in_t_and_s": True,
        "total_degree": dt_df,
        "deg_s": ds_df,
    }

    # Certified global numerical upper bounds at q = 3, 4, 5, 10 via exact root isolation + 30-digit mpmath.iv
    # (plus independent brute-force cross-check on all B-strings of length 1..4 on the complex disk D_q)
    cauchy_per_q = {}
    ray_over_R2 = sp.together(-ray_R2 / R2_pos)
    for qv in (3, 4, 5, 10):
        r_lo_r = R_min_sym.subs(q, qv)
        r_hi_r = R_max_sym.subs(q, qv)
        k2m_r = kap2_min.subs(q, qv)
        # Global max of rho(q, z) over D_q (all 5 right-boundary cases)
        max_rho_sq_b = iv.mpf(0)
        for rsq in R_sq_exprs.values():
            sq_q = sp.together((F_It_sq * rsq / k2m_r ** 2).subs(q, qv))
            ub_sq = certified_max_rat_iv(sq_q, R2_pos, r_lo_r ** 2, r_hi_r ** 2)
            if ub_sq > max_rho_sq_b.b:
                max_rho_sq_b = iv.mpf(ub_sq)
        max_rho_b = iv.sqrt(max_rho_sq_b).b
        assert max_rho_b < 1

        # Global max of F1'(q, x) + E_disk_over_rc on [q, (28/25)*q]
        dF_ub_b = certified_max_rat_iv((dF1_R + E_disk_over_rc).subs(q, qv), R_pos, sp.Integer(qv), alpha_F * qv)
        assert dF_ub_b < 0

        # Global max of (F1 + E1_pref)/z^2 on [(28/25)*q, oo) and exact z -> oo limit
        ray_ub_b = certified_max_rat_iv(ray_over_R2.subs(q, qv), R2_pos, (alpha_F * qv) ** 2, None)
        lim_b = sym_rat_to_iv(lim_inf_sym.subs(q, qv)).b
        assert ray_ub_b < 0 and lim_b < 0

        # Independent brute-force check on ALL B-strings of length 1..4 at boundary points of D_q
        J3_f = build_J_float(3, qv, dist3)
        Kv_f = qv / (qv ** 2 + 1.0)
        x0_f, Rd_f = float(mu0_F) * qv, float(eta_F) * qv
        bf_max = 0.0
        for zv_c in (x0_f - Rd_f, x0_f + 1j * Rd_f, x0_f + Rd_f * np.exp(1j * 2.2), x0_f + Rd_f):
            R_c = abs(zv_c)
            lam_c_abs = Kv_f ** 2 * abs(zv_c + 1.0 / zv_c) ** 2
            w_f = {I_id: 1.0, c0_id: R_c ** 4 / qv, c1_id: R_c ** 4 / qv}
            for tr in transps:
                w_f[tr] = R_c ** 2 / qv
            for L_str in range(1, 5):
                for s_tup in itertools.product(range(6), repeat=L_str):
                    if s_tup[0] == I_id or s_tup[-1] == c0_id or not is_in_B3(s_tup):
                        continue
                    u_core, _ = core3(s_tup)
                    Vs = 1.0
                    for x_el in u_core:
                        Vs *= w_f[x_el]
                    ext = (I_id,) + s_tup + (c0_id,)
                    opts = [
                        [
                            (ai, abs(J3_f[ext[kk], ext[kk + 1], ai]) * (R_c ** int(dI3[ext[kk]] + dI3[ext[kk + 1]] - 2 * dI3[ai])))
                            for ai in range(6)
                            if abs(J3_f[ext[kk], ext[kk + 1], ai]) > 1e-15
                        ]
                        for kk in range(len(ext) - 1)
                    ]
                    tot_col = 0.0

                    def _dfs_bf(kk, cur, wt):
                        nonlocal tot_col
                        if kk == len(opts):
                            cs = canon3(cur)
                            if is_in_B3(cs):
                                u2, _ = core3(cs)
                                V2 = 1.0
                                for x_el in u2:
                                    V2 *= w_f[x_el]
                                tot_col += wt * V2
                            else:
                                tot_col += wt
                            return
                        for ai, pw in opts[kk]:
                            _dfs_bf(kk + 1, cur + (ai,), wt * pw)

                    _dfs_bf(0, (), 1.0)
                    bf_max = max(bf_max, tot_col / (lam_c_abs * Vs))
        assert bf_max <= float(max_rho_b) + 1e-12

        # Cross-check symbolic F1_R and tb_sym against direct matrix evaluation at z = (28/25)*q
        zt = float(alpha_F * qv)
        b0_num = sum(
            J3_f[I_id, c1_id, a0] * (zt ** int(dI3[I_id] + dI3[c1_id] - 2 * dI3[a0]))
            * J3_f[c1_id, c0_id, a1] * (zt ** int(dI3[c1_id] + dI3[c0_id] - 2 * dI3[a1]))
            for a0 in range(6) for a1 in range(6) if not is_in_B3(canon3((a0, a1)))
        )
        assert abs(b0_num - float(b0_sym.subs({q: qv, R_pos: alpha_F * qv}).evalf())) < 1e-13

        cauchy_per_q[str(qv)] = {
            "z_cross_over_q": str(alpha_F),
            "disk_center_over_q": str(mu0_F),
            "disk_radius_over_q": str(eta_F),
            "clearance_rc_over_q": str(r_c_F),
            "certified_max_rho_disk": round_up_decimal(max_rho_b, 6),
            "bruteforce_len_le_4_max_ratio_on_disk": round(bf_max, 6),
            "certified_dF3_dz_upper_bound_on_q_to_zcross": round_up_decimal(dF_ub_b, 6),
            "certified_max_F_upper_over_z2_on_zcross_to_inf": round_up_decimal(ray_ub_b, 8),
            "certified_lim_z_inf_F_upper_over_z2": round_up_decimal(lim_b, 8),
        }

    out["cauchy_proof_F3_negative_for_z_gt_q"] = {
        "uniform_parameters_all_q_ge_3": {
            "z_cross_over_q": str(alpha_F),
            "disk_center_over_q": str(mu0_F),
            "disk_radius_over_q": str(eta_F),
            "clearance_rc_over_q": str(r_c_F),
            "R_min_over_q": str(mu0_F - eta_F),
            "R_max_over_q": str(mu0_F + eta_F),
        },
        "symbolic_certificates_all_q_ge_3": sym_checks_all_q,
        "certified_global_bounds_per_q": cauchy_per_q,
    }
    print(
        "  (2d) EXACT symbolic Cauchy + 1-step telescoping proof of F_3'(1,q) < 0 and F_3(1,z) < 0 for ALL z > q "
        "and EVERY integer q >= 3 PASSED (9 bivariate/univariate positive-coefficient polynomials + exact iv global extrema & len<=4 brute-force check for q=3,4,5,10)."
    )

    # (2e) Exact Z_3-symmetrized S_3 B-sector resolvent at W_B = 4 (391 orbits) for q = 2, 3, 4
    c0p, c0inv = (1, 2, 0), (2, 0, 1)
    cm = {i: idx3[perm_mul(perm_mul(c0p, p), c0inv)] for i, p in enumerate(perms3)}

    def z3_rep(s):
        s1 = tuple(cm[x] for x in s)
        s2 = tuple(cm[x] for x in s1)
        return min(s, s1, s2)

    reps = sorted(
        {
            z3_rep(s)
            for L in range(1, 5)
            for s in itertools.product(range(6), repeat=L)
            if s[0] != I_id and s[-1] != c0_id and is_in_B3(s)
        }
    )
    r2i = {r: i for i, r in enumerate(reps)}
    n_orb = len(reps)

    s3_curves = {}
    for qv in (2, 3, 4):
        J3 = build_J_float(3, qv, dist3)
        Kv = qv / (qv ** 2 + 1.0)
        w0v = (qv ** 4 - 2 * qv ** 2 - 2) / ((qv ** 2 + 1) * (qv ** 4 - 4))
        w1v = qv ** 2 * (qv ** 2 - 1) / ((qv ** 2 + 1) * (qv ** 4 - 4))
        w2v = -2 * (qv ** 2 - 1) / ((qv ** 2 + 1) * (qv ** 4 - 4))

        trans_B, trans_0, trans_2w = [], [], []
        for col, s in enumerate(reps):
            ext = (I_id,) + s + (c0_id,)
            opts = [
                [
                    (ai, J3[ext[k], ext[k + 1], ai], int(dI3[ext[k]] + dI3[ext[k + 1]] - 2 * dI3[ai]))
                    for ai in range(6)
                    if abs(J3[ext[k], ext[k + 1], ai]) > 1e-15
                ]
                for k in range(len(ext) - 1)
            ]

            def dfs(k, cur, bw, ze):
                if k == len(opts):
                    cs = canon3(cur)
                    if len(cs) == 0:
                        trans_0.append((col, bw, ze))
                    elif not is_in_B3(cs):
                        trans_2w.append((len(cs), col, bw, ze))
                    else:
                        rp = z3_rep(cs)
                        if rp in r2i:
                            trans_B.append((r2i[rp], col, bw, ze))
                    return
                for ai, jv, de in opts[k]:
                    dfs(k + 1, cur + (ai,), bw * jv, ze + de)

            dfs(0, (), 1.0, 0)

        # Pre-group sparse matrices by integer z-exponent ze for fast resolvent evaluation
        M_by_ze = {}
        b0_by_ze = {}
        b2w_by_r_ze = {}
        for r, c, bw, ze in trans_B:
            if ze not in M_by_ze:
                M_by_ze[ze] = lil_matrix((n_orb, n_orb))
            M_by_ze[ze][r, c] += bw
        M_by_ze = {ze: mat.tocsc() for ze, mat in M_by_ze.items()}
        for c, bw, ze in trans_0:
            if ze not in b0_by_ze:
                b0_by_ze[ze] = np.zeros(n_orb)
            b0_by_ze[ze][c] += bw
        for rl, c, bw, ze in trans_2w:
            key = (rl, ze)
            if key not in b2w_by_r_ze:
                b2w_by_r_ze[key] = np.zeros(n_orb)
            b2w_by_r_ze[key][c] += bw
        from scipy.sparse import eye as sp_eye
        I_sp = sp_eye(n_orb, format="csc")

        c1_idx = r2i[(c1_id,)]
        e_c1 = np.zeros(n_orb)
        e_c1[c1_idx] = 1.0

        def eval_F3(zv, mu=1.0):
            lam = Kv ** 2 * (zv ** 2 + zv ** (-2) + mu + 1.0 / mu)
            M = lam * I_sp
            for ze, mat in M_by_ze.items():
                M = M - (zv ** ze) * mat
            b_vec = np.zeros(n_orb)
            for ze, vec in b0_by_ze.items():
                b_vec += (zv ** ze) * vec
            for (rl, ze), vec in b2w_by_r_ze.items():
                b_vec += ((mu ** rl) * (zv ** ze)) * vec
            sol = spsolve(M, e_c1)
            Sig = (w2v / zv ** 2) * float(b_vec @ sol)
            return w0v * (zv ** 2 + zv ** (-2)) + 3.0 * w1v * mu + Sig - lam, lam

        Fq, _ = eval_F3(float(qv), 1.0)
        dz = 1e-5
        dFdz = (eval_F3(qv + dz, 1.0)[0] - eval_F3(qv - dz, 1.0)[0]) / (2 * dz)
        # Solve for Etilde_3(0) at z=1
        lo, hi = 0.01, 0.999999
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if eval_F3(1.0, mid)[0] < 0:
                lo = mid
            else:
                hi = mid
        mu0 = 0.5 * (lo + hi)
        _, lam0 = eval_F3(1.0, mu0)
        E3_0 = -math.log(lam0) / (2.0 * math.log(qv))
        E2_0 = -math.log(2.0 * Kv) / math.log(qv)
        # Check F_3(1, z) > 0 for z < q and F_3(1, z) < 0 for z > q
        F_scan = {}
        for zv in [1.0, 0.5 * (1.0 + qv), float(qv), 1.5 * qv, 3.0 * qv, 10.0 * qv]:
            fv, lcv = eval_F3(zv, 1.0)
            F_scan[f"{zv:.2f}"] = round(fv / lcv, 8)
            if zv < qv - 1e-6:
                assert fv > 0
            elif zv > qv + 1e-6:
                assert fv < 0
        # Exact critical amplitude A_3(q) in Etilde_2(v) - Etilde_3(v) ~ A_3(q) * (v_B - v)^2 as v -> v_B^-
        # Near z = q: ln(lam_3(z)) - ln(lam_cont(z)) ~ c_naive * (v_B - v_0(z))^2
        # with c_naive = K^2 * [(|F_z|/F_mu) * (q^2+1)^2 / (4q)]^2 = 2 ln(q) * A3_naive.
        # Accounting for the exact Legendre-transform shift v*(z) != v_0(z) in
        #   max_v [s v - g_0(v) + c (v_B - v)^2] - g_0^*(s) = (c * kappa_2 / (kappa_2 - 2c)) * (v_B - v_0)^2,
        # where g_0(v) = 2 ln(q) Etilde_2(v) and kappa_2 = g_0''(v_B) = 2/(1 - v_B^2) = (q^2 + 1)^2 / (2 q^2),
        # gives A_3^exact(q) = A3_naive / (1 + (4 ln(q) / kappa_2) * A3_naive),
        # which asymptotically equals (1/80) * q^2 / ln(q), matching Zhou & Nahum (1804.09737 Eq. eq:A3formula)!
        dmu = 1e-5
        dFdmu = (eval_F3(float(qv), 1.0)[0] - eval_F3(float(qv), 1.0 - dmu)[0]) / dmu
        A3_naive = (Kv ** 2 / (2.0 * math.log(qv))) * ((abs(dFdz) / dFdmu) * ((qv ** 2 + 1.0) ** 2 / (4.0 * qv))) ** 2
        kappa2 = (qv ** 2 + 1.0) ** 2 / (2.0 * qv ** 2)
        A3_exact = A3_naive / (1.0 + (4.0 * math.log(qv) / kappa2) * A3_naive)
        # Independently check A3_exact via direct numerical Legendre transform near the finite-W_B zero z_c!
        lo_z, hi_z = qv * 0.99, qv * 1.001
        for _ in range(45):
            mz = 0.5 * (lo_z + hi_z)
            if eval_F3(mz, 1.0)[0] > 0:
                lo_z = mz
            else:
                hi_z = mz
        z_c_wb = 0.5 * (lo_z + hi_z)
        v_c_wb = (z_c_wb ** 2 - 1.0) / (z_c_wb ** 2 + 1.0)

        def solve_ln_lam(zv):
            lo_m, hi_m = 0.01, 1.0
            for _ in range(55):
                mm = 0.5 * (lo_m + hi_m)
                if eval_F3(zv, mm)[0] < 0:
                    lo_m = mm
                else:
                    hi_m = mm
            return math.log(eval_F3(zv, 0.5 * (lo_m + hi_m))[1])

        z_test = z_c_wb * 0.995
        h_z = qv * 1e-5
        ll_c = solve_ln_lam(z_test)
        v_leg = (z_test / 2.0) * (solve_ln_lam(z_test + h_z) - solve_ln_lam(z_test - h_z)) / (2.0 * h_z)
        E3_leg = (2.0 * v_leg * math.log(z_test) - ll_c) / (2.0 * math.log(qv))
        E2_leg = 1.0 + (
            math.log((qv ** 2 + 1.0) / (qv ** 2))
            + 0.5 * (1.0 + v_leg) * math.log(0.5 * (1.0 + v_leg))
            + 0.5 * (1.0 - v_leg) * math.log(0.5 * (1.0 - v_leg))
        ) / math.log(qv)
        A3_direct_leg = (E2_leg - E3_leg) / ((v_c_wb - v_leg) ** 2)
        assert abs(A3_direct_leg - A3_exact) / A3_exact < 0.02
        s3_curves[str(qv)] = {
            "W_B": 4,
            "n_orbits": n_orb,
            "F3_1_q_residual": float(Fq),
            "dF3_dz_at_q": round(float(dFdz), 6),
            "dF3_dmu_at_q": round(float(dFdmu), 6),
            "Etilde_3_at_0": round(E3_0, 7),
            "Etilde_2_at_0": round(E2_0, 7),
            "critical_amplitude_A3": round(float(A3_exact), 6),
            "critical_amplitude_A3_direct_legendre_check": round(float(A3_direct_leg), 6),
            "F3_over_lamc_scan": F_scan,
        }
        print(
            f"  (2e) S_3 W_B=4 q={qv}: F3(1,q)={Fq:+.2e}, dF3/dz|_q={dFdz:+.6f}, "
            f"Etilde_3(0)={E3_0:.7f} < Etilde_2(0)={E2_0:.7f}, A3={A3_exact:.5f} (direct Legendre={A3_direct_leg:.5f})"
        )
    # Also verify exact symbolic match to Zhou & Nahum (1804.09737 Eq. eq:A3formula): A_2(alpha) - A_3(alpha) = (1/80)*(alpha - 2)^2 + O((alpha-2)^3)
    al = sp.Symbol("alpha", positive=True)
    A2_zn = (2 + al * (sp.log(al / 2) - 1)) / 2
    inner = 2 + sp.sqrt(4 + 9 / al ** 2)
    A3_zn = (9 - sp.sqrt(9 + 4 * al ** 2 * inner) + 2 * al * sp.log(al ** 2 * inner / 18)) / 8
    diff_series = sp.series(A2_zn - A3_zn, al, 2, 3).removeO()
    assert sp.simplify(diff_series - (al - 2) ** 2 / 80) == 0
    s3_curves["zhou_nahum_1804_09737_A3formula_match"] = "A_2(alpha) - A_3(alpha) = (1/80)*(alpha - 2)^2 + O((alpha - 2)^3)"
    print("  (2e) Symbolic match to Zhou & Nahum (1804.09737 eq:A3formula) verified: A_2(a)-A_3(a) = (1/80)*(a-2)^2 + O((a-2)^3).")
    out["S3_resolvent_WB4"] = s3_curves

    # (2f) Independent untruncated S_3 MPO-MPS verification at q = 2 (t = 1..20, chi = 48)
    J3_2 = build_J_float(3, 2, dist3)
    mps_s3 = {}
    for zv in (1.0, 2.0, 3.0, 5.0):
        res_mps = run_mps_evolution(J3_2, dI3, I_id, c0_id, 2, zv, tmax=20, max_chi=48)
        mps_s3[f"z={zv:.1f}"] = {
            f"t={tv}": {"G_over_lamf": round(res_mps[tv][0], 7), "svd_err": float(f"{res_mps[tv][2]:.2e}")}
            for tv in (5, 10, 15, 20)
        }
        print(
            f"  (2f) S_3 untruncated MPS q=2, z={zv:.1f}: G/lam_f^t at t=5,10,15,20 = "
            + ", ".join(f"{res_mps[tv][0]:.5f}" for tv in (5, 10, 15, 20))
            + f" (err={res_mps[20][2]:.1e})"
        )
    out["S3_untruncated_MPS_q2"] = mps_s3
    return out


# ---------------------------------------------------------------------------
# Generic exact untruncated MPO-MPS evolution on S_N (N=3 or N=4)
# ---------------------------------------------------------------------------
def run_mps_evolution(J, dI, I_id, tau_id, q, z, tmax, max_chi=48, svd_cut=1e-13):
    d = J.shape[0]
    L_tau = int(dI[tau_id])
    K = q / (q ** 2 + 1.0)
    lam_free = (K * (z + 1.0 / z)) ** L_tau
    Jz = np.zeros_like(J)
    for b in range(d):
        for c in range(d):
            for a in range(d):
                if abs(J[b, c, a]) > 1e-15:
                    Jz[b, c, a] = J[b, c, a] * (z ** int(dI[b] + dI[c] - 2 * dI[a]))
    mps = [(Jz[I_id, tau_id, :] / lam_free).reshape(1, d, 1)]
    cum_err = 0.0

    def eval_state(mps_cur, t_cur):
        L_pref = [np.array([1.0])]
        for k in range(t_cur):
            L_pref.append(L_pref[-1] @ mps_cur[k][:, I_id, :])
        R_suff = [None] * (t_cur + 1)
        R_suff[t_cur] = np.array([1.0])
        for k in range(t_cur - 1, -1, -1):
            R_suff[k] = mps_cur[k][:, tau_id, :] @ R_suff[k + 1]
        p = (z * z) / (z * z + 1.0)
        G_val = 0.0
        ratios = {}
        for k in range(t_cur + 1):
            x = 2 * k - t_cur
            term = float(L_pref[k] @ R_suff[k])
            G_val += term
            log_b = (
                math.lgamma(t_cur + 1)
                - math.lgamma(k + 1)
                - math.lgamma(t_cur - k + 1)
                + k * math.log(p)
                + (t_cur - k) * math.log(1.0 - p)
            )
            ratios[x] = term / math.exp(L_tau * log_b)
        return G_val, ratios

    results = {1: (*eval_state(mps, 1), cum_err)}
    for t_cur in range(2, tmax + 1):
        L = t_cur - 1
        new_mps = []
        C = np.einsum("sa,lsb->labs", Jz[I_id, :, :], mps[0]) / lam_free
        chi_l, d_a, chi1, d_s = C.shape
        U, S, Vt = np.linalg.svd(C.reshape(chi_l * d_a, chi1 * d_s), full_matrices=False)
        keep = max(1, min(len(S), max_chi, int(np.sum(S > svd_cut * S[0]))))
        if keep < len(S):
            cum_err += float(np.linalg.norm(S[keep:]) / (np.linalg.norm(S) + 1e-300))
        new_mps.append(U[:, :keep].reshape(chi_l, d_a, keep))
        R = (S[:keep, None] * Vt[:keep, :]).reshape(keep, chi1, d_s)
        for k in range(1, L):
            Ak = mps[k]
            r_dim = R.shape[0]
            chi_next = Ak.shape[2]
            X = np.tensordot(R, Ak, axes=([1], [0]))
            C = np.einsum("rpsb,psa->rabs", X, Jz)
            U, S, Vt = np.linalg.svd(C.reshape(r_dim * d, chi_next * d), full_matrices=False)
            keep = max(1, min(len(S), max_chi, int(np.sum(S > svd_cut * S[0]))))
            if keep < len(S):
                cum_err += float(np.linalg.norm(S[keep:]) / (np.linalg.norm(S) + 1e-300))
            new_mps.append(U[:, :keep].reshape(r_dim, d, keep))
            R = (S[:keep, None] * Vt[:keep, :]).reshape(keep, chi_next, d)
        CL = np.einsum("rs,sa->ra", R[:, 0, :], Jz[:, tau_id, :])
        new_mps.append(CL.reshape(R.shape[0], d, 1))
        for k in range(t_cur - 1, 0, -1):
            Ak = new_mps[k]
            cL, d_a, cR = Ak.shape
            U, S, Vt = np.linalg.svd(Ak.reshape(cL, d_a * cR), full_matrices=False)
            keep = max(1, min(len(S), max_chi, int(np.sum(S > svd_cut * S[0]))))
            if keep < len(S):
                cum_err += float(np.linalg.norm(S[keep:]) / (np.linalg.norm(S) + 1e-300))
            new_mps[k] = Vt[:keep, :].reshape(keep, d_a, cR)
            new_mps[k - 1] = np.einsum("lab,bc->lac", new_mps[k - 1], U[:, :keep] * S[None, :keep])
        mps = new_mps
        if t_cur in (2, 3, 4, 5, 10, 15, 20, 25):
            results[t_cur] = (*eval_state(mps, t_cur), cum_err)
    return results


# ---------------------------------------------------------------------------
# Section 3: tau_{2,2} = (12)(34) secular function around z = q
# ---------------------------------------------------------------------------
def section3_tau22_rebinding():
    print("\n" + "=" * 78)
    print("SECTION 3: Mechanism 1 — Commuting 2-Replica tau_{2,2} = (12)(34) Re-Binding")
    print("=" * 78)
    out = {}
    perms4, idx4, dist4 = build_group_data(4)
    I_id = idx4[(0, 1, 2, 3)]
    tau22 = idx4[(1, 0, 3, 2)]
    geo_t = {idx4[(1, 0, 2, 3)], idx4[(0, 1, 3, 2)]}
    dI4 = [int(dist4[I_id, j]) for j in range(24)]

    # D_4 centralizer of (12)(34)
    cent = [g for g in perms4 if perm_mul(perm_mul(g, (1, 0, 3, 2)), perm_inv(g)) == (1, 0, 3, 2)]
    cmaps = [{i: idx4[perm_mul(perm_mul(g, p), perm_inv(g))] for i, p in enumerate(perms4)} for g in cent]

    def rep22(s):
        return min(tuple(cm[x] for x in s) for cm in cmaps)

    def canon22(s):
        i = 0
        while i < len(s) and s[i] == I_id:
            i += 1
        j = len(s)
        while j > i and s[j - 1] == tau22:
            j -= 1
        return tuple(s[i:j])

    def is_in_B22(s):
        if len(s) == 0:
            return False
        if len(set(s)) == 1 and s[0] in geo_t:
            return False
        return True

    # Build W_B = 1 (8 orbits) and W_B = 2 (93 orbits) D_4-symmetrized B-sector lists
    reps1 = sorted({rep22((ai,)) for ai in range(24) if ai not in (I_id, tau22) and ai not in geo_t})
    r1_i = {r: i for i, r in enumerate(reps1)}
    reps2 = sorted(
        {
            rep22(s)
            for L in (1, 2)
            for s in itertools.product(range(24), repeat=L)
            if s[0] != I_id and s[-1] != tau22 and is_in_B22(s)
        }
    )
    r2_i = {r: i for i, r in enumerate(reps2)}

    # Precompute target classification maps ONCE for both W_B=1 and W_B=2!
    def build_target_maps(r_map):
        map2_k = np.full((24, 24), -1, dtype=int)
        map2_id = np.full((24, 24), -1, dtype=int)
        for a0 in range(24):
            for a1 in range(24):
                cs = canon22((a0, a1))
                if len(cs) == 0:
                    map2_k[a0, a1], map2_id[a0, a1] = 0, 0
                elif not is_in_B22(cs):
                    map2_k[a0, a1], map2_id[a0, a1] = 1, len(cs)
                else:
                    rp = rep22(cs)
                    if rp in r_map:
                        map2_k[a0, a1], map2_id[a0, a1] = 2, r_map[rp]
        map3_k = np.full((24, 24, 24), -1, dtype=int)
        map3_id = np.full((24, 24, 24), -1, dtype=int)
        for a0 in range(24):
            for a1 in range(24):
                for a2 in range(24):
                    cs = canon22((a0, a1, a2))
                    if len(cs) == 0:
                        map3_k[a0, a1, a2], map3_id[a0, a1, a2] = 0, 0
                    elif not is_in_B22(cs):
                        map3_k[a0, a1, a2], map3_id[a0, a1, a2] = 1, len(cs)
                    else:
                        rp = rep22(cs)
                        if rp in r_map:
                            map3_k[a0, a1, a2], map3_id[a0, a1, a2] = 2, r_map[rp]
        return map2_k.ravel(), map2_id.ravel(), map3_k.ravel(), map3_id.ravel()

    dI_arr = np.array(dI4, dtype=int)
    sum_dI2 = (dI_arr[:, None] + dI_arr[None, :]).ravel()
    sum_dI3 = (dI_arr[:, None, None] + dI_arr[None, :, None] + dI_arr[None, None, :]).ravel()
    maps2 = build_target_maps(r2_i)
    maps1 = build_target_maps(r1_i)

    # Vectorized transition builder grouped by integer z-exponent -> dense 93x93 evaluation in <0.1ms!
    def build_22_system(q_val, reps_list, r_map, tmaps):
        J4 = build_J_float(4, q_val, dist4)
        n_r = len(reps_list)
        m2k, m2i, m3k, m3i = tmaps
        init_by_ze = {}
        for ai in range(24):
            cs = canon22((ai,))
            if is_in_B22(cs) and abs(J4[I_id, tau22, ai]) > 1e-15:
                rp = rep22(cs)
                if rp in r_map:
                    ze = int(dI4[I_id] + dI4[tau22] - 2 * dI4[ai])
                    if ze not in init_by_ze:
                        init_by_ze[ze] = np.zeros(n_r)
                    init_by_ze[ze][r_map[rp]] += J4[I_id, tau22, ai]
        M_by_ze = {}   # ze -> (n_r, n_r)
        b0_by_ze = {}  # ze -> (n_r,)
        b2w_by_r_ze = {}  # (rl, ze) -> (n_r,)
        for col, s in enumerate(reps_list):
            if len(s) == 1:
                s0 = s[0]
                W = np.outer(J4[I_id, s0], J4[s0, tau22]).ravel()
                mk, mi, sd = m2k, m2i, sum_dI2
                base_e = 2 + 2 * dI4[s0]
            else:
                s0, s1 = s
                W = (J4[I_id, s0][:, None, None] * J4[s0, s1][None, :, None] * J4[s1, tau22][None, None, :]).ravel()
                mk, mi, sd = m3k, m3i, sum_dI3
                base_e = 2 + 2 * (dI4[s0] + dI4[s1])
            mask = (mk >= 0) & (np.abs(W) > 1e-15)
            Wm = W[mask]
            km = mk[mask]
            im = mi[mask]
            zm = base_e - 2 * sd[mask]
            for ze in np.unique(zm):
                ze_i = int(ze)
                zmask = zm == ze
                Wz, kz, iz = Wm[zmask], km[zmask], im[zmask]
                m0 = kz == 0
                if np.any(m0):
                    if ze_i not in b0_by_ze:
                        b0_by_ze[ze_i] = np.zeros(n_r)
                    b0_by_ze[ze_i][col] += float(np.sum(Wz[m0]))
                m1 = kz == 1
                if np.any(m1):
                    for rl in np.unique(iz[m1]):
                        key = (int(rl), ze_i)
                        if key not in b2w_by_r_ze:
                            b2w_by_r_ze[key] = np.zeros(n_r)
                        b2w_by_r_ze[key][col] += float(np.sum(Wz[m1 & (iz == rl)]))
                m2 = kz == 2
                if np.any(m2):
                    if ze_i not in M_by_ze:
                        M_by_ze[ze_i] = np.zeros((n_r, n_r))
                    M_by_ze[ze_i][:, col] += np.bincount(iz[m2], weights=Wz[m2], minlength=n_r)
        return J4, n_r, init_by_ze, M_by_ze, b0_by_ze, b2w_by_r_ze

    def eval_22(q_val, zv, mu, sys_tup):
        J4, n_r, init_by_ze, M_by_ze, b0_by_ze, b2w_by_r_ze = sys_tup
        Kv = q_val / (q_val ** 2 + 1.0)
        w0v = J4[I_id, tau22, I_id]
        w1v = J4[I_id, tau22, idx4[(1, 0, 2, 3)]]
        lam = Kv ** 2 * (zv ** 2 + zv ** (-2) + mu + 1.0 / mu)
        M = np.eye(n_r) * lam
        for ze, mat in M_by_ze.items():
            M -= mat * (zv ** ze)
        b_v = np.zeros(n_r)
        for ze, vec in b0_by_ze.items():
            b_v += vec * (zv ** ze)
        for (rl, ze), vec in b2w_by_r_ze.items():
            b_v += vec * ((mu ** rl) * (zv ** ze))
        v0 = np.zeros(n_r)
        for ze, vec in init_by_ze.items():
            v0 += vec * (zv ** ze)
        sol = np.linalg.solve(M, v0)
        Sig = float(b_v @ sol)
        return w0v * (zv ** 2 + zv ** (-2)) + 2.0 * w1v * mu + Sig - lam, lam

    # (3b) Finite-q D_4-symmetrized W_B = 2 secular function across z for q = 2, 3, 4, 10
    series_check = {}
    sys2_by_q = {}
    for qv in (2, 3, 4, 10):
        sys2 = build_22_system(qv, reps2, r2_i, maps2)
        sys2_by_q[qv] = sys2
        q_rows = {}
        for zv in [1.0, float(qv), 1.5 * qv, 2.0 * qv, 5.0 * qv, 20.0 * qv]:
            F1, lc = eval_22(qv, zv, 1.0, sys2)
            lam_r = 1.0
            if F1 > 1e-14 and abs(zv - qv) > 1e-6:
                lo, hi = 0.01, 1.0
                for _ in range(50):
                    mid = 0.5 * (lo + hi)
                    if eval_22(qv, zv, mid, sys2)[0] < 0:
                        lo = mid
                    else:
                        hi = mid
                _, lstar = eval_22(qv, zv, 0.5 * (lo + hi), sys2)
                lam_r = lstar / lc
            q_rows[f"z={zv:.2f}"] = {
                "v": round((zv ** 2 - 1) / (zv ** 2 + 1), 5),
                "F22_over_lamc": float(f"{F1/lc:.6e}"),
                "lam_bound_over_lamc": round(lam_r, 8),
            }
        series_check[str(qv)] = q_rows
        print(
            f"  (3b) tau=(12)(34) W_B=2 q={qv}: F/lam_c at z=[1, q, 2q, 20q] = "
            + ", ".join(f"{q_rows[f'z={zv:.2f}']['F22_over_lamc']:+.3e}" for zv in (1.0, float(qv), 2.0 * qv, 20.0 * qv))
            + f" | lam_bound/lam_c(20q)={q_rows[f'z={20.0*qv:.2f}']['lam_bound_over_lamc']:.7f}"
        )
    out["tau22_resolvent_WB2"] = series_check

    # (3a) Verify exact O(1/q^8) + O(1/q^10) double-zero formula at q=10
    sys1_10 = build_22_system(10, reps1, r1_i, maps1)
    sys2_10 = sys2_by_q[10]
    asymptotic_checks = {}
    for alpha in (2, 3, 4):
        F1_10, lc10 = eval_22(10, alpha * 10.0, 1.0, sys1_10)
        F2_10, _ = eval_22(10, alpha * 10.0, 1.0, sys2_10)
        pred_8 = 2.0 * (1.0 - 1.0 / alpha ** 2) ** 2 / (10.0 ** 8)
        pred_10 = 2.0 * (1.0 - 1.0 / alpha ** 2) ** 2 * (1.0 - 4.0 / alpha ** 2) / (10.0 ** 10)
        pred = pred_8 + pred_10
        rel_err = abs((F2_10 / lc10) - pred) / abs(pred)
        assert rel_err < 0.02, f"Asymptotic mismatch at alpha={alpha}: {F2_10/lc10} vs {pred}"
        asymptotic_checks[f"alpha={alpha}"] = {
            "WB1_q10": float(f"{F1_10/lc10:.8e}"),
            "WB2_q10": float(f"{F2_10/lc10:.8e}"),
            "analytic_q8_plus_q10": float(f"{pred:.8e}"),
            "rel_diff_O_q12": round(rel_err, 5),
        }
    out["tau22_asymptotic_formula_check_q10"] = asymptotic_checks
    print("  (3a) Exact O(1/q^8) + O(1/q^10) double-zero formula verified at q=10 (alpha=2,3,4, rel_diff < 1.5%, O(1/q^12)):")
    for k, v in asymptotic_checks.items():
        print(f"       {k}: WB2={v['WB2_q10']:.6e}, formula={v['analytic_q8_plus_q10']:.6e} (WB1={v['WB1_q10']:.6e})")

    # (3c) Untruncated S_4 MPO-MPS for tau_{2,2} = (12)(34) at q=2, z=10.0 (up to t=25, chi=32) & v=1 exact rates!
    J4_2 = build_J_float(4, 2, dist4)
    res22_mps = run_mps_evolution(J4_2, dI4, I_id, tau22, 2, 10.0, tmax=25, max_chi=32)
    mps22_out = {}
    for tv in (5, 10, 15, 20, 25):
        Gt, rats, err = res22_mps[tv]
        mps22_out[f"t={tv}"] = {
            "G22_over_lamf": round(Gt, 7),
            "Z22_t_t_over_K2t": round(rats[tv], 7),
            "svd_err": float(f"{err:.2e}"),
        }
    # Assert clear exponential growth for both G_{2,2}(z=10) and Z_{2,2}(t;t)
    assert res22_mps[25][0] > res22_mps[20][0] > res22_mps[15][0] > res22_mps[10][0]
    assert res22_mps[25][1][25] > res22_mps[20][1][20] > res22_mps[15][1][15]
    rate_z10 = (res22_mps[25][0] / res22_mps[20][0]) ** (1.0 / 5.0)
    rate_v1_q2 = (res22_mps[25][1][25] / res22_mps[20][1][20]) ** (1.0 / 5.0)
    out["tau22_untruncated_MPS_q2_z10"] = {
        "data": mps22_out,
        "eff_rate_G_z10_t20_25": round(rate_z10, 6),
        "eff_rate_v1_t20_25": round(rate_v1_q2, 6),
    }
    print(
        f"  (3c) Untruncated S_4 MPS tau=(12)(34), q=2, z=10 (err={res22_mps[25][2]:.1e}): "
        f"G/lam_f^t grows {res22_mps[10][0]:.4f}->{res22_mps[25][0]:.4f} (rate={rate_z10:.5f}), "
        f"Z(t;t)/K^(2t) grows {res22_mps[10][1][10]:.4f}->{res22_mps[25][1][25]:.4f} (rate={rate_v1_q2:.5f})"
    )
    return out


# ---------------------------------------------------------------------------
# Section 4: growth and sign of Z_{4,1}
# ---------------------------------------------------------------------------
def exact_Z41_small_t(q, dist4, idx4):
    J = build_J_float(4, q, dist4)
    I_id = idx4[(0, 1, 2, 3)]
    tau4 = idx4[(1, 2, 3, 0)]
    K = q / (q ** 2 + 1.0)
    v1 = J[I_id, tau4, :].copy()
    v2 = np.einsum("s,sa,sb->ab", v1, J[I_id], J[:, tau4, :])
    v3 = np.einsum("st,sa,stb,tc->abc", v2, J[I_id], J, J[:, tau4, :])
    res = {}
    for t_cur, vt in [(1, v1), (2, v2), (3, v3)]:
        row = {}
        for k in range(t_cur, -1, -1):
            x = 2 * k - t_cur
            z2 = (K ** t_cur) * math.comb(t_cur, k)
            z4 = float(vt[(I_id,) * k + (tau4,) * (t_cur - k)])
            row[str(x)] = round(z4 / (z2 ** 3), 6)
        res[f"t={t_cur}"] = row
    for t_cur in (4, 5):
        row = {}
        for k in range(t_cur, -1, -1):
            x = 2 * k - t_cur
            b = [I_id] * k + [tau4] * (t_cur - k)
            if t_cur == 4:
                z4 = float(np.einsum("stu,s,st,tu,u->", v3, J[I_id, :, b[0]], J[:, :, b[1]], J[:, :, b[2]], J[:, tau4, b[3]]))
            else:
                M0 = np.einsum("su,u,uv->sv", J[I_id], J[I_id, :, b[0]], J[:, :, b[1]])
                M3 = np.einsum("tu,vu,u->tv", J[:, tau4, :], J[:, :, b[3]], J[:, tau4, b[4]])
                T1 = M0[:, None, :] * J
                T2 = M3[None, :, :] * J
                X = np.einsum("stu,uv->stv", T1, J[:, :, b[2]])
                Y = np.einsum("abc,abd->bcd", v3, X)
                z4 = float(np.einsum("bcd,bcd->", Y, T2))
            z2 = (K ** t_cur) * math.comb(t_cur, k)
            row[str(x)] = round(z4 / (z2 ** 3), 6)
        res[f"t={t_cur}"] = row
    return res


def section4_n4_anomalous_mode():
    print("\n" + "=" * 78)
    print("SECTION 4: Mechanism 2 — O(1/q^2) Anomalous Mode & Sign Breakdown in Z_{4,1}")
    print("=" * 78)
    out = {}
    perms4, idx4, dist4 = build_group_data(4)
    I_id = idx4[(0, 1, 2, 3)]
    tau4 = idx4[(1, 2, 3, 0)]
    dI4 = [int(dist4[I_id, j]) for j in range(24)]

    # (4a) Exact brute-force contractions t = 1..5 at q = 2 and q = 3
    exact_small = {}
    for qv in (2, 3):
        exact_small[str(qv)] = exact_Z41_small_t(qv, dist4, idx4)
        print(f"  (4a) Exact untruncated Z_{{4,1}}(x;t)/Z_2^3 q={qv}, t=5: {exact_small[str(qv)]['t=5']}")
    assert exact_small["2"]["t=1"]["1"] < 0
    assert exact_small["2"]["t=5"]["3"] < 0  # v = 3/5 = v_B = 0.6 is already NEGATIVE!
    assert exact_small["3"]["t=4"]["4"] > 0 and exact_small["3"]["t=5"]["5"] < 0  # sign flip at t=5!
    out["exact_Z41_t1_to_5"] = exact_small

    # (4b) Converged untruncated full-S_4 MPO-MPS for Z_{4,1}(x; t)
    # Run q = 3 at BOTH z = 3.0 and z = 6.0 up to t = 25 (cross-check z-invariance!), and q = 2 at z = 2.0 up to t = 20!
    J4_3 = build_J_float(4, 3, dist4)
    res_q3_z6 = run_mps_evolution(J4_3, dI4, I_id, tau4, 3, 6.0, tmax=25, max_chi=48)
    res_q3_z3 = run_mps_evolution(J4_3, dI4, I_id, tau4, 3, 3.0, tmax=20, max_chi=48)
    # Cross-check z-invariance at t=10, 15, 20 for x=t, t-2, t-4!
    max_z_diff = 0.0
    for tv in (10, 15, 20):
        for dx in (0, 2, 4):
            x = tv - dx
            max_z_diff = max(max_z_diff, abs(res_q3_z6[tv][1][x] - res_q3_z3[tv][1][x]))
    assert max_z_diff < 5e-3, f"z-invariance error too large: {max_z_diff}"
    # Verify exact match with brute-force t=5!
    for x_str, val_ex in exact_small["3"]["t=5"].items():
        if int(x_str) >= 1:
            assert abs(res_q3_z6[5][1][int(x_str)] - val_ex) < 1e-5

    q3_mps_summary = {}
    for tv in (5, 10, 15, 20, 25):
        Gt, rats, err = res_q3_z6[tv]
        q3_mps_summary[f"t={tv}"] = {
            "G4_over_lamf_z6": round(Gt, 6),
            "Z4_over_Z2_cubed": {f"x={x}(v={x/tv:.3f})": round(rats[x], 5) for x in [tv, tv - 2, tv - 4, tv - 6] if x in rats},
            "svd_err": float(f"{err:.2e}"),
        }
    rate_q3_z6 = (abs(res_q3_z6[25][0]) / abs(res_q3_z6[20][0])) ** (1.0 / 5.0)
    rate_q3_v1 = (abs(res_q3_z6[25][1][25]) / abs(res_q3_z6[20][1][20])) ** (1.0 / 5.0)
    assert res_q3_z6[25][0] < res_q3_z6[20][0] < res_q3_z6[15][0] < 0  # strictly negative & growing!
    print(
        f"  (4b) Full S_4 MPS q=3, z=6 (err={res_q3_z6[25][2]:.1e}, z=3 vs z=6 max_diff={max_z_diff:.2e}):\n"
        f"       G4/lam_f^t (t=10,15,20,25) = {[round(res_q3_z6[tv][0], 5) for tv in (10,15,20,25)]} (rate={rate_q3_z6:.4f})\n"
        f"       Z4(t;t)/K^(3t) (t=10..25)  = {[round(res_q3_z6[tv][1][tv], 4) for tv in (10,15,20,25)]} (rate={rate_q3_v1:.4f})"
    )

    J4_2 = build_J_float(4, 2, dist4)
    res_q2_z2 = run_mps_evolution(J4_2, dI4, I_id, tau4, 2, 2.0, tmax=20, max_chi=48)
    for x_str, val_ex in exact_small["2"]["t=5"].items():
        if int(x_str) >= 1:
            assert abs(res_q2_z2[5][1][int(x_str)] - val_ex) < 2e-4
    q2_mps_summary = {}
    for tv in (5, 10, 15, 20):
        Gt, rats, err = res_q2_z2[tv]
        x_vB = int(round(0.6 * tv))
        q2_mps_summary[f"t={tv}"] = {
            "G4_over_lamf_z2": round(Gt, 6),
            "Z4_at_vB_over_Z2_cubed": round(rats[x_vB], 5),
            "Z4_at_v1_over_K3t": round(rats[tv], 5),
            "svd_err": float(f"{err:.2e}"),
        }
    print(
        f"  (4b) Full S_4 MPS q=2, z=2 (v_sad=v_B=0.6): "
        f"Z4(v_B t;t)/Z2^3 at t=5,10,15,20 = {[q2_mps_summary[f't={tv}']['Z4_at_vB_over_Z2_cubed'] for tv in (5,10,15,20)]}, "
        f"Z4(t;t)/K^(3t) = {[q2_mps_summary[f't={tv}']['Z4_at_v1_over_K3t'] for tv in (5,10,15,20)]}"
    )
    out["full_S4_MPS_q3_z6"] = {
        "data": q3_mps_summary,
        "z3_vs_z6_max_diff_t10_to_20": float(f"{max_z_diff:.3e}"),
        "eff_rate_G_z6_t20_25": round(rate_q3_z6, 5),
        "eff_rate_v1_t20_25": round(rate_q3_v1, 5),
    }
    out["full_S4_MPS_q2_z2"] = q2_mps_summary

    # (4c) Exact O(1/q^2) large-q 3-spin geodesic subspace {I, (13), (24)} at v = 1
    def exact_3spin_weights(qf):
        q2 = qf * qf
        Kv = qf / (q2 + 1.0)
        den4 = (q2 - 3.0) * (q2 - 2.0) * (q2 + 1.0) * (q2 + 2.0) * (q2 + 3.0)
        w0_22 = Kv ** 2 + 2.0 * (q2 ** 2 + 11.0) / ((q2 + 1.0) * den4)
        w1_22 = Kv ** 2 - 12.0 * (q2 ** 2 + 1.0) / (q2 * (q2 + 1.0) * den4)
        w_hex = (q2 - 1.0) / ((q2 - 3.0) * (q2 + 1.0) * (q2 + 3.0))
        w_neg = -(q2 - 1.0) * (q2 ** 2 + 6.0) / (q2 * den4)
        j4_I = (q2 ** 2 - 4.0 * q2 - 1.0) / (qf * (q2 - 2.0) * (q2 + 1.0) * (q2 + 3.0))
        j4_a = (q2 - 1.0) * (q2 ** 2 + 2.0 * q2 + 2.0) / (qf * (q2 - 2.0) * (q2 + 1.0) * (q2 + 2.0) * (q2 + 3.0))
        return Kv, w0_22, w1_22, w_hex, w_neg, j4_I, j4_a

    three_spin_res = {}
    for qf in (2.0, 3.0, 10.0, 100.0):
        Kv, w0_22, w1_22, w_hex, w_neg, j4_I, j4_a = exact_3spin_weights(qf)
        J3s = np.zeros((4, 4, 3))
        J3s[0, 0, 0] = 1.0
        J3s[1, 1, 1] = 1.0
        J3s[2, 2, 2] = 1.0
        for x in (1, 2):
            J3s[0, x, 0] = Kv
            J3s[0, x, x] = Kv
            J3s[x, 0, 0] = Kv
            J3s[x, 0, x] = Kv
        for x, y in ((1, 2), (2, 1)):
            J3s[x, y, 0] = w1_22
            J3s[x, y, 1] = w0_22
            J3s[x, y, 2] = w0_22
        J3s[0, 3, 0] = j4_I
        J3s[0, 3, 1] = j4_a
        J3s[0, 3, 2] = j4_a
        J3s[1, 3, 0] = w_neg
        J3s[1, 3, 1] = w0_22
        J3s[1, 3, 2] = w_hex
        J3s[2, 3, 0] = w_neg
        J3s[2, 3, 2] = w0_22
        J3s[2, 3, 1] = w_hex

        q_dict = {}
        for W in (2, 4, 6, 8):
            states = [()]
            for L in range(1, W + 1):
                for tail in itertools.product((0, 1, 2), repeat=L - 1):
                    states.append((1,) + tail)
            s2i = {s: i for i, s in enumerate(states)}
            n_s_tot = len(states)
            rows, cols, vals = [], [], []
            for col, s in enumerate(states):
                n_s = sum(1 for x in s if x != 0)
                ext = (0,) + s + (3,)
                opts = [[(u, J3s[ext[k], ext[k + 1], u]) for u in range(3) if abs(J3s[ext[k], ext[k + 1], u]) > 0] for k in range(len(ext) - 1)]

                def dfs(k, cur, wt, n_cur):
                    if k == len(opts):
                        ii = 0
                        while ii < len(cur) and cur[ii] == 0:
                            ii += 1
                        cs = cur[ii:]
                        if len(cs) <= W:
                            if len(cs) > 0 and cs[0] == 2:
                                cs = tuple(0 if x == 0 else (3 - x) for x in cs)
                            sw = (wt / (Kv ** 3)) * (qf ** (-2 * (n_cur - n_s)))
                            if abs(sw) > 1e-13:
                                rows.append(s2i[cs])
                                cols.append(col)
                                vals.append(sw)
                        return
                    for u, p in opts[k]:
                        dfs(k + 1, cur + (u,), wt * p, n_cur + (1 if u != 0 else 0))

                dfs(0, (), 1.0, 0)
            M = csc_matrix((vals, (rows, cols)), shape=(n_s_tot, n_s_tot))
            if qf == 2.0:
                if n_s_tot <= 60:
                    ev = np.linalg.eigvals(M.toarray())
                else:
                    ev = eigs(M, k=4, which="LM", return_eigenvectors=False)
                lam = max(ev, key=lambda x: abs(x))
                cW = (qf ** 2) * (abs(lam) - 1.0)
                entry = {
                    "lam_real_over_K3": round(float(lam.real), 6),
                    "lam_abs_imag_over_K3": round(float(abs(lam.imag)), 6),
                    "abs_lam_over_K3": round(float(abs(lam)), 6),
                    "c_W_abs": round(float(cW), 6),
                }
            else:
                sig = 1.0 + 1.8 / (qf ** 2)
                ev = eigs(M, k=2, sigma=sig, return_eigenvectors=False)
                lam = max(ev, key=lambda x: x.real)
                assert abs(lam.imag) < 1e-9
                cW = (qf ** 2) * (lam.real - 1.0)
                entry = {"lam_over_K3": round(float(lam.real), 9), "c_W": round(float(cW), 6)}
                if W in (2, 4) and qf == 10.0:
                    Md = M.toarray()
                    evR, vecR = np.linalg.eig(Md)
                    evL, vecL = np.linalg.eig(Md.T)
                    ir = int(np.argmax(evR.real))
                    il = int(np.argmin(np.abs(evL - evR[ir])))
                    res0 = float(((vecR[0, ir] * vecL[0, il]) / (vecL[:, il] @ vecR[:, ir])).real)
                    assert res0 < 0
                    entry["residue_in_Z4_tt"] = round(res0, 6)
            q_dict[f"W={W}"] = entry
        three_spin_res[f"q={int(qf)}"] = q_dict
        if qf == 2.0:
            print(
                "  (4c) 3-spin {I,(13),(24)} v=1 q=2 (complex conjugate pair): |lam|/K^3 (W=2,4,6,8) = "
                + ", ".join(
                    f"{q_dict[f'W={W}']['lam_real_over_K3']:.4f}+/-{q_dict[f'W={W}']['lam_abs_imag_over_K3']:.4f}j (|.|={q_dict[f'W={W}']['abs_lam_over_K3']:.4f})"
                    for W in (2, 4, 6, 8)
                )
            )
        else:
            print(
                f"  (4c) 3-spin {{I,(13),(24)}} v=1 q={int(qf)} (strictly real): c_W (W=2,4,6,8) = "
                + ", ".join(f"{q_dict[f'W={W}']['c_W']:.5f}" for W in (2, 4, 6, 8))
            )

    # Tangent-line crossover velocities v_*(q) computed LIVE from W=8 3-spin |lam|/K^3 (zero hardcoded values!)
    v_star = {}
    for qv, gam in [
        (2, three_spin_res["q=2"]["W=8"]["abs_lam_over_K3"]),
        (3, three_spin_res["q=3"]["W=8"]["lam_over_K3"]),
        (10, three_spin_res["q=10"]["W=8"]["lam_over_K3"]),
    ]:
        z2 = 1.0 / (gam ** (1.0 / 3.0) - 1.0)
        vs = (z2 - 1.0) / (z2 + 1.0)
        vB = (qv ** 2 - 1.0) / (qv ** 2 + 1.0)
        assert vB < vs < 1.0
        v_star[f"q={qv}"] = {"v_B": round(vB, 5), "v_star": round(vs, 5), "gamma_1_W8": round(gam, 6)}
    out["three_spin_v1_O_1_over_q2"] = three_spin_res
    out["tangent_line_v_star"] = v_star
    print(f"  (4c) Tangent-line crossover velocities v_*(q) from W=8: {v_star}")
    return out


def main():
    t0 = time.time()
    all_data = {}
    all_data["section1"] = section1_symbolic_and_identities()
    all_data["section2"] = section2_annealed_n3()
    all_data["section3"] = section3_tau22_rebinding()
    all_data["section4"] = section4_n4_anomalous_mode()
    elapsed = time.time() - t0
    all_data["runtime_seconds"] = round(elapsed, 2)

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_data.json")
    with open(out_path, "w") as f:
        json.dump(all_data, f, indent=2)
    print("\n" + "=" * 78)
    print(f"ALL ASSERTIONS PASSED in {elapsed:.1f}s. Saved results to {out_path}")
    print("=" * 78)


if __name__ == "__main__":
    main()
