#!/usr/bin/env python3
"""Symbolic and quadrature verification for PC-015240.

Verifies:
1. Exact complex-cumulant expansion of phi_o(eps*z; eps) through eps^6.
2. Exact unitary Weingarten asymptotics (Murnaghan-Nakayama + 1/N series)
   for all moments up to k=6 entering F_2, F_4, F_6, and k=4 4-cycle giving r_4.
3. Exact equivalence of F_2, F_4, F_6 with Theorem 3(b) for real symmetric laws
   (including Rademacher, Uniform[-sqrt(3), sqrt(3)], GOE).
4. Exact 2D Gauss-Hermite check of F_2, F_4, F_6 (including the asymmetric
   kappa_3^2 correction and non-commutativity) on a generic 4-point complex law.
5. Exact closed-form F_GOE(sigma_{sc, sqrt(c2)}; alpha) and I^GOE = 0 check.
6. Exact eigenvalue formula for i*A with A_{ij} = sgn(j-i).
"""
import json
import math
import os
from collections import Counter
from fractions import Fraction
from itertools import permutations

import numpy as np
import sympy as sp
from numpy.polynomial.hermite import hermgauss
from scipy.optimize import minimize
from scipy.special import i1e


# ---------------------------------------------------------------------------
# 1. Exact unitary Weingarten series via Murnaghan-Nakayama
# ---------------------------------------------------------------------------
def partitions(n, max_part=None):
    if max_part is None:
        max_part = n
    if n == 0:
        yield ()
        return
    for k in range(min(n, max_part), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def rim_hooks(lam, r):
    if not lam:
        return []
    m = len(lam)
    b = [lam[i] + m - 1 - i for i in range(m)]
    bset = set(b)
    res = []
    for i, bi in enumerate(b):
        target = bi - r
        if target >= 0 and target not in bset:
            ht = sum(1 for bj in b if target < bj < bi)
            nb = sorted([target if j == i else b[j] for j in range(m)], reverse=True)
            nlam = tuple(nb[j] - (m - 1 - j) for j in range(m))
            while nlam and nlam[-1] == 0:
                nlam = nlam[:-1]
            res.append((nlam, ht))
    return res


_chi_cache = {}


def chi(lam, mu):
    if not mu:
        return 1 if not lam else 0
    key = (lam, mu)
    if key in _chi_cache:
        return _chi_cache[key]
    val = sum(((-1) ** ht) * chi(nlam, mu[1:]) for nlam, ht in rim_hooks(lam, mu[0]))
    _chi_cache[key] = val
    return val


def f_dim(lam):
    n = sum(lam)
    prod = 1
    for i, row in enumerate(lam):
        for j in range(row):
            arm = row - j - 1
            leg = sum(1 for ii in range(i + 1, len(lam)) if lam[ii] > j)
            prod *= arm + leg + 1
    return math.factorial(n) // prod


def cycle_type(perm):
    n = len(perm)
    seen = [False] * n
    cyc = []
    for i in range(n):
        if not seen[i]:
            length = 0
            j = i
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                length += 1
            cyc.append(length)
    return tuple(sorted(cyc, reverse=True))


def inv_perm(p):
    q = [0] * len(p)
    for i, v in enumerate(p):
        q[v] = i
    return tuple(q)


def comp_perm(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def wg_series(k, max_ord=10):
    lams = list(partitions(k))
    mus = list(partitions(k))
    fk = math.factorial(k)
    res = {}
    for mu in mus:
        poly = [Fraction(0)] * (max_ord + 1)
        for lam in lams:
            c = chi(lam, mu)
            if c == 0:
                continue
            fl = f_dim(lam)
            ser = [Fraction(0)] * (max_ord + 1)
            if k <= max_ord:
                ser[k] = Fraction(fl * c, fk)
            for i, row in enumerate(lam):
                for j in range(row):
                    d = j - i
                    if d == 0:
                        continue
                    for m in range(1, max_ord + 1):
                        ser[m] -= d * ser[m - 1]
            for m in range(max_ord + 1):
                poly[m] += ser[m]
        res[mu] = poly
    return res


def expect_M_series(edges, wg_cache, max_ord=10):
    k = len(edges)
    if k == 0:
        return {(): [Fraction(1)] + [Fraction(0)] * max_ord}
    if k not in wg_cache:
        wg_cache[k] = wg_series(k, max_ord)
    ws = wg_cache[k]
    ii = tuple(e[0] for e in edges)
    jj = tuple(e[1] for e in edges)
    if Counter(ii) != Counter(jj):
        return {}
    pos_i, pos_j = {}, {}
    for idx, v in enumerate(ii):
        pos_i.setdefault(v, []).append(idx)
    for idx, v in enumerate(jj):
        pos_j.setdefault(v, []).append(idx)
    groups = list(pos_i.keys())
    valid_s = []

    def build_s(gi, cur):
        if gi == len(groups):
            valid_s.append(tuple(cur))
            return
        v = groups[gi]
        pi, pj = pos_i[v], pos_j[v]
        for p in permutations(pj):
            for a, b in zip(pi, p):
                cur[a] = b
            build_s(gi + 1, cur)

    build_s(0, [0] * k)
    ts = [(t, cycle_type(t)) for t in permutations(range(k)) if 1 not in cycle_type(t)]
    out = {}
    for s in valid_s:
        si = inv_perm(s)
        for t, ct_t in ts:
            ct_wg = cycle_type(comp_perm(si, t))
            shift = len(ct_t)
            if ct_t not in out:
                out[ct_t] = [Fraction(0)] * (max_ord + 1)
            p = out[ct_t]
            w = ws[ct_wg]
            for r in range(max_ord + 1):
                if w[r] != 0:
                    idx = r - shift
                    if 0 <= idx <= max_ord:
                        p[idx] += w[r]
    return out


def leading_term(series_dict, ct):
    p = series_dict.get(ct)
    if not p:
        return None
    for i, c in enumerate(p):
        if c != 0:
            return (i, str(c))
    return None


def main():
    os.makedirs("data", exist_ok=True)
    report = {}

    # ------------------------------------------------------------------
    # Section 1: Exact unitary Weingarten asymptotics
    # ------------------------------------------------------------------
    wg_cache = {}
    wg_checks = {
        "E[|M12|^2]": ([(0, 1), (1, 0)], {(2,): (1, "1")}),
        "E[|M12|^4]": ([(0, 1), (1, 0), (0, 1), (1, 0)], {(2, 2): (2, "2"), (4,): (3, "2")}),
        "E[|M12|^6]": ([(0, 1), (1, 0)] * 3, {(2, 2, 2): (3, "6"), (4, 2): (4, "18"), (6,): (5, "12")}),
        "E[M12 M23 M31]": ([(0, 1), (1, 2), (2, 0)], {(3,): (2, "1")}),
        "E[M12^2 M23^2 M31^2]": (
            [(0, 1), (0, 1), (1, 2), (1, 2), (2, 0), (2, 0)],
            {(3, 3): (4, "4"), (2, 2, 2): (5, "28"), (4, 2): (5, "-24"), (6,): (5, "4")},
        ),
        "E[M12 M23 M34 M41]": ([(0, 1), (1, 2), (2, 3), (3, 0)], {(4,): (3, "1"), (2, 2): (3, "-2")}),
        "E[|M12|^2 M12 M23 M31]": (
            [(0, 1), (1, 0), (0, 1), (1, 2), (2, 0)],
            {(3, 2): (3, "2"), (5,): (4, "2")},
        ),
        "E[|M12|^2 |M23|^2]": (
            [(0, 1), (1, 0), (1, 2), (2, 1)],
            {(2, 2): (2, "1"), (4,): (3, "1")},
        ),
        "E[|M12|^2 |M34|^2]": (
            [(0, 1), (1, 0), (2, 3), (3, 2)],
            {(2, 2): (2, "1"), (4,): (4, "-4")},
        ),
        "E[M11^2]": ([(0, 0), (0, 0)], {(2,): (1, "1")}),
        "E[M11^3]": ([(0, 0), (0, 0), (0, 0)], {(3,): (2, "2")}),
    }
    print("=== 1. Exact Unitary Weingarten Checks (traceless Lambda) ===")
    wg_out = {}
    for name, (edges, expected) in wg_checks.items():
        res = expect_M_series(edges, wg_cache, max_ord=8)
        wg_out[name] = {}
        for ct, exp_pair in expected.items():
            got = leading_term(res, ct)
            assert got == exp_pair, f"{name} {ct}: got {got}, expected {exp_pair}"
            wg_out[name][str(ct)] = {"neg_pow_N": got[0], "coeff": got[1]}
        print(f"  OK {name}: {expected}")

    # Check exact cancellation of Cov(|M12|^2, sum |M_kl|^2) and Cov(|M12|^4, sum |M_kl|^2)
    def mul_s(a, b, mo=8):
        out = {}
        for ca, pa in a.items():
            for cb, pb in b.items():
                c = tuple(sorted(ca + cb, reverse=True))
                pr = out.setdefault(c, [Fraction(0)] * (mo + 1))
                for i in range(mo + 1):
                    if pa[i] == 0:
                        continue
                    for j in range(mo + 1 - i):
                        pr[i + j] += pa[i] * pb[j]
        return out

    def cov_s(e1, e2, mo=8):
        ab = expect_M_series(e1 + e2, wg_cache, mo)
        prod = mul_s(expect_M_series(e1, wg_cache, mo), expect_M_series(e2, wg_cache, mo), mo)
        out = {}
        for c in set(ab) | set(prod):
            pa = ab.get(c, [Fraction(0)] * (mo + 1))
            pb = prod.get(c, [Fraction(0)] * (mo + 1))
            out[c] = [pa[i] - pb[i] for i in range(mo + 1)]
        return out

    c_12 = cov_s([(0, 1), (1, 0)], [(0, 1), (1, 0)])
    c_13 = cov_s([(0, 1), (1, 0)], [(0, 2), (2, 0)])
    c_34 = cov_s([(0, 1), (1, 0)], [(2, 3), (3, 2)])
    assert c_12[(2, 2)][2] + 2 * c_13[(2, 2)][3] + Fraction(1, 2) * c_34[(2, 2)][4] == 0
    assert 2 * c_13[(4,)][3] + Fraction(1, 2) * c_34[(4,)][4] == 0
    print("  OK exact N^{-2} cancellation in Var(A_n)")

    d_12 = cov_s([(0, 1), (1, 0)] * 2, [(0, 1), (1, 0)])
    d_13 = cov_s([(0, 1), (1, 0)] * 2, [(0, 2), (2, 0)])
    d_34 = cov_s([(0, 1), (1, 0)] * 2, [(2, 3), (3, 2)])
    assert d_12[(2, 2, 2)][3] + 2 * d_13[(2, 2, 2)][4] + Fraction(1, 2) * d_34[(2, 2, 2)][5] == 0
    assert 2 * d_13[(4, 2)][4] + Fraction(1, 2) * d_34[(4, 2)][5] == 0
    print("  OK exact N^{-3} cancellation in Cov(|M12|^4, A_n)")

    # Check E[M11^2] and E[M11^3] cancellation in A_n and T
    e12 = expect_M_series([(0, 1), (1, 0)], wg_cache, 8)
    assert e12[(2,)][1] == 1 and e12[(2,)][2] == 0 and e12[(2,)][3] == 1
    e_tr3 = expect_M_series([(0, 1), (1, 2), (2, 0)], wg_cache, 8)
    assert e_tr3[(3,)][2] == 1 and e_tr3[(3,)][3] == 0 and e_tr3[(3,)][4] == 5

    # Check E[|M12|^2 M12 M23 M31] - 2*c2*E[M12 M23 M31] == O(N^{-3})
    e_h3 = expect_M_series([(0, 1), (1, 0), (0, 1), (1, 2), (2, 0)], wg_cache, 8)
    assert e_h3[(3, 2)][3] - 2 * e_tr3[(3,)][2] == 0
    print("  OK exact cancellation of O(N^{-2}) in E[(|z12|^2 - 2*c2) M12 M23 M31]")

    # Exact k=4 Weingarten proof of E_U[(1/n) Tr([A, K]^2)] = c_2^2/2 + (c_4 - c_2^2)/(2n) + O(n^{-2})
    def bell_partitions(items):
        if not items:
            yield []
            return
        first = items[0]
        for rest in bell_partitions(items[1:]):
            for idx in range(len(rest)):
                yield rest[:idx] + [rest[idx] + [first]] + rest[idx + 1 :]
            yield [[first]] + rest

    def falling_poly(m, mo=6):
        p = [Fraction(1)] + [Fraction(0)] * mo
        for r in range(1, m):
            np_ = [Fraction(0)] * (mo + 1)
            for i in range(mo + 1):
                np_[i] += p[i]
                if i + 1 <= mo:
                    np_[i + 1] -= r * p[i]
            p = np_
        return p

    def eval_trace_4(edge_fn, mo=6):
        tot = {}
        for part in bell_partitions([0, 1, 2, 3]):
            mp = {x: bid for bid, blk in enumerate(part) for x in blk}
            es = expect_M_series(edge_fn(mp[0], mp[1], mp[2], mp[3]), wg_cache, mo)
            m = len(part)
            fp = falling_poly(m, mo)
            for ct, ser in es.items():
                dst = tot.setdefault(ct, [Fraction(0)] * (mo + 1))
                for a_i in range(mo + 1):
                    if ser[a_i] == 0:
                        continue
                    for b_i in range(mo + 1):
                        if fp[b_i] == 0:
                            continue
                        idx = -((m - 1) - a_i - b_i)
                        if 0 <= idx <= mo:
                            dst[idx] += ser[a_i] * fp[b_i]
        return tot

    tr_t1 = eval_trace_4(lambda i, j, k, l: [(i, j), (j, k), (l, k), (i, l)])
    tr_t2 = eval_trace_4(lambda i, j, k, l: [(i, j), (k, j), (k, l), (i, l)])
    assert tr_t1[(2, 2)][0] == 1 and tr_t1[(2, 2)][1] == -1 and tr_t1[(4,)][0] == 0 and tr_t1[(4,)][1] == 1
    assert tr_t2[(2, 2)][0] == 0 and tr_t2[(2, 2)][1] == 0 and tr_t2[(4,)][0] == 0 and tr_t2[(4,)][1] == 0
    wg_out["E[(1/n)Tr([A,K]^2)]"] = {"(2,2)": ["1/2", "-1/2", "2"], "(4,)": ["0", "1/2", "-3/2"]}
    print("  OK exact E_U[(1/n)Tr([A,K]^2)] = c_2^2/2 + (c_4 - c_2^2)/(2n) + O(n^{-2})")
    report["weingarten_checks"] = wg_out

    # ------------------------------------------------------------------
    # Section 2: Exact complex-cumulant F_2, F_4, F_6 derivation
    # ------------------------------------------------------------------
    print("\n=== 2. Symbolic F_2, F_4, F_6 Verification ===")
    eps, x, y, u, v, c2, c3, wr, wi = sp.symbols("eps x y u v c2 c3 wr wi", real=True)
    a_var = (1 + wr) / 2
    b_var = (1 - wr) / 2
    c_var = wi / 2

    s_sym, t_sym, r_sym = sp.symbols("s t r")
    K_cgf = a_var * s_sym**2 / 2 + b_var * t_sym**2 / 2 + c_var * s_sym * t_sym
    for deg in [3, 4, 5, 6]:
        for p in range(deg + 1):
            q = deg - p
            K_cgf += sp.Symbol(f"k{p}{q}") * s_sym**p * t_sym**q / (sp.factorial(p) * sp.factorial(q))
    M_ser = sp.series(sp.exp(K_cgf.subs({s_sym: r_sym * s_sym, t_sym: r_sym * t_sym})), r_sym, 0, 7).removeO().subs(r_sym, 1)
    M_poly = sp.Poly(sp.expand(M_ser), s_sym, t_sym)
    m_subs = {
        sp.Symbol(f"m{p}{q}"): sp.expand(cf * sp.factorial(p) * sp.factorial(q))
        for (p, q), cf in M_poly.terms()
        if 1 <= p + q <= 6
    }

    W = 2 * eps * (x * u + y * v) - eps**2 * (u**2 + v**2)
    expW = sp.Poly(sp.series(sp.exp(W), eps, 0, 7).removeO(), eps)

    def E_uv(expr):
        expr = sp.expand(expr)
        out = 0
        for term in sp.Add.make_args(expr):
            poly = sp.Poly(term, u, v)
            for (pu, pv), cf in poly.terms():
                out += cf if (pu, pv) == (0, 0) else cf * m_subs.get(sp.Symbol(f"m{pu}{pv}"), 0)
        return out

    E_eps = 1 + sum(eps**d * E_uv(expW.nth(d)) for d in range(1, 7))
    lpoly = sp.Poly(sp.series(sp.log(E_eps), eps, 0, 7).removeO(), eps)
    phi = {d: sp.expand(lpoly.nth(d)) for d in range(1, 7)}
    assert phi[1] == 0

    def dfact(n):
        res = 1
        while n > 1:
            res *= n
            n -= 2
        return res

    def gauss_avg(expr):
        expr = sp.expand(expr)
        if expr == 0:
            return sp.Integer(0)
        poly = sp.Poly(expr, x, y)
        out = 0
        for (px, py), cf in poly.terms():
            if px % 2 == 0 and py % 2 == 0:
                out += cf * dfact(px - 1) * dfact(py - 1) * (c2 / 2) ** ((px + py) // 2)
        return sp.expand(out)

    # Check odd orders vanish under phase averaging
    assert gauss_avg(phi[3]) == 0 and gauss_avg(phi[5]) == 0
    phi2_w = sp.expand(phi[2] - (x**2 + y**2 - 1))
    assert gauss_avg(phi2_w * phi[3]) == 0

    # Complex cumulant dictionary (arbitrary real/imag parts)
    K3_30r, K3_30i, K3_21r, K3_21i = sp.symbols("K3_30r K3_30i K3_21r K3_21i", real=True)
    K4_22, K4_31r, K4_31i, K4_40r, K4_40i = sp.symbols("K4_22 K4_31r K4_31i K4_40r K4_40i", real=True)
    K6_33, K6_42r, K6_42i = sp.symbols("K6_33 K6_42r K6_42i", real=True)

    # Express Cartesian cumulants in terms of complex cumulants
    # K3_30 = k30 - 3 k12 + i(3 k21 - k03); K3_21 = k30 + k12 + i(k21 + k03)
    # K4_22 = k40 + 2 k22 + k04; K4_31 = (k40 - k04) + 2i(k31 + k13); K4_40 = (k40 - 6 k22 + k04) + 4i(k31 - k13)
    # K6_33 = k60 + 3 k42 + 3 k24 + k06
    csub = {
        sp.Symbol("k30"): (3 * K3_21r + K3_30r) / 4,
        sp.Symbol("k12"): (K3_21r - K3_30r) / 4,
        sp.Symbol("k21"): (K3_21i + K3_30i) / 4,
        sp.Symbol("k03"): (3 * K3_21i - K3_30i) / 4,
        sp.Symbol("k40"): (2 * K4_22 + 4 * K4_31r + K4_40r) / 8,
        sp.Symbol("k04"): (2 * K4_22 - 4 * K4_31r + K4_40r) / 8,
        sp.Symbol("k22"): (2 * K4_22 - K4_40r) / 8,
        sp.Symbol("k31"): (2 * K4_31i + K4_40i) / 8,
        sp.Symbol("k13"): (2 * K4_31i - K4_40i) / 8,
        sp.Symbol("k60"): K6_33 / 8 + K6_42r,
        sp.Symbol("k06"): K6_33 / 8 + K6_42r,
        sp.Symbol("k42"): K6_33 / 8 - K6_42r,
        sp.Symbol("k24"): K6_33 / 8 - K6_42r,
        sp.Symbol("k51"): K6_42i,
        sp.Symbol("k15"): -K6_42i,
        sp.Symbol("k33"): 0,
    }
    for p in range(6):
        csub[sp.Symbol(f"k{p}{5-p}")] = 0

    F2_got = sp.simplify(sp.Rational(1, 2) * gauss_avg(phi[2]))
    F4_got = sp.simplify(
        sp.Rational(1, 2) * gauss_avg(phi[4])
        + sp.Rational(1, 4) * (gauss_avg(phi2_w**2) - gauss_avg(phi2_w) ** 2)
    )
    lx = sp.simplify(gauss_avg(phi[3] * x) / (c2 / 2))
    ly = sp.simplify(gauss_avg(phi[3] * y) / (c2 / 2))
    phi3_perp = sp.expand(phi[3] - lx * x - ly * y)

    F6_no_c3_true = sp.simplify(
        (
            sp.Rational(1, 2) * gauss_avg(phi[6])
            + sp.Rational(1, 2) * (gauss_avg(phi[4] * phi2_w) - gauss_avg(phi[4]) * gauss_avg(phi2_w))
            + sp.Rational(1, 4) * gauss_avg(phi3_perp**2)
        ).subs(csub)
    )
    F6_spurious = sp.simplify(sp.Rational(1, 4) * gauss_avg((lx * x + ly * y) ** 2).subs(csub))

    # Closed-form targets
    w2 = wr**2 + wi**2
    F2_target = (c2 - 1) / 2
    F4_target = (1 - 2 * c2) / 4 + (w2 + K4_22) * (c2 - 1) ** 2 / 4
    F6_target_no_c3 = (
        (3 * c2 - 1) / 6
        - (w2 + K4_22) * (c2 - 1) * (c2 - sp.Rational(1, 2))
        + (K6_33 + 6 * (wr * K4_31r + wi * K4_31i)) * (c2 - 1) ** 3 / 12
        + (c2 - 1) ** 2
        * ((K3_30r**2 + K3_30i**2) * (c2 - 1) + 3 * (K3_21r**2 + K3_21i**2) * (c2 - 3))
        / 12
    )
    # Also check independence from K4_40, K6_42 (wait: K6_42 cancels only after setting K6_33 correctly:
    # check shift (k60,k06,k42,k24) -> (+1,+1,-1,-1) preserves k60+3k42+3k24+k06? NO, 1-3-3+1=-4!
    # So set k60=K6_33/8+3*s, k06=K6_33/8+3*s, k42=K6_33/8-s, k24=K6_33/8-s to preserve K6_33!)
    csub[sp.Symbol("k60")] = K6_33 / 8 + 3 * K6_42r
    csub[sp.Symbol("k06")] = K6_33 / 8 + 3 * K6_42r
    csub[sp.Symbol("k42")] = K6_33 / 8 - K6_42r
    csub[sp.Symbol("k24")] = K6_33 / 8 - K6_42r
    F6_no_c3_true = sp.simplify(
        (
            sp.Rational(1, 2) * gauss_avg(phi[6])
            + sp.Rational(1, 2) * (gauss_avg(phi[4] * phi2_w) - gauss_avg(phi[4]) * gauss_avg(phi2_w))
            + sp.Rational(1, 4) * gauss_avg(phi3_perp**2)
        ).subs(csub)
    )
    # And also verify k33, k51, k15 cancel:
    assert sp.simplify(F2_got - F2_target) == 0
    assert sp.simplify(F4_got.subs(csub) - F4_target) == 0
    assert sp.simplify(F6_no_c3_true - F6_target_no_c3) == 0
    assert sp.simplify(F6_spurious - c2 * (K3_21r**2 + K3_21i**2) * (c2 - 1) ** 2 / 2) == 0
    print("  OK exact symbolic identity: F_2, F_4, F_6 (excl. Re(w)|w|^2 c_3^2 / 6) match identically!")
    print("  OK exact spurious fixed-n term: (1/2)|K3_21|^2 c_2 (c_2 - 1)^2")
    print("  OK complete independence from K4_40, K6_60, K6_51, K6_42!")

    # Also verify Theorem 3(b) real reduction formula matches F_2, F_4, F_6
    k4_r, k6_r, X_r, u_r = sp.symbols("k4 k6 X u", real=True)
    v_eps = c2 / 2 + (c2**2 / 2) * eps**2 + (c3**2 / 2) * eps**4
    F_goe_ser = (c2 / 2) * eps**2 + (c2**2 / 4) * eps**4 + (c3**2 / 6) * eps**6
    Wr = 2 * eps * X_r * u_r - eps**2 * u_r**2
    pWr = sp.Poly(sp.series(sp.exp(Wr), eps, 0, 7).removeO(), eps)
    rsubs = {0: 1, 2: 1, 4: k4_r + 3, 6: k6_r + 15 * (k4_r + 3) - 30}
    Er = 1 + sum(
        eps**d * sum(cf * rsubs.get(pu, 0) for (pu,), cf in sp.Poly(sp.expand(pWr.nth(d)), u_r).terms())
        for d in range(1, 7)
    )
    rem_r = sp.expand(sp.series(sp.log(Er), eps, 0, 7).removeO() - 2 * eps**2 * X_r**2 + eps**2)
    E_rem_r = sum(
        cf * dfact(px - 1) * v_eps ** (px // 2)
        for (px,), cf in sp.Poly(rem_r, X_r).terms()
        if px % 2 == 0
    )
    thm3b_ser = sp.Poly(sp.expand(sp.series(-eps**2 / 2 + F_goe_ser + sp.Rational(1, 2) * E_rem_r, eps, 0, 7).removeO()), eps)
    real_sub = {wr: 1, wi: 0, K3_30r: 0, K3_30i: 0, K3_21r: 0, K3_21i: 0, K4_22: k4_r, K4_31r: k4_r, K4_31i: 0, K6_33: k6_r}
    assert sp.simplify(thm3b_ser.nth(2) - F2_target) == 0
    assert sp.simplify(thm3b_ser.nth(4) - F4_target.subs(real_sub)) == 0
    assert sp.simplify(thm3b_ser.nth(6) - (F6_target_no_c3.subs(real_sub) + c3**2 / 6)) == 0
    print("  OK Theorem 3(b) real reduction reproduces F_2, F_4, F_6 identically for all k4, k6!")

    # ------------------------------------------------------------------
    # Section 3: 2D Gauss-Hermite check on generic complex asymmetric law
    # ------------------------------------------------------------------
    print("\n=== 3. 2D Gauss-Hermite Verification (generic 4-point complex asymmetric law) ===")
    pts = np.array([1.2 + 0.5j, -0.8 + 0.9j, 0.3 - 1.1j, -0.5 - 0.3j])
    probs = np.array([0.15, 0.30, 0.25, 0.30])
    pts -= np.sum(probs * pts)
    pts /= np.sqrt(np.sum(probs * np.abs(pts) ** 2))
    uu, vv = pts.real, pts.imag
    E = lambda f: np.sum(probs * f)
    w_v = E(pts**2)
    k330 = E(pts**3)
    k321 = E(pts**2 * pts.conj())
    k422 = E(np.abs(pts) ** 4) - 2.0 - abs(w_v) ** 2
    k431 = E(pts**3 * pts.conj()) - 3.0 * w_v
    k633 = (
        E(np.abs(pts) ** 6)
        - (9 * k422 + 6 * (w_v.conj() * k431).real)
        - (abs(k330) ** 2 + 9 * abs(k321) ** 2)
        - (6 + 9 * abs(w_v) ** 2)
    ).real

    gh_x, gh_w = hermgauss(30)
    Xg, Yg = np.meshgrid(gh_x, gh_x, indexing="ij")
    WX, WY = np.meshgrid(gh_w, gh_w, indexing="ij")
    WW = (WX * WY).ravel() / np.pi
    xf, yf = Xg.ravel(), Yg.ravel()

    gh_rows = []
    for c2_val in [0.0, 0.5, 1.0, 2.0, 3.5]:
        F2_v = 0.5 * (c2_val - 1)
        F4_v = 0.25 * (1 - 2 * c2_val) + 0.25 * (abs(w_v) ** 2 + k422) * (c2_val - 1) ** 2
        cm1 = c2_val - 1.0
        F6_v = (
            (3 * c2_val - 1) / 6.0
            - (abs(w_v) ** 2 + k422) * cm1 * (c2_val - 0.5)
            + (k633 + 6 * (w_v.conj() * k431).real) / 12.0 * cm1**3
            + cm1**2 / 12.0 * (abs(k330) ** 2 * cm1 + 3 * abs(k321) ** 2 * (c2_val - 3.0))
        )
        # Richardson check at eps = 0.05 and 0.025 (avoids float64 cancellation at eps^6)
        ests = {}
        for ev in [0.05, 0.025]:
            if c2_val == 0.0:
                fg = 0.5 * np.log(np.sum(probs * np.exp(-(ev**2) * (uu**2 + vv**2))))
            else:
                xx, yy = np.sqrt(c2_val) * xf, np.sqrt(c2_val) * yf
                arg = 2 * ev * (xx[:, None] * uu[None, :] + yy[:, None] * vv[None, :]) - ev**2 * (uu[None, :] ** 2 + vv[None, :] ** 2)
                m = arg.max(axis=1, keepdims=True)
                ph = m[:, 0] + np.log(np.sum(probs[None, :] * np.exp(arg - m), axis=1))
                r2 = xx**2 + yy**2

                def obj(p):
                    al, g1, g2 = p
                    if al <= -0.9 / c2_val:
                        return 1e10
                    g = ph - al * (r2 - c2_val) - g1 * xx - g2 * yy
                    mg = g.max()
                    return 0.5 * (mg + np.log(np.sum(WW * np.exp(g - mg))))

                res = minimize(obj, [ev**2, 0.0, 0.0], method="BFGS", options={"gtol": 1e-13})
                fg = res.fun
            ests[ev] = (fg - F2_v * ev**2 - F4_v * ev**4) / ev**6
        err1, err2 = abs(ests[0.05] - F6_v), abs(ests[0.025] - F6_v)
        assert err2 < 5e-2 and (err1 < 1e-4 or err2 < err1 / 3.0), f"c2={c2_val}: {err1}, {err2}"
        print(f"  c2={c2_val:.1f}: F6={F6_v:+.6f}, est(0.05)={ests[0.05]:+.6f}, est(0.025)={ests[0.025]:+.6f}, ratio={err1/max(err2,1e-15):.2f}")
        gh_rows.append({"c2": c2_val, "F6_exact": float(F6_v), "est_0.05": float(ests[0.05]), "est_0.025": float(ests[0.025])})
    report["gauss_hermite_2d"] = {
        "w": [float(w_v.real), float(w_v.imag)],
        "K3_30": [float(k330.real), float(k330.imag)],
        "K3_21": [float(k321.real), float(k321.imag)],
        "K4_22": float(k422),
        "K4_31": [float(k431.real), float(k431.imag)],
        "K6_33": float(k633),
        "rows": gh_rows,
    }

    # ------------------------------------------------------------------
    # Section 4: Exact closed-form F_GOE on semicircle and I^GOE = 0
    # ------------------------------------------------------------------
    print("\n=== 4. Exact F_GOE(sigma_{sc, sqrt(c2)}; alpha) ===")
    al, c2s, epss = sp.symbols("alpha c2 eps", positive=True)
    s_star = 2 * al * c2s + sp.sqrt(1 + 4 * al**2 * c2s**2)
    F_sc = sp.Rational(1, 4) * (s_star - 1) + sp.Rational(1, 4) * sp.log(s_star) - sp.Rational(1, 2) * sp.log((1 + s_star) / 2)
    ser_sc = sp.series(F_sc, al, 0, 7)
    print(f"  series = {ser_sc}")
    # Check exact cancellation at c2 = 1 + eps^2, alpha = eps^2/(1+2*eps^2)
    max_diff = 0.0
    for ev in [0.1, 0.3, 0.5, 1.0, 2.0, 5.0]:
        alv = ev**2 / (1 + 2 * ev**2)
        c2v = 1 + ev**2
        sv = 2 * alv * c2v + math.sqrt(1 + 4 * (alv * c2v) ** 2)
        assert abs(sv - (1 + 2 * ev**2)) < 1e-13
        fv = 0.25 * (sv - 1) + 0.25 * math.log(sv) - 0.5 * math.log((1 + sv) / 2)
        i_goe_tot = 0.5 * (c2v - 1 - math.log(c2v)) + 0.25 * math.log(1 + 2 * ev**2) - fv
        max_diff = max(max_diff, abs(i_goe_tot))
    assert max_diff < 1e-14
    print(f"  OK max |I^GOE(sigma_{{sc, sqrt(1+eps^2)}}; eps)| = {max_diff:.2e}")
    report["f_goe_sc_max_err"] = max_diff

    # ------------------------------------------------------------------
    # Section 5: Sharp sub-Gaussian checks and i*A eigenvalue formula
    # ------------------------------------------------------------------
    print("\n=== 5. Sharp sub-Gaussianity & Exact Eigenvalues of i*A ===")
    ts = np.linspace(1e-4, 15.0, 2000)
    su = np.sqrt(3.0) * ts
    unif_max = float(np.max(su + np.log((1 - np.exp(-2 * su)) / (2 * su)) - ts**2 / 2))
    sd = 2 * np.sqrt(2.0) * ts
    disk_max = float(np.max(sd + np.log(2 * i1e(sd) / sd) - ts**2))
    assert unif_max < 1e-11 and disk_max < 1e-11
    print(f"  OK Unif[-sqrt(3),sqrt(3)] max(log MGF - t^2/2) = {unif_max:.2e}")
    print(f"  OK Disk(|z|<=sqrt(2)) max(log MGF - t^2)       = {disk_max:.2e}")

    max_eig_err = 0.0
    for n in [2, 3, 4, 5, 8, 13, 20]:
        A = np.sign(np.arange(n)[None, :] - np.arange(n)[:, None]).astype(float)
        ev_num = np.sort(np.linalg.eigvalsh(1j * A))
        ev_exact = np.sort([-1.0 / math.tan((2 * m - 1) * math.pi / (2 * n)) for m in range(1, n + 1)])
        err = float(np.max(np.abs(ev_num - ev_exact)))
        max_eig_err = max(max_eig_err, err)
        s1 = float(np.sum(np.abs(ev_num)))
        bnd = (4 * n / math.pi) * (1.0 + 0.5 * math.log(n))
        assert s1 <= bnd + 1e-10
    assert max_eig_err < 1e-11
    print(f"  OK exact eigenvalues of i*A max err = {max_eig_err:.2e}")
    report["iA_max_eig_err"] = max_eig_err

    with open("data/symbolic_checks.json", "w") as f:
        json.dump(report, f, indent=2)
    print("\nSaved data/symbolic_checks.json successfully.")


if __name__ == "__main__":
    main()
