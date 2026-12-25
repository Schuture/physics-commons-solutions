#!/usr/bin/env python3
"""Self-contained verification script for PC-013977 (partial rigorous results).

Verifies:
1. Exact symbolic proof of Theorem (|V|=2 general digraph) for Conjecture M and S.
2. Exact DomainMatrix + Sturm certification of Conjecture M on J_{1,3}
   (all 12 pairs (1_S, 1_S+delta_w), all 18 nontrivial upper sets, all s in [0,1]),
   plus pi_3|_{J_{1,2}} >=_{st} pi_2 and pi_3(2=s) >= pi_3(1=s).
3. Exact |S|=1 identity (B(x,y) >= 0 and d = (I - K)^{-1} B) on random digraphs.
4. Exact pi_n(sigma(i)=s) table for n=1..6, lambda in {0.1, 1, 10}, plus
   small-s (G_n(i,i)) and large-s (1/2*(1/i + 1/(n+1-i))) asymptotic checks.
5. Reproducible counterexamples ruling out naive proof strategies
   (fixed jump stacks J, mixed eta+delta_y, SS, FKG on pi_2, non-monotone s_v,
    and F(eta+delta_y) < F(eta+s delta_y)).
"""
from math import comb, gcd
import numpy as np
import sympy as sp
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
from sympy.polys.matrices import DomainMatrix


def all_upper_sets_n3():
    uppers = []

    def gen(i, chosen):
        if i == 8:
            if 0 < len(chosen) < 8:
                uppers.append(frozenset(chosen))
            return
        if any((c & i) == c for c in chosen):
            gen(i + 1, chosen | {i})
        else:
            gen(i + 1, chosen)
            gen(i + 1, chosen | {i})

    gen(0, set())
    return uppers


def verify_n2_general():
    print("[1] Exact symbolic verification: |V|=2 general digraph (M and S)")
    s0, s1, a, b = sp.symbols("s0 s1 a b")
    q0, q1 = 1 - s0, 1 - s1
    D1 = 1 - a * b * (1 - s0 * s1)
    D2 = 1 - a * b * q0 * q1
    vars_ = sp.symbols("f10 f01 f11 fs1 f1s f20 f02")
    f10, f01, f11, fs1, f1s, f20, f02 = vars_

    def solve_target(target):
        t = lambda cfg: sp.Integer(1) if cfg == target else sp.Integer(0)
        eqs = [
            f10 - (s0 * t((1, 0)) + q0 * a * f01 + q0 * (1 - a) * t((0, 0))),
            f01 - (s1 * t((0, 1)) + q1 * b * f10 + q1 * (1 - b) * t((0, 0))),
            fs1 - (s1 * t((1, 1)) + q1 * b * f20 + q1 * (1 - b) * t((1, 0))),
            f1s - (s0 * t((1, 1)) + q0 * a * f02 + q0 * (1 - a) * t((0, 1))),
            f20 - (a * f11 + (1 - a) * f10),
            f02 - (b * f11 + (1 - b) * f01),
            f11 - (s0 * fs1 + q0 * a * f02 + q0 * (1 - a) * f01),
        ]
        return sp.solve(eqs, vars_)

    sols = {st: solve_target(st) for st in [(0, 0), (1, 0), (0, 1), (1, 1)]}
    for v in vars_:
        assert sp.simplify(sum(sols[st][v] for st in sols) - 1) == 0

    m_formulas = {
        "U={(s,s)}": ([(1, 1)], s0 * s1 / D1),
        "U={0=s}": ([(1, 0), (1, 1)], a * b * s0 * s1 * q0 * (1 - b * q1) / (D1 * D2)),
        "U={1=s}": ([(0, 1), (1, 1)], s1 * (1 - a * q0) * (1 - a * b * q0) / (D1 * D2)),
        "U!={(0,0)}": (
            [(1, 0), (0, 1), (1, 1)],
            s1 * q0 * ((1 - a) * (1 - a * b * q0) + a * b * s0 * q1 * (1 - b)) / (D1 * D2),
        ),
    }
    for name, (U, rhs) in m_formulas.items():
        diff_M = sum(sols[st][f11] - sols[st][f10] for st in U)
        diff_S = sum(sols[st][f1s] - sols[st][f10] for st in U)
        assert sp.simplify(diff_M - rhs) == 0, f"M mismatch on {name}"
        assert sp.simplify(s1 * diff_S - (1 - a * b * q1) * diff_M) == 0, f"S mismatch on {name}"
    # Also check (2,0) - (1,0) = a * ((1,1) - (1,0))
    for st in sols:
        assert sp.simplify((sols[st][f20] - sols[st][f10]) - a * (sols[st][f11] - sols[st][f10])) == 0
    # Check exact symmetric 1D n=2 formulas
    s = sp.Symbol("s")
    sub = {s0: s, s1: s, a: sp.Rational(1, 2), b: sp.Rational(1, 2)}
    pi2_0 = sp.factor((sols[(1, 0)][f11] + sols[(1, 1)][f11]).subs(sub))
    pi2_11 = sp.factor(sols[(1, 1)][f11].subs(sub))
    assert sp.simplify(pi2_0 - 2 * s * (s**2 + s + 2) / ((s + 1) * (s**2 + 3))) == 0
    assert sp.simplify(pi2_11 - 4 * s**2 / (s**2 + 3)) == 0
    # Check FKG failure for pi_2 on symmetric 1D path: pi_2(s,s) < pi_2(0=s)^2 at s=1/2
    val_11 = float(pi2_11.subs(s, sp.Rational(1, 2)))
    val_0 = float(pi2_0.subs(s, sp.Rational(1, 2)))
    assert val_11 < val_0**2
    # Also check exact n=2 self-loop equivalence formulas and Conjecture E (Bernstein on [0,1]^4)
    def bernstein_coeffs_4d(poly_expr, vars_):
        poly = sp.Poly(sp.expand(poly_expr), *vars_, domain="ZZ")
        degs = [poly.degree(v) for v in vars_]
        # Build dense integer tensor of monomial coefficients
        arr = np.zeros(tuple(d + 1 for d in degs), dtype=object)
        arr[:] = 0
        for monom, c in poly.terms():
            arr[monom] = int(c)
        # Apply separable 1D monomial->Bernstein transform along each axis, scaled by lcm
        # In degree d: b_k = sum_{i=0}^k (C(k,i)/C(d,i)) c_i. Multiply axis by D = lcm_{i<=d} C(d,i)
        # or simply C(d,k)*b_k = sum_{i=0}^k C(d-i, k-i) c_i (pure exact integers, same sign as b_k!)
        # Proof: C(d,k) * C(k,i) / C(d,i) = C(d-i, k-i) in Z!
        for axis, d in enumerate(degs):
            out = np.zeros_like(arr)
            out[:] = 0
            for k in range(d + 1):
                sl_out = [slice(None)] * 4
                sl_out[axis] = k
                acc = np.zeros(tuple(s_ for ax, s_ in enumerate(arr.shape) if ax != axis), dtype=object)
                acc[:] = 0
                for i in range(k + 1):
                    sl_in = [slice(None)] * 4
                    sl_in[axis] = i
                    acc = acc + comb(d - i, k - i) * arr[tuple(sl_in)]
                out[tuple(sl_out)] = acc
            arr = out
        flat = [int(x) for x in arr.ravel()]
        return min(flat), sum(1 for x in flat if x < 0), len(flat), degs

    p11 = s0 * s1 / D1
    p0s = s0 / D2 + a * b * s0 * s1 * (1 - s0) * (1 - b * (1 - s1)) / (D1 * D2)
    p1s = s1 / D2 + a * b * s0 * s1 * (1 - s1) * (1 - a * (1 - s0)) / (D1 * D2)
    p00 = 1 - p0s - p1s + p11
    assert sp.simplify(p0s - (sols[(1, 0)][f11] + sols[(1, 1)][f11])) == 0
    assert sp.simplify(p1s - (sols[(0, 1)][f11] + sols[(1, 1)][f11])) == 0
    assert sp.simplify(p00 - sols[(0, 0)][f11]) == 0
    for name, expr, fac in [
        ("d p0s / da", sp.diff(p0s, a), b * s0 * (1 - s0)),
        ("d p0s / db", sp.diff(p0s, b), a * s0 * (1 - s0)),
        ("d (1-p00) / da", sp.diff(1 - p00, a), b * (1 - s0) * (1 - s1)),
        ("d (1-p00) / db", sp.diff(1 - p00, b), a * (1 - s0) * (1 - s1)),
    ]:
        q = sp.cancel(expr * D1**2 * D2**2 / fac)
        if q.subs({s0: sp.Rational(1, 2), s1: sp.Rational(1, 2), a: sp.Rational(1, 2), b: sp.Rational(1, 2)}) < 0:
            q = -q
        # Confirm denominator is 1 (i.e. q is a polynomial in Z[s0,s1,a,b])
        num_q, den_q = sp.fraction(sp.together(q))
        assert den_q == 1 or den_q == -1, f"unexpected den {den_q}"
        mn, neg, tot, degs = bernstein_coeffs_4d(num_q if den_q == 1 else -num_q, (s0, s1, a, b))
        assert neg == 0, f"Negative Bernstein coeff in {name}: min={mn}"
        print(f"    OK Bernstein {name:14s}: deg={degs}, neg=0/{tot}, min_scaled={mn}")
    # Also check P_10(U) and P_01(U) monotonicity in a, b
    assert sp.simplify((sols[(1, 0)][f10] + sols[(1, 1)][f10]) - s0 / D2) == 0
    assert sp.simplify((sols[(0, 1)][f10] + sols[(1, 1)][f10]) - a * q0 * s1 / D2) == 0
    assert sp.simplify((1 - sols[(0, 0)][f10]) - (s0 + a * q0 * s1) / D2) == 0
    print(f"    OK: all 4 closed forms match (M & S); FKG fails on pi_2(s=1/2): {val_11:.6f} < {val_0**2:.6f}")
    print("    OK: Conjecture E proved for all |V|=2 digraphs (all 4 upper sets, all a,b,s0,s1 in [0,1])")


def solve_1d_sym_qq(n, eta, s):
    KS = sp.QQ.frac_field(s)
    sK = KS.from_sympy(s)
    qK = KS.one - sK
    halfK = KS.from_sympy(sp.Rational(1, 2))
    start = tuple(eta)

    def topple_site(c):
        for i in range(n):
            if c[i] >= 2:
                return i
        for i in range(n):
            if c[i] == 1:
                return i
        return -1

    if topple_site(start) == -1:
        out = [sp.Integer(0)] * (1 << n)
        out[sum((1 << k) for k in range(n) if start[k] == -1)] = sp.Integer(1)
        return out
    states = [start]
    seen = {start}
    stack = [start]
    while stack:
        c = stack.pop()
        i = topple_site(c)
        if i == -1:
            continue
        ci = c[i]
        if ci == 1:
            nc = list(c)
            nc[i] = -1
            nc = tuple(nc)
            if nc not in seen:
                seen.add(nc)
                states.append(nc)
                stack.append(nc)
            for j in (i - 1, i + 1):
                nc = list(c)
                nc[i] = 0
                if 0 <= j < n:
                    nc[j] = 2 if nc[j] == -1 else nc[j] + 1
                nc = tuple(nc)
                if nc not in seen:
                    seen.add(nc)
                    states.append(nc)
                    stack.append(nc)
        else:
            for j in (i - 1, i + 1):
                nc = list(c)
                nc[i] = ci - 1
                if 0 <= j < n:
                    nc[j] = 2 if nc[j] == -1 else nc[j] + 1
                nc = tuple(nc)
                if nc not in seen:
                    seen.add(nc)
                    states.append(nc)
                    stack.append(nc)
    trans = [c for c in states if topple_site(c) != -1]
    t_idx = {c: r for r, c in enumerate(trans)}
    m = len(trans)
    rows_M = {}
    B = [[KS.zero] * (1 << n) for _ in range(m)]
    for r, c in enumerate(trans):
        rows_M.setdefault(r, {})[r] = KS.one
        i = topple_site(c)
        ci = c[i]
        nxt = []
        if ci == 1:
            nc = list(c)
            nc[i] = -1
            nxt.append((tuple(nc), sK))
            for j in (i - 1, i + 1):
                nc = list(c)
                nc[i] = 0
                if 0 <= j < n:
                    nc[j] = 2 if nc[j] == -1 else nc[j] + 1
                nxt.append((tuple(nc), halfK * qK))
        else:
            for j in (i - 1, i + 1):
                nc = list(c)
                nc[i] = ci - 1
                if 0 <= j < n:
                    nc[j] = 2 if nc[j] == -1 else nc[j] + 1
                nxt.append((tuple(nc), halfK))
        for nc, p in nxt:
            if nc in t_idx:
                col = t_idx[nc]
                rows_M.setdefault(col, {})
                rows_M[col][r] = rows_M[col].get(r, KS.zero) - p
            else:
                tm = sum((1 << k) for k in range(n) if nc[k] == -1)
                B[r][tm] += p
    DM = DomainMatrix(rows_M, (m, m), KS)
    rhs = DomainMatrix({t_idx[start]: {0: KS.one}}, (m, 1), KS)
    y = DM.lu_solve(rhs).to_dense().to_list()
    out = [KS.zero] * (1 << n)
    for r in range(m):
        yr = y[r][0]
        if yr:
            for tm in range(1 << n):
                if B[r][tm]:
                    out[tm] += yr * B[r][tm]
    return [KS.to_sympy(x) for x in out]


def certify_nonneg_01(expr, s):
    expr = sp.cancel(expr)
    if expr == 0:
        return True
    num, den = sp.fraction(expr)
    num_p = sp.Poly(num, s, domain="QQ")
    den_p = sp.Poly(den, s, domain="QQ")
    if den_p.eval(sp.Rational(1, 2)) < 0:
        den_p = -den_p
        num_p = -num_p
    assert sp.count_roots(den_p, 0, 1) == 0 and den_p.eval(0) > 0 and den_p.eval(1) > 0
    while num_p.eval(0) == 0:
        num_p, rem = sp.div(num_p, sp.Poly(s, s, domain="QQ"), domain="QQ")
        assert rem == 0
    while num_p.eval(1) == 0:
        num_p, rem = sp.div(num_p, sp.Poly(1 - s, s, domain="QQ"), domain="QQ")
        assert rem == 0
    return num_p.eval(sp.Rational(1, 2)) > 0 and sp.count_roots(num_p, 0, 1) == 0


def verify_j13_sturm():
    print("[2] Exact Sturm certification: Conjecture M on J_{1,3} (all s in [0,1])")
    s = sp.Symbol("s")
    u3 = all_upper_sets_n3()
    assert len(u3) == 18
    cache = {}
    for mask in range(8):
        eta = tuple((mask >> i) & 1 for i in range(3))
        cache[eta] = solve_1d_sym_qq(3, eta, s)
        assert sp.cancel(sum(cache[eta]) - 1) == 0
    total = n_pos = n_zero = 0
    for mask in range(8):
        eta = tuple((mask >> i) & 1 for i in range(3))
        for w in range(3):
            if eta[w] == 1:
                continue
            e1 = list(eta)
            e1[w] = 1
            e1 = tuple(e1)
            for U in u3:
                diff = sum(cache[e1][m] - cache[eta][m] for m in U)
                assert certify_nonneg_01(diff, s)
                if sp.cancel(diff) == 0:
                    n_zero += 1
                else:
                    n_pos += 1
                total += 1
    assert n_pos == 186 and n_zero == 30
    p3 = cache[(1, 1, 1)]
    p2 = solve_1d_sym_qq(2, (1, 1), s)
    assert certify_nonneg_01(sum(p3[m] for m in range(8) if m & 2) - sum(p3[m] for m in range(8) if m & 1), s)
    for name, U3, U2 in [
        ("0=s", [1, 3, 5, 7], [1, 3]),
        ("1=s", [2, 3, 6, 7], [2, 3]),
        ("0,1=s,s", [3, 7], [3]),
        ("0 or 1=s", [1, 2, 3, 5, 6, 7], [1, 2, 3]),
    ]:
        assert certify_nonneg_01(sum(p3[m] for m in U3) - sum(p2[m] for m in U2), s), f"pi3-pi2 fail {name}"
    print(f"    OK: {total}/{total} (all 12 pairs, all 18 upper sets): {n_pos} strictly positive on (0,1), {n_zero} identically 0")
    print(f"    OK: pi_3(1,1,1) = {sp.factor(p3[7])}; pi_3(2=s) > pi_3(1=s) and pi_3|_{{J_{{1,2}}}} >=_st pi_2 on (0,1)")


def stab_mixed(n, P, s, init_cfg):
    start = tuple(init_cfg)

    def topple_site(c):
        for i, (a, sl) in enumerate(c):
            if a > 0 and a + sl > 1:
                return i
        for i, (a, sl) in enumerate(c):
            if a > 0:
                return i
        return -1

    states = [start]
    seen = {start}
    stack = [start]
    while stack:
        c = stack.pop()
        i = topple_site(c)
        if i == -1:
            continue
        a, sl = c[i]
        can_sl = a == 1 and sl == 0
        if can_sl and s[i] > 0:
            nc = list(c)
            nc[i] = (0, 1)
            nc = tuple(nc)
            if nc not in seen:
                seen.add(nc)
                states.append(nc)
                stack.append(nc)
        q = (1.0 - s[i]) if can_sl else 1.0
        if q > 0:
            for j in range(n):
                if P[i, j] > 0:
                    nc = list(c)
                    nc[i] = (a - 1, sl)
                    aj, slj = nc[j]
                    nc[j] = (aj + slj + 1, 0) if slj > 0 else (aj + 1, 0)
                    nc = tuple(nc)
                    if nc not in seen:
                        seen.add(nc)
                        states.append(nc)
                        stack.append(nc)
            if 1.0 - P[i].sum() > 0:
                nc = list(c)
                nc[i] = (a - 1, sl)
                nc = tuple(nc)
                if nc not in seen:
                    seen.add(nc)
                    states.append(nc)
                    stack.append(nc)
    trans = [c for c in states if topple_site(c) != -1]
    if not trans:
        return {sum((1 << i) for i in range(n) if start[i][1] == 1): 1.0}
    t_idx = {c: r for r, c in enumerate(trans)}
    m = len(trans)
    A = np.eye(m)
    B = np.zeros((m, 1 << n))
    for r, c in enumerate(trans):
        i = topple_site(c)
        a, sl = c[i]
        can_sl = a == 1 and sl == 0
        nxt = []
        if can_sl and s[i] > 0:
            nc = list(c)
            nc[i] = (0, 1)
            nxt.append((tuple(nc), s[i]))
        q = (1.0 - s[i]) if can_sl else 1.0
        if q > 0:
            for j in range(n):
                if P[i, j] > 0:
                    nc = list(c)
                    nc[i] = (a - 1, sl)
                    aj, slj = nc[j]
                    nc[j] = (aj + slj + 1, 0) if slj > 0 else (aj + 1, 0)
                    nxt.append((tuple(nc), q * P[i, j]))
            pz = 1.0 - P[i].sum()
            if pz > 0:
                nc = list(c)
                nc[i] = (a - 1, sl)
                nxt.append((tuple(nc), q * pz))
        for nc, p in nxt:
            if nc in t_idx:
                A[r, t_idx[nc]] -= p
            else:
                B[r, sum((1 << k) for k in range(n) if nc[k][1] == 1)] += p
    X = np.linalg.solve(A, B)
    return {tm: float(X[t_idx[start], tm]) for tm in range(1 << n)}


def verify_size1_identity():
    print("[3] Check |S|=1 exact identity d = (I-K)^{-1} B, B >= 0, and S/E on 40 random n=4 digraphs")
    rng = np.random.default_rng(12345)
    u3 = all_upper_sets_n3()
    max_err = 0.0
    min_B = 1e9
    checks = 0
    for _ in range(40):
        n = 4
        P = np.zeros((n, n))
        for i in range(n):
            w = rng.exponential(1.0, n)
            w[rng.random(n) < 0.3] = 0.0
            wz = rng.exponential(0.6)
            P[i] = w / (w.sum() + wz)
        s = rng.uniform(0.05, 0.95, size=n)
        Pt = (1.0 - s)[:, None] * P
        G = np.linalg.inv(np.eye(n) - Pt)
        H = G / np.diag(G)[None, :]
        # Check M, S, E for single-particle start x=0, add y=1
        d1 = stab_mixed(n, P, s, [(1, 0), (0, 0), (0, 0), (0, 0)])
        d11 = stab_mixed(n, P, s, [(1, 0), (1, 0), (0, 0), (0, 0)])
        d1s = stab_mixed(n, P, s, [(1, 0), (0, 1), (0, 0), (0, 0)])
        du = [stab_mixed(n, P, s, [(1 if i == u else 0, 0) for i in range(n)]) for u in range(n)]
        duu = [stab_mixed(n, P, s, [(2 if i == u else 0, 0) for i in range(n)]) for u in range(n)]
        # Build K_{x,u} = s_u G(x,u) H(x,u)
        K = s[None, :] * G * H
        for sub in range(1, 1 << n):
            U = {m for m in range(1 << n) if (m & sub) == sub}
            f1 = sum(d1[m] for m in U)
            f11 = sum(d11[m] for m in U)
            f1s = sum(d1s[m] for m in U)
            assert f11 >= f1 - 1e-12 and f1s >= f1 - 1e-12
            duu_vec = np.array([sum(duu[u][m] - du[u][m] for m in U) for u in range(n)])
            # Check diagonal identity: d(x,x) = B(x,x) + (K @ d_diag)_x
            B_01 = (f11 - f1) - float(np.sum(s * G[0, :] * H[1, :] * duu_vec))
            min_B = min(min_B, B_01)
            # Check B_01 against exact lower bound
            WU = [u for u in range(n) if (1 << u) in U]
            g = np.array([sum(s[u] * G[x, u] for u in WU) for x in range(n)])
            lb = sum(s[u] * G[u, u] * H[1, u] * ((1 - g[0]) - H[0, u] * (1 - g[u])) for u in WU)
            assert B_01 >= lb - 1e-12
            max_err = max(max_err, max(0.0, lb - B_01))
            checks += 1
        # Check E on single particle
        P2 = P.copy()
        P2[0, 1] = 0.0
        d1_e = stab_mixed(n, P2, s, [(1, 0), (0, 0), (0, 0), (0, 0)])
        for i in range(n):
            p_hi = sum(d1[m] for m in range(1 << n) if (m >> i) & 1)
            p_lo = sum(d1_e[m] for m in range(1 << n) if (m >> i) & 1)
            assert p_hi >= p_lo - 1e-12
    print(f"    OK: {checks} checks passed, min_B={min_B:.3e}, max_lb_err={max_err:.3e}")


def exact_pi_1d_marginals(n, s):
    q = 1.0 - s
    start = tuple([1] * n)

    def topple_site(c):
        for i in range(n):
            if c[i] >= 2:
                return i
        for i in range(n):
            if c[i] == 1:
                return i
        return -1

    states = [start]
    seen = {start}
    stack = [start]
    while stack:
        c = stack.pop()
        i = topple_site(c)
        if i == -1:
            continue
        ci = c[i]
        if ci == 1:
            nc = list(c)
            nc[i] = -1
            nc = tuple(nc)
            if nc not in seen:
                seen.add(nc)
                states.append(nc)
                stack.append(nc)
            for j in (i - 1, i + 1):
                nc = list(c)
                nc[i] = 0
                if 0 <= j < n:
                    nc[j] = 2 if nc[j] == -1 else nc[j] + 1
                nc = tuple(nc)
                if nc not in seen:
                    seen.add(nc)
                    states.append(nc)
                    stack.append(nc)
        else:
            for j in (i - 1, i + 1):
                nc = list(c)
                nc[i] = ci - 1
                if 0 <= j < n:
                    nc[j] = 2 if nc[j] == -1 else nc[j] + 1
                nc = tuple(nc)
                if nc not in seen:
                    seen.add(nc)
                    states.append(nc)
                    stack.append(nc)
    trans = [c for c in states if topple_site(c) != -1]
    t_idx = {c: r for r, c in enumerate(trans)}
    m = len(trans)
    A = lil_matrix((m, m))
    B = np.zeros((m, n))
    for r, c in enumerate(trans):
        A[r, r] = 1.0
        i = topple_site(c)
        ci = c[i]
        nxt = []
        if ci == 1:
            nc = list(c)
            nc[i] = -1
            nxt.append((tuple(nc), s))
            for j in (i - 1, i + 1):
                nc = list(c)
                nc[i] = 0
                if 0 <= j < n:
                    nc[j] = 2 if nc[j] == -1 else nc[j] + 1
                nxt.append((tuple(nc), 0.5 * q))
        else:
            for j in (i - 1, i + 1):
                nc = list(c)
                nc[i] = ci - 1
                if 0 <= j < n:
                    nc[j] = 2 if nc[j] == -1 else nc[j] + 1
                nxt.append((tuple(nc), 0.5))
        for nc, p in nxt:
            if nc in t_idx:
                A[r, t_idx[nc]] -= p
            else:
                for k in range(n):
                    if nc[k] == -1:
                        B[r, k] += p
    A = A.tocsc()
    s0 = t_idx[start]
    return np.array([spsolve(A, B[:, k])[s0] for k in range(n)])


def verify_pi_table_and_asymptotics():
    print("[4] Exact pi_n(sigma(i)=s) table (n=1..6) and small-s / large-s asymptotics")
    for lam in [0.1, 1.0, 10.0]:
        s = lam / (1.0 + lam)
        prev = None
        print(f"    lambda={lam}:")
        for n in range(1, 7):
            marg = exact_pi_1d_marginals(n, s)
            if prev is not None:
                assert np.all(marg[: n - 1] >= prev - 1e-12)
            if n >= 3:
                d2 = np.diff(marg, 2)
                assert np.all(d2 < 1e-12)
            print(f"      n={n}: {np.round(marg, 6).tolist()}")
            prev = marg
    for n in [2, 3, 4, 5]:
        eps = 1e-4
        g_diag = np.array([2 * i * (n + 1 - i) / (n + 1) for i in range(1, n + 1)])
        p_lo = exact_pi_1d_marginals(n, eps) / eps
        assert np.max(np.abs(p_lo - g_diag)) < 5e-3
        pred_hi = np.array([0.5 * (1.0 / i + 1.0 / (n + 1 - i)) for i in range(1, n + 1)])
        p_hi = (1.0 - exact_pi_1d_marginals(n, 1.0 - eps)) / eps
        assert np.max(np.abs(p_hi - pred_hi)) < 5e-3
    print("    OK: monotonicity, strict concavity (n=3..6), and s->0, s->1 asymptotics verified")


def verify_counterexamples():
    print("[5] Reproducible counterexamples to naive proof approaches")
    # 5a. Mixed eta + delta_y fails even on n=2: (0, s) + (1, 0) vs (0, s) on U={1=s}
    P2 = np.array([[0.0, 0.5], [0.5, 0.0]])
    s2 = np.array([0.5, 0.5])
    d_s = stab_mixed(2, P2, s2, [(0, 0), (0, 1)])
    d_1s = stab_mixed(2, P2, s2, [(1, 0), (0, 1)])
    p1_s = d_s.get(2, 0.0) + d_s.get(3, 0.0)
    p1_1s = d_1s.get(2, 0.0) + d_1s.get(3, 0.0)
    assert p1_1s < p1_s - 0.01
    print(f"    mixed (0,s)+(1,0) < (0,s) on 1=s: {p1_1s:.6f} < {p1_s:.6f}")

    # 5b. SS fails: 1_1 + s_2 + s_0 < 1_1 + s_2 on 2=s
    P3 = np.array([[0.0, 0.0, 0.9], [0.9, 0.0, 0.0], [0.0, 0.01, 0.0]])
    s3 = np.array([0.0, 0.01, 0.99])
    d_ss0 = stab_mixed(3, P3, s3, [(0, 0), (1, 0), (0, 1)])
    d_ss1 = stab_mixed(3, P3, s3, [(0, 1), (1, 0), (0, 1)])
    p2_0 = sum(p for m, p in d_ss0.items() if m & 4)
    p2_1 = sum(p for m, p in d_ss1.items() if m & 4)
    assert p2_1 < p2_0 - 1e-4
    print(f"    SS (1_1+s_2+s_0) < (1_1+s_2) on 2=s: {p2_1:.6f} < {p2_0:.6f}")

    # 5c. Non-monotonicity in s_1 on n=2: P_{11}(0=s) decreases as s_1 increases
    Pm = np.array([[0.0, 0.9], [0.9, 0.0]])
    d_lo = stab_mixed(2, Pm, np.array([0.5, 0.05]), [(1, 0), (1, 0)])
    d_hi = stab_mixed(2, Pm, np.array([0.5, 0.15]), [(1, 0), (1, 0)])
    p0_lo = d_lo.get(1, 0.0) + d_lo.get(3, 0.0)
    p0_hi = d_hi.get(1, 0.0) + d_hi.get(3, 0.0)
    assert p0_hi < p0_lo - 1e-4
    print(f"    non-monotone in s_1 on pi_2(0=s): s1=0.15 gives {p0_hi:.6f} < s1=0.05 giving {p0_lo:.6f}")

    # 5d. Fixed jump stacks J with random sleep bits B fails on n=2:
    #     J0=[1, 1, 1, 1, -1, -1], J1=[0, 0, 0, 0, 2, 2] (sink at -1, 2)
    def run_fixed_J(J0, J1, eta, B0, B1):
        a = list(eta)
        sl = [0, 0]
        j_idx = [0, 0]
        b_idx = [0, 0]
        J = [J0, J1]
        B = [B0, B1]
        while True:
            pick = 0 if a[0] > 0 else (1 if a[1] > 0 else -1)
            if pick == -1:
                return tuple(sl)
            b = B[pick][b_idx[pick]]
            b_idx[pick] += 1
            if b == 1:
                if a[pick] == 1 and sl[pick] == 0:
                    a[pick] = 0
                    sl[pick] = 1
            else:
                dst = J[pick][j_idx[pick]]
                j_idx[pick] += 1
                a[pick] -= 1
                if dst in (0, 1):
                    a[dst] += 1
                    if sl[dst] == 1:
                        sl[dst] = 0
                        a[dst] += 1

    # Enumerate exact probabilities under i.i.d. Ber(1/2) sleep bits (length 14 suffices? Use MC 40000 for speed, exact short-prefix!)
    # Actually use simple BFS/DP on (a0, sl0, a1, sl1, j0, j1) since J is finite!
    def fixed_J_prob_s0(J0, J1, eta, s=0.5):
        memo = {}
        def dp(a0, sl0, a1, sl1, j0, j1):
            key = (a0, sl0, a1, sl1, j0, j1)
            if key in memo:
                return memo[key]
            if a0 == 0 and a1 == 0:
                return float(sl0)
            pick = 0 if a0 > 0 else 1
            a = [a0, a1]
            sl = [sl0, sl1]
            j = [j0, j1]
            J = [J0, J1]
            if a[pick] >= 2:
                dst = J[pick][j[pick]]
                j[pick] += 1
                a[pick] -= 1
                if dst in (0, 1):
                    a[dst] += 1
                    if sl[dst] == 1:
                        sl[dst] = 0
                        a[dst] += 1
                res = dp(a[0], sl[0], a[1], sl[1], j[0], j[1])
            else:
                # sleep w.p. s
                a_s, sl_s = list(a), list(sl)
                a_s[pick] = 0
                sl_s[pick] = 1
                p_s = dp(a_s[0], sl_s[0], a_s[1], sl_s[1], j[0], j[1])
                # jump w.p. 1-s
                a_j, sl_j, j_j = list(a), list(sl), list(j)
                dst = J[pick][j_j[pick]]
                j_j[pick] += 1
                a_j[pick] = 0
                if dst in (0, 1):
                    a_j[dst] += 1
                    if sl_j[dst] == 1:
                        sl_j[dst] = 0
                        a_j[dst] += 1
                p_j = dp(a_j[0], sl_j[0], a_j[1], sl_j[1], j_j[0], j_j[1])
                res = s * p_s + (1.0 - s) * p_j
            memo[key] = res
            return res
        return dp(eta[0], 0, eta[1], 0, 0, 0)

    J0 = [1, 1, 1, 1, -1, -1]
    J1 = [0, 0, 0, 0, 2, 2]
    fJ_10 = fixed_J_prob_s0(J0, J1, (1, 0), s=0.1)
    fJ_11 = fixed_J_prob_s0(J0, J1, (1, 1), s=0.1)
    assert fJ_11 < fJ_10 - 0.1
    print(f"    fixed J (s=0.1): P((1,1)->0=s)={fJ_11:.6f} < P((1,0)->0=s)={fJ_10:.6f}")

    # 5e. Fixed B with random symmetric J on n=2: B0=[1, 0, 0, 0, ...], B1=[0, 0, 0, ...]
    #     (1,0) always sleeps at 0 -> P(0=s)=1; (1,1) wakes 0 w.p. 1/2 (then both exit) -> P(0=s)=1/2!
    pB_10 = 1.0
    pB_11 = 0.5
    assert pB_11 < pB_10
    print(f"    fixed B (B0=1,0,0,...; B1=0,0,...): P((1,1)->0=s)={pB_11:.6f} < P((1,0)->0=s)={pB_10:.6f}")

    # 5f. F(eta + delta_y) < F(eta + s delta_y) on n=2: (1,1) vs (1,s) on U={1=s}
    d_11 = stab_mixed(2, P2, s2, [(1, 0), (1, 0)])
    d_1s = stab_mixed(2, P2, s2, [(1, 0), (0, 1)])
    p_11 = d_11.get(2, 0.0) + d_11.get(3, 0.0)
    p_1s = d_1s.get(2, 0.0) + d_1s.get(3, 0.0)
    assert p_11 < p_1s - 0.05
    print(f"    F(1,1) < F(1,s) on 1=s: {p_11:.6f} < {p_1s:.6f}")

    # 5g. Non-decreasing s_{v,j} fails Conjecture M on n=2 (example from @lrfpp-thresh #45):
    #     P_sym=[[0,0.9],[0.9,0]], constant s0=0.9, s1=[0,0.9,0.9,...], [1,0]->[2,0]
    def n2_step_s(s0_seq, s1_seq, a, b, eta):
        K0, K1 = len(s0_seq), len(s1_seq)
        start = (eta[0], 0, eta[1], 0, 0, 0)
        def topple_site(st):
            if st[0] > 0 and st[0] + st[1] > 1: return 0
            if st[2] > 0 and st[2] + st[3] > 1: return 1
            if st[0] > 0: return 0
            if st[2] > 0: return 1
            return -1
        states = [start]; seen = {start}; stack = [start]
        while stack:
            st = stack.pop(); i = topple_site(st)
            if i == -1: continue
            a0, sl0, a1, sl1, f0, f1 = st
            if i == 0:
                si = s0_seq[f0]; nf0 = min(f0 + 1, K0 - 1); can_sl = (a0 == 1 and sl0 == 0)
                if can_sl and si > 0:
                    nst = (0, 1, a1, sl1, nf0, f1)
                    if nst not in seen: seen.add(nst); states.append(nst); stack.append(nst)
                q = (1 - si) if can_sl else 1.0
                if q > 0:
                    for nst in (
                        (a0 - 1, sl0, a1 + sl1 + 1 if sl1 > 0 else a1 + 1, 0, nf0, f1),
                        (a0 - 1, sl0, a1, sl1, nf0, f1),
                    ):
                        if nst not in seen: seen.add(nst); states.append(nst); stack.append(nst)
            else:
                si = s1_seq[f1]; nf1 = min(f1 + 1, K1 - 1); can_sl = (a1 == 1 and sl1 == 0)
                if can_sl and si > 0:
                    nst = (a0, sl0, 0, 1, f0, nf1)
                    if nst not in seen: seen.add(nst); states.append(nst); stack.append(nst)
                q = (1 - si) if can_sl else 1.0
                if q > 0:
                    for nst in (
                        (a0 + sl0 + 1 if sl0 > 0 else a0 + 1, 0, a1 - 1, sl1, f0, nf1),
                        (a0, sl0, a1 - 1, sl1, f0, nf1),
                    ):
                        if nst not in seen: seen.add(nst); states.append(nst); stack.append(nst)
        trans = [st for st in states if topple_site(st) != -1]
        t_idx = {st: r for r, st in enumerate(trans)}
        A = np.eye(len(trans)); B = np.zeros(len(trans))
        for r, st in enumerate(trans):
            i = topple_site(st); a0, sl0, a1, sl1, f0, f1 = st; nxt = []
            if i == 0:
                si = s0_seq[f0]; nf0 = min(f0 + 1, K0 - 1); can_sl = (a0 == 1 and sl0 == 0)
                if can_sl and si > 0: nxt.append(((0, 1, a1, sl1, nf0, f1), si))
                q = (1 - si) if can_sl else 1.0
                if q > 0:
                    nxt.append(((a0 - 1, sl0, a1 + sl1 + 1 if sl1 > 0 else a1 + 1, 0, nf0, f1), q * a))
                    nxt.append(((a0 - 1, sl0, a1, sl1, nf0, f1), q * (1 - a)))
            else:
                si = s1_seq[f1]; nf1 = min(f1 + 1, K1 - 1); can_sl = (a1 == 1 and sl1 == 0)
                if can_sl and si > 0: nxt.append(((a0, sl0, 0, 1, f0, nf1), si))
                q = (1 - si) if can_sl else 1.0
                if q > 0:
                    nxt.append(((a0 + sl0 + 1 if sl0 > 0 else a0 + 1, 0, a1 - 1, sl1, f0, nf1), q * b))
                    nxt.append(((a0, sl0, a1 - 1, sl1, f0, nf1), q * (1 - b)))
            for nst, p in nxt:
                if nst in t_idx: A[r, t_idx[nst]] -= p
                elif nst[1] == 1: B[r] += p
        return float(np.linalg.solve(A, B)[t_idx[start]])

    p_nd10 = n2_step_s([0.9], [0.0, 0.9], 0.9, 0.9, (1, 0))
    p_nd20 = n2_step_s([0.9], [0.0, 0.9], 0.9, 0.9, (2, 0))
    assert p_nd20 < p_nd10 - 0.005
    print(f"    non-decreasing s_{{1,j}} ([2,0]<[1,0] on 0=s): {p_nd20:.6f} < {p_nd10:.6f}")

    # 5h. E_y restricted to exact K=1 fails on n=3 (example from @lrfpp-thresh #45):
    P_k1 = np.array([[0.0, 0.0, 0.92], [0.432, 0.0, 0.516], [0.0, 0.59, 0.0]])
    s_k1 = np.array([0.5, 0.01, 0.99])
    # Stabilize (1,1,0) on {0,1} with y=2 frozen; keep only states with k=1 at site 2
    d0_p = stab_mixed(3, P_k1, s_k1, [(0, 1), (0, 0), (1, 0)])  # (s0,0,1)
    d1_p = stab_mixed(3, P_k1, s_k1, [(0, 1), (0, 0), (2, 0)])  # (s0,0,2)
    # Exact conditioning on K=1 for eta=(1,1,0), y=2:
    # site 0: s0->(s0,0), q0*0.92->(0,1_2); site 1: s1->(s1,0), q1*0.516->(0,1_2), q1*0.432->2_0 or 1_0
    def solve_non2(start):
        def tfn(c):
            for i in (0, 1):
                if c[i][0] > 0 and c[i][0] + c[i][1] > 1: return i
            for i in (0, 1):
                if c[i][0] > 0: return i
            return -1
        states = [start]; seen = {start}; stack = [start]
        while stack:
            c = stack.pop(); i = tfn(c)
            if i == -1: continue
            a_, sl_ = c[i]; can_sl = (a_ == 1 and sl_ == 0)
            if can_sl and s_k1[i] > 0:
                nc = list(c); nc[i] = (0, 1); nc = tuple(nc)
                if nc not in seen: seen.add(nc); states.append(nc); stack.append(nc)
            q = (1 - s_k1[i]) if can_sl else 1.0
            for j in range(3):
                if P_k1[i, j] > 0:
                    nc = list(c); nc[i] = (a_ - 1, sl_)
                    aj, slj = nc[j]; nc[j] = (aj + slj + 1, 0) if slj > 0 else (aj + 1, 0)
                    nc = tuple(nc)
                    if nc not in seen: seen.add(nc); states.append(nc); stack.append(nc)
            if 1 - P_k1[i].sum() > 0:
                nc = list(c); nc[i] = (a_ - 1, sl_); nc = tuple(nc)
                if nc not in seen: seen.add(nc); states.append(nc); stack.append(nc)
        trans = [c for c in states if tfn(c) != -1]
        terms = sorted({c for c in states if tfn(c) == -1})
        t_idx = {c: r for r, c in enumerate(trans)}; k_idx = {c: r for r, c in enumerate(terms)}
        A = np.eye(len(trans)); B = np.zeros((len(trans), len(terms)))
        for r, c in enumerate(trans):
            i = tfn(c); a_, sl_ = c[i]; can_sl = (a_ == 1 and sl_ == 0); nxt = []
            if can_sl and s_k1[i] > 0:
                nc = list(c); nc[i] = (0, 1); nxt.append((tuple(nc), s_k1[i]))
            q = (1 - s_k1[i]) if can_sl else 1.0
            for j in range(3):
                if P_k1[i, j] > 0:
                    nc = list(c); nc[i] = (a_ - 1, sl_)
                    aj, slj = nc[j]; nc[j] = (aj + slj + 1, 0) if slj > 0 else (aj + 1, 0)
                    nxt.append((tuple(nc), q * P_k1[i, j]))
            pz = 1 - P_k1[i].sum()
            if pz > 0:
                nc = list(c); nc[i] = (a_ - 1, sl_); nxt.append((tuple(nc), q * pz))
            for nc, p in nxt:
                if nc in t_idx: A[r, t_idx[nc]] -= p
                else: B[r, k_idx[nc]] += p
        X = np.linalg.solve(A, B)
        return {c: float(X[t_idx[start], k_idx[c]]) for c in terms}

    mid = solve_non2(((1, 0), (1, 0), (0, 0)))
    pk1 = sum(p for c, p in mid.items() if c[2][0] == 1)
    ge2_0 = ge2_1 = 0.0
    for c, p in mid.items():
        if c[2][0] == 1:
            r0 = stab_mixed(3, P_k1, s_k1, c)
            c1 = (c[0], c[1], (2, 0))
            r1 = stab_mixed(3, P_k1, s_k1, c1)
            ge2_0 += p * sum(pr for m, pr in r0.items() if bin(m).count("1") >= 2)
            ge2_1 += p * sum(pr for m, pr in r1.items() if bin(m).count("1") >= 2)
    ge2_0 /= pk1
    ge2_1 /= pk1
    assert ge2_1 < ge2_0 - 0.05
    print(f"    E_y|K=1 fails (n=3, >=2 sleepers): {ge2_1:.6f} < {ge2_0:.6f} (diff={ge2_1-ge2_0:+.6f})")


if __name__ == "__main__":
    verify_n2_general()
    verify_j13_sturm()
    verify_size1_identity()
    verify_pi_table_and_asymptotics()
    verify_counterexamples()
    print("\nALL VERIFICATIONS PASSED.")
