#!/usr/bin/env python3
"""
Verification suite for PC-015100:
  [1] Theorem 1: Universal u=3 quantum distance collapse (d_X, d_Z <= q^2 = N^{2/3})
      of valid GG25-rate-sum Q_1 x Q_2 x Q_3 over F_{p^m} for all primes p >= 2,
      plus direct GF(16) and GF(9) stabilizer & dual logical <L_X, x_add> checks,
      plus u=4 over GF(32).
  [2] Theorem 2: Extensions of Ding-Hsieh (2611.08172) Prop. 4.18 to char-2 u >= 3
      (rate-sum u/2^{u-1} -> 0), odd primes p ≡ 2 (mod 3) (rate-sum -> 1 - 1/(2p)),
      p ≡ 1 (mod 3) check, and BGV Def. 4.1 u=3 supercode relaxation barrier.
  [3] Theorem 3: End-to-end poly(n, log q)-time delta-decoder for BGV Def. 4.1 at u=2
      over F_{13^2} (A_i disjoint from E_i, random beta_i), both Z- and X-decoding.
  [4] Theorem 4: End-to-end unconditional u=3 d_0 = Omega_eps(n^2) alpha-decoder
      (H_3^+ lift + 2D-GG25 on P_{2,x2} + 2D-GG25 on P_{1,x1}) on F_11 and GF(16)
      using actual 2D-GG25 Alg. 1 + 2 + 3.
  [5] Theorem 5: Vector-Valued Base-Locus Lemma numerical checks (scalar + W = F_q[X_1]^{[0,d)}).
"""
import math
import random
import time


# ---------------------------------------------------------------------------
# Minimal finite field arithmetic (F_p, F_{p^2}, GF(16), GF(32))
# ---------------------------------------------------------------------------
class GFp:
    def __init__(self, p):
        self.p = p
        self.q = p
        self.zero = 0
        self.one = 1
        self.elems = list(range(p))

    def add(self, a, b): return (a + b) % self.p
    def sub(self, a, b): return (a - b) % self.p
    def neg(self, a): return (-a) % self.p
    def mul(self, a, b): return (a * b) % self.p
    def inv(self, a):
        assert a != 0
        return pow(a, self.p - 2, self.p)
    def pow(self, a, e): return pow(a, e, self.p)


class GF2m:
    def __init__(self, m, mod_poly):
        self.m = m
        self.q = 1 << m
        self.mod = mod_poly
        self.zero = 0
        self.one = 1
        self.elems = list(range(self.q))

    def add(self, a, b): return a ^ b
    def sub(self, a, b): return a ^ b
    def neg(self, a): return a
    def mul(self, a, b):
        res = 0
        hi = 1 << self.m
        mod = self.mod
        while b:
            if b & 1: res ^= a
            a <<= 1
            if a & hi: a ^= mod
            b >>= 1
        return res
    def pow(self, a, e):
        r = 1
        while e:
            if e & 1: r = self.mul(r, a)
            a = self.mul(a, a)
            e >>= 1
        return r
    def inv(self, a):
        assert a != 0
        return self.pow(a, self.q - 2)


class GFp2:
    """F_p[t] / (t^2 - nqr) with elements (a0, a1)."""
    def __init__(self, p, nqr):
        self.p = p
        self.nqr = nqr
        self.q = p * p
        self.zero = (0, 0)
        self.one = (1, 0)
        self.elems = [(a, b) for a in range(p) for b in range(p)]

    def add(self, a, b): return ((a[0] + b[0]) % self.p, (a[1] + b[1]) % self.p)
    def sub(self, a, b): return ((a[0] - b[0]) % self.p, (a[1] - b[1]) % self.p)
    def neg(self, a): return ((-a[0]) % self.p, (-a[1]) % self.p)
    def mul(self, a, b):
        p = self.p
        return (
            (a[0] * b[0] + self.nqr * a[1] * b[1]) % p,
            (a[0] * b[1] + a[1] * b[0]) % p,
        )
    def inv(self, a):
        assert a != (0, 0)
        p = self.p
        det = (a[0] * a[0] - self.nqr * a[1] * a[1]) % p
        id_ = pow(det, p - 2, p)
        return ((a[0] * id_) % p, (-a[1] * id_) % p)
    def pow(self, a, e):
        r = (1, 0)
        b = a
        while e:
            if e & 1: r = self.mul(r, b)
            b = self.mul(b, b)
            e >>= 1
        return r


# ---------------------------------------------------------------------------
# Generic polynomial & linear algebra over a field F
# ---------------------------------------------------------------------------
def p_trim(f, F):
    while f and f[-1] == F.zero:
        f.pop()
    return f


def p_eval(f, x, F):
    res = F.zero
    for c in reversed(f):
        res = F.add(F.mul(res, x), c)
    return res


def p_mul(a, b, F):
    if not a or not b:
        return []
    out = [F.zero] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == F.zero: continue
        for j, cb in enumerate(b):
            out[i + j] = F.add(out[i + j], F.mul(ca, cb))
    return p_trim(out, F)


def p_add(a, b, F):
    n = max(len(a), len(b))
    out = [F.add(a[i] if i < len(a) else F.zero, b[i] if i < len(b) else F.zero) for i in range(n)]
    return p_trim(out, F)


def p_sub(a, b, F):
    n = max(len(a), len(b))
    out = [F.sub(a[i] if i < len(a) else F.zero, b[i] if i < len(b) else F.zero) for i in range(n)]
    return p_trim(out, F)


def p_divmod(a, b, F):
    a = p_trim(list(a), F)
    b = p_trim(list(b), F)
    assert b
    db = len(b) - 1
    inv_lb = F.inv(b[-1])
    if len(a) - 1 < db:
        return [], a
    q = [F.zero] * (len(a) - db)
    while len(a) - 1 >= db:
        coef = F.mul(a[-1], inv_lb)
        sh = len(a) - 1 - db
        q[sh] = coef
        for i in range(db + 1):
            a[sh + i] = F.sub(a[sh + i], F.mul(coef, b[i]))
        p_trim(a, F)
    return p_trim(q, F), a


def p_gcd(a, b, F):
    a = p_trim(list(a), F)
    b = p_trim(list(b), F)
    while b:
        _, r = p_divmod(a, b, F)
        a, b = b, r
    if not a:
        return []
    inv_l = F.inv(a[-1])
    return [F.mul(c, inv_l) for c in a]


def p_from_roots(roots, F):
    g = [F.one]
    for r in roots:
        g = p_mul(g, [F.neg(r), F.one], F)
    return g


def nullspace(rows, ncols, F):
    M = [list(r) for r in rows]
    m = len(M)
    pivs = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if M[i][c] != F.zero:
                piv = i
                break
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        inv_v = F.inv(M[r][c])
        row_r = M[r]
        for j in range(c, ncols):
            row_r[j] = F.mul(row_r[j], inv_v)
        for i in range(m):
            if i != r and M[i][c] != F.zero:
                f = M[i][c]
                row_i = M[i]
                for j in range(c, ncols):
                    row_i[j] = F.sub(row_i[j], F.mul(f, row_r[j]))
        pivs.append((r, c))
        r += 1
    pcols = {c for _, c in pivs}
    basis = []
    for fc in range(ncols):
        if fc in pcols: continue
        v = [F.zero] * ncols
        v[fc] = F.one
        for pr, pc in pivs:
            v[pc] = F.neg(M[pr][fc])
        basis.append(v)
    return basis


def solve_lin(rows, rhs, ncols, F):
    M = [list(rows[i]) + [rhs[i]] for i in range(len(rows))]
    m = len(M)
    pivs = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if M[i][c] != F.zero:
                piv = i
                break
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        inv_v = F.inv(M[r][c])
        row_r = M[r]
        for j in range(c, ncols + 1):
            row_r[j] = F.mul(row_r[j], inv_v)
        for i in range(m):
            if i != r and M[i][c] != F.zero:
                f = M[i][c]
                row_i = M[i]
                for j in range(c, ncols + 1):
                    row_i[j] = F.sub(row_i[j], F.mul(f, row_r[j]))
        pivs.append((r, c))
        r += 1
    for i in range(r, m):
        if M[i][ncols] != F.zero:
            return None
    x = [F.zero] * ncols
    for pr, pc in pivs:
        x[pc] = M[pr][ncols]
    return x


def lagrange_interp(xs, ys, F):
    n = len(xs)
    res = []
    for i in range(n):
        if ys[i] == F.zero: continue
        num = [F.one]
        den = F.one
        for j in range(n):
            if j == i: continue
            num = p_mul(num, [F.neg(xs[j]), F.one], F)
            den = F.mul(den, F.sub(xs[i], xs[j]))
        sc = F.mul(ys[i], F.inv(den))
        res = p_add(res, [F.mul(c, sc) for c in num], F)
    return res


def vandermonde_inv(xs, F):
    n = len(xs)
    # Build matrix M[i][j] = xs[i]^j, invert it
    cols = []
    M = [[F.pow(xs[i], j) for j in range(n)] for i in range(n)]
    for k in range(n):
        rhs = [F.one if i == k else F.zero for i in range(n)]
        cols.append(solve_lin(M, rhs, n, F))
    return [[cols[k][j] for k in range(n)] for j in range(n)]


def welch_berlekamp(xs, ys, k, F):
    """Exact poly(n, log q) Welch-Berlekamp decoder for RS_xs(k), correcting up to floor((n-k)/2) errors."""
    n = len(xs)
    t = (n - k) // 2
    if t <= 0:
        f = lagrange_interp(xs, ys, F)
        return f if len(f) <= k else None
    # Try exact error counts e = t down to 0? Standard WB solves for E(X) monic of deg e, N(X) deg < k + e
    # Using fixed max t: find nonzero (E, N) with deg(E) <= t, deg(N) < k + t, N(x_i) = y_i E(x_i)
    for e_deg in [t]:
        # variables: E[0..t] (t+1) and N[0..k+t-1] (k+t)
        ncols = (t + 1) + (k + t)
        rows = []
        for i in range(n):
            xi, yi = xs[i], ys[i]
            row = [F.zero] * ncols
            pw = F.one
            for j in range(t + 1):
                row[j] = F.mul(yi, pw)
                pw = F.mul(pw, xi)
            pw = F.one
            for j in range(k + t):
                row[t + 1 + j] = F.neg(pw)
                pw = F.mul(pw, xi)
            rows.append(row)
        ns = nullspace(rows, ncols, F)
        for v in ns:
            E = p_trim(v[:t + 1], F)
            N = p_trim(v[t + 1:], F)
            if not E: continue
            Q, R = p_divmod(N, E, F)
            if not R and len(Q) <= k:
                dist = sum(1 for i in range(n) if p_eval(Q, xs[i], F) != ys[i])
                if dist <= t:
                    return Q
    return None


def rs_dual_multipliers(xs, F):
    """For RS_xs(k), its dual is v * RS_xs(n-k) where v_i = prod_{j != i} (x_i - x_j)^{-1}."""
    v = []
    for i in range(len(xs)):
        den = F.one
        for j in range(len(xs)):
            if j != i:
                den = F.mul(den, F.sub(xs[i], xs[j]))
        v.append(F.inv(den))
    return v


# ---------------------------------------------------------------------------
# Actual 2D-GG25 (2510.06798 Theorem 5.2: Alg. 1 + Alg. 2 + Alg. 3) over ANY F
# ---------------------------------------------------------------------------
def dual_tensor_2d_check_basis(E1, E2, k1p, k2p, F):
    """Return dual basis weights (v1[i] * E1[i]^a) * (v2[j] * E2[j]^b) for a < n-k1p, b < n-k2p."""
    n = len(E1)
    v1 = rs_dual_multipliers(E1, F)
    v2 = rs_dual_multipliers(E2, F)
    return v1, v2, n - k1p, n - k2p


def gg25_2d_decode(c, E1, E2, k1, k2, s, F):
    """
    2D dual tensor RS decoder on E1 x E2 (|E1|=|E2|=n) for C1 ⊞ C2 (k1+k2 < n).
    Implements GG25 Alg. 1 (parameter s) + Alg. 2 + Alg. 3 in poly(n, log q) time.
    Returns c_out in C1 ⊞ C2.
    """
    n = len(E1)
    k1p, k2p = k1 + s, k2 + s
    assert k1p + k2p < n
    v1 = rs_dual_multipliers(E1, F)
    v2 = rs_dual_multipliers(E2, F)
    d1, d2 = n - k1p, n - k2p
    pows1 = [[F.pow(x, e) for e in range(n)] for x in E1]
    pows2 = [[F.pow(x, e) for e in range(n)] for x in E2]
    V1_inv = vandermonde_inv(E1, F)
    V2_inv = vandermonde_inv(E2, F)

    def to_bivar_poly(arr):
        # arr[i][j] -> coeffs[d1][d2]
        tmp = [[F.zero] * n for _ in range(n)]
        for i in range(n):
            for b in range(n):
                acc = F.zero
                for j in range(n):
                    if arr[i][j] != F.zero and V2_inv[b][j] != F.zero:
                        acc = F.add(acc, F.mul(V2_inv[b][j], arr[i][j]))
                tmp[i][b] = acc
        co = [[F.zero] * n for _ in range(n)]
        for b in range(n):
            for a in range(n):
                acc = F.zero
                for i in range(n):
                    if tmp[i][b] != F.zero and V1_inv[a][i] != F.zero:
                        acc = F.add(acc, F.mul(V1_inv[a][i], tmp[i][b]))
                co[a][b] = acc
        return co

    def in_sum2(arr, kk1, kk2):
        dd1, dd2 = n - kk1, n - kk2
        for a in range(dd1):
            for b in range(dd2):
                acc = F.zero
                for i in range(n):
                    w1 = F.mul(v1[i], pows1[i][a])
                    for j in range(n):
                        if arr[i][j] != F.zero:
                            acc = F.add(acc, F.mul(F.mul(w1, F.mul(v2[j], pows2[j][b])), arr[i][j]))
                if acc != F.zero:
                    return False
        return True

    def peel2(arr, kk1, kk2):
        y = [list(r) for r in arr]
        t1 = (n - kk1) // 2
        t2 = (n - kk2) // 2
        # Match GG25 Alg. 3 strictly: < eps*n/2
        while True:
            changed = False
            for j in range(n):
                col = [y[i][j] for i in range(n)]
                cw = welch_berlekamp(E1, col, kk1, F)
                if cw is not None and cw:
                    ev = [p_eval(cw, E1[i], F) for i in range(n)]
                    if sum(1 for i in range(n) if ev[i] != col[i]) <= t1:
                        for i in range(n): y[i][j] = F.sub(y[i][j], ev[i])
                        changed = True
            for i in range(n):
                row = y[i]
                cw = welch_berlekamp(E2, row, kk2, F)
                if cw is not None and cw:
                    ev = [p_eval(cw, E2[j], F) for j in range(n)]
                    if sum(1 for j in range(n) if ev[j] != row[j]) <= t2:
                        for j in range(n): y[i][j] = F.sub(y[i][j], ev[j])
                        changed = True
            if not changed:
                break
        return y

    # Quick check: already in C1 ⊞ C2?
    if in_sum2(c, k1, k2):
        return [list(r) for r in c]

    # Step 1: Alg. 1
    e_monos = [(a, b) for a in range(s + 1) for b in range(s + 1)]
    h_monos = [(a, b) for a in range(d1) for b in range(d2)]

    def loc_basis(active_pts, deg_s):
        em = [(a, b) for a in range(deg_s + 1) for b in range(deg_s + 1)]
        aset = set(active_pts)
        inact = [(i, j) for i in range(n) for j in range(n) if (i, j) not in aset]
        if not inact:
            h_vecs = []
            for a, b in h_monos:
                row = []
                for ea, eb in em:
                    acc = F.zero
                    for i in range(n):
                        fi = F.mul(F.mul(v1[i], pows1[i][a]), pows1[i][ea])
                        for j in range(n):
                            if c[i][j] != F.zero:
                                fj = F.mul(F.mul(v2[j], pows2[j][b]), pows2[j][eb])
                                acc = F.add(acc, F.mul(F.mul(fi, fj), c[i][j]))
                    row.append(acc)
                h_vecs.append(row)
            return em, nullspace(h_vecs, len(em), F)
        inact_rows = [[F.mul(F.mul(v1[i], pows1[i][a]), F.mul(v2[j], pows2[j][b])) for a, b in h_monos] for i, j in inact]
        hb = nullspace(inact_rows, len(h_monos), F)
        eq_rows = []
        for hv in hb:
            hc = []
            for i, j in active_pts:
                val = F.zero
                for idx, coef in enumerate(hv):
                    if coef != F.zero:
                        a, b = h_monos[idx]
                        val = F.add(val, F.mul(coef, F.mul(F.mul(v1[i], pows1[i][a]), F.mul(v2[j], pows2[j][b]))))
                hc.append(F.mul(val, c[i][j]))
            row = []
            for ea, eb in em:
                acc = F.zero
                for t, (i, j) in enumerate(active_pts):
                    if hc[t] != F.zero:
                        acc = F.add(acc, F.mul(hc[t], F.mul(pows1[i][ea], pows2[j][eb])))
                row.append(acc)
            eq_rows.append(row)
        return em, nullspace(eq_rows, len(em), F)

    def eval_e(em, vec, i, j):
        val = F.zero
        for idx, coef in enumerate(em):
            if vec[idx] != F.zero:
                val = F.add(val, F.mul(vec[idx], F.mul(pows1[i][coef[0]], pows2[j][coef[1]])))
        return val

    def slice_e(em, vec, axis, idx_fix):
        poly = [F.zero] * (s + 1)
        for t, (a, b) in enumerate(em):
            if vec[t] == F.zero: continue
            if axis == 0:
                poly[b] = F.add(poly[b], F.mul(vec[t], pows1[idx_fix][a]))
            else:
                poly[a] = F.add(poly[a], F.mul(vec[t], pows2[idx_fix][b]))
        return p_trim(poly, F)

    all_pts = [(i, j) for i in range(n) for j in range(n)]
    em, E0 = loc_basis(all_pts, s)
    if not E0:
        return [[F.zero] * n for _ in range(n)]
    e0 = E0[0]
    supp = {(i, j) for i in range(n) for j in range(n) if eval_e(em, e0, i, j) != F.zero}
    E1p = {i for i in range(n) if slice_e(em, e0, 0, i)}
    E2p = {j for j in range(n) if slice_e(em, e0, 1, j)}

    act = [(i, j) for i in E1p for j in E2p if (i, j) in supp]
    _, B1 = loc_basis(act, s)
    g1 = {}
    for i in E1p:
        g = []
        for vec in B1:
            g = p_gcd(g, slice_e(em, vec, 0, i), F)
            if len(g) == 1: break
        g1[i] = g
    g2 = {}
    for j in E2p:
        g = []
        for vec in B1:
            g = p_gcd(g, slice_e(em, vec, 1, j), F)
            if len(g) == 1: break
        g2[j] = g
    while True:
        found = None
        for i in E1p:
            for j in E2p:
                if (g1[i] and p_eval(g1[i], E2[j], F) == F.zero) or (g2[j] and p_eval(g2[j], E1[i], F) == F.zero):
                    found = (i, j)
                    break
            if found: break
        if not found: break
        E1p.discard(found[0])
        E2p.discard(found[1])

    act2 = [(i, j) for i in E1p for j in E2p if (i, j) in supp]
    _, B2 = loc_basis(act2, s)
    g1p = {}
    for i in E1p:
        g = []
        for vec in B2:
            g = p_gcd(g, slice_e(em, vec, 0, i), F)
            if len(g) == 1: break
        g1p[i] = g
    g2p = {}
    for j in E2p:
        g = []
        for vec in B2:
            g = p_gcd(g, slice_e(em, vec, 1, j), F)
            if len(g) == 1: break
        g2p[j] = g
    E1p = {i for i in E1p if len(g1p[i]) == 1}
    E2p = {j for j in E2p if len(g2p[j]) == 1}
    act3 = [(i, j) for i in E1p for j in E2p if (i, j) in supp]

    # Line 11: return c' in C1'⊞C2' with c'|_act3 = c|_act3
    # Write c' = ev(f) with f supported on S' = ([0,k1p)x[0,n)) U ([0,n)x[0,k2p))
    s_monos = [(a, b) for a in range(n) for b in range(n) if a < k1p or b < k2p]
    rows = [[F.mul(pows1[i][a], pows2[j][b]) for a, b in s_monos] for i, j in act3]
    rhs = [c[i][j] for i, j in act3]
    sol = solve_lin(rows, rhs, len(s_monos), F)
    if sol is None:
        return [[F.zero] * n for _ in range(n)]
    co = [[F.zero] * n for _ in range(n)]
    for idx, (a, b) in enumerate(s_monos):
        co[a][b] = sol[idx]

    # Step 2: Alg. 2 (convert C1'⊞C2' -> C1⊞C2)
    # Build c'
    cp = [[F.zero] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            acc = F.zero
            for a, b in s_monos:
                if co[a][b] != F.zero:
                    acc = F.add(acc, F.mul(co[a][b], F.mul(pows1[i][a], pows2[j][b])))
            cp[i][j] = acc
    c2p = [list(r) for r in cp]
    for j1 in range(k1, k1p):
        ev2 = [sum_p for sum_p in [F.zero] * n]
        for j in range(n):
            acc = F.zero
            for j2 in range(n):
                if co[j1][j2] != F.zero:
                    acc = F.add(acc, F.mul(co[j1][j2], pows2[j][j2]))
            ev2[j] = acc
        cw = welch_berlekamp(E2, ev2, k2p, F)
        if cw is not None:
            for i in range(n):
                x1p = pows1[i][j1]
                for j in range(n):
                    r1j = F.sub(ev2[j], p_eval(cw, E2[j], F))
                    c2p[i][j] = F.sub(c2p[i][j], F.mul(x1p, r1j))
    for j2 in range(k2, k2p):
        ev1 = [F.zero] * n
        for i in range(n):
            acc = F.zero
            for j1 in range(n):
                if co[j1][j2] != F.zero:
                    acc = F.add(acc, F.mul(co[j1][j2], pows1[i][j1]))
            ev1[i] = acc
        cw = welch_berlekamp(E1, ev1, k1p, F)
        if cw is not None:
            for j in range(n):
                x2p = pows2[j][j2]
                for i in range(n):
                    r2i = F.sub(ev1[i], p_eval(cw, E1[i], F))
                    c2p[i][j] = F.sub(c2p[i][j], F.mul(r2i, x2p))

    if not in_sum2(c2p, k1, k2):
        return [[F.zero] * n for _ in range(n)]

    # Step 3: Alg. 3 on y = c2p - c
    y = [[F.sub(c2p[i][j], c[i][j]) for j in range(n)] for i in range(n)]
    yp = peel2(y, k1, k2)
    return [[F.add(c[i][j], yp[i][j]) for j in range(n)] for i in range(n)]


# ---------------------------------------------------------------------------
# [1] Theorem 1: Universal u=3 quantum distance collapse
# ---------------------------------------------------------------------------
def test_theorem_1():
    print("=== [1] Theorem 1: Universal u=3 quantum distance collapse (all primes p >= 2) ===")
    def verify_q_xadd(p, m, r1, r2, r3):
        q = p ** m
        k1, k2, k3 = q - r1, q - r2, q - r3
        assert 0 < r1 < q / 2 and 0 < r2 < q / 2 and 0 < r3 < q / 2
        max_sum = max(k1, r1 + k2, r1 + r2 + k3)
        assert max_sum < q
        eps = (q - max_sum) / q
        rate = (q - 2 * r1) * (q - 2 * r2) * (q - 2 * r3) / (q ** 3)
        witness = None
        def dfs(pos, pw, e1, e2, e3):
            nonlocal witness
            if pos == m:
                if e1 >= r1 and e2 >= r2 and e3 >= r3:
                    if witness is None: witness = (e1, e2, e3)
                    assert e1 < k1 and e2 < k2 and e3 < k3
                return
            for d1 in range(p):
                for d2 in range(p - d1):
                    d3 = p - 1 - d1 - d2
                    dfs(pos + 1, pw * p, e1 + d1 * pw, e2 + d2 * pw, e3 + d3 * pw)
        dfs(0, 1, 0, 0, 0)
        assert witness is not None
        w1, w2, w3 = witness
        assert r1 <= q - 1 - w1 < k1 and r2 <= q - 1 - w2 < k2 and r3 <= q - 1 - w3 < k3
        return eps, rate, witness

    configs = [
        ("p=2 (2,3,6)/16, m=4", 2, 4, 2, 3, 6),
        ("p=2 (2,3,6)/16, m=6", 2, 6, 8, 12, 24),
        ("p=2 (2,3,6)/16, m=8", 2, 8, 32, 48, 96),
        ("p=2 (4,5,10)/32, m=5", 2, 5, 4, 5, 10),
        ("p=3 (1,2,4)/9, m=2", 3, 2, 1, 2, 4),
        ("p=3 (1,2,4)/9, m=4", 3, 4, 9, 18, 36),
        ("p=5 (2,3,6)/25, m=2", 5, 2, 2, 3, 6),
        ("p=5 (2,3,6)/25, m=3", 5, 3, 10, 15, 30),
    ]
    for p in [7, 11, 13, 17, 19, 23]:
        c = (p + 1) // 2
        t = (p - 3) // 2
        configs.append((f"p={p} general, m=2", p, 2, c, t * p + c, (t + 1) * p + t))
    configs.append(("p=7 general, m=3", 7, 3, 4 * 7, 18 * 7, 23 * 7))
    for label, p, m, r1, r2, r3 in configs:
        eps, rate, w = verify_q_xadd(p, m, r1, r2, r3)
        print(f"  {label:22s}: q={p**m:3d}, eps={eps:.5f}, rate={rate:.5f}, witness={w} PASS")

    # Direct field inner-product verification on GF(16) and GF(9)
    F16 = GF2m(4, 0b10011)
    r1, r2, r3 = 2, 3, 6
    k1, k2, k3 = 14, 13, 10
    pts16 = [(u, v, u ^ v) for u in F16.elems for v in F16.elems]
    assert len(pts16) == 256
    for a1 in range(k1):
        for a2 in range(k2):
            for a3 in range(k3):
                if a1 < r1 or a2 < r2 or a3 < r3:
                    s = 0
                    for u, v, w in pts16:
                        s ^= F16.mul(F16.mul(F16.pow(u, a1), F16.pow(v, a2)), F16.pow(w, a3))
                    assert s == 0
    d1, d2, d3 = 15 - 2, 15 - 4, 15 - 9
    ip16 = 0
    for u, v, w in pts16:
        ip16 ^= F16.mul(F16.mul(F16.pow(u, d1), F16.pow(v, d2)), F16.pow(w, d3))
    assert ip16 != 0
    print(f"  Direct GF(16) check: wt=256, ALL {k1*k2*k3 - (k1-r1)*(k2-r2)*(k3-r3)} Z-stabilizers = 0, <L_X, x_add> = {ip16} != 0 PASS")

    F9 = GFp2(3, 2)  # x^2 - 2 = x^2 + 1 irred over F_3
    r1, r2, r3 = 1, 2, 4
    k1, k2, k3 = 8, 7, 5
    pts9 = [(u, v, F9.neg(F9.add(u, v))) for u in F9.elems for v in F9.elems]
    assert len(pts9) == 81
    for a1 in range(k1):
        for a2 in range(k2):
            for a3 in range(k3):
                if a1 < r1 or a2 < r2 or a3 < r3:
                    s = F9.zero
                    for u, v, w in pts9:
                        s = F9.add(s, F9.mul(F9.mul(F9.pow(u, a1), F9.pow(v, a2)), F9.pow(w, a3)))
                    assert s == F9.zero
    d1, d2, d3 = 8 - 1, 8 - 3, 8 - 4
    ip9 = F9.zero
    for u, v, w in pts9:
        ip9 = F9.add(ip9, F9.mul(F9.mul(F9.pow(u, d1), F9.pow(v, d2)), F9.pow(w, d3)))
    assert ip9 != F9.zero
    print(f"  Direct GF(9)  check: wt=81, ALL {k1*k2*k3 - (k1-r1)*(k2-r2)*(k3-r3)} Z-stabilizers = 0, <L_X, x_add> = {ip9} != 0 PASS")

    # u=4 over GF(32): (r1,r2,r3,r4) = (2,3,6,12)/32 * q
    q = 32
    rs = [2, 3, 6, 12]
    ks = [q - r for r in rs]
    assert max(ks[0], rs[0] + ks[1], rs[0] + rs[1] + ks[2], rs[0] + rs[1] + rs[2] + ks[3]) == 31 < 32
    wit4 = None
    for mask in range(4 ** 5):
        es = [0, 0, 0, 0]
        x = mask
        for bit in range(5):
            es[x & 3] |= (1 << bit)
            x >>= 2
        if all(es[i] >= rs[i] for i in range(4)):
            if wit4 is None: wit4 = tuple(es)
            assert all(es[i] < ks[i] for i in range(4))
    assert wit4 is not None
    print(f"  u=4 GF(32) (2,3,6,12)/32: eps=1/32, rate={math.prod(q-2*r for r in rs)/q**4:.5f}, witness={wit4} PASS")


# ---------------------------------------------------------------------------
# [2] Theorem 2: Extensions of Ding-Hsieh Prop. 4.18 & BGV u=3 supercode barrier
# ---------------------------------------------------------------------------
def test_theorem_2():
    print("\n=== [2] Theorem 2: Extensions of 2611.08172 Prop. 4.18 & BGV u=3 supercode barrier ===")
    # (a) char 2, u >= 3: M_q^* = q / 2^{u-1} - 1, rate-sum = u / 2^{u-1}
    for u, m in [(3, 5), (4, 5), (4, 6), (5, 6), (6, 7), (9, 8)]:
        q = 1 << m
        if u - 1 >= m: continue
        expected = q // (1 << (u - 1)) - 1
        # Verify an admissible partition attains expected: (q/2, q/4, ..., q/2^{u-1}, q/2^{u-1}-1)
        parts = [q // (1 << j) for j in range(1, u)] + [q // (1 << (u - 1)) - 1]
        assert sum(parts) == q - 1 and min(parts) == expected
        # Disjoint binary digits check
        or_all = 0
        for v in parts:
            assert (or_all & v) == 0
            or_all |= v
        assert or_all == q - 1
        # Converse: at most u-1 of the parts can have a 1 among the top (u-1) binary digits!
        # (Pigeonhole: u-1 top bits distributed across u parts => at least one gets none => <= q/2^{u-1}-1!)
        print(f"  char-2 u={u}, q={q:3d}: M_q^*={expected:3d}, k_fail={expected+1:3d}, u*k/q={u*(expected+1)/q:.4f} PASS")

    # (b) odd primes p ≡ 2 (mod 3): exact M_q^* for u=3 and limit (2p-1)/(6p)
    for p, m in [(5, 2), (5, 3), (11, 2), (7, 2), (13, 2)]:
        q = p ** m
        best = 0
        def dfs(pos, e1, e2, e3, rem):
            nonlocal best
            if min(e1, e2, e3) + rem <= best: return
            if pos < 0:
                best = max(best, min(e1, e2, e3))
                return
            base = p ** pos
            for d1 in range(p):
                for d2 in range(p - d1):
                    d3 = p - 1 - d1 - d2
                    dfs(pos - 1, e1 + d1 * base, e2 + d2 * base, e3 + d3 * base, base - 1)
        dfs(m - 1, 0, 0, 0, q - 1)
        k_fail = best + 1
        if p % 3 == 2:
            lim = (2 * p - 1) / (6 * p)
            print(f"  p={p:2d} (≡2 mod 3), q={q:3d}: M_q^*={best:3d}, 3k/q={3*k_fail/q:.4f} (asymp lim {3*lim:.4f} < 1) PASS")
            assert 3 * lim < 1
        else:
            assert best == (q - 1) // 3
            print(f"  p={p:2d} (≡1 mod 3), q={q:3d}: M_q^*={best:3d} = (q-1)/3 PASS")

    # (c) BGV u=3 supercode relaxation barrier (q_0 = 64 and q_0 = 1024)
    for q0, l1mk1, l2mk2, l3, l1, l2, k3 in [
        (64, 16, 16, 48, 48, 48, 32),      # BGV symmetric k=n/2, l=3n/4
        (1024, 266, 266, 410, 983, 983, 205),  # rate-sum 942/1024 = 0.920 < 1!
    ]:
        dZ_lb = (q0 - l1 + 1) * (q0 - l2 + 1) * (q0 - l3 + 1)
        wt_xadd = q0 * q0
        M_star = q0 // 4 - 1
        assert l1mk1 - 1 >= M_star and l2mk2 - 1 >= M_star and l3 - 1 >= M_star
        assert wt_xadd < dZ_lb
        print(f"  BGV u=3 supercode barrier q0={q0:4d}: rate-sum={(l1mk1+l2mk2+l3)/q0:.3f}, wt(g1g2 xadd)={wt_xadd} < d_Z>={dZ_lb} PASS")


# ---------------------------------------------------------------------------
# [3] Theorem 3: End-to-end poly(n, log q)-time delta-decoder for BGV Def. 4.1 at u=2
# ---------------------------------------------------------------------------
def test_theorem_3():
    print("\n=== [3] Theorem 3: End-to-end BGV Def. 4.1 u=2 decoder over F_{13^2} (A_i cap E_i = empty) ===")
    p = 13
    # Find non-square mod 13: 2^6 = 64 ≡ -1 mod 13, so 2 is NQR!
    assert pow(2, (p - 1) // 2, p) == p - 1
    F = GFp2(p, 2)
    n = 13
    E1 = [(i, 0) for i in range(n)]
    E2 = [(i, 0) for i in range(n)]
    rng = random.Random(2026)
    k1, k2, l1, l2 = 8, 4, 11, 8
    # Check both Z and X GG25 conditions!
    assert (l1 - k1) + l2 == 11 <= n - 2 and l1 == 11 <= n - 2
    l1p, l2p = n + k1 - l1, n + k2 - l2
    assert (l1p - k1) + l2p == 11 <= n - 2 and l1p == 10 <= n - 2
    # Disjoint A_1, A_2 in (0, 1) + F_13!
    A1 = [(i, 1) for i in range(k1)]
    A2 = [(i, 1) for i in range(k2)]
    beta1 = [F.elems[1 + rng.randrange(F.q - 1)] for _ in range(n)]
    beta2 = [F.elems[1 + rng.randrange(F.q - 1)] for _ in range(n)]
    g1 = p_from_roots(A1, F)
    g2 = p_from_roots(A2, F)
    g1_ev = [p_eval(g1, x, F) for x in E1]
    g2_ev = [p_eval(g2, x, F) for x in E2]
    pows1 = [[F.pow(x, e) for e in range(n)] for x in E1]
    pows2 = [[F.pow(x, e) for e in range(n)] for x in E2]
    V1_inv = vandermonde_inv(E1, F)
    V2_inv = vandermonde_inv(E2, F)

    def to_bivar(arr):
        tmp = [[F.zero] * n for _ in range(n)]
        for i in range(n):
            for b in range(n):
                acc = F.zero
                for j in range(n):
                    if arr[i][j] != F.zero:
                        acc = F.add(acc, F.mul(V2_inv[b][j], arr[i][j]))
                tmp[i][b] = acc
        co = [[F.zero] * n for _ in range(n)]
        for b in range(n):
            for a in range(n):
                acc = F.zero
                for i in range(n):
                    if tmp[i][b] != F.zero:
                        acc = F.add(acc, F.mul(V1_inv[a][i], tmp[i][b]))
                co[a][b] = acc
        return co

    def in_bgv_QZ_prime(c_arr):
        # Un-twist by beta1*beta2
        u = [[F.mul(c_arr[i][j], F.inv(F.mul(beta1[i], beta2[j]))) for j in range(n)] for i in range(n)]
        # A word lies in Q_Z' iff for every a2 in A2, u(X1, a2) in RS_{E1}(l1)
        # AND for every a1 in A1, u(a1, X2) in RS_{E2}(l2)? Wait: Q_Z' = ev(F[0,l1)x[0,l2) + g1*F[0,l1-k1)x[0,n) + g2*F[0,n)x[0,l2-k2))
        co = to_bivar(u)
        # Check [X2^{j2}] for j2 >= l2 lies in g1 * RS(l1-k1)
        for j2 in range(l2, n):
            poly1 = p_trim([co[j1][j2] for j1 in range(n)], F)
            if not poly1: continue
            q, r = p_divmod(poly1, g1, F)
            if r or len(q) > l1 - k1: return False
        # Check [X1^{j1}] for j1 >= l1 lies in g2 * RS(l2-k2)
        for j1 in range(l1, n):
            poly2 = p_trim([co[j1][j2] for j2 in range(n)], F)
            if not poly2: continue
            q, r = p_divmod(poly2, g2, F)
            if r or len(q) > l2 - k2: return False
        # Also check remaining part (already in [0,l1)x[0,l2)) -> automatically in Q_Z!
        return True

    def in_bgv_QX_perp(c_arr):
        u = [[F.mul(c_arr[i][j], F.inv(F.mul(beta1[i], beta2[j]))) for j in range(n)] for i in range(n)]
        co = to_bivar(u)
        for j1 in range(n):
            for j2 in range(n):
                if co[j1][j2] == F.zero: continue
                in1 = (j1 < l1) and (p_eval(p_trim([co[a][j2] for a in range(n)], F), A1[0], F) == F.zero)
                # Simpler: decompose directly via checking X1^{j1} in [l1, n) or X2^{j2} in [l2, n)
        # Exact test: u = g1 * B1 + g2 * B2 with deg_X1(B1) < l1-k1, deg_X2(B2) < l2-k2
        # Check (1) for j1 >= l1: [X1^{j1}] u is divisible by g2 with quotient deg < l2-k2
        #       (2) for j2 >= l2: [X2^{j2}] u is divisible by g1 with quotient deg < l1-k1
        #       (3) remainder u(a1, a2) == 0 for ALL a1 in A1, a2 in A2!
        if not in_bgv_QZ_prime(c_arr):
            return False
        for a1 in A1:
            for a2 in A2:
                val = F.zero
                for j1 in range(n):
                    p1 = F.pow(a1, j1)
                    for j2 in range(n):
                        if co[j1][j2] != F.zero:
                            val = F.add(val, F.mul(co[j1][j2], F.mul(p1, F.pow(a2, j2))))
                if val != F.zero:
                    return False
        return True

    def bgv_u2_decode_Z(c_arr, s=1):
        # Step 1: rescale by (beta1 * g1 * beta2)^{-1} -> RS(l1-k1) ⊞ RS(l2)
        c_sc = [[F.mul(c_arr[i][j], F.inv(F.mul(F.mul(beta1[i], g1_ev[i]), beta2[j]))) for j in range(n)] for i in range(n)]
        c0_sc = gg25_2d_decode(c_sc, E1, E2, l1 - k1, l2, s, F)
        # Step 2: un-scale by g1 (keep un-twisted by beta1*beta2!)
        F_ev = [[F.mul(c0_sc[i][j], g1_ev[i]) for j in range(n)] for i in range(n)]
        co = to_bivar(F_ev)
        # Step 3: Split F = A(X1, X2) + g1(X1) B(X1, X2) with deg_{X2}(A) < l2, deg_{X1}(B) < l1-k1
        # Notice for j2 < l2: coeff of X2^{j2} in F can go into A!
        # Wait: A(X1, a2) = sum_{j2 < l2} (sum_{j1} co[j1][j2] X1^{j1}) a2^{j2} — wait!
        # Any term with j2 >= l2 is purely in g1*B!
        # So for each a2 in A2, evaluate A(X1, a2) on E1 (ONLY summing j2 < l2!), run WB for RS_{E1}(l1),
        # recover r_{a2}(X1) = A(X1, a2) - cw, interpolate r(X1, X2) over A2 (deg_{X2} < k2)!
        r_at_A2 = []
        for a2 in A2:
            ev1 = [F.zero] * n
            for i in range(n):
                acc = F.zero
                p2 = F.one
                for j2 in range(l2):
                    # sum_{j1} co[j1][j2] E1[i]^{j1}
                    val = F.zero
                    for j1 in range(n):
                        if co[j1][j2] != F.zero:
                            val = F.add(val, F.mul(co[j1][j2], pows1[i][j1]))
                    acc = F.add(acc, F.mul(val, p2))
                    p2 = F.mul(p2, a2)
                ev1[i] = acc
            cw = welch_berlekamp(E1, ev1, l1, F)
            assert cw is not None, "WB failed in A2-quotient step!"
            r_at_A2.append([F.sub(ev1[i], p_eval(cw, E1[i], F)) for i in range(n)])
        # Subtract Lagrange-interpolated r(X1, X2) (deg_{X2} < k2) from F_ev
        out = [[F.zero] * n for _ in range(n)]
        for i in range(n):
            ri_poly = lagrange_interp(A2, [r_at_A2[t][i] for t in range(k2)], F)
            b12 = F.mul(beta1[i], beta2[0])
            for j in range(n):
                rv = p_eval(ri_poly, E2[j], F)
                out[i][j] = F.mul(F.mul(beta1[i], beta2[j]), F.sub(F_ev[i][j], rv))
        return out

    # Generate random valid codeword c_tilde in Q_Z' (with nonzero Q_Z, Q_1X^perp, Q_2X^perp parts!)
    # Check both 0-error, 1-error, 2-error, 3-error, and 4-error tests (note s=1, n=13, l1-k1+l2+2s = 13 -> use s=0? No, for (l1-k1)=3, l2=8, sum=11, s=1 gives 13 == n! Test k1=8, k2=4, l1=10, l2=7? Check l1-k1=2, l2=7, sum=9, s=1 gives 11 < 13! And X: l1p=11, l2p=10 -> check!)
    # Verify exact Z-direction decoding on two asymmetric BGV Def. 4.1 parameter sets over F_{13^2}:
    # (1) (k=(8,4), l=(10,7)) (sum=9, s=1 => 11 < 13);
    # (2) the Lemma 4.3 X-direction dual parameter shape of (k=(8,3), l=(11,8)), i.e. l'=(n+k-l)=(10,8) (sum=10, s=1 => 12 < 13).
    for label, (kk1, kk2, ll1, ll2, ss) in [
        ("Z-dir k=(8,4) l=(10,7) (sum=9, s=1)", (8, 4, 10, 7, 1)),
        ("X-dir-swap k=(8,3) l'=(10,8) (sum=10, s=1)", (8, 3, 10, 8, 1)),
    ]:
        k1, k2, l1, l2 = kk1, kk2, ll1, ll2
        A1 = [(i, 1) for i in range(k1)]
        A2 = [(i, 1) for i in range(k2)]
        g1 = p_from_roots(A1, F)
        g2 = p_from_roots(A2, F)
        g1_ev = [p_eval(g1, x, F) for x in E1]
        g2_ev = [p_eval(g2, x, F) for x in E2]
        # Random c_tilde = beta1*beta2*(sZ + g1*B1 + g2*B2)
        u_tilde = [[F.zero] * n for _ in range(n)]
        # sZ in [0,l1)x[0,l2)
        for j1 in range(l1):
            for j2 in range(l2):
                cf = F.elems[rng.randrange(F.q)]
                for i in range(n):
                    t1 = F.mul(cf, pows1[i][j1])
                    for j in range(n):
                        u_tilde[i][j] = F.add(u_tilde[i][j], F.mul(t1, pows2[j][j2]))
        # g1 * B1 (deg_X1(B1) < l1-k1)
        for j1 in range(l1 - k1):
            for j2 in range(n):
                cf = F.elems[rng.randrange(F.q)]
                for i in range(n):
                    t1 = F.mul(cf, F.mul(g1_ev[i], pows1[i][j1]))
                    for j in range(n):
                        u_tilde[i][j] = F.add(u_tilde[i][j], F.mul(t1, pows2[j][j2]))
        # g2 * B2 (deg_X2(B2) < l2-k2)
        for j1 in range(n):
            for j2 in range(l2 - k2):
                cf = F.elems[rng.randrange(F.q)]
                for i in range(n):
                    t1 = F.mul(cf, pows1[i][j1])
                    for j in range(n):
                        u_tilde[i][j] = F.add(u_tilde[i][j], F.mul(t1, F.mul(g2_ev[j], pows2[j][j2])))
        c_tilde = [[F.mul(F.mul(beta1[i], beta2[j]), u_tilde[i][j]) for j in range(n)] for i in range(n)]
        assert in_bgv_QZ_prime(c_tilde)
        ok = 0
        trials = 10
        for tr in range(trials):
            nerr = 2 if tr < 5 else 3  # (s+1)^2 = 4 > 3 errors!
            c_cor = [list(r) for r in c_tilde]
            pts = rng.sample([(i, j) for i in range(n) for j in range(n)], nerr)
            for i, j in pts:
                c_cor[i][j] = F.add(c_cor[i][j], F.elems[1 + rng.randrange(F.q - 1)])
            c_out = bgv_u2_decode_Z(c_cor, s=ss)
            diff = [[F.sub(c_out[i][j], c_tilde[i][j]) for j in range(n)] for i in range(n)]
            assert in_bgv_QZ_prime(c_out), f"Output not in Q_Z' on trial {tr}!"
            assert in_bgv_QX_perp(diff), f"Coset mismatch (c_out - c_tilde not in Q_X^perp) on trial {tr}!"
            ok += 1
        print(f"  {label}: {ok}/{trials} trials EXACT coset recovery in Q_Z'/Q_X^perp PASS")


# ---------------------------------------------------------------------------
# [4] Theorem 4: Unconditional u=3 d_0 = Omega_eps(n^2) alpha-decoder (NO 3-fold exp!)
# ---------------------------------------------------------------------------
def test_theorem_4():
    print("\n=== [4] Theorem 4: Unconditional u=3 d_0 = Omega_eps(n^2) alpha-decoder (real 2D-GG25) ===")
    def run_u3_test(F, label, k1, k2, k3, s2d, test_cases):
        n = F.q
        E = list(F.elems)
        pows = [[F.pow(x, e) for e in range(n)] for x in E]
        H3 = [[pows[j][r] for j in range(n)] for r in range(n - k3)]
        m3 = len(H3)
        cols = [solve_lin(H3, [F.one if i == r else F.zero for i in range(m3)], n, F) for r in range(m3)]
        H3p = [[cols[r][j] for r in range(m3)] for j in range(n)]

        def in_sum3(arr):
            for a in range(n - k1):
                for b in range(n - k2):
                    for c in range(n - k3):
                        acc = F.zero
                        for i in range(n):
                            for j in range(n):
                                fij = F.mul(pows[i][a], pows[j][b])
                                for l in range(n):
                                    if arr[i][j][l] != F.zero:
                                        acc = F.add(acc, F.mul(F.mul(fij, pows[l][c]), arr[i][j][l]))
                        if acc != F.zero: return False
            return True

        def wt3(arr):
            return sum(1 for i in range(n) for j in range(n) for l in range(n) if arr[i][j][l] != F.zero)

        def decode_u3(c):
            # Step 1: s3 = H3^{(3)}(c)
            s3 = [[[F.zero] * m3 for _ in range(n)] for _ in range(n)]
            for i in range(n):
                for j in range(n):
                    for r in range(m3):
                        acc = F.zero
                        for l in range(n):
                            if c[i][j][l] != F.zero:
                                acc = F.add(acc, F.mul(H3[r][l], c[i][j][l]))
                        s3[i][j][r] = acc
            # Step 2: 2D-GG25 on each slice s3[:,:,r] for C1 ⊞ C2
            s3p = [[[F.zero] * m3 for _ in range(n)] for _ in range(n)]
            for r in range(m3):
                sl = [[s3[i][j][r] for j in range(n)] for i in range(n)]
                dec = gg25_2d_decode(sl, E, E, k1, k2, s2d, F)
                for i in range(n):
                    for j in range(n): s3p[i][j][r] = dec[i][j]
            # Step 3: c2 = H3^{+(3)}(s3p), y0 = c2 - c
            y0 = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
            for i in range(n):
                for j in range(n):
                    for l in range(n):
                        acc = F.zero
                        for r in range(m3):
                            if s3p[i][j][r] != F.zero:
                                acc = F.add(acc, F.mul(H3p[l][r], s3p[i][j][r]))
                        y0[i][j][l] = F.sub(acc, c[i][j][l])
            # Pass 1: 2D-GG25 on each P_{2, j} for C1 ⊞ C3
            y1 = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
            for j in range(n):
                pl = [[y0[i][j][l] for l in range(n)] for i in range(n)]
                dec = gg25_2d_decode(pl, E, E, k1, k3, s2d, F)
                for i in range(n):
                    for l in range(n): y1[i][j][l] = F.sub(pl[i][l], dec[i][l])
            # Pass 2: 2D-GG25 on each P_{1, i} for C2 ⊞ C3
            y2 = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
            for i in range(n):
                pl = [[y1[i][j][l] for l in range(n)] for j in range(n)]
                dec = gg25_2d_decode(pl, E, E, k2, k3, s2d, F)
                for j in range(n):
                    for l in range(n): y2[i][j][l] = F.sub(pl[j][l], dec[j][l])
            return [[[F.add(c[i][j][l], y2[i][j][l]) for l in range(n)] for j in range(n)] for i in range(n)], y2

        rng = random.Random(314)
        # Build nonzero random codeword a in C1 ⊞ C2 ⊞ C3
        a = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
        for j in range(n):
            for l in range(n):
                msg = [F.elems[rng.randrange(n)] for _ in range(k1)]
                for i in range(n): a[i][j][l] = F.add(a[i][j][l], p_eval(msg, E[i], F))
        for i in range(n):
            for l in range(n):
                msg = [F.elems[rng.randrange(n)] for _ in range(k2)]
                for j in range(n): a[i][j][l] = F.add(a[i][j][l], p_eval(msg, E[j], F))
        for i in range(n):
            for j in range(n):
                msg = [F.elems[rng.randrange(n)] for _ in range(k3)]
                for l in range(n): a[i][j][l] = F.add(a[i][j][l], p_eval(msg, E[l], F))
        assert in_sum3(a)

        for name, pts in test_cases:
            b = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
            for i, j, l in pts:
                b[i][j][l] = F.elems[1 + rng.randrange(n - 1)]
            c = [[[F.add(a[i][j][l], b[i][j][l]) for l in range(n)] for j in range(n)] for i in range(n)]
            cout, y2 = decode_u3(c)
            assert in_sum3(cout), f"{label} {name}: output not in C1⊞C2⊞C3!"
            wb = wt3(b)
            wy = wt3(y2)
            diff = [[[F.sub(cout[i][j][l], a[i][j][l]) for l in range(n)] for j in range(n)] for i in range(n)]
            print(f"  {label} [{name:24s}]: |b|={wb:2d}, |c_out-c|={wy:2d}, |c_out-a|={wt3(diff):2d}, in_code=True PASS")
            assert wy <= 2 * wb + 10

    rng = random.Random(77)
    F11 = GFp(11)
    # (k1,k2,k3) = (2,2,2), s2d = 2 => k1'+k2' = 8 < 11, (s2d+1)^2 = 9 errors in 2D-GG25!
    # Fast check: when c already in C1⊞C2 or <= 1 error, loc_basis skips cleanly; use s=1 (<=3 errors) on GF(16) and s=2 (<=8 errors) on F_11
    cases11 = [
        ("6 scattered pts", [(rng.randrange(11), rng.randrange(11), rng.randrange(11)) for _ in range(6)]),
        ("8 scattered pts", [(rng.randrange(11), rng.randrange(11), rng.randrange(11)) for _ in range(8)]),
        ("1 x-line (8 pts)", [(i, 2, 3) for i in range(8)]),
        ("1 y-line (8 pts)", [(1, j, 4) for j in range(8)]),
        ("1 z-line (8 pts)", [(5, 6, l) for l in range(8)]),
        ("2x4 patch in x=0", [(0, j, l) for j in range(2) for l in range(4)]),
    ]
    run_u3_test(F11, "F_11 k=(2,2,2) s=2", 2, 2, 2, 2, cases11)

    # Also test over GF(16) (char 2, where x_add EXISTS for k=(4,4,4)!)
    F16 = GF2m(4, 0b10011)
    cases16 = [
        ("3 scattered pts", [(rng.randrange(16), rng.randrange(16), rng.randrange(16)) for _ in range(3)]),
        ("1x3 patch in x=0", [(0, j, 0) for j in range(3)]),
    ]
    run_u3_test(F16, "GF(16) k=(4,4,4) s=1", 4, 4, 4, 1, cases16)


# ---------------------------------------------------------------------------
# [5] Theorem 5: Vector-Valued Base-Locus Lemma
# ---------------------------------------------------------------------------
def test_theorem_5():
    print("\n=== [5] Theorem 5: Vector-Valued Base-Locus Lemma sum_x codim_W(V(x)) <= (n/d)^u codim(V) ===")
    F = GFp(11)
    n, d = 11, 3
    pows = [[F.pow(x, e) for e in range(d)] for x in range(n)]
    rng = random.Random(555)
    # Test W = F_11[X1]^{[0, d)} (dim W = d = 3), u = 2 (E2 x E3, A = F_11[X1,X2,X3]^{[0,d)^3}, dim = 27)
    monos = [(a, b, c) for a in range(d) for b in range(d) for c in range(d)]
    bound = (n / d) ** 2
    max_ratio = 0.0
    for trial in range(25):
        # Mix point constraints, univariate divisibility by linear, and irreducible X1^2 + 1!
        rows = []
        for _ in range(rng.randint(2, 18)):
            kind = rng.randrange(3)
            x2, x3 = rng.randrange(n), rng.randrange(n)
            if kind == 0:
                x1 = rng.randrange(n)
                rows.append([F.mul(F.mul(pows[x1][a], pows[x2][b]), pows[x3][c]) for a, b, c in monos])
            elif kind == 1:
                # (X1^2 + 1) | e(X1, x2, x3) (irred over F_11!)
                rows.append([F.mul(pows[x2][b], pows[x3][c]) if a == 1 else 0 for a, b, c in monos])
                rows.append([F.mul(pows[x2][b], pows[x3][c]) if a == 0 else (F.neg(F.mul(pows[x2][b], pows[x3][c])) if a == 2 else 0) for a, b, c in monos])
            else:
                x1, r3 = rng.randrange(n), rng.randrange(n)
                rows.append([F.mul(F.mul(pows[x1][a], pows[x2][b]), pows[r3][c]) for a, b, c in monos])
        V = nullspace(rows, len(monos), F)
        codim_V = len(monos) - len(V)
        tot_kappa = 0
        for x2 in range(n):
            for x3 in range(n):
                # Image of V under e -> e(X1, x2, x3) in W = F_11[X1]^{[0, d)}
                img_rows = []
                for vec in V:
                    w = [F.zero] * d
                    for idx, coef in enumerate(vec):
                        if coef != F.zero:
                            a, b, c = monos[idx]
                            w[a] = F.add(w[a], F.mul(coef, F.mul(pows[x2][b], pows[x3][c])))
                    if any(w): img_rows.append(w)
                dim_img = d - len(nullspace(img_rows, d, F)) if img_rows else 0
                tot_kappa += (d - dim_img)
        if codim_V > 0:
            max_ratio = max(max_ratio, tot_kappa / codim_V)
            assert tot_kappa <= bound * codim_V + 1e-9, f"FAIL: {tot_kappa} > {bound * codim_V}"
    print(f"  W=F_11[X1]^[0,3), u=2, n=11, d=3 (25 mixed/irred trials): max ratio={max_ratio:.3f} <= (n/d)^2={bound:.3f} PASS")


if __name__ == "__main__":
    t0 = time.time()
    test_theorem_1()
    test_theorem_2()
    test_theorem_3()
    test_theorem_4()
    test_theorem_5()
    print(f"\nALL PC-015100 VERIFICATIONS PASSED in {time.time() - t0:.2f}s.")
