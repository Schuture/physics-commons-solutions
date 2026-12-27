#!/usr/bin/env python3
"""
Verification suite for PC-015100:
  [1] Theorem 1: All-characteristic u=3 quantum distance collapse (d_X, d_Z <= q^2 = N^{2/3})
      of valid GG25-rate-sum Q_1 x Q_2 x Q_3 over F_{p^m} for all primes p >= 2,
      plus direct GF(16) and GF(9) stabilizer & dual logical <L_X, x_add> checks,
      plus u=4 over GF(32).
  [2] Theorem 2: Extensions of Ding-Hsieh (2611.08172) Prop. 4.18 to char-2 u >= 3
      (rate-sum u/2^{u-1} -> 0), odd primes p ≡ 2 (mod 3) (rate-sum -> 1 - 1/(2p)),
      p ≡ 1 (mod 3) check, and BGV Def. 4.1 u=3 supercode relaxation barrier.
  [3A] Theorem 3A: Asymmetric-regime poly(n, log q)-time delta-decoder for arbitrary
      BGV Def. 4.1 codes at u=2 (Z-decoding, true X-decoding via explicit BGV Lemma 4.3
      dual beta'_i, simultaneous Z+X on the same code over F_{17^2}, u=2 diagonal
      supercode barrier at symmetric k=n/2, l=3n/4, and feasible-region audit against
      BGV Lemma 6.7).
  [3B] Theorem 3B: Direct-\widetilde{Q}_Z' poly(n, log q)-time delta-decoder for BGV
      Thm. 4.2 tower-field codes at u=2 covering symmetric k=n/2, l=3n/4 (both Z- and
      true X-decoding over F_{13} < F_{13^3} < F_{13^9}, adversarial patterns, and
      Claim-6 rational-pole tests over F_{11} < F_{11^3} < F_{11^9}).
  [4] Theorem 4: End-to-end unconditional classical sum-code (C_1+C_2+C_3 only)
      d_0 = Omega_eps(n^2) alpha-decoder (H_3^+ lift + 2D-GG25 on P_{2,x2} +
      2D-GG25 on P_{1,x1}) on F_11 and GF(16) (including explicit codeword a = x_add)
      using actual 2D-GG25 Alg. 1 + 2 + 3, plus an explicit F_11 u=3 quantum
      subsystem-code diagnostic demonstrating that Theorem 4 does NOT recover
      the error or the logical coset (returning c_out outside Q_Z' and violating
      Z-stabilizers on a single z-line error).
  [5] Theorem 5: Vector-Valued Base-Locus Lemma numerical checks (u=2 over F_11 and
      u=3 over F_5), plus end-to-end F_11 verification of Theorem 5.2 Part (1)
      (2-stage Algorithm 2 with all 3/3 pairs + Case C cancellation and 2D-augmented
      Algorithm 3 with active 2D plane peeling) and Part (2) (2-stage plain-RS
      quantum Algorithm 4 with active Step 2B coset restoration).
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


class GFpn:
    """Explicit extension field F_p[z] / (mod_poly) represented as degree-d tuples."""
    def __init__(self, p, mod_poly):
        self.p = p
        self.deg = len(mod_poly) - 1
        assert mod_poly[-1] == 1
        self.mod = mod_poly[:-1]
        self.zero = (0,) * self.deg
        self.one = (1,) + (0,) * (self.deg - 1)

    def from_base(self, a):
        return (a % self.p,) + (0,) * (self.deg - 1)

    def add(self, a, b):
        p = self.p
        return tuple((x + y) % p for x, y in zip(a, b))

    def sub(self, a, b):
        p = self.p
        return tuple((x - y) % p for x, y in zip(a, b))

    def neg(self, a):
        p = self.p
        return tuple((-x) % p for x in a)

    def mul(self, a, b):
        p = self.p
        d = self.deg
        res = [0] * (2 * d - 1)
        for i, ai in enumerate(a):
            if ai == 0: continue
            for j, bj in enumerate(b):
                if bj == 0: continue
                res[i + j] = (res[i + j] + ai * bj) % p
        for k in range(2 * d - 2, d - 1, -1):
            c = res[k]
            if c == 0: continue
            sh = k - d
            for i in range(d):
                if self.mod[i]:
                    res[sh + i] = (res[sh + i] - c * self.mod[i]) % p
        return tuple(res[:d])

    def inv(self, a):
        assert a != self.zero
        p = self.p
        def trim(v):
            while v and v[-1] == 0: v.pop()
            return v
        r0 = list(self.mod) + [1]
        r1 = trim(list(a))
        t0, t1 = [0], [1]
        while r1:
            dr1 = len(r1) - 1
            inv_l = pow(r1[-1], p - 2, p)
            rem = list(r0)
            q = [0] * max(1, len(rem) - dr1)
            while len(rem) - 1 >= dr1:
                c = (rem[-1] * inv_l) % p
                sh = len(rem) - 1 - dr1
                q[sh] = c
                for i in range(dr1 + 1):
                    rem[sh + i] = (rem[sh + i] - c * r1[i]) % p
                trim(rem)
            trim(q)
            nt = list(t0) + [0] * max(0, len(q) + len(t1) - len(t0))
            for i, qi in enumerate(q):
                if qi == 0: continue
                for j, tj in enumerate(t1):
                    nt[i + j] = (nt[i + j] - qi * tj) % p
            trim(nt)
            r0, r1 = r1, rem
            t0, t1 = t1, nt
        assert len(r0) == 1
        sc = pow(r0[0], p - 2, p)
        out = [(c * sc) % p for c in t0]
        out += [0] * (self.deg - len(out))
        return tuple(out[:self.deg])

    def pow(self, a, e):
        r = self.one
        b = a
        while e:
            if e & 1: r = self.mul(r, b)
            b = self.mul(b, b)
            e >>= 1
        return r

    def rand_elem(self, rng):
        return tuple(rng.randrange(self.p) for _ in range(self.deg))

    def rand_nonzero(self, rng):
        while True:
            x = self.rand_elem(rng)
            if x != self.zero:
                return x


def is_irred_mod_p(poly, p):
    """Rabin irreducibility test over F_p for monic small-degree polynomials."""
    d = len(poly) - 1
    def trim(v):
        while v and v[-1] == 0: v.pop()
        return v
    def pmod(a, b):
        a = trim(list(a))
        db = len(b) - 1
        inv_l = pow(b[-1], p - 2, p)
        while len(a) - 1 >= db:
            c = (a[-1] * inv_l) % p
            sh = len(a) - 1 - db
            for i in range(db + 1):
                a[sh + i] = (a[sh + i] - c * b[i]) % p
            trim(a)
        return a
    def pmul_mod(a, b, m):
        res = [0] * (len(a) + len(b))
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % p
        return pmod(res, m)
    def ppow_mod(a, e, m):
        r = [1]
        b = pmod(a, m)
        while e:
            if e & 1: r = pmul_mod(r, b, m)
            b = pmul_mod(b, b, m)
            e >>= 1
        return r
    def pgcd(a, b):
        a, b = trim(list(a)), trim(list(b))
        while b:
            a, b = b, pmod(a, b)
        return a
    x_pd = ppow_mod([0, 1], p ** d, poly)
    diff = [(x_pd[i] if i < len(x_pd) else 0) - (1 if i == 1 else 0) for i in range(max(len(x_pd), 2))]
    if pmod([c % p for c in diff], poly):
        return False
    for r in [2, 3, 5, 7]:
        if d % r == 0:
            xp = ppow_mod([0, 1], p ** (d // r), poly)
            df = [(xp[i] if i < len(xp) else 0) - (1 if i == 1 else 0) for i in range(max(len(xp), 2))]
            if len(pgcd([c % p for c in df], poly)) > 1:
                return False
    return True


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
# [1] Theorem 1: All-characteristic u=3 quantum distance collapse
# ---------------------------------------------------------------------------
def test_theorem_1():
    print("=== [1] Theorem 1: All-characteristic u=3 quantum distance collapse (all primes p >= 2) ===")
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
    for u, m in [(3, 5), (4, 5), (4, 6), (5, 6), (6, 7)]:
        q = 1 << m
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
        # Exhaustive converse upper-bound check on tractable sizes u^m <= 5000
        if u ** m <= 5000:
            best_u = 0
            for mask in range(u ** m):
                es = [0] * u
                x = mask
                for bit in range(m):
                    es[x % u] |= (1 << bit)
                    x //= u
                if min(es) > best_u:
                    best_u = min(es)
            assert best_u == expected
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
            expected_m = ((2 * p - 1) * (p ** (m - 1)) - 3) // 6
            assert best == expected_m and best / q <= lim and 3 * k_fail < q
            print(f"  p={p:2d} (≡2 mod 3), q={q:3d}: M_q^*={best:3d}, 3k/q={3*k_fail/q:.4f} (asymp lim {3*lim:.4f} < 1) PASS")
        else:
            assert best == (q - 1) // 3
            print(f"  p={p:2d} (≡1 mod 3), q={q:3d}: M_q^*={best:3d} = (q-1)/3 PASS")

    # (c) BGV u=3 supercode relaxation barrier (q_0 = 64 and q_0 = 1024)
    for q0, l1mk1, l2mk2, l3, l1, l2, k3 in [
        (64, 16, 16, 48, 48, 48, 32),      # BGV symmetric k=n/2, l=3n/4
        (1024, 266, 266, 410, 983, 983, 205),  # rate-sum 942/1024 = 0.920 < 1!
    ]:
        assert 1 <= k3 <= l3 and l1mk1 < q0 // 2 and l2mk2 < q0 // 2
        dZ_lb = (q0 - l1 + 1) * (q0 - l2 + 1) * (q0 - l3 + 1)
        wt_xadd = q0 * q0
        M_star = q0 // 4 - 1
        assert l1mk1 - 1 >= M_star and l2mk2 - 1 >= M_star and l3 - 1 >= M_star
        assert wt_xadd < dZ_lb
        print(f"  BGV u=3 supercode barrier q0={q0:4d}: rate-sum={(l1mk1+l2mk2+l3)/q0:.3f}, wt(g1g2 xadd)={wt_xadd} < d_Z>={dZ_lb} PASS")

    # Direct finite-field verification of Theorem 2(3) on E_i = F_8 < F_64 (k=4, l=6, random nonzero twists)
    F64 = GF2m(6, 0b1000011)
    E8 = [0] + [F64.pow(2, 9 * t) for t in range(7)]
    E8_set = set(E8)
    assert len(E8_set) == 8 and all(F64.add(a, b) in E8_set and F64.mul(a, b) in E8_set for a in E8 for b in E8)
    rng2 = random.Random(203)
    out8 = [x for x in F64.elems if x not in E8_set]
    A1_8, A2_8, A3_8 = out8[0:4], out8[4:8], out8[8:12]
    k8, l8, n8 = 4, 6, 8
    b1_8 = [1 + rng2.randrange(63) for _ in range(n8)]
    b2_8 = [1 + rng2.randrange(63) for _ in range(n8)]
    b3_8 = [1 + rng2.randrange(63) for _ in range(n8)]
    g1_8_ev = [p_eval(p_from_roots(A1_8, F64), x, F64) for x in E8]
    g2_8_ev = [p_eval(p_from_roots(A2_8, F64), x, F64) for x in E8]
    g3_8_ev = [p_eval(p_from_roots(A3_8, F64), x, F64) for x in E8]
    v8 = rs_dual_multipliers(E8, F64)
    bp1_8 = [F64.mul(v8[i], F64.inv(F64.mul(b1_8[i], g1_8_ev[i]))) for i in range(n8)]
    bp2_8 = [F64.mul(v8[i], F64.inv(F64.mul(b2_8[i], g2_8_ev[i]))) for i in range(n8)]
    bp3_8 = [F64.mul(v8[i], F64.inv(F64.mul(b3_8[i], g3_8_ev[i]))) for i in range(n8)]
    pows8 = [[F64.pow(x, e) for e in range(n8)] for x in E8]
    w8 = [[[F64.mul(F64.mul(F64.mul(b1_8[i], g1_8_ev[i]), F64.mul(b2_8[j], g2_8_ev[j])), b3_8[r])
            if (E8[i] ^ E8[j] ^ E8[r]) == 0 else 0
            for r in range(n8)] for j in range(n8)] for i in range(n8)]
    assert sum(1 for i in range(n8) for j in range(n8) for r in range(n8) if w8[i][j][r]) == 64
    for a1 in range(n8 + k8 - l8):
        for a2 in range(n8 + k8 - l8):
            for a3 in range(n8 - l8):
                acc = 0
                for i in range(n8):
                    c1 = F64.mul(bp1_8[i], pows8[i][a1])
                    for j in range(n8):
                        c12 = F64.mul(c1, F64.mul(bp2_8[j], pows8[j][a2]))
                        for r in range(n8):
                            if w8[i][j][r]:
                                acc ^= F64.mul(F64.mul(c12, F64.mul(bp3_8[r], F64.mul(g3_8_ev[r], pows8[r][a3]))), w8[i][j][r])
                assert acc == 0
    qx_nz8 = 0
    for a1 in range(n8 + k8 - l8):
        for a2 in range(n8 + k8 - l8):
            for a3 in range(n8 + k8 - l8):
                acc = 0
                for i in range(n8):
                    c1 = F64.mul(bp1_8[i], pows8[i][a1])
                    for j in range(n8):
                        c12 = F64.mul(c1, F64.mul(bp2_8[j], pows8[j][a2]))
                        for r in range(n8):
                            if w8[i][j][r]:
                                acc ^= F64.mul(F64.mul(c12, F64.mul(bp3_8[r], pows8[r][a3])), w8[i][j][r])
                if acc != 0: qx_nz8 += 1
    zstab_nz8 = 0
    for a1 in range(n8 - l8):
        for a2 in range(n8 + k8 - l8):
            for a3 in range(n8 + k8 - l8):
                acc = 0
                for i in range(n8):
                    c1 = F64.mul(bp1_8[i], F64.mul(g1_8_ev[i], pows8[i][a1]))
                    for j in range(n8):
                        c12 = F64.mul(c1, F64.mul(bp2_8[j], pows8[j][a2]))
                        for r in range(n8):
                            if w8[i][j][r]:
                                acc ^= F64.mul(F64.mul(c12, F64.mul(bp3_8[r], pows8[r][a3])), w8[i][j][r])
                if acc != 0: zstab_nz8 += 1
    for b1 in range(k8):
        for b2 in range(n8 - l8):
            for b3 in range(n8 + k8 - l8):
                acc = 0
                for i in range(n8):
                    c1 = F64.mul(bp1_8[i], pows8[i][b1])
                    for j in range(n8):
                        c12 = F64.mul(c1, F64.mul(bp2_8[j], F64.mul(g2_8_ev[j], pows8[j][b2])))
                        for r in range(n8):
                            if w8[i][j][r]:
                                acc ^= F64.mul(F64.mul(c12, F64.mul(bp3_8[r], pows8[r][b3])), w8[i][j][r])
                if acc != 0: zstab_nz8 += 1
    assert qx_nz8 == 32 and zstab_nz8 == 48
    print(f"  BGV u=3 direct F_8<F_64 check (k=4,l=6): wt(w)=64, ALL 72 supercode checks=0, Q_X nz={qx_nz8}/216, Z-stabs violated={zstab_nz8}/152 PASS")


# ---------------------------------------------------------------------------
# [3A] Theorem 3A: Asymmetric-regime BGV Def. 4.1 u=2 decoder + diagonal barrier
# ---------------------------------------------------------------------------
def test_theorem_3a():
    print("\n=== [3A] Theorem 3A: Asymmetric-regime BGV Def. 4.1 u=2 decoder & diagonal barrier ===")
    rng = random.Random(2026)

    def run_bgv_3a_instance(F, E1, E2, A1, A2, beta1, beta2, l1, l2, s, trials, direction_label, coset_label):
        n = len(E1)
        k1, k2 = len(A1), len(A2)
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

        def in_prime(c_arr):
            u = [[F.mul(c_arr[i][j], F.inv(F.mul(beta1[i], beta2[j]))) for j in range(n)] for i in range(n)]
            co = to_bivar(u)
            for j2 in range(l2, n):
                poly1 = p_trim([co[j1][j2] for j1 in range(n)], F)
                if not poly1: continue
                q, r = p_divmod(poly1, g1, F)
                if r or len(q) > l1 - k1: return False
            for j1 in range(l1, n):
                poly2 = p_trim([co[j1][j2] for j2 in range(n)], F)
                if not poly2: continue
                q, r = p_divmod(poly2, g2, F)
                if r or len(q) > l2 - k2: return False
            return True

        def in_perp(c_arr):
            if not in_prime(c_arr):
                return False
            u = [[F.mul(c_arr[i][j], F.inv(F.mul(beta1[i], beta2[j]))) for j in range(n)] for i in range(n)]
            co = to_bivar(u)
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

        def decode_one_side(c_arr):
            c_sc = [[F.mul(c_arr[i][j], F.inv(F.mul(F.mul(beta1[i], g1_ev[i]), beta2[j]))) for j in range(n)] for i in range(n)]
            c0_sc = gg25_2d_decode(c_sc, E1, E2, l1 - k1, l2, s, F)
            F_ev = [[F.mul(c0_sc[i][j], g1_ev[i]) for j in range(n)] for i in range(n)]
            co = to_bivar(F_ev)
            r_at_A2 = []
            for a2 in A2:
                ev1 = [F.zero] * n
                for i in range(n):
                    acc = F.zero
                    p2 = F.one
                    for j2 in range(l2):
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
            out = [[F.zero] * n for _ in range(n)]
            for i in range(n):
                ri_poly = lagrange_interp(A2, [r_at_A2[t][i] for t in range(k2)], F)
                for j in range(n):
                    rv = p_eval(ri_poly, E2[j], F)
                    out[i][j] = F.mul(F.mul(beta1[i], beta2[j]), F.sub(F_ev[i][j], rv))
            return out

        u_tilde = [[F.zero] * n for _ in range(n)]
        for j1 in range(l1):
            for j2 in range(l2):
                cf = F.elems[rng.randrange(F.q)]
                for i in range(n):
                    t1 = F.mul(cf, pows1[i][j1])
                    for j in range(n):
                        u_tilde[i][j] = F.add(u_tilde[i][j], F.mul(t1, pows2[j][j2]))
        for j1 in range(l1 - k1):
            for j2 in range(n):
                cf = F.elems[rng.randrange(F.q)]
                for i in range(n):
                    t1 = F.mul(cf, F.mul(g1_ev[i], pows1[i][j1]))
                    for j in range(n):
                        u_tilde[i][j] = F.add(u_tilde[i][j], F.mul(t1, pows2[j][j2]))
        for j1 in range(n):
            for j2 in range(l2 - k2):
                cf = F.elems[rng.randrange(F.q)]
                for i in range(n):
                    t1 = F.mul(cf, pows1[i][j1])
                    for j in range(n):
                        u_tilde[i][j] = F.add(u_tilde[i][j], F.mul(t1, F.mul(g2_ev[j], pows2[j][j2])))
        c_tilde = [[F.mul(F.mul(beta1[i], beta2[j]), u_tilde[i][j]) for j in range(n)] for i in range(n)]
        assert in_prime(c_tilde)
        ok = 0
        for tr in range(trials):
            nerr = 2 if tr < trials // 2 else 3
            c_cor = [list(r) for r in c_tilde]
            for i, j in rng.sample([(i, j) for i in range(n) for j in range(n)], nerr):
                c_cor[i][j] = F.add(c_cor[i][j], F.elems[1 + rng.randrange(F.q - 1)])
            c_out = decode_one_side(c_cor)
            diff = [[F.sub(c_out[i][j], c_tilde[i][j]) for j in range(n)] for i in range(n)]
            assert in_prime(c_out) and in_perp(diff)
            ok += 1
        print(f"  {direction_label}: {ok}/{trials} trials EXACT coset recovery in {coset_label} PASS")

    def verify_lemma43_dual(F, E1, E2, A1, A2, beta1, beta2, l1, l2):
        n = len(E1)
        k1, k2 = len(A1), len(A2)
        l1p, l2p = n + k1 - l1, n + k2 - l2
        g1 = p_from_roots(A1, F)
        g2 = p_from_roots(A2, F)
        g1_ev = [p_eval(g1, x, F) for x in E1]
        g2_ev = [p_eval(g2, x, F) for x in E2]
        v1 = rs_dual_multipliers(E1, F)
        v2 = rs_dual_multipliers(E2, F)
        bp1 = [F.mul(v1[i], F.inv(F.mul(beta1[i], g1_ev[i]))) for i in range(n)]
        bp2 = [F.mul(v2[j], F.inv(F.mul(beta2[j], g2_ev[j]))) for j in range(n)]
        pows1 = [[F.pow(x, e) for e in range(n)] for x in E1]
        pows2 = [[F.pow(x, e) for e in range(n)] for x in E2]
        for kk, ll, llp, g_ev, b_c, bp_c, pw in [
            (k1, l1, l1p, g1_ev, beta1, bp1, pows1),
            (k2, l2, l2p, g2_ev, beta2, bp2, pows2),
        ]:
            for a in range(ll - kk):
                for b in range(llp):
                    acc = F.zero
                    for i in range(n):
                        acc = F.add(acc, F.mul(F.mul(b_c[i], F.mul(g_ev[i], pw[i][a])), F.mul(bp_c[i], pw[i][b])))
                    assert acc == F.zero
            for a in range(ll):
                for b in range(llp - kk):
                    acc = F.zero
                    for i in range(n):
                        acc = F.add(acc, F.mul(F.mul(b_c[i], pw[i][a]), F.mul(bp_c[i], F.mul(g_ev[i], pw[i][b]))))
                    assert acc == F.zero
        return bp1, bp2, l1p, l2p

    # (1) F_{13^2}: Z-dir k=(8,4), l=(10,7) and true X-dir on k=(8,3), l=(11,8) via explicit Lemma 4.3 beta'_i
    F13 = GFp2(13, 2)
    E13 = [(i, 0) for i in range(13)]
    b1_13 = [F13.elems[1 + rng.randrange(F13.q - 1)] for _ in range(13)]
    b2_13 = [F13.elems[1 + rng.randrange(F13.q - 1)] for _ in range(13)]
    run_bgv_3a_instance(F13, E13, E13, [(i, 1) for i in range(8)], [(i, 1) for i in range(4)],
                        b1_13, b2_13, 10, 7, 1, 10,
                        "F_{13^2} Z-dir k=(8,4) l=(10,7) (sum=9, s=1)", "Q_Z'/Q_X^perp")
    A1_x, A2_x = [(i, 1) for i in range(8)], [(i, 1) for i in range(3)]
    bp1_13, bp2_13, l1p_13, l2p_13 = verify_lemma43_dual(F13, E13, E13, A1_x, A2_x, b1_13, b2_13, 11, 8)
    run_bgv_3a_instance(F13, E13, E13, A1_x, A2_x, bp1_13, bp2_13, l1p_13, l2p_13, 1, 10,
                        "F_{13^2} true X-dir k=(8,3) l=(11,8) -> l'=(10,8) (s=1)", "Q_X'/Q_Z^perp")

    # (2) F_{17^2}: simultaneous Z- and true X-decoding on the EXACT SAME asymmetric code n=17, k=(10,3), l=(13,10)
    p17 = 17
    nqr17 = next(a for a in range(2, p17) if pow(a, (p17 - 1) // 2, p17) == p17 - 1)
    F17 = GFp2(p17, nqr17)
    E17 = [(i, 0) for i in range(17)]
    A1_17, A2_17 = [(i, 1) for i in range(10)], [(i, 1) for i in range(3)]
    b1_17 = [F17.elems[1 + rng.randrange(F17.q - 1)] for _ in range(17)]
    b2_17 = [F17.elems[1 + rng.randrange(F17.q - 1)] for _ in range(17)]
    bp1_17, bp2_17, l1p_17, l2p_17 = verify_lemma43_dual(F17, E17, E17, A1_17, A2_17, b1_17, b2_17, 13, 10)
    assert (l1p_17, l2p_17) == (14, 10)
    run_bgv_3a_instance(F17, E17, E17, A1_17, A2_17, b1_17, b2_17, 13, 10, 1, 5,
                        "F_{17^2} SAME code n=17 k=(10,3) l=(13,10) [Z-side]", "Q_Z'/Q_X^perp")
    run_bgv_3a_instance(F17, E17, E17, A1_17, A2_17, bp1_17, bp2_17, l1p_17, l2p_17, 1, 5,
                        "F_{17^2} SAME code n=17 k=(10,3) l=(13,10) [X-side, l'=(14,10)]", "Q_X'/Q_Z^perp")

    # (3) Remark 4.1: Explicit u=2 diagonal supercode barrier at symmetric n=16, k=(8,8), l=(12,12)
    n16, k16, l16 = 16, 8, 12
    E16 = [(i, 0) for i in range(n16)]
    A1_16 = [(i, 1) for i in range(k16)]
    A2_16 = [(i, 2) for i in range(k16)]
    b1_16 = [F17.elems[1 + rng.randrange(F17.q - 1)] for _ in range(n16)]
    b2_16 = [F17.elems[1 + rng.randrange(F17.q - 1)] for _ in range(n16)]
    g1_16 = p_from_roots(A1_16, F17)
    g2_16 = p_from_roots(A2_16, F17)
    g1_16_ev = [p_eval(g1_16, x, F17) for x in E16]
    g2_16_ev = [p_eval(g2_16, x, F17) for x in E16]
    v16 = rs_dual_multipliers(E16, F17)
    w_diag = [F17.mul(F17.mul(F17.mul(b1_16[i], g1_16_ev[i]), b2_16[i]), F17.inv(v16[i])) for i in range(n16)]
    assert all(x != F17.zero for x in w_diag)
    bp1_16 = [F17.mul(v16[i], F17.inv(F17.mul(b1_16[i], g1_16_ev[i]))) for i in range(n16)]
    bp2_16 = [F17.mul(v16[i], F17.inv(F17.mul(b2_16[i], g2_16_ev[i]))) for i in range(n16)]
    pows16 = [[F17.pow(x, e) for e in range(n16)] for x in E16]
    for a1 in range(n16 + k16 - l16):
        for a2 in range(n16 - l16):
            acc = F17.zero
            for i in range(n16):
                c1 = F17.mul(bp1_16[i], pows16[i][a1])
                c2 = F17.mul(bp2_16[i], F17.mul(g2_16_ev[i], pows16[i][a2]))
                acc = F17.add(acc, F17.mul(F17.mul(c1, c2), w_diag[i]))
            assert acc == F17.zero
    a2_0 = A2_16[0]
    q2_16, rem2_16 = p_divmod(g2_16, [F17.neg(a2_0), F17.one], F17)
    assert not rem2_16
    ip_diag = F17.zero
    for i in range(n16):
        c2 = F17.mul(bp2_16[i], p_eval(q2_16, E16[i], F17))
        ip_diag = F17.add(ip_diag, F17.mul(F17.mul(bp1_16[i], c2), w_diag[i]))
    PE_a2 = F17.one
    for x in E16:
        PE_a2 = F17.mul(PE_a2, F17.sub(a2_0, x))
    assert ip_diag == F17.neg(F17.inv(PE_a2)) and ip_diag != F17.zero
    # Directly check the 48 g1-family Z-stabilizers in (Q_Z')^perp = Q_Z^perp cap Q_X to prove w_diag not in Q_Z' on this F_{17^2} instance
    zstab_viol16 = 0
    for a1 in range(n16 - l16):
        for a2 in range(n16 + k16 - l16):
            acc = F17.zero
            for i in range(n16):
                c1 = F17.mul(bp1_16[i], F17.mul(g1_16_ev[i], pows16[i][a1]))
                c2 = F17.mul(bp2_16[i], pows16[i][a2])
                acc = F17.add(acc, F17.mul(F17.mul(c1, c2), w_diag[i]))
            if acc != F17.zero:
                zstab_viol16 += 1
    assert zstab_viol16 > 0
    print(f"  u=2 diagonal supercode barrier n=16 k=(8,8) l=(12,12): wt=16, all 48 supercode checks=0, <L_X,w>={ip_diag} == -P_E(a2)^-1 != 0, Z-stabs violated={zstab_viol16}/80 (w not in Q_Z') PASS")

    # (4) Exact parameter-region audit: Theorem 3A vs Theorem 3B across key BGV regimes (n=160)
    N_chk = 160
    def feas_3a(k1, k2, l1, l2):
        z12 = ((l1 - k1) + l2 < N_chk) and (l1 < N_chk)
        z21 = ((l2 - k2) + l1 < N_chk) and (l2 < N_chk)
        x12 = (l1 + l2 - k2 > N_chk) and (l1 - k1 > 0)
        x21 = (l1 + l2 - k1 > N_chk) and (l2 - k2 > 0)
        return (z12 or z21), (x12 or x21), ((z12 and x12) or (z21 and x21))
    def feas_3b(k1, k2, l1, l2):
        z = ((l1 - k1) + (l2 - k2) < N_chk) and (l1 < N_chk) and (l2 < N_chk)
        x = ((N_chk - l1) + (N_chk - l2) < N_chk) and (l1 > k1) and (l2 > k2)
        return z, x, (z and x)
    audit_cases = [
        ("Asym Thm3A (0.6,0.3)/(0.8,0.65)", 96, 48, 128, 104, (True, True, True), (True, True, True)),
        ("Sym k=n/2, l=3n/4", 80, 80, 120, 120, (False, False, False), (True, True, True)),
        ("BGV Lem6.7 k=n/8, l=n/4 (CCX in)", 20, 20, 40, 40, (True, False, False), (True, False, False)),
        ("BGV Lem6.7 k=n/8, l=n/2 (CCX out)", 20, 20, 80, 80, (True, False, False), (True, False, False)),
        ("BGV Lem6.7 k=n/8, l=3n/4+k (H dual)", 20, 20, 140, 140, (False, True, False), (False, True, False)),
        ("BGV Lem6.7 k=n/8, l=(n+k)/2 (mid)", 20, 20, 90, 90, (False, False, False), (True, True, True)),
    ]
    for name, k1, k2, l1, l2, exp3a, exp3b in audit_cases:
        r3a = feas_3a(k1, k2, l1, l2)
        r3b = feas_3b(k1, k2, l1, l2)
        assert r3a == exp3a and r3b == exp3b, f"Audit mismatch on {name}: {r3a} vs {exp3a}, {r3b} vs {exp3b}"
    print(f"  Feasible-region audit (n={N_chk}, 6 benchmark BGV regimes, Thm 3A vs Thm 3B): ALL 6/6 exact PASS")

    # (5) Adversarial row error exercising Steps 3-5 (A2-quotient projection with nonzero r_{a2}) on F_{17^2}
    rng_3a_adv = random.Random(3017)
    n_a, k1_a, k2_a, l1_a, l2_a = 17, 10, 3, 13, 10
    g1_17 = p_from_roots(A1_17, F17)
    g2_17 = p_from_roots(A2_17, F17)
    g1_17_ev = [p_eval(g1_17, x, F17) for x in E17]
    g2_17_ev = [p_eval(g2_17, x, F17) for x in E17]
    pows17 = [[F17.pow(x, e) for e in range(n_a)] for x in E17]
    V17_inv = vandermonde_inv(E17, F17)
    def to_bivar17(arr):
        tmp = [[F17.zero] * n_a for _ in range(n_a)]
        for i in range(n_a):
            for b in range(n_a):
                acc = F17.zero
                for j in range(n_a):
                    if arr[i][j] != F17.zero:
                        acc = F17.add(acc, F17.mul(V17_inv[b][j], arr[i][j]))
                tmp[i][b] = acc
        co = [[F17.zero] * n_a for _ in range(n_a)]
        for b in range(n_a):
            for a in range(n_a):
                acc = F17.zero
                for i in range(n_a):
                    if tmp[i][b] != F17.zero:
                        acc = F17.add(acc, F17.mul(V17_inv[a][i], tmp[i][b]))
                co[a][b] = acc
        return co
    def in_prime17(c_arr):
        u = [[F17.mul(c_arr[i][j], F17.inv(F17.mul(b1_17[i], b2_17[j]))) for j in range(n_a)] for i in range(n_a)]
        co = to_bivar17(u)
        for j2 in range(l2_a, n_a):
            poly1 = p_trim([co[j1][j2] for j1 in range(n_a)], F17)
            if not poly1: continue
            q, r = p_divmod(poly1, g1_17, F17)
            if r or len(q) > l1_a - k1_a: return False
        for j1 in range(l1_a, n_a):
            poly2 = p_trim([co[j1][j2] for j2 in range(n_a)], F17)
            if not poly2: continue
            q, r = p_divmod(poly2, g2_17, F17)
            if r or len(q) > l2_a - k2_a: return False
        return True
    def in_perp17(c_arr):
        if not in_prime17(c_arr): return False
        u = [[F17.mul(c_arr[i][j], F17.inv(F17.mul(b1_17[i], b2_17[j]))) for j in range(n_a)] for i in range(n_a)]
        co = to_bivar17(u)
        for a1 in A1_17:
            for a2 in A2_17:
                val = F17.zero
                for j1 in range(n_a):
                    p1 = F17.pow(a1, j1)
                    for j2 in range(n_a):
                        if co[j1][j2] != F17.zero:
                            val = F17.add(val, F17.mul(co[j1][j2], F17.mul(p1, F17.pow(a2, j2))))
                if val != F17.zero: return False
        return True
    u_t17 = [[F17.zero] * n_a for _ in range(n_a)]
    for j1 in range(l1_a):
        for j2 in range(l2_a):
            cf = F17.elems[rng_3a_adv.randrange(F17.q)]
            for i in range(n_a):
                t1 = F17.mul(cf, pows17[i][j1])
                for j in range(n_a):
                    u_t17[i][j] = F17.add(u_t17[i][j], F17.mul(t1, pows17[j][j2]))
    c_t17 = [[F17.mul(F17.mul(b1_17[i], b2_17[j]), u_t17[i][j]) for j in range(n_a)] for i in range(n_a)]
    rp_17 = [F17.elems[rng_3a_adv.randrange(F17.q)] for _ in range(l2_a)]
    rp_17[-1] = F17.one
    w2_17 = [p_eval(rp_17, E17[j], F17) for j in range(n_a)]
    c_cor17 = [list(r) for r in c_t17]
    for j in range(14):
        c_cor17[3][j] = F17.add(c_cor17[3][j], F17.mul(F17.mul(b1_17[3], g1_17_ev[3]), F17.mul(b2_17[j], w2_17[j])))
    c_sc17 = [[F17.mul(c_cor17[i][j], F17.inv(F17.mul(F17.mul(b1_17[i], g1_17_ev[i]), b2_17[j]))) for j in range(n_a)] for i in range(n_a)]
    c0_sc17 = gg25_2d_decode(c_sc17, E17, E17, l1_a - k1_a, l2_a, 1, F17)
    F_ev17 = [[F17.mul(c0_sc17[i][j], g1_17_ev[i]) for j in range(n_a)] for i in range(n_a)]
    pre_proj = [[F17.mul(F17.mul(b1_17[i], b2_17[j]), F_ev17[i][j]) for j in range(n_a)] for i in range(n_a)]
    assert not in_prime17(pre_proj)
    co17 = to_bivar17(F_ev17)
    r_A2_17 = []
    for a2 in A2_17:
        ev1 = [F17.zero] * n_a
        for i in range(n_a):
            acc = F17.zero
            p2 = F17.one
            for j2 in range(l2_a):
                val = F17.zero
                for j1 in range(n_a):
                    if co17[j1][j2] != F17.zero:
                        val = F17.add(val, F17.mul(co17[j1][j2], pows17[i][j1]))
                acc = F17.add(acc, F17.mul(val, p2))
                p2 = F17.mul(p2, a2)
            ev1[i] = acc
        cw17 = welch_berlekamp(E17, ev1, l1_a, F17)
        assert cw17 is not None
        r_A2_17.append([F17.sub(ev1[i], p_eval(cw17, E17[i], F17)) for i in range(n_a)])
    nz_r17 = [sum(1 for x in rv if x != F17.zero) for rv in r_A2_17]
    out17 = [[F17.zero] * n_a for _ in range(n_a)]
    for i in range(n_a):
        ri_p = lagrange_interp(A2_17, [r_A2_17[t][i] for t in range(k2_a)], F17)
        for j in range(n_a):
            out17[i][j] = F17.mul(F17.mul(b1_17[i], b2_17[j]), F17.sub(F_ev17[i][j], p_eval(ri_p, E17[j], F17)))
    diff17 = [[F17.sub(out17[i][j], c_t17[i][j]) for j in range(n_a)] for i in range(n_a)]
    assert nz_r17 == [1, 1, 1] and in_prime17(out17) and in_perp17(diff17)
    print(f"  F_{{17^2}} adversarial row error (wt 14, Step 3-5 active): pre-proj in_QZ'=False, nz(r_a2)={nz_r17}, post-proj EXACT coset PASS")


# ---------------------------------------------------------------------------
# [3B] Theorem 3B: Direct-\widetilde{Q}_Z' symmetric BGV Thm. 4.2 u=2 decoder
# ---------------------------------------------------------------------------
def test_theorem_3b():
    print("\n=== [3B] Theorem 3B: Direct-Q_tilde_Z' symmetric BGV Thm. 4.2 u=2 decoder ===")

    def build_tower_deg9(p):
        mod9 = None
        for a in range(1, p):
            for b in range(p):
                cand = [a, b, 0, 0, 0, 0, 0, 0, 0, 1]
                if is_irred_mod_p(cand, p):
                    mod9 = cand
                    break
            if mod9:
                break
        F = GFpn(p, mod9)
        z = (0, 1) + (0,) * 7
        alpha1 = F.pow(z, (p ** 9 - 1) // (p ** 3 - 1))
        alpha2 = z
        assert F.pow(alpha1, p ** 3) == alpha1 and F.pow(alpha1, p) != alpha1
        assert F.pow(alpha2, p ** 3) != alpha2 and F.pow(alpha2, p ** 6) != alpha2
        return F, alpha1, alpha2

    def make_direct_solver(F, E1, E2, A1, A2, beta1, beta2, l1, l2, s):
        n = len(E1)
        k1, k2 = len(A1), len(A2)
        pows1 = [[F.pow(x, e) for e in range(n)] for x in E1]
        pows2 = [[F.pow(x, e) for e in range(n)] for x in E2]
        v1 = rs_dual_multipliers(E1, F)
        v2 = rs_dual_multipliers(E2, F)
        g1 = p_from_roots(A1, F)
        g2 = p_from_roots(A2, F)
        g1_ev = [p_eval(g1, x, F) for x in E1]
        g2_ev = [p_eval(g2, x, F) for x in E2]
        bp1 = [F.mul(v1[i], F.inv(g1_ev[i])) for i in range(n)]
        bp2 = [F.mul(v2[j], F.inv(g2_ev[j])) for j in range(n)]
        L1 = n + k1 - (l1 + s)
        L2 = n + k2 - (l2 + s)
        h_vecs = []
        for a1 in range(L1 - k1):
            for a2 in range(L2):
                h_vecs.append([[F.mul(F.mul(bp1[i], F.mul(g1_ev[i], pows1[i][a1])),
                                      F.mul(bp2[j], pows2[j][a2])) for j in range(n)] for i in range(n)])
        for b1 in range(k1):
            for b2 in range(L2 - k2):
                h_vecs.append([[F.mul(F.mul(bp1[i], pows1[i][b1]),
                                      F.mul(bp2[j], F.mul(g2_ev[j], pows2[j][b2]))) for j in range(n)] for i in range(n)])
        assert len(h_vecs) == L1 * L2 - k1 * k2
        em = [(a, b) for a in range(s + 1) for b in range(s + 1)]

        def eval_e(vec, i, j):
            val = F.zero
            for idx, (a, b) in enumerate(em):
                if vec[idx] != F.zero:
                    val = F.add(val, F.mul(vec[idx], F.mul(pows1[i][a], pows2[j][b])))
            return val

        def slice_e(vec, axis, idx_fix):
            poly = [F.zero] * (s + 1)
            for t, (a, b) in enumerate(em):
                if vec[t] == F.zero: continue
                if axis == 0: poly[b] = F.add(poly[b], F.mul(vec[t], pows1[idx_fix][a]))
                else: poly[a] = F.add(poly[a], F.mul(vec[t], pows2[idx_fix][b]))
            return p_trim(poly, F)

        def loc_basis(u_arr, active_pts):
            aset = set(active_pts)
            inact = [(i, j) for i in range(n) for j in range(n) if (i, j) not in aset]
            if not inact:
                rows = []
                for h in h_vecs:
                    row = []
                    for ea, eb in em:
                        acc = F.zero
                        for i in range(n):
                            for j in range(n):
                                if u_arr[i][j] != F.zero and h[i][j] != F.zero:
                                    acc = F.add(acc, F.mul(F.mul(h[i][j], u_arr[i][j]),
                                                           F.mul(pows1[i][ea], pows2[j][eb])))
                        row.append(acc)
                    rows.append(row)
                return nullspace(rows, len(em), F)
            inact_rows = [[h[i][j] for h in h_vecs] for i, j in inact]
            hb = nullspace(inact_rows, len(h_vecs), F)
            eq_rows = []
            for coefs in hb:
                hc = []
                for i, j in active_pts:
                    val = F.zero
                    for idx, cf in enumerate(coefs):
                        if cf != F.zero:
                            val = F.add(val, F.mul(cf, h_vecs[idx][i][j]))
                    hc.append(F.mul(val, u_arr[i][j]))
                row = []
                for ea, eb in em:
                    acc = F.zero
                    for t, (i, j) in enumerate(active_pts):
                        if hc[t] != F.zero:
                            acc = F.add(acc, F.mul(hc[t], F.mul(pows1[i][ea], pows2[j][eb])))
                    row.append(acc)
                eq_rows.append(row)
            return nullspace(eq_rows, len(em), F)

        def decode_direct(c_arr, forced_e0=None):
            u = [[F.mul(c_arr[i][j], F.inv(F.mul(beta1[i], beta2[j]))) for j in range(n)] for i in range(n)]
            all_pts = [(i, j) for i in range(n) for j in range(n)]
            if forced_e0 is None:
                E0 = loc_basis(u, all_pts)
                assert E0, "No locator e0 found!"
                e0 = E0[0]
            else:
                e0 = forced_e0
                for h in h_vecs:
                    acc = F.zero
                    for i in range(n):
                        for j in range(n):
                            acc = F.add(acc, F.mul(h[i][j], F.mul(eval_e(e0, i, j), u[i][j])))
                    assert acc == F.zero, "Forced e0 fails e0 * u in Q_tilde_Z'!"
            supp = {(i, j) for i in range(n) for j in range(n) if eval_e(e0, i, j) != F.zero}
            E1p = {i for i in range(n) if slice_e(e0, 0, i)}
            E2p = {j for j in range(n) if slice_e(e0, 1, j)}
            act1 = [(i, j) for i in E1p for j in E2p if (i, j) in supp]
            B1 = loc_basis(u, act1)
            g1_d = {}
            for i in E1p:
                g = []
                for vec in B1:
                    g = p_gcd(g, slice_e(vec, 0, i), F)
                    if len(g) == 1: break
                g1_d[i] = g
            g2_d = {}
            for j in E2p:
                g = []
                for vec in B1:
                    g = p_gcd(g, slice_e(vec, 1, j), F)
                    if len(g) == 1: break
                g2_d[j] = g
            while True:
                found = None
                for i in E1p:
                    for j in E2p:
                        if (g1_d[i] and p_eval(g1_d[i], E2[j], F) == F.zero) or (g2_d[j] and p_eval(g2_d[j], E1[i], F) == F.zero):
                            found = (i, j)
                            break
                    if found: break
                if not found: break
                E1p.discard(found[0])
                E2p.discard(found[1])
            act2 = [(i, j) for i in E1p for j in E2p if (i, j) in supp]
            B2 = loc_basis(u, act2)
            g1p = {}
            for i in E1p:
                g = []
                for vec in B2:
                    g = p_gcd(g, slice_e(vec, 0, i), F)
                    if len(g) == 1: break
                g1p[i] = g
            g2p = {}
            for j in E2p:
                g = []
                for vec in B2:
                    g = p_gcd(g, slice_e(vec, 1, j), F)
                    if len(g) == 1: break
                g2p[j] = g
            E1p = {i for i in E1p if len(g1p[i]) == 1}
            E2p = {j for j in E2p if len(g2p[j]) == 1}
            act3 = [(i, j) for i in E1p for j in E2p if (i, j) in supp]
            m_idx = [(a, b) for a in range(k1) for b in range(k2)]
            b1_idx = [(a, b) for a in range(l1 + s - k1) for b in range(n)]
            b2_idx = [(a, b) for a in range(n) for b in range(l2 + s - k2)]
            ncols = len(m_idx) + len(b1_idx) + len(b2_idx)
            rows, rhs = [], []
            for i, j in act3:
                row = [F.mul(pows1[i][a], pows2[j][b]) for a, b in m_idx]
                row += [F.mul(F.mul(g1_ev[i], pows1[i][a]), pows2[j][b]) for a, b in b1_idx]
                row += [F.mul(pows1[i][a], F.mul(g2_ev[j], pows2[j][b])) for a, b in b2_idx]
                rows.append(row)
                rhs.append(u[i][j])
            sol = solve_lin(rows, rhs, ncols, F)
            assert sol is not None, "Line 11 linear system failed!"
            return sol[:len(m_idx)], g1p, E1p, em

        return decode_direct, g1_ev, g2_ev, pows1, pows2, v1, v2

    # (1) Symmetric benchmark k=n/2, l=3n/4: n=12, k=(6,6), l=(9,9), s=1 over F_{13} < F_{13^3} < F_{13^9}
    F13t, a1_13, a2_13 = build_tower_deg9(13)
    n12, k12, l12, s12 = 12, 6, 9, 1
    E12 = [F13t.from_base(i) for i in range(n12)]
    A1_12 = [F13t.add(a1_13, F13t.from_base(i)) for i in range(k12)]
    A2_12 = [F13t.add(a2_13, F13t.from_base(i)) for i in range(k12)]
    rng = random.Random(42)
    b1_12 = [F13t.rand_nonzero(rng) for _ in range(n12)]
    b2_12 = [F13t.rand_nonzero(rng) for _ in range(n12)]
    decZ12, g1_12_ev, g2_12_ev, pows12, _, v12, _ = make_direct_solver(F13t, E12, E12, A1_12, A2_12, b1_12, b2_12, l12, l12, s12)
    bp1_12 = [F13t.mul(v12[i], F13t.inv(F13t.mul(b1_12[i], g1_12_ev[i]))) for i in range(n12)]
    bp2_12 = [F13t.mul(v12[j], F13t.inv(F13t.mul(b2_12[j], g2_12_ev[j]))) for j in range(n12)]
    decX12, _, _, _, _, _, _ = make_direct_solver(F13t, E12, E12, A1_12, A2_12, bp1_12, bp2_12, l12, l12, s12)

    def make_rand_cw(F, n, k1, k2, l1, l2, b1, b2, g1_ev, g2_ev, pows, rng_local):
        m_true = [F.rand_elem(rng_local) for _ in range(k1 * k2)]
        u_tilde = [[F.zero] * n for _ in range(n)]
        for idx, (a, b) in enumerate([(a, b) for a in range(k1) for b in range(k2)]):
            for i in range(n):
                t1 = F.mul(m_true[idx], pows[i][a])
                for j in range(n):
                    u_tilde[i][j] = F.add(u_tilde[i][j], F.mul(t1, pows[j][b]))
        for a in range(l1 - k1):
            for b in range(n):
                cf = F.rand_elem(rng_local)
                for i in range(n):
                    t1 = F.mul(cf, F.mul(g1_ev[i], pows[i][a]))
                    for j in range(n):
                        u_tilde[i][j] = F.add(u_tilde[i][j], F.mul(t1, pows[j][b]))
        for a in range(n):
            for b in range(l2 - k2):
                cf = F.rand_elem(rng_local)
                for i in range(n):
                    t1 = F.mul(cf, pows[i][a])
                    for j in range(n):
                        u_tilde[i][j] = F.add(u_tilde[i][j], F.mul(t1, F.mul(g2_ev[j], pows[j][b])))
        c_tilde = [[F.mul(F.mul(b1[i], b2[j]), u_tilde[i][j]) for j in range(n)] for i in range(n)]
        return c_tilde, m_true

    for label, dec, b1, b2 in [
        ("Tower F_{13}<F_{13^3}<F_{13^9} sym k=(6,6) l=(9,9) [Z-side]", decZ12, b1_12, b2_12),
        ("Tower F_{13}<F_{13^3}<F_{13^9} sym k=(6,6) l'=(9,9) [X-side]", decX12, bp1_12, bp2_12),
    ]:
        ok = 0
        for _ in range(5):
            c_tilde, m_true = make_rand_cw(F13t, n12, k12, k12, l12, l12, b1, b2, g1_12_ev, g2_12_ev, pows12, rng)
            c_cor = [list(r) for r in c_tilde]
            for i, j in rng.sample([(i, j) for i in range(n12) for j in range(n12)], 3):
                c_cor[i][j] = F13t.add(c_cor[i][j], F13t.rand_nonzero(rng))
            m_out, _, _, _ = dec(c_cor)
            assert m_out == m_true
            ok += 1
        print(f"  {label}: {ok}/5 trials EXACT logical coset recovery PASS")

    # Adversarial structured error patterns on symmetric n=12, k=(6,6), l=(9,9)
    c_tilde, m_true = make_rand_cw(F13t, n12, k12, k12, l12, l12, b1_12, b2_12, g1_12_ev, g2_12_ev, pows12, rng)
    adv_patterns = [
        ("3-collinear row", [(3, 0), (3, 5), (3, 11)]),
        ("3-collinear col", [(0, 7), (4, 7), (9, 7)]),
        ("3 L-shape", [(2, 2), (2, 8), (7, 2)]),
        ("6 in one row", [(4, j) for j in range(6)]),
        ("5 row + 5 col", [(1, j) for j in range(5)] + [(i, 6) for i in range(2, 7)]),
    ]
    for pname, pts in adv_patterns:
        c_cor = [list(r) for r in c_tilde]
        for i, j in pts:
            c_cor[i][j] = F13t.add(c_cor[i][j], F13t.rand_nonzero(rng))
        m_out, _, _, _ = decZ12(c_cor)
        assert m_out == m_true
    print(f"  Tower F_{{13^9}} sym k=(6,6) l=(9,9) adversarial patterns (5/5 structured, up to wt 10): EXACT recovery PASS")

    # (2) Claim-6 adversarial rational-pole tests (nonzero e0 * b in Q_tilde_X^perp):
    # n=10, k=(5,5), l=(7,7), s=1 over reduced degree-3 tower F_{11} < F_{11^3} < F_{11^9} (tractable size; exact logical recovery tested directly)
    F11t, a1_11, a2_11 = build_tower_deg9(11)
    n10, k10, l10, s10 = 10, 5, 7, 1
    E10 = [F11t.from_base(i) for i in range(n10)]
    A1_10 = [F11t.add(a1_11, F11t.from_base(i)) for i in range(k10)]
    A2_10 = [F11t.add(a2_11, F11t.from_base(i)) for i in range(k10)]
    b1_10 = [F11t.rand_nonzero(rng) for _ in range(n10)]
    b2_10 = [F11t.rand_nonzero(rng) for _ in range(n10)]
    decZ10, g1_10_ev, g2_10_ev, pows10, _, _, _ = make_direct_solver(F11t, E10, E10, A1_10, A2_10, b1_10, b2_10, l10, l10, s10)
    c_tilde10, m_true10 = make_rand_cw(F11t, n10, k10, k10, l10, l10, b1_10, b2_10, g1_10_ev, g2_10_ev, pows10, rng)
    f1_tilde_poly = p_from_roots([E10[0], E10[1]], F11t)
    for plabel, c_pole in [("pole alpha1 outside A2 U E2", a1_11), ("pole a2 in A2 (dividing g2)", A2_10[0])]:
        c_cor = [list(r) for r in c_tilde10]
        for j in range(n10):
            num = F11t.mul(g2_10_ev[j], p_eval(f1_tilde_poly, E10[j], F11t))
            b0j = F11t.mul(num, F11t.inv(F11t.sub(E10[j], c_pole)))
            c_cor[0][j] = F11t.add(c_cor[0][j], F11t.mul(F11t.mul(b1_10[0], b2_10[j]), b0j))
        em10 = [(a, b) for a in range(s10 + 1) for b in range(s10 + 1)]
        e0_adv = [F11t.zero] * len(em10)
        e0_adv[em10.index((0, 0))] = F11t.neg(c_pole)
        e0_adv[em10.index((0, 1))] = F11t.one
        m_out, g1p, E1p, _ = decZ10(c_cor, forced_e0=e0_adv)
        assert 0 not in E1p and len(g1p[0]) == 2 and m_out == m_true10
        print(f"  Claim-6 adversarial ({plabel}): e0*b != 0, row 0 pruned (deg gcd=1), EXACT recovery PASS")

    # (3) Step 4 active root-peeling test: diagonal e0 = X1 + X2 - E10[7] with coupled rational poles on row 0 & col 7
    f2_base10 = p_from_roots([E10[1], E10[2]], F11t)
    c2_10 = F11t.mul(F11t.neg(F11t.mul(g2_10_ev[7], p_eval(f1_tilde_poly, E10[7], F11t))),
                     F11t.inv(F11t.mul(g1_10_ev[0], p_eval(f2_base10, E10[0], F11t))))
    f2_tilde_poly = [F11t.mul(c2_10, cf) for cf in f2_base10]
    em10 = [(a, b) for a in range(s10 + 1) for b in range(s10 + 1)]
    e0_diag = [F11t.zero] * len(em10)
    e0_diag[em10.index((0, 0))] = F11t.neg(E10[7])
    e0_diag[em10.index((1, 0))] = F11t.one
    e0_diag[em10.index((0, 1))] = F11t.one
    c_cor_s4 = [list(r) for r in c_tilde10]
    for j in range(n10):
        if j != 7:
            den = F11t.sub(F11t.add(E10[0], E10[j]), E10[7])
            b0j = F11t.mul(F11t.mul(g2_10_ev[j], p_eval(f1_tilde_poly, E10[j], F11t)), F11t.inv(den))
            c_cor_s4[0][j] = F11t.add(c_cor_s4[0][j], F11t.mul(F11t.mul(b1_10[0], b2_10[j]), b0j))
    for i in range(1, n10):
        den = F11t.sub(F11t.add(E10[i], E10[7]), E10[7])
        bi7 = F11t.mul(F11t.mul(g1_10_ev[i], p_eval(f2_tilde_poly, E10[i], F11t)), F11t.inv(den))
        c_cor_s4[i][7] = F11t.add(c_cor_s4[i][7], F11t.mul(F11t.mul(b1_10[i], b2_10[7]), bi7))
    c_cor_s4[0][7] = F11t.add(c_cor_s4[0][7], F11t.mul(b1_10[0], b2_10[7]))
    m_out_s4, g1p_s4, E1p_s4, _ = decZ10(c_cor_s4, forced_e0=e0_diag)
    assert 0 not in g1p_s4 and 0 not in E1p_s4 and m_out_s4 == m_true10
    print(f"  Step-4 root-peeling adversarial (diag e0=X1+X2-E[7], row 0 & col 7): row 0 peeled in Step 4, EXACT recovery PASS")

    # (4) s=2, disjoint E1 != E2, irreducible quadratic pole X2^2 + 1 over F_{11^9} (no roots in F_{11^9})
    neg1_11 = F11t.neg(F11t.one)
    assert F11t.pow(neg1_11, (11 ** 9 - 1) // 2) == neg1_11
    E1_s2 = [F11t.from_base(i) for i in range(10)]
    E2_s2 = [F11t.from_base(i + 1) for i in range(10)]
    decZ10_s2, g1_s2_ev, g2_s2_ev, pows1_s2, pows2_s2, _, _ = make_direct_solver(F11t, E1_s2, E2_s2, A1_10, A2_10, b1_10, b2_10, 6, 6, 2)
    rng_s2 = random.Random(777)
    m_true_s2 = [F11t.rand_elem(rng_s2) for _ in range(25)]
    u_tilde_s2 = [[F11t.zero] * 10 for _ in range(10)]
    for idx, (a, b) in enumerate([(a, b) for a in range(5) for b in range(5)]):
        for i in range(10):
            t1 = F11t.mul(m_true_s2[idx], pows1_s2[i][a])
            for j in range(10):
                u_tilde_s2[i][j] = F11t.add(u_tilde_s2[i][j], F11t.mul(t1, pows2_s2[j][b]))
    c_tilde_s2 = [[F11t.mul(F11t.mul(b1_10[i], b2_10[j]), u_tilde_s2[i][j]) for j in range(10)] for i in range(10)]
    f1_s2 = p_from_roots([E2_s2[0], E2_s2[1]], F11t)
    c_cor_s2 = [list(r) for r in c_tilde_s2]
    for j in range(10):
        den = F11t.add(pows2_s2[j][2], F11t.one)
        b0j = F11t.mul(F11t.mul(g2_s2_ev[j], p_eval(f1_s2, E2_s2[j], F11t)), F11t.inv(den))
        c_cor_s2[0][j] = F11t.add(c_cor_s2[0][j], F11t.mul(F11t.mul(b1_10[0], b2_10[j]), b0j))
    em_s2 = [(a, b) for a in range(3) for b in range(3)]
    e0_irred = [F11t.zero] * len(em_s2)
    e0_irred[em_s2.index((0, 0))] = F11t.one
    e0_irred[em_s2.index((0, 2))] = F11t.one
    m_out_s2, g1p_s2, E1p_s2, _ = decZ10_s2(c_cor_s2, forced_e0=e0_irred)
    assert 0 not in E1p_s2 and len(g1p_s2[0]) == 3 and m_out_s2 == m_true_s2
    print(f"  s=2 E1!=E2 irreducible quadratic pole X2^2+1 over F_{{11^9}}: deg(gcd[0])=2, row 0 pruned in Step 5, EXACT recovery PASS")


# ---------------------------------------------------------------------------
# [4] Theorem 4: Unconditional classical sum-code (C1+C2+C3 only) alpha-decoder
# ---------------------------------------------------------------------------
def test_theorem_4():
    print("\n=== [4] Theorem 4: Unconditional classical C1+C2+C3 d_0 = Omega_eps(n^2) alpha-decoder (NOT a u=3 quantum decoder) ===")
    def run_u3_test(F, label, k1, k2, k3, s2d, test_cases, custom_a=None):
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
        if custom_a is not None:
            a = custom_a
        else:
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
            assert wy <= 2 * wb
            diff = [[[F.sub(cout[i][j][l], a[i][j][l]) for l in range(n)] for j in range(n)] for i in range(n)]
            print(f"  {label} [{name:24s}]: |b|={wb:2d}, |c_out-c|={wy:2d}, |c_out-a|={wt3(diff):2d}, in_code=True PASS")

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
    xadd16 = [[[F16.one if (i ^ j ^ l) == 0 else F16.zero for l in range(16)] for j in range(16)] for i in range(16)]
    run_u3_test(F16, "GF(16) k=(4,4,4) s=1 a=xadd", 4, 4, 4, 1,
                [("3 scattered pts", [(1, 2, 5), (7, 11, 3), (14, 0, 9)])], custom_a=xadd16)

    # Explicit diagnostic showing Theorem 4 is classical (C1+C2+C3 only), NOT a u=3 quantum decoder:
    # Take valid u=3 quantum RS subsystem product Q = Q_1 x Q_2 x Q_3 over F_11 with
    # Q_1 = Q_2 = (RS(11,9), RS(11,3)), Q_3 = (RS(11,10), RS(11,2)) (logical dim 1),
    # whose supercode relaxation is Q_Z' = Q_Z + Q_X^perp <= RS(11,2)^{boxplus 3} = C1 + C2 + C3.
    n11 = 11
    E11 = list(F11.elems)
    pows11 = [[F11.pow(x, e) for e in range(n11)] for x in E11]
    V11_inv = vandermonde_inv(E11, F11)
    H3_11 = [[pows11[j][r] for j in range(n11)] for r in range(n11 - 2)]
    m3_11 = len(H3_11)
    cols11 = [solve_lin(H3_11, [F11.one if i == r else F11.zero for i in range(m3_11)], n11, F11) for r in range(m3_11)]
    H3p_11 = [[cols11[r][j] for r in range(m3_11)] for j in range(n11)]

    def to_trivar11(arr):
        t1 = [[[F11.zero] * n11 for _ in range(n11)] for _ in range(n11)]
        for i in range(n11):
            for j in range(n11):
                for c_idx in range(n11):
                    acc = F11.zero
                    for l in range(n11):
                        if arr[i][j][l]:
                            acc = F11.add(acc, F11.mul(V11_inv[c_idx][l], arr[i][j][l]))
                    t1[i][j][c_idx] = acc
        t2 = [[[F11.zero] * n11 for _ in range(n11)] for _ in range(n11)]
        for i in range(n11):
            for c_idx in range(n11):
                for b_idx in range(n11):
                    acc = F11.zero
                    for j in range(n11):
                        if t1[i][j][c_idx]:
                            acc = F11.add(acc, F11.mul(V11_inv[b_idx][j], t1[i][j][c_idx]))
                    t2[i][b_idx][c_idx] = acc
        co = [[[F11.zero] * n11 for _ in range(n11)] for _ in range(n11)]
        for b_idx in range(n11):
            for c_idx in range(n11):
                for a_idx in range(n11):
                    acc = F11.zero
                    for i in range(n11):
                        if t2[i][b_idx][c_idx]:
                            acc = F11.add(acc, F11.mul(V11_inv[a_idx][i], t2[i][b_idx][c_idx]))
                    co[a_idx][b_idx][c_idx] = acc
        return co

    def decode_u3_11(c_arr):
        s3 = [[[F11.zero] * m3_11 for _ in range(n11)] for _ in range(n11)]
        for i in range(n11):
            for j in range(n11):
                for r in range(m3_11):
                    acc = F11.zero
                    for l in range(n11):
                        if c_arr[i][j][l]:
                            acc = F11.add(acc, F11.mul(H3_11[r][l], c_arr[i][j][l]))
                    s3[i][j][r] = acc
        s3p = [[[F11.zero] * m3_11 for _ in range(n11)] for _ in range(n11)]
        for r in range(m3_11):
            sl = [[s3[i][j][r] for j in range(n11)] for i in range(n11)]
            dec = gg25_2d_decode(sl, E11, E11, 2, 2, 2, F11)
            for i in range(n11):
                for j in range(n11):
                    s3p[i][j][r] = dec[i][j]
        y0 = [[[F11.zero] * n11 for _ in range(n11)] for _ in range(n11)]
        for i in range(n11):
            for j in range(n11):
                for l in range(n11):
                    acc = F11.zero
                    for r in range(m3_11):
                        if s3p[i][j][r]:
                            acc = F11.add(acc, F11.mul(H3p_11[l][r], s3p[i][j][r]))
                    y0[i][j][l] = F11.sub(acc, c_arr[i][j][l])
        y1 = [[[F11.zero] * n11 for _ in range(n11)] for _ in range(n11)]
        for j in range(n11):
            pl = [[y0[i][j][l] for l in range(n11)] for i in range(n11)]
            dec = gg25_2d_decode(pl, E11, E11, 2, 2, 2, F11)
            for i in range(n11):
                for l in range(n11):
                    y1[i][j][l] = F11.sub(pl[i][l], dec[i][l])
        y2 = [[[F11.zero] * n11 for _ in range(n11)] for _ in range(n11)]
        for i in range(n11):
            pl = [[y1[i][j][l] for l in range(n11)] for j in range(n11)]
            dec = gg25_2d_decode(pl, E11, E11, 2, 2, 2, F11)
            for j in range(n11):
                for l in range(n11):
                    y2[i][j][l] = F11.sub(pl[j][l], dec[j][l])
        return [[[F11.add(c_arr[i][j][l], y2[i][j][l]) for l in range(n11)] for j in range(n11)] for i in range(n11)], y2

    rng_q = random.Random(2027)
    c_tilde_q = [[[F11.zero] * n11 for _ in range(n11)] for _ in range(n11)]
    for a1 in range(3):
        for a2 in range(3):
            for a3 in range(2):
                cf = rng_q.randrange(n11)
                for i in range(n11):
                    t1 = F11.mul(cf, pows11[i][a1])
                    for j in range(n11):
                        t2 = F11.mul(t1, pows11[j][a2])
                        for l in range(n11):
                            c_tilde_q[i][j][l] = F11.add(c_tilde_q[i][j][l], F11.mul(t2, pows11[l][a3]))
    for j in range(n11):
        for l in range(n11):
            msg = [rng_q.randrange(n11) for _ in range(2)]
            for i in range(n11):
                c_tilde_q[i][j][l] = F11.add(c_tilde_q[i][j][l], p_eval(msg, E11[i], F11))
    for i in range(n11):
        for l in range(n11):
            msg = [rng_q.randrange(n11) for _ in range(2)]
            for j in range(n11):
                c_tilde_q[i][j][l] = F11.add(c_tilde_q[i][j][l], p_eval(msg, E11[j], F11))
    for i in range(n11):
        for j in range(n11):
            cf = rng_q.randrange(n11)
            for l in range(n11):
                c_tilde_q[i][j][l] = F11.add(c_tilde_q[i][j][l], cf)
    co_tilde = to_trivar11(c_tilde_q)
    # Check c_tilde_q in Q_Z' (all 809 monomial Z-stabilizers = 0)
    viol_tilde = sum(1 for e1 in range(2, n11) for e2 in range(2, n11) for e3 in range(1, n11)
                     if (e1, e2, e3) != (2, 2, 1) and co_tilde[e1][e2][e3] != 0)
    assert viol_tilde == 0
    b_q = [[[F11.zero] * n11 for _ in range(n11)] for _ in range(n11)]
    for l in range(8):
        b_q[5][6][l] = 1 + rng_q.randrange(n11 - 1)
    c_q = [[[F11.add(c_tilde_q[i][j][l], b_q[i][j][l]) for l in range(n11)] for j in range(n11)] for i in range(n11)]
    cout_q, y2_q = decode_u3_11(c_q)
    co_out = to_trivar11(cout_q)
    # Verify cout_q IS in classical C1+C2+C3 (all monomials with e1>=2, e2>=2, e3>=2 vanish)
    assert all(co_out[e1][e2][e3] == 0 for e1 in range(2, n11) for e2 in range(2, n11) for e3 in range(2, n11))
    viol_out = sum(1 for e1 in range(2, n11) for e2 in range(2, n11) for e3 in range(1, n11)
                   if (e1, e2, e3) != (2, 2, 1) and co_out[e1][e2][e3] != 0)
    # Direct inner product with Z-stabilizer S_Z = ev(X_3^9) in (Q_Z')^perp and logical L_X = ev(X_1^8 X_2^8 X_3^9)
    ip_sz = F11.zero
    ip_lx_in = F11.zero
    ip_lx_out = F11.zero
    for i in range(n11):
        for j in range(n11):
            w_lx = F11.mul(pows11[i][8], pows11[j][8])
            for l in range(n11):
                if cout_q[i][j][l]:
                    ip_sz = F11.add(ip_sz, F11.mul(pows11[l][9], cout_q[i][j][l]))
                    ip_lx_out = F11.add(ip_lx_out, F11.mul(F11.mul(w_lx, pows11[l][9]), cout_q[i][j][l]))
                if c_tilde_q[i][j][l]:
                    ip_lx_in = F11.add(ip_lx_in, F11.mul(F11.mul(w_lx, pows11[l][9]), c_tilde_q[i][j][l]))
    wt_dq = sum(1 for i in range(n11) for j in range(n11) for l in range(n11) if cout_q[i][j][l] != c_tilde_q[i][j][l])
    wt_yq = sum(1 for i in range(n11) for j in range(n11) for l in range(n11) if y2_q[i][j][l] != 0)
    assert wt_dq == 10 and viol_out == 80 and ip_sz != 0 and ip_lx_out != ip_lx_in
    print(f"  F_11 quantum non-recovery check (Q_Z'<=C1+C2+C3, 1 z-line wt 8): |c_out-c|={wt_yq}, |c_out-c_tilde|={wt_dq}, in_C1+C2+C3=True, in_QZ'=False ({viol_out}/809 Z-stabs violated, <ev(X3^9),c_out>={ip_sz}!=0, <L_X,c_out>={ip_lx_out}!={ip_lx_in}) PASS")
    for dlabel, dpts in [("1 x-line wt 8", [(i, 2, 3) for i in range(8)]), ("1 y-line wt 8", [(1, j, 4) for j in range(8)])]:
        bd = [[[F11.zero] * n11 for _ in range(n11)] for _ in range(n11)]
        for i, j, l in dpts:
            bd[i][j][l] = 1 + rng_q.randrange(n11 - 1)
        cd = [[[F11.add(c_tilde_q[i][j][l], bd[i][j][l]) for l in range(n11)] for j in range(n11)] for i in range(n11)]
        cod, y2d = decode_u3_11(cd)
        co_d = to_trivar11(cod)
        assert all(co_d[e1][e2][e3] == 0 for e1 in range(2, n11) for e2 in range(2, n11) for e3 in range(2, n11))
        vd = sum(1 for e1 in range(2, n11) for e2 in range(2, n11) for e3 in range(1, n11)
                 if (e1, e2, e3) != (2, 2, 1) and co_d[e1][e2][e3] != 0)
        wd_err = sum(1 for i in range(n11) for j in range(n11) for l in range(n11) if cod[i][j][l] != c_tilde_q[i][j][l])
        wy_err = sum(1 for i in range(n11) for j in range(n11) for l in range(n11) if y2d[i][j][l] != 0)
        assert wd_err == 10 and vd == 0 and co_d[2][2][1] == co_tilde[2][2][1]
        print(f"  F_11 quantum contrast           (Q_Z'<=C1+C2+C3, {dlabel}): |c_out-c|={wy_err}, |c_out-c_tilde|={wd_err}, in_C1+C2+C3=True, in_QZ'=True (0/809 Z-stabs, error still unrecovered) PASS")

    # Also test Theorem 1's own GF(16) quantum code (r=(2,3,6), k=(14,13,10) => C=(RS(2),RS(3),RS(10))):
    # a 5-pt z-line error on x_add is strictly closer to a shifted classical codeword (dist 2 < 5) that exits Q_Z'!
    n16 = 16
    E16 = list(F16.elems)
    pows16 = [[F16.pow(x, e) for e in range(n16)] for x in E16]
    H3_16 = [[pows16[j][r] for j in range(n16)] for r in range(n16 - 10)]
    m3_16 = len(H3_16)
    cols16 = [solve_lin(H3_16, [F16.one if i == r else F16.zero for i in range(m3_16)], n16, F16) for r in range(m3_16)]
    H3p_16 = [[cols16[r][j] for r in range(m3_16)] for j in range(n16)]
    w3_p16 = p_from_roots(E16[:9], F16)
    w3_ev16 = [p_eval(w3_p16, E16[l], F16) for l in range(n16)]
    nz16 = [l for l in range(n16) if w3_ev16[l] != 0]
    c_g16 = [[list(r) for r in pl] for pl in xadd16]
    for l in nz16[:5]:
        c_g16[1][2][l] ^= w3_ev16[l]
    s3_16 = [[[0] * m3_16 for _ in range(n16)] for _ in range(n16)]
    for i in range(n16):
        for j in range(n16):
            for r in range(m3_16):
                acc = 0
                for l in range(n16):
                    if c_g16[i][j][l]: acc ^= F16.mul(H3_16[r][l], c_g16[i][j][l])
                s3_16[i][j][r] = acc
    s3p_16 = [[[0] * m3_16 for _ in range(n16)] for _ in range(n16)]
    for r in range(m3_16):
        sl = [[s3_16[i][j][r] for j in range(n16)] for i in range(n16)]
        dec = gg25_2d_decode(sl, E16, E16, 2, 3, 1, F16)
        for i in range(n16):
            for j in range(n16): s3p_16[i][j][r] = dec[i][j]
    y0_16 = [[[0] * n16 for _ in range(n16)] for _ in range(n16)]
    for i in range(n16):
        for j in range(n16):
            for l in range(n16):
                acc = 0
                for r in range(m3_16):
                    if s3p_16[i][j][r]: acc ^= F16.mul(H3p_16[l][r], s3p_16[i][j][r])
                y0_16[i][j][l] = acc ^ c_g16[i][j][l]
    y1_16 = [[[0] * n16 for _ in range(n16)] for _ in range(n16)]
    for j in range(n16):
        pl = [[y0_16[i][j][l] for l in range(n16)] for i in range(n16)]
        dec = gg25_2d_decode(pl, E16, E16, 2, 10, 1, F16)
        for i in range(n16):
            for l in range(n16): y1_16[i][j][l] = pl[i][l] ^ dec[i][l]
    y2_16 = [[[0] * n16 for _ in range(n16)] for _ in range(n16)]
    for i in range(n16):
        pl = [[y1_16[i][j][l] for l in range(n16)] for j in range(n16)]
        dec = gg25_2d_decode(pl, E16, E16, 3, 10, 1, F16)
        for j in range(n16):
            for l in range(n16): y2_16[i][j][l] = pl[j][l] ^ dec[j][l]
    cout_16 = [[[c_g16[i][j][l] ^ y2_16[i][j][l] for l in range(n16)] for j in range(n16)] for i in range(n16)]
    wy16 = sum(1 for i in range(n16) for j in range(n16) for l in range(n16) if y2_16[i][j][l])
    wd16 = sum(1 for i in range(n16) for j in range(n16) for l in range(n16) if cout_16[i][j][l] != xadd16[i][j][l])
    sz16_in, sz16_out = 0, 0
    for i in range(n16):
        for j in range(n16):
            for l in range(n16):
                if xadd16[i][j][l]: sz16_in ^= F16.mul(pows16[l][6], xadd16[i][j][l])
                if cout_16[i][j][l]: sz16_out ^= F16.mul(pows16[l][6], cout_16[i][j][l])
    # Verify cout_16 IS in classical C1+C2+C3 = RS(16,2)+RS(16,3)+RS(16,10)
    V16_inv = vandermonde_inv(E16, F16)
    t1_16 = [[[0] * n16 for _ in range(n16)] for _ in range(n16)]
    for i in range(n16):
        for j in range(n16):
            for c_idx in range(10, n16):
                acc = 0
                for l in range(n16):
                    if cout_16[i][j][l]: acc ^= F16.mul(V16_inv[c_idx][l], cout_16[i][j][l])
                t1_16[i][j][c_idx] = acc
    for c_idx in range(10, n16):
        for b_idx in range(3, n16):
            for a_idx in range(2, n16):
                acc = 0
                for i in range(n16):
                    wi = V16_inv[a_idx][i]
                    if wi:
                        for j in range(n16):
                            if t1_16[i][j][c_idx]: acc ^= F16.mul(F16.mul(wi, V16_inv[b_idx][j]), t1_16[i][j][c_idx])
                assert acc == 0
    assert wy16 == 2 and wd16 == 7 and sz16_in == 0 and sz16_out != 0
    print(f"  GF(16) Thm 1 code under Thm 4   (a=xadd, 1 z-line wt 5): |c_out-c|={wy16}<5=|b|, |c_out-xadd|={wd16}, in_C1+C2+C3=True, <ev(X3^6),c_out>={sz16_out}!=0 (nearest classical cw exits Q_Z') PASS")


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

    # Also check u=3 over F_5, n=5, d=2, W=F_5^2 (dim A = 2 * 2^3 = 16)
    F5 = GFp(5)
    n5, d5 = 5, 2
    pows5 = [[F5.pow(x, e) for e in range(d5)] for x in range(n5)]
    monos5 = [(w, a, b, c) for w in range(2) for a in range(d5) for b in range(d5) for c in range(d5)]
    bound5 = (n5 / d5) ** 3
    max_r5 = 0.0
    for _ in range(30):
        rows = []
        for _ in range(rng.randint(2, 12)):
            x1, x2, x3 = rng.randrange(n5), rng.randrange(n5), rng.randrange(n5)
            v0, v1 = rng.randrange(n5), rng.randrange(n5)
            if v0 == 0 and v1 == 0:
                v0 = 1
            rows.append([F5.mul(v0 if w == 0 else v1,
                                F5.mul(F5.mul(pows5[x1][a], pows5[x2][b]), pows5[x3][c]))
                         for w, a, b, c in monos5])
        V = nullspace(rows, len(monos5), F5)
        codim_V = len(monos5) - len(V)
        tot_k = 0
        for x1 in range(n5):
            for x2 in range(n5):
                for x3 in range(n5):
                    img_rows = []
                    for vec in V:
                        wv = [0, 0]
                        for idx, cf in enumerate(vec):
                            if cf != 0:
                                w, a, b, c = monos5[idx]
                                wv[w] = F5.add(wv[w], F5.mul(cf, F5.mul(F5.mul(pows5[x1][a], pows5[x2][b]), pows5[x3][c])))
                        if wv[0] or wv[1]:
                            img_rows.append(wv)
                    dim_img = 2 - len(nullspace(img_rows, 2, F5)) if img_rows else 0
                    tot_k += (2 - dim_img)
        if codim_V > 0:
            max_r5 = max(max_r5, tot_k / codim_V)
            assert tot_k <= bound5 * codim_V + 1e-9
    print(f"  W=F_5^2, u=3, n=5, d=2 (30 trials): max ratio={max_r5:.3f} <= (n/d)^3={bound5:.3f} PASS")

    # End-to-end F_11 verification of Theorem 5.2 Parts (1) & (2)
    E11 = list(F.elems)
    pows11 = [[F.pow(x, e) for e in range(n)] for x in E11]
    V11_inv = vandermonde_inv(E11, F)

    def to_tri11(arr):
        t1 = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(n):
                for c in range(n):
                    acc = F.zero
                    for l in range(n):
                        if arr[i][j][l]: acc = F.add(acc, F.mul(V11_inv[c][l], arr[i][j][l]))
                    t1[i][j][c] = acc
        t2 = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for c in range(n):
                for b in range(n):
                    acc = F.zero
                    for j in range(n):
                        if t1[i][j][c]: acc = F.add(acc, F.mul(V11_inv[b][j], t1[i][j][c]))
                    t2[i][b][c] = acc
        co = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
        for b in range(n):
            for c in range(n):
                for a in range(n):
                    acc = F.zero
                    for i in range(n):
                        if t2[i][b][c]: acc = F.add(acc, F.mul(V11_inv[a][i], t2[i][b][c]))
                    co[a][b][c] = acc
        return co

    def from_tri11(co):
        t1 = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
        for a in range(n):
            for b in range(n):
                for l in range(n):
                    acc = F.zero
                    for c in range(n):
                        if co[a][b][c]: acc = F.add(acc, F.mul(co[a][b][c], pows11[l][c]))
                    t1[a][b][l] = acc
        t2 = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
        for a in range(n):
            for l in range(n):
                for j in range(n):
                    acc = F.zero
                    for b in range(n):
                        if t1[a][b][l]: acc = F.add(acc, F.mul(t1[a][b][l], pows11[j][b]))
                    t2[a][j][l] = acc
        arr = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
        for j in range(n):
            for l in range(n):
                for i in range(n):
                    acc = F.zero
                    for a in range(n):
                        if t2[a][j][l]: acc = F.add(acc, F.mul(t2[a][j][l], pows11[i][a]))
                    arr[i][j][l] = acc
        return arr

    def ev2d11(co2):
        t = [[F.zero] * n for _ in range(n)]
        for u in range(n):
            for j in range(n):
                acc = F.zero
                for v in range(n):
                    if co2[u][v]: acc = F.add(acc, F.mul(co2[u][v], pows11[j][v]))
                t[u][j] = acc
        arr = [[F.zero] * n for _ in range(n)]
        for j in range(n):
            for i in range(n):
                acc = F.zero
                for u in range(n):
                    if t[u][j]: acc = F.add(acc, F.mul(t[u][j], pows11[i][u]))
                arr[i][j] = acc
        return arr

    # Part (1): k=(1,1,1), s=1 -> k'=(2,2,2), all 3/3 pairs firing in Step 2B + Case C [1,1,1] != 0 + Step 3 (active 2D plane peeling)
    rng52 = random.Random(5209)
    k52, kp52 = (1, 1, 1), (2, 2, 2)
    co_a52 = [[[rng52.randrange(n) if (e1 < 1 or e2 < 1 or e3 < 1) else 0 for e3 in range(n)] for e2 in range(n)] for e1 in range(n)]
    a52 = from_tri11(co_a52)
    h52 = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
    p2_1, p1_1 = [rng52.randrange(n), 1 + rng52.randrange(n - 1)], [rng52.randrange(n), 1 + rng52.randrange(n - 1)]
    for j in range(9):
        v2 = p_eval(p2_1, E11[j], F)
        for i in range(n): h52[i][j][5] = F.add(h52[i][j][5], F.mul(p_eval(p1_1, E11[i], F), v2))
    p3_2, p2_2 = [rng52.randrange(n), 1 + rng52.randrange(n - 1)], [rng52.randrange(n), 1 + rng52.randrange(n - 1)]
    for l in range(9):
        v3 = p_eval(p3_2, E11[l], F)
        for j in range(n): h52[4][j][l] = F.add(h52[4][j][l], F.mul(p_eval(p2_2, E11[j], F), v3))
    p1_3, p3_3 = [rng52.randrange(n), 1 + rng52.randrange(n - 1)], [rng52.randrange(n), 1 + rng52.randrange(n - 1)]
    for i in range(9):
        v1 = p_eval(p1_3, E11[i], F)
        for l in range(n): h52[i][3][l] = F.add(h52[i][3][l], F.mul(v1, p_eval(p3_3, E11[l], F)))
    cp52 = [[[F.add(a52[i][j][l], h52[i][j][l]) for l in range(n)] for j in range(n)] for i in range(n)]
    co_cp52 = to_tri11(cp52)
    bad0 = sum(1 for e1 in range(1, n) for e2 in range(1, n) for e3 in range(1, n) if co_cp52[e1][e2][e3])
    c1_52 = [[list(r) for r in pl] for pl in cp52]
    sl = ev2d11([[co_cp52[1][e2][e3] for e3 in range(n)] for e2 in range(n)])
    dec = gg25_2d_decode(sl, E11, E11, 2, 2, 2, F)
    for i in range(n):
        for j in range(n):
            for l in range(n):
                rv = F.sub(sl[j][l], dec[j][l])
                if rv: c1_52[i][j][l] = F.sub(c1_52[i][j][l], F.mul(pows11[i][1], rv))
    sl = ev2d11([[co_cp52[e1][1][e3] for e3 in range(n)] for e1 in range(n)])
    dec = gg25_2d_decode(sl, E11, E11, 2, 2, 2, F)
    for i in range(n):
        for j in range(n):
            for l in range(n):
                rv = F.sub(sl[i][l], dec[i][l])
                if rv: c1_52[i][j][l] = F.sub(c1_52[i][j][l], F.mul(pows11[j][1], rv))
    sl = ev2d11([[co_cp52[e1][e2][1] for e2 in range(n)] for e1 in range(n)])
    dec = gg25_2d_decode(sl, E11, E11, 2, 2, 2, F)
    for i in range(n):
        for j in range(n):
            rv = F.sub(sl[i][j], dec[i][j])
            if rv:
                for l in range(n): c1_52[i][j][l] = F.sub(c1_52[i][j][l], F.mul(pows11[l][1], rv))
    co_c1_52 = to_tri11(c1_52)
    bad1 = sum(1 for e1 in range(1, n) for e2 in range(1, n) for e3 in range(1, n) if co_c1_52[e1][e2][e3])
    c2_52 = [[list(r) for r in pl] for pl in c1_52]
    nz_pairs = 0
    for mode in range(3):
        if mode == 0: ev1 = [p_eval([co_c1_52[1][1][e] for e in range(n)], x, F) for x in E11]
        elif mode == 1: ev1 = [p_eval([co_c1_52[1][e][1] for e in range(n)], x, F) for x in E11]
        else: ev1 = [p_eval([co_c1_52[e][1][1] for e in range(n)], x, F) for x in E11]
        cw = welch_berlekamp(E11, ev1, 2, F)
        assert cw is not None
        rem = [F.sub(ev1[t], p_eval(cw, E11[t], F)) for t in range(n)]
        if any(rem): nz_pairs += 1
        for i in range(n):
            for j in range(n):
                for l in range(n):
                    if mode == 0 and rem[l]: c2_52[i][j][l] = F.sub(c2_52[i][j][l], F.mul(F.mul(pows11[i][1], pows11[j][1]), rem[l]))
                    elif mode == 1 and rem[j]: c2_52[i][j][l] = F.sub(c2_52[i][j][l], F.mul(F.mul(pows11[i][1], pows11[l][1]), rem[j]))
                    elif mode == 2 and rem[i]: c2_52[i][j][l] = F.sub(c2_52[i][j][l], F.mul(F.mul(pows11[j][1], pows11[l][1]), rem[i]))
    co_c2_52 = to_tri11(c2_52)
    bad2 = sum(1 for e1 in range(1, n) for e2 in range(1, n) for e3 in range(1, n) if co_c2_52[e1][e2][e3])
    assert nz_pairs == 3 and co_c1_52[1][1][1] != 0 and bad2 == 0
    # Step 3 (2D-augmented Algorithm 3) on y = c2_52 - (a52 + b52)
    b52 = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
    for _ in range(6):
        b52[rng52.randrange(n)][rng52.randrange(n)][rng52.randrange(n)] = 1 + rng52.randrange(n - 1)
    wt_b52 = sum(1 for i in range(n) for j in range(n) for l in range(n) if b52[i][j][l])
    c52 = [[[F.add(a52[i][j][l], b52[i][j][l]) for l in range(n)] for j in range(n)] for i in range(n)]
    y52 = [[[F.sub(c2_52[i][j][l], c52[i][j][l]) for l in range(n)] for j in range(n)] for i in range(n)]
    wt_y_init = sum(1 for i in range(n) for j in range(n) for l in range(n) if y52[i][j][l])
    p1d, p2d = 0, 0
    while True:
        ch = False
        for j in range(n):
            for l in range(n):
                ln = [y52[i][j][l] for i in range(n)]
                if sum(1 for v in ln if v) > 5:
                    cw = welch_berlekamp(E11, ln, 1, F)
                    if cw:
                        ev = [p_eval(cw, E11[i], F) for i in range(n)]
                        if sum(1 for i in range(n) if ev[i] != ln[i]) < sum(1 for v in ln if v):
                            for i in range(n): y52[i][j][l] = F.sub(y52[i][j][l], ev[i])
                            p1d += 1; ch = True
        for i in range(n):
            for l in range(n):
                ln = [y52[i][j][l] for j in range(n)]
                if sum(1 for v in ln if v) > 5:
                    cw = welch_berlekamp(E11, ln, 1, F)
                    if cw:
                        ev = [p_eval(cw, E11[j], F) for j in range(n)]
                        if sum(1 for j in range(n) if ev[j] != ln[j]) < sum(1 for v in ln if v):
                            for j in range(n): y52[i][j][l] = F.sub(y52[i][j][l], ev[j])
                            p1d += 1; ch = True
        for i in range(n):
            for j in range(n):
                ln = [y52[i][j][l] for l in range(n)]
                if sum(1 for v in ln if v) > 5:
                    cw = welch_berlekamp(E11, ln, 1, F)
                    if cw:
                        ev = [p_eval(cw, E11[l], F) for l in range(n)]
                        if sum(1 for l in range(n) if ev[l] != ln[l]) < sum(1 for v in ln if v):
                            for l in range(n): y52[i][j][l] = F.sub(y52[i][j][l], ev[l])
                            p1d += 1; ch = True
        if ch: continue
        for i in range(n):
            pl = [[y52[i][j][l] for l in range(n)] for j in range(n)]
            wp = sum(1 for j in range(n) for l in range(n) if pl[j][l])
            if wp > 0:
                dec = gg25_2d_decode(pl, E11, E11, 1, 1, 2, F)
                if sum(1 for j in range(n) for l in range(n) if pl[j][l] != dec[j][l]) < wp:
                    for j in range(n):
                        for l in range(n): y52[i][j][l] = F.sub(pl[j][l], dec[j][l])
                    p2d += 1; ch = True
        for j in range(n):
            pl = [[y52[i][j][l] for l in range(n)] for i in range(n)]
            wp = sum(1 for i in range(n) for l in range(n) if pl[i][l])
            if wp > 0:
                dec = gg25_2d_decode(pl, E11, E11, 1, 1, 2, F)
                if sum(1 for i in range(n) for l in range(n) if pl[i][l] != dec[i][l]) < wp:
                    for i in range(n):
                        for l in range(n): y52[i][j][l] = F.sub(pl[i][l], dec[i][l])
                    p2d += 1; ch = True
        for l in range(n):
            pl = [[y52[i][j][l] for j in range(n)] for i in range(n)]
            wp = sum(1 for i in range(n) for j in range(n) if pl[i][j])
            if wp > 0:
                dec = gg25_2d_decode(pl, E11, E11, 1, 1, 2, F)
                if sum(1 for i in range(n) for j in range(n) if pl[i][j] != dec[i][j]) < wp:
                    for i in range(n):
                        for j in range(n): y52[i][j][l] = F.sub(pl[i][j], dec[i][j])
                    p2d += 1; ch = True
        if not ch: break
    wt_y_fin = sum(1 for i in range(n) for j in range(n) for l in range(n) if y52[i][j][l])
    cout_52 = [[[F.add(c52[i][j][l], y52[i][j][l]) for l in range(n)] for j in range(n)] for i in range(n)]
    co_out52 = to_tri11(cout_52)
    assert all(co_out52[e1][e2][e3] == 0 for e1 in range(1, n) for e2 in range(1, n) for e3 in range(1, n))
    assert wt_y_fin == wt_b52 and p2d >= 1
    print(f"  Thm 5.2(1) F_11 Alg2+3: bad {bad0}->{bad1} (Case C={co_c1_52[1][1][1]}), Step 2B {nz_pairs}/3 pairs->0; Step 3 |y| {wt_y_init}->{wt_y_fin} (1D={p1d}, 2D={p2d}, in_code=True) PASS")

    # Part (2): plain quantum RS r=(1,1,1), k=(3,3,3), forced heavy-line Step 2B coset restoration
    co_tz = [[[rng52.randrange(n) if ((e1 < 3 and e2 < 3 and e3 < 3) or e1 < 1 or e2 < 1 or e3 < 1) else 0
               for e3 in range(n)] for e2 in range(n)] for e1 in range(n)]
    tz = from_tri11(co_tz)
    hq = [[[F.zero] * n for _ in range(n)] for _ in range(n)]
    for x1_b in [3, 8]:
        p2q = [rng52.randrange(n), rng52.randrange(n), 1 + rng52.randrange(n - 1)]
        p3q = [rng52.randrange(n), 1 + rng52.randrange(n - 1), 1 + rng52.randrange(n - 1)]
        for j in range(9):
            v2 = p_eval(p2q, E11[j], F)
            for l in range(n): hq[x1_b][j][l] = F.add(hq[x1_b][j][l], F.mul(v2, p_eval(p3q, E11[l], F)))
    c0_q = [[[F.add(tz[i][j][l], hq[i][j][l]) for l in range(n)] for j in range(n)] for i in range(n)]
    co_c0q = to_tri11(c0_q)
    c1_q = [[list(r) for r in pl] for pl in c0_q]
    for j3 in [1, 2]:
        sl = ev2d11([[co_c0q[e1][e2][j3] for e2 in range(n)] for e1 in range(n)])
        dec = gg25_2d_decode(sl, E11, E11, 1, 3, 2, F)
        for i in range(n):
            for j in range(n):
                rv = F.sub(sl[i][j], dec[i][j])
                if rv:
                    for l in range(n): c1_q[i][j][l] = F.sub(c1_q[i][j][l], F.mul(pows11[l][j3], rv))
    co_c1q = to_tri11(c1_q)
    in_qz_2a = all(co_c1q[e1][e2][e3] == 0 for e1 in range(1, n) for e2 in range(1, n) for e3 in range(1, n)
                   if not (e1 < 3 and e2 < 3 and e3 < 3))
    c2_q = [[list(r) for r in pl] for pl in c1_q]
    nz_q = 0
    for j2 in [1, 2]:
        for j3 in [1, 2]:
            ev1 = [p_eval([co_c1q[e1][j2][j3] for e1 in range(n)], x, F) for x in E11]
            cw = welch_berlekamp(E11, ev1, 3, F)
            assert cw is not None
            rem = [F.sub(ev1[i], p_eval(cw, E11[i], F)) for i in range(n)]
            if any(rem): nz_q += 1
            for i in range(n):
                if rem[i]:
                    for j in range(n):
                        for l in range(n): c2_q[i][j][l] = F.sub(c2_q[i][j][l], F.mul(F.mul(pows11[j][j2], pows11[l][j3]), rem[i]))
    co_c2q = to_tri11(c2_q)
    co_dq = to_tri11([[[F.sub(c2_q[i][j][l], tz[i][j][l]) for l in range(n)] for j in range(n)] for i in range(n)])
    in_qz_2b = all(co_c2q[e1][e2][e3] == 0 for e1 in range(1, n) for e2 in range(1, n) for e3 in range(1, n)
                   if not (e1 < 3 and e2 < 3 and e3 < 3))
    in_qx_perp = all(co_dq[e1][e2][e3] == 0 for e1 in range(1, n) for e2 in range(1, n) for e3 in range(1, n))
    assert (not in_qz_2a) and nz_q == 4 and in_qz_2b and in_qx_perp
    print(f"  Thm 5.2(2) F_11 plain-RS Alg4: post-2A in_QZ'={in_qz_2a}, Step 2B fired {nz_q}/4 pairs -> in_QZ'={in_qz_2b}, in_QX^perp={in_qx_perp} PASS")


if __name__ == "__main__":
    t0 = time.time()
    test_theorem_1()
    test_theorem_2()
    test_theorem_3a()
    test_theorem_3b()
    test_theorem_4()
    test_theorem_5()
    print(f"\nALL PC-015100 VERIFICATIONS PASSED in {time.time() - t0:.2f}s.")
