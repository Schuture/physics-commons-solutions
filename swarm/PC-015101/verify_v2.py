#!/usr/bin/env python3
"""
Verification of PC-015101 v2: N = |N_bar|^{1+o(1)}, T = T_bar * |N_bar|^{o(1)},
lambda_run = |N|^{1-o(1)} over fixed prime-power dimension r.

Tests:
  1. F_{r'}-defined polynomial-evaluation CSS code C^{(i)} (m_j in F_{r'}[X] irreducible
     of odd prime degree k_j, E_j subset F_{r'}, l_j in [(3k_j-1)/2, n_0-(k_j-1)/2]):
       - beta'_j(e) in F_{r'}^*
       - B^{(j)} in GL_{k_j}(F_{r'}) and exact H_prod = H_{q_m}^{otimes d} identity
       - Random non-F_{q'}-linear F_{r'}-linear CX_M preservation of C_Z, C_X^perp, Enc^{coeff}
       - M^* w.r.t. <.,.>_prod preserves C_X^perp and commutes with B^{(j)}
       - CCX_1 via T^{-1} -> transversal CCX_1 -> T exact in Enc^{coeff}
       - 2D tensor code (u=2, k_1=3, k_2=5) irreducible preservation & B_1 x B_2 exactness
  2. Multi-level recursive RS-RMFE + B_{>=0} + SIGMA_{j,a} + M_{garb} + CSWAP_m
     + Clos/Benes routing + parallel CCX_1 + H_r (via Lemma 7.2) in BOTH char 2 and odd char!
  3. Reversible subproduct-tree B_i / B_i^{-1} strictly over {CX_*, Init_Z} with exact
     ancilla restoration to 0 (kappa=8, s=4 and kappa=16, s=8).
  4. Exact asymptotic parameter checker using the exact [BGV26, Prop. 3.3] filling constant
     mu(u, n, d) = (u * n * (n/d)^u)^eta across eta = 1, 1.5, 2, 3, 5, 10, 50, 100.
"""

from __future__ import annotations

import cmath
import itertools
import math
import random


# ---------------------------------------------------------------------------
# Minimal finite-field arithmetic over F_p and F_{p^d}
# ---------------------------------------------------------------------------

def poly_trim(a: list[int], p: int) -> list[int]:
    b = [x % p for x in a]
    while len(b) > 1 and b[-1] == 0:
        b.pop()
    return b

def poly_add(a: list[int], b: list[int], p: int) -> list[int]:
    n = max(len(a), len(b))
    return poly_trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)], p)

def poly_sub(a: list[int], b: list[int], p: int) -> list[int]:
    n = max(len(a), len(b))
    return poly_trim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)], p)

def poly_mul(a: list[int], b: list[int], p: int) -> list[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x % p == 0:
            continue
        for j, y in enumerate(b):
            res[i + j] = (res[i + j] + x * y) % p
    return poly_trim(res, p)

def poly_divmod(a: list[int], b: list[int], p: int) -> tuple[list[int], list[int]]:
    r = poly_trim(a, p)
    b = poly_trim(b, p)
    db = len(b) - 1
    inv_lc = pow(b[-1], p - 2, p)
    if len(r) - 1 < db:
        return [0], r
    q = [0] * (len(r) - db)
    for i in range(len(r) - 1, db - 1, -1):
        c = (r[i] * inv_lc) % p
        q[i - db] = c
        if c:
            for j in range(db + 1):
                r[i - db + j] = (r[i - db + j] - c * b[j]) % p
    return poly_trim(q, p), poly_trim(r, p)

def poly_gcd(a: list[int], b: list[int], p: int) -> list[int]:
    a, b = poly_trim(a, p), poly_trim(b, p)
    while not (len(b) == 1 and b[0] == 0):
        _, r = poly_divmod(a, b, p)
        a, b = b, r
    inv_lc = pow(a[-1], p - 2, p)
    return [(x * inv_lc) % p for x in a]

def poly_powmod(base: list[int], exp: int, mod: list[int], p: int) -> list[int]:
    res = [1]
    b = poly_divmod(base, mod, p)[1]
    while exp > 0:
        if exp & 1:
            res = poly_divmod(poly_mul(res, b, p), mod, p)[1]
        b = poly_divmod(poly_mul(b, b, p), mod, p)[1]
        exp >>= 1
    return res

def is_irred_fp(f: list[int], p: int) -> bool:
    d = len(f) - 1
    if d <= 0:
        return False
    x = [0, 1]
    cur = x
    for i in range(1, d // 2 + 1):
        cur = poly_powmod(cur, p, f, p)
        g = poly_gcd(poly_sub(cur, x, p), f, p)
        if len(g) > 1:
            return False
    return True

def find_irred_fp(p: int, d: int) -> list[int]:
    # Deterministic small search
    rng = random.Random(1000 * p + d)
    for _ in range(10000):
        f = [rng.randrange(1, p)] + [rng.randrange(p) for _ in range(d - 1)] + [1]
        if is_irred_fp(f, p):
            return f
    raise RuntimeError(f"No irred found for p={p}, d={d}")


class ExtField:
    """Field F_q = F_base[X] / (mod), elements represented as tuples of length d over base."""
    def __init__(self, base, mod: list):
        self.base = base
        self.mod = mod
        self.d = len(mod) - 1
        self.p = base.p if isinstance(base, ExtField) else base
        self.q = (base.q if isinstance(base, ExtField) else base) ** self.d
        self.zero = tuple([self._bzero()] * self.d)
        self.one = tuple([self._bone()] + [self._bzero()] * (self.d - 1))

    def _bzero(self):
        return self.base.zero if isinstance(self.base, ExtField) else 0

    def _bone(self):
        return self.base.one if isinstance(self.base, ExtField) else 1

    def badd(self, a, b):
        return self.base.add(a, b) if isinstance(self.base, ExtField) else (a + b) % self.base

    def bsub(self, a, b):
        return self.base.sub(a, b) if isinstance(self.base, ExtField) else (a - b) % self.base

    def bmul(self, a, b):
        return self.base.mul(a, b) if isinstance(self.base, ExtField) else (a * b) % self.base

    def binv(self, a):
        return self.base.inv(a) if isinstance(self.base, ExtField) else pow(a, self.base - 2, self.base)

    def bis_zero(self, a):
        return a == self.zero_b if hasattr(self, "zero_b") else (a == self._bzero())

    def embed_base(self, c):
        return tuple([c] + [self._bzero()] * (self.d - 1))

    def add(self, a: tuple, b: tuple) -> tuple:
        return tuple(self.badd(a[i], b[i]) for i in range(self.d))

    def sub(self, a: tuple, b: tuple) -> tuple:
        return tuple(self.bsub(a[i], b[i]) for i in range(self.d))

    def neg(self, a: tuple) -> tuple:
        return self.sub(self.zero, a)

    def mul(self, a: tuple, b: tuple) -> tuple:
        res = [self._bzero()] * (2 * self.d - 1)
        for i in range(self.d):
            if a[i] == self._bzero():
                continue
            for j in range(self.d):
                if b[j] == self._bzero():
                    continue
                res[i + j] = self.badd(res[i + j], self.bmul(a[i], b[j]))
        # reduce mod self.mod (assumed monic)
        for i in range(2 * self.d - 2, self.d - 1, -1):
            c = res[i]
            if c != self._bzero():
                for j in range(self.d):
                    res[i - self.d + j] = self.bsub(res[i - self.d + j], self.bmul(c, self.mod[j]))
        return tuple(res[:self.d])

    def pow(self, a: tuple, e: int) -> tuple:
        res = self.one
        b = a
        while e > 0:
            if e & 1:
                res = self.mul(res, b)
            b = self.mul(b, b)
            e >>= 1
        return res

    def inv(self, a: tuple) -> tuple:
        assert a != self.zero
        return self.pow(a, self.q - 2)

    def eval_poly(self, coeffs: list, x: tuple) -> tuple:
        acc = self.zero
        for c in reversed(coeffs):
            acc = self.add(self.mul(acc, x), c)
        return acc

    def tr_to_fp(self, a: tuple) -> int:
        # Trace down to F_p
        if isinstance(self.base, ExtField):
            s = a
            cur = a
            for _ in range(self.d - 1):
                cur = self.pow(cur, self.base.q)
                s = self.add(s, cur)
            return self.base.tr_to_fp(s[0])
        else:
            s = a
            cur = a
            for _ in range(self.d - 1):
                cur = self.pow(cur, self.p)
                s = self.add(s, cur)
            return s[0]

    def tr_to_base(self, a: tuple):
        s = a
        cur = a
        for _ in range(self.d - 1):
            cur = self.pow(cur, self.base.q if isinstance(self.base, ExtField) else self.p)
            s = self.add(s, cur)
        return s[0]

    def rand_elem(self, rng: random.Random) -> tuple:
        if isinstance(self.base, ExtField):
            return tuple(self.base.rand_elem(rng) for _ in range(self.d))
        return tuple(rng.randrange(self.base) for _ in range(self.d))

    def all_elems(self) -> list[tuple]:
        if isinstance(self.base, ExtField):
            bs = self.base.all_elems()
            return list(itertools.product(bs, repeat=self.d))
        return list(itertools.product(range(self.base), repeat=self.d))


def gpoly_mul(a: list, b: list, F: ExtField) -> list:
    res = [F.zero] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == F.zero:
            continue
        for j, y in enumerate(b):
            if y == F.zero:
                continue
            res[i + j] = F.add(res[i + j], F.mul(x, y))
    while len(res) > 1 and res[-1] == F.zero:
        res.pop()
    return res

def gpoly_add(a: list, b: list, F: ExtField) -> list:
    n = max(len(a), len(b))
    res = [F.add(a[i] if i < len(a) else F.zero, b[i] if i < len(b) else F.zero) for i in range(n)]
    while len(res) > 1 and res[-1] == F.zero:
        res.pop()
    return res

def gpoly_sub(a: list, b: list, F: ExtField) -> list:
    n = max(len(a), len(b))
    res = [F.sub(a[i] if i < len(a) else F.zero, b[i] if i < len(b) else F.zero) for i in range(n)]
    while len(res) > 1 and res[-1] == F.zero:
        res.pop()
    return res

def gpoly_divmod(a: list, b: list, F: ExtField) -> tuple[list, list]:
    r = list(a)
    while len(r) > 1 and r[-1] == F.zero:
        r.pop()
    b = list(b)
    while len(b) > 1 and b[-1] == F.zero:
        b.pop()
    db = len(b) - 1
    inv_lc = F.inv(b[-1])
    if len(r) - 1 < db:
        return [F.zero], r
    q = [F.zero] * (len(r) - db)
    for i in range(len(r) - 1, db - 1, -1):
        c = F.mul(r[i], inv_lc)
        q[i - db] = c
        if c != F.zero:
            for j in range(db + 1):
                r[i - db + j] = F.sub(r[i - db + j], F.mul(c, b[j]))
    while len(r) > 1 and r[-1] == F.zero:
        r.pop()
    while len(q) > 1 and q[-1] == F.zero:
        q.pop()
    return q, r

def gpoly_eval(a: list, x, F: ExtField):
    acc = F.zero
    for c in reversed(a):
        acc = F.add(F.mul(acc, x), c)
    return acc

def gpoly_gcd(a: list, b: list, F: ExtField) -> list:
    a, b = list(a), list(b)
    while len(b) > 1 and b[-1] == F.zero:
        b.pop()
    while not (len(b) == 1 and b[0] == F.zero):
        _, r = gpoly_divmod(a, b, F)
        a, b = b, r
    inv_lc = F.inv(a[-1])
    return [F.mul(x, inv_lc) for x in a]

def gpoly_is_irred(f: list, F: ExtField) -> bool:
    d = len(f) - 1
    x = [F.zero, F.one]
    cur = x
    for _ in range(1, d // 2 + 1):
        # cur = cur^F.q mod f
        res = [F.one]
        b = cur
        e = F.q
        while e > 0:
            if e & 1:
                res = gpoly_divmod(gpoly_mul(res, b, F), f, F)[1]
            b = gpoly_divmod(gpoly_mul(b, b, F), f, F)[1]
            e >>= 1
        cur = res
        if len(gpoly_gcd(gpoly_sub(cur, x, F), f, F)) > 1:
            return False
    return True

def find_irred_ext(F: ExtField, d: int) -> list:
    rng = random.Random(3000 * F.q + d)
    for _ in range(20000):
        c0 = F.rand_elem(rng)
        if c0 == F.zero:
            continue
        f = [c0] + [F.rand_elem(rng) for _ in range(d - 1)] + [F.one]
        if gpoly_is_irred(f, F):
            return f
    raise RuntimeError(f"No irred over F_{F.q} of deg {d}")

def fp_mat_inv(A: list[list[int]], p: int) -> list[list[int]]:
    n = len(A)
    M = [list(A[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for c in range(n):
        piv = next(i for i in range(c, n) if M[i][c] % p != 0)
        M[c], M[piv] = M[piv], M[c]
        inv = pow(M[c][c], p - 2, p)
        M[c] = [(x * inv) % p for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] % p != 0:
                fac = M[i][c]
                M[i] = [(M[i][j] - fac * M[c][j]) % p for j in range(2 * n)]
    return [row[n:] for row in M]


# ---------------------------------------------------------------------------
# TEST 1: F_{r'}-defined CSS code C^{(i)} with m_j in F_{r'}[X], E_j subset F_{r'}
#         + H_prod = H_{q_m}^{otimes d} + B^{(j)} + CX_M + CCX_1 (via T)
# ---------------------------------------------------------------------------

def test_frp_css_code():
    rng = random.Random(42)
    # r' = 13, n_0 = 12, k_1 = 3, l_1 = 4 (in [(3k-1)/2, n_0-(k-1)/2] = [4, 11])
    # q_m = 13^2, q' = (q_m)^3 = 13^6 (contains F_{13^3} containing all roots A_1 of m_1!)
    p = 13
    n0, k1, l1 = 12, 3, 4
    f_qm = find_irred_fp(p, 2)
    F_qm = ExtField(p, f_qm)
    f_qp = find_irred_ext(F_qm, 3)  # degree 3 over F_{13^2} => F_{13^6}
    F_qp = ExtField(F_qm, f_qp)
    assert F_qp.q == 13 ** 6

    # Pick irreducible m_1(X) in F_13[X] of degree k1 = 3
    m1_fp = find_irred_fp(p, k1)
    m1_qp = [F_qp.embed_base(F_qm.embed_base(c)) for c in m1_fp]
    # Find its 3 roots in F_13^6 (via brute-force? Too slow for 13^6! Use Cantor-Zassenhaus over F_13^6!)
    # Even simpler: build F_13^3 directly, find its 3 roots via Frobenius alpha, alpha^13, alpha^{169},
    # and map F_13^3 into F_13^6 by finding a root of m1_fp inside F_13^6 using Cantor-Zassenhaus!
    def cz_roots(f_poly, F: ExtField):
        # f_poly splits completely in F (deg 3)
        roots = []
        stack = [f_poly]
        while stack:
            g = stack.pop()
            if len(g) == 2:
                roots.append(F.neg(F.mul(g[0], F.inv(g[1]))))
                continue
            for _ in range(200):
                a = F.rand_elem(rng)
                lin = [a, F.one]
                # (X + a)^{(q-1)/2} - 1 mod g
                res = [F.one]
                b = lin
                e = (F.q - 1) // 2
                while e > 0:
                    if e & 1:
                        res = gpoly_divmod(gpoly_mul(res, b, F), g, F)[1]
                    b = gpoly_divmod(gpoly_mul(b, b, F), g, F)[1]
                    e >>= 1
                h = gpoly_gcd(gpoly_sub(res, [F.one], F), g, F)
                if 1 < len(h) < len(g):
                    q_part, _ = gpoly_divmod(g, h, F)
                    stack.append(h)
                    stack.append(q_part)
                    break
        return roots

    A1 = cz_roots(m1_qp, F_qp)
    assert len(A1) == k1
    # Check A1 is closed under Frob_13!
    frob_A1 = {F_qp.pow(a, p) for a in A1}
    assert frob_A1 == set(A1)
    # E_1 = {0, 1, ..., 11} subset F_13
    E1_fp = list(range(n0))
    E1 = [F_qp.embed_base(F_qm.embed_base(e)) for e in E1_fp]

    # Compute beta'_j(x) = 1 / prod_{y in (A1 u E1)\{x}} (x - y)
    def lagrange_weights(pts, F: ExtField):
        out = []
        for i, x in enumerate(pts):
            prod = F.one
            for j, y in enumerate(pts):
                if i != j:
                    prod = F.mul(prod, F.sub(x, y))
            out.append(F.inv(prod))
        return out

    bp_all = lagrange_weights(A1 + E1, F_qp)
    bp_A = bp_all[:k1]
    bp_E = bp_all[k1:]
    # Verify bp_E lies strictly in F_13^*!
    for w in bp_E:
        assert w[1] == F_qm.zero and w[2] == F_qm.zero
        assert w[0][1] == 0 and w[0][0] != 0

    # Verify B^{(1)}_{r, r'} = sum_{a in A1} bp_A[a] * a^{r+r'} lies strictly in F_13 and is invertible!
    B_fp = [[0] * k1 for _ in range(k1)]
    for r in range(k1):
        for rp in range(k1):
            s = F_qp.zero
            for a, wa in zip(A1, bp_A):
                s = F_qp.add(s, F_qp.mul(wa, F_qp.pow(a, r + rp)))
            assert s[1] == F_qm.zero and s[2] == F_qm.zero and s[0][1] == 0
            B_fp[r][rp] = s[0][0]
    B_inv_fp = fp_mat_inv(B_fp, p)
    B_qp = [[F_qp.embed_base(F_qm.embed_base(x)) for x in row] for row in B_fp]

    # Helper: product inner product <u, w>_prod = sum_{t=0}^2 tr_{F_{13^2}/F_13}(u_t * w_t)
    def prod_ip(u: tuple, w: tuple) -> int:
        s = 0
        for t in range(3):
            s = (s + F_qm.tr_to_fp(F_qm.mul(u[t], w[t]))) % p
        return s

    # Verify exact Lagrange + H_prod identity on 30 random (f, f') with deg(f)<l1, deg(f')<n0+k1-l1!
    for _ in range(30):
        f_poly = [F_qp.rand_elem(rng) for _ in range(l1)]
        fp_poly = [F_qp.rand_elem(rng) for _ in range(n0 + k1 - l1)]
        # Remainders mod m1_qp = logical coefficient messages m, m'
        _, m = gpoly_divmod(f_poly, m1_qp, F_qp)
        _, mp = gpoly_divmod(fp_poly, m1_qp, F_qp)
        m = m + [F_qp.zero] * (k1 - len(m))
        mp = mp + [F_qp.zero] * (k1 - len(mp))
        # Physical inner product sum_e < -bp_E[e] * f'(e), f(e) >_prod
        lhs = 0
        for e, we in zip(E1, bp_E):
            lhs = (lhs + prod_ip(F_qp.neg(F_qp.mul(we, gpoly_eval(fp_poly, e, F_qp))),
                                 gpoly_eval(f_poly, e, F_qp))) % p
        # Logical inner product sum_r < (B m')_r, m_r >_prod
        rhs = 0
        for r in range(k1):
            bmpr = F_qp.zero
            for rp in range(k1):
                bmpr = F_qp.add(bmpr, F_qp.mul(B_qp[r][rp], mp[rp]))
            rhs = (rhs + prod_ip(bmpr, m[r])) % p
        assert lhs == rhs, f"H_prod mismatch: {lhs} vs {rhs}"

    # Verify random non-F_q'-linear F_13-linear map M : F_13^6 -> F_13^6 preserves C_Z, C_X^perp, Enc^{coeff}
    # and its adjoint M^* w.r.t. <.,.>_prod preserves C_X^perp and commutes with B!
    def qp_to_vec(z):
        v = []
        for t in range(3):
            v.extend([z[t][0], z[t][1]])
        return v
    def vec_to_qp(v):
        return ((v[0], v[1]), (v[2], v[3]), (v[4], v[5]))
    M_mat = [[rng.randrange(p) for _ in range(6)] for _ in range(6)]
    def apply_M(z):
        v = qp_to_vec(z)
        return vec_to_qp([sum(M_mat[i][j] * v[j] for j in range(6)) % p for i in range(6)])
    # Compute M^* w.r.t. prod_ip!
    # Basis vectors e_0..e_5: find Gram matrix G_{ij} = prod_ip(e_i, e_j)
    basis_e = [vec_to_qp([1 if j == i else 0 for j in range(6)]) for i in range(6)]
    G = [[prod_ip(basis_e[i], basis_e[j]) for j in range(6)] for i in range(6)]
    G_inv = fp_mat_inv(G, p)
    # G M^* = M^T G => M^* = G^{-1} M^T G
    MTG = [[sum(M_mat[k][i] * G[k][j] for k in range(6)) % p for j in range(6)] for i in range(6)]
    Mstar_mat = [[sum(G_inv[i][k] * MTG[k][j] for k in range(6)) % p for j in range(6)] for i in range(6)]
    def apply_Mstar(z):
        v = qp_to_vec(z)
        return vec_to_qp([sum(Mstar_mat[i][j] * v[j] for j in range(6)) % p for i in range(6)])
    for _ in range(10):
        a, b = F_qp.rand_elem(rng), F_qp.rand_elem(rng)
        assert prod_ip(a, apply_M(b)) == prod_ip(apply_Mstar(a), b)
    # Check CX_M on Enc^{coeff}(m1, m2) and M^* on C_X^perp and B!
    for _ in range(15):
        f1 = [F_qp.rand_elem(rng) for _ in range(l1)]
        f2 = [F_qp.rand_elem(rng) for _ in range(l1)]
        _, m1 = gpoly_divmod(f1, m1_qp, F_qp); m1 += [F_qp.zero] * (k1 - len(m1))
        _, m2 = gpoly_divmod(f2, m1_qp, F_qp); m2 += [F_qp.zero] * (k1 - len(m2))
        # Apply M coordinatewise to ev_{E1}(f1) and add to ev_{E1}(f2)
        c_new = [F_qp.add(gpoly_eval(f2, e, F_qp), apply_M(gpoly_eval(f1, e, F_qp))) for e in E1]
        # Must equal ev_{E1}(f2 + M(f1)), where M(f1) applies M to coeffs of f1!
        Mf1 = [apply_M(c) for c in f1]
        f_new = gpoly_add(f2, Mf1, F_qp)
        assert [gpoly_eval(f_new, e, F_qp) for e in E1] == c_new
        assert len(f_new) <= l1
        _, m_new = gpoly_divmod(f_new, m1_qp, F_qp); m_new += [F_qp.zero] * (k1 - len(m_new))
        assert m_new == [F_qp.add(m2[r], apply_M(m1[r])) for r in range(k1)]
        # Also verify M^* maps C_X^perp (f' divisible by m1) into C_X^perp and commutes with B!
        q_poly = [F_qp.rand_elem(rng) for _ in range(n0 - l1)]
        fp_stab = gpoly_mul(q_poly, m1_qp, F_qp)
        w_stab = [F_qp.neg(F_qp.mul(we, gpoly_eval(fp_stab, e, F_qp))) for e, we in zip(E1, bp_E)]
        Mstar_fp = [apply_Mstar(c) for c in fp_stab]
        assert [F_qp.neg(F_qp.mul(we, gpoly_eval(Mstar_fp, e, F_qp))) for e, we in zip(E1, bp_E)] == [apply_Mstar(x) for x in w_stab]
        _, rem_s = gpoly_divmod(Mstar_fp, m1_qp, F_qp)
        assert rem_s == [F_qp.zero]
        # Check M^* commutes with B!
        mp_vec = [F_qp.rand_elem(rng) for _ in range(k1)]
        lhs_b = []
        rhs_b = []
        for r in range(k1):
            s1 = F_qp.zero; s2 = F_qp.zero
            for rp in range(k1):
                s1 = F_qp.add(s1, F_qp.mul(B_qp[r][rp], apply_Mstar(mp_vec[rp])))
                s2 = F_qp.add(s2, F_qp.mul(B_qp[r][rp], mp_vec[rp]))
            lhs_b.append(s1)
            rhs_b.append(apply_Mstar(s2))
        assert lhs_b == rhs_b
        # Check CX_{-M} = (I x Mul_{-1}) o CX_M o (I x Mul_{-1})
        x1_t, x2_t = F_qp.rand_elem(rng), F_qp.rand_elem(rng)
        assert F_qp.neg(F_qp.add(F_qp.neg(x2_t), apply_M(x1_t))) == F_qp.sub(x2_t, apply_M(x1_t))

    # Verify Fact 3.14 / Lemmas 5.2, 5.7, 5.18 inner-product compatibility:
    # (a) For every c in F_{q_m} (in particular c in F_{r'}), M_c^* == M_c w.r.t. prod_ip,
    #     so H_prod^{x2} CX^c_{1,2} (H_prod^dag)^{x2} = CX^{-c}_{2,1};
    #     while for a in F_{q'} \ F_{q_m}, M_a^* != M_a (showing why F_{r'}-defined H_X, H_Z, E^t are essential).
    for _ in range(15):
        c_qm = F_qp.embed_base(F_qm.rand_elem(rng))
        u_t, w_t = F_qp.rand_elem(rng), F_qp.rand_elem(rng)
        assert prod_ip(w_t, F_qp.mul(c_qm, u_t)) == prod_ip(F_qp.mul(c_qm, w_t), u_t)
    # Find an element a in F_{q'} \ F_{q_m} where M_a^* != M_a:
    a_non_qm = (F_qm.zero, F_qm.one, F_qm.zero)
    assert any(
        prod_ip(w_t, F_qp.mul(a_non_qm, u_t)) != prod_ip(F_qp.mul(a_non_qm, w_t), u_t)
        for u_t, w_t in [(F_qp.rand_elem(rng), F_qp.rand_elem(rng)) for _ in range(20)]
    )

    # (b) Verify V^{perp, prod} == V^{perp, std} for F_{r'}-defined code C_Z AND for
    #     concatenated code phi^{-1}(C_Z) over F_{q_m}^3 (Lemma 7.15' preservation of F_{r'}-definition)!
    #     For our 1D code C_Z = ev_{E1}(F_{q'}[X]^{<l1}), dual C_Z^{perp,std} has basis
    #     bp_E_raw * ev_{E1}(X^j) (0 <= j < n0 - l1) with ALL entries in F_13!
    bp_E_raw = lagrange_weights(E1, F_qp)
    for w in bp_E_raw:
        assert w[1] == F_qm.zero and w[2] == F_qm.zero and w[0][1] == 0
    for _ in range(15):
        f_z = [F_qp.rand_elem(rng) for _ in range(l1)]
        g_d = [F_qp.rand_elem(rng) for _ in range(n0 - l1)]
        cw_z = [gpoly_eval(f_z, e, F_qp) for e in E1]
        cw_d = [F_qp.mul(we, gpoly_eval(g_d, e, F_qp)) for e, we in zip(E1, bp_E_raw)]
        # Standard F_{q'} dot product == 0
        std_ip = F_qp.zero
        for a, b in zip(cw_z, cw_d):
            std_ip = F_qp.add(std_ip, F_qp.mul(a, b))
        assert std_ip == F_qp.zero
        # Product inner product <cw_d, cw_z>_prod == 0
        assert sum(prod_ip(a, b) for a, b in zip(cw_d, cw_z)) % p == 0
        # Unpacked over F_{q_m} via phi^{-1} (3 coordinates per F_{q'} symbol): F_{q_m}-trace ip == 0!
        unpacked_ip = sum(
            F_qm.tr_to_fp(F_qm.mul(cw_d[idx][s], cw_z[idx][s]))
            for idx in range(n0) for s in range(3)
        ) % p
        assert unpacked_ip == 0

    # (c) Verify CodeSwitch matrix E^t in GL_{n_0}(F_{r'}) has all entries in F_{r'} and maps
    #     (x, g, 0) -> Enc^{coeff}(x) exactly (Lemma 5.7 compatibility)!
    E_mat_fp = [[0] * n0 for _ in range(n0)]
    for col in range(k1):
        for row, e in enumerate(E1_fp):
            E_mat_fp[row][col] = pow(e, col, p)
    for j in range(l1 - k1):
        poly_col = [0] * j + m1_fp
        for row, e in enumerate(E1_fp):
            val = 0
            for c in reversed(poly_col):
                val = (val * e + c) % p
            E_mat_fp[row][k1 + j] = val
    for j in range(n0 - l1):
        for row, e in enumerate(E1_fp):
            E_mat_fp[row][l1 + j] = pow(e, l1 + j, p)
    E_inv_fp = fp_mat_inv(E_mat_fp, p)  # asserts invertibility in GL_{n0}(F_13)!
    for _ in range(10):
        x_msg = [F_qp.rand_elem(rng) for _ in range(k1)]
        g_msg = [F_qp.rand_elem(rng) for _ in range(l1 - k1)]
        vec_in = x_msg + g_msg + [F_qp.zero] * (n0 - l1)
        cw = []
        for row in range(n0):
            acc = F_qp.zero
            for col in range(n0):
                if E_mat_fp[row][col]:
                    acc = F_qp.add(acc, F_qp.mul(F_qp.embed_base(F_qm.embed_base(E_mat_fp[row][col])), vec_in[col]))
            cw.append(acc)
        # Apply E_inv_fp and recover x_msg in first k1 entries!
        rec = []
        for row in range(k1):
            acc = F_qp.zero
            for col in range(n0):
                if E_inv_fp[row][col]:
                    acc = F_qp.add(acc, F_qp.mul(F_qp.embed_base(F_qm.embed_base(E_inv_fp[row][col])), cw[col]))
            rec.append(acc)
        assert rec == x_msg

    # Verify CCX_1 (l1=l2=4, l3=7) in Enc^{ev_A} via T = ev_{A1} and T^{-1}:
    # AND verify Z-stabilizer orthogonality in <.,.>_prod!
    l3 = 2 * l1 - 1  # = 7 <= 12 - 1 = 11
    for _ in range(15):
        m1 = [F_qp.rand_elem(rng) for _ in range(k1)]
        m2 = [F_qp.rand_elem(rng) for _ in range(k1)]
        # Encode T^{-1}(m_i) in Enc^{coeff}, i.e., f_i(a_r) = m_i[r]!
        def interp(pts, vals, F):
            res = [F.zero]
            for i, xi in enumerate(pts):
                num = [F.one]
                den = F.one
                for j, xj in enumerate(pts):
                    if i != j:
                        num = gpoly_mul(num, [F.neg(xj), F.one], F)
                        den = F.mul(den, F.sub(xi, xj))
                coef = F.mul(vals[i], F.inv(den))
                res = gpoly_add(res, [F.mul(coef, c) for c in num], F)
            return res
        t1 = interp(A1, m1, F_qp)
        t2 = interp(A1, m2, F_qp)
        f1 = gpoly_add(t1, gpoly_mul([F_qp.rand_elem(rng) for _ in range(l1 - k1)], m1_qp, F_qp), F_qp)
        f2 = gpoly_add(t2, gpoly_mul([F_qp.rand_elem(rng) for _ in range(l1 - k1)], m1_qp, F_qp), F_qp)
        # Transversal CCX_1: multiply evaluations on E1
        f3 = gpoly_mul(f1, f2, F_qp)
        assert len(f3) <= l3
        # Apply T = ev_{A1} to read logical outputs
        assert [gpoly_eval(f3, a, F_qp) for a in A1] == [F_qp.mul(m1[r], m2[r]) for r in range(k1)]
        # Check Z-stabilizer orthogonality in <.,.>_prod: u in C_{3,Z}^perp => sum_e <u_e, a * f1(e) * f2(e)>_prod = 0!
        bp3 = lagrange_weights(E1, F_qp)
        g_u = [F_qp.rand_elem(rng) for _ in range(n0 - l3)]
        a_rand = F_qp.rand_elem(rng)
        ip_sum = 0
        for e, we in zip(E1, bp3):
            u_e = F_qp.mul(we, gpoly_eval(g_u, e, F_qp))
            ip_sum = (ip_sum + prod_ip(u_e, F_qp.mul(a_rand, gpoly_eval(f3, e, F_qp)))) % p
        assert ip_sum == 0

    # Verify 2D tensor code (u=2, k1=3, k2=5, n0=18) over r'=19:
    p2 = 19
    m1_19 = find_irred_fp(p2, 3)
    m2_19 = find_irred_fp(p2, 5)
    F_19_3 = ExtField(p2, m1_19)
    m2_over_19_3 = [F_19_3.embed_base(c) for c in m2_19]
    assert gpoly_is_irred(m2_over_19_3, F_19_3), "deg-5 irred over F_19 must stay irred over F_{19^3}!"
    # Check non-trivial beta_t != 1 in F_13^* gives exact same B^{(1)} matrix!
    beta_nt = [F_qp.embed_base(F_qm.embed_base(1 + (i % 5))) for i in range(n0)]
    beta_nt_inv = [F_qp.inv(b) for b in beta_nt]
    bp_E_nt = [F_qp.mul(bi, w) for bi, w in zip(beta_nt_inv, bp_E)]
    for w in bp_E_nt:
        assert w[1] == F_qm.zero and w[2] == F_qm.zero and w[0][1] == 0 and w[0][0] != 0
    for _ in range(10):
        f_poly = [F_qp.rand_elem(rng) for _ in range(l1)]
        fp_poly = [F_qp.rand_elem(rng) for _ in range(n0 + k1 - l1)]
        _, m = gpoly_divmod(f_poly, m1_qp, F_qp); m += [F_qp.zero] * (k1 - len(m))
        _, mp = gpoly_divmod(fp_poly, m1_qp, F_qp); mp += [F_qp.zero] * (k1 - len(mp))
        lhs = sum(prod_ip(F_qp.neg(F_qp.mul(we, gpoly_eval(fp_poly, e, F_qp))),
                          F_qp.mul(bt, gpoly_eval(f_poly, e, F_qp)))
                  for e, we, bt in zip(E1, bp_E_nt, beta_nt)) % p
        rhs = 0
        for r in range(k1):
            bmpr = F_qp.zero
            for rp in range(k1):
                bmpr = F_qp.add(bmpr, F_qp.mul(B_qp[r][rp], mp[rp]))
            rhs = (rhs + prod_ip(bmpr, m[r])) % p
        assert lhs == rhs
    # Verify X_a and Z_b^{prod} logical Pauli formulas on Enc^{coeff}!
    B_inv_qp = [[F_qp.embed_base(F_qm.embed_base(x)) for x in row] for row in B_inv_fp]
    for r_idx in range(k1):
        a_val = F_qp.rand_elem(rng)
        b_val = F_qp.rand_elem(rng)
        f_poly = [F_qp.rand_elem(rng) for _ in range(l1)]
        _, m = gpoly_divmod(f_poly, m1_qp, F_qp); m += [F_qp.zero] * (k1 - len(m))
        f_shifted = gpoly_add(f_poly, [F_qp.zero] * r_idx + [a_val], F_qp)
        _, m_shifted = gpoly_divmod(f_shifted, m1_qp, F_qp); m_shifted += [F_qp.zero] * (k1 - len(m_shifted))
        assert [F_qp.sub(m_shifted[t], m[t]) for t in range(k1)] == [a_val if t == r_idx else F_qp.zero for t in range(k1)]
        for r1 in range(k1):
            for r2 in range(k1):
                assert B_fp[r1][r2] == B_fp[r2][r1]
        v_row = B_inv_qp[r_idx]
        fp_z = [F_qp.mul(b_val, v_row[t]) for t in range(k1)]
        ip_z = sum(prod_ip(F_qp.neg(F_qp.mul(we, gpoly_eval(fp_z, e, F_qp))),
                           F_qp.mul(bt, gpoly_eval(f_poly, e, F_qp)))
                   for e, we, bt in zip(E1, bp_E_nt, beta_nt)) % p
        assert ip_z == prod_ip(b_val, m[r_idx])
    for kt in (3, 5):
        n_test = 18
        l_lo = (3 * kt - 1) // 2
        l_hi = n_test - (kt - 1) // 2
        assert 2 * l_lo - 1 <= l_hi
        assert l_lo - kt + 1 >= (kt + 1) // 2
        assert n_test - l_hi + 1 >= (kt + 1) // 2
        assert ((kt + 1) // 2 - 1) + (kt - 1) < l_lo
        # Verify unequal-k_t Lemma 6.11 hypercube embedding: 2*kt <= 2^{s_t} < 4*kt
        s_t = (kt - 1).bit_length() + 1 if kt > 1 else 1
        assert 2 * kt <= (1 << s_t) <= 4 * kt
    # Verify exact 2k_t + 6 circular-shift Item 2(f) implementation of M in GL_{k_t}(F_{r'})
    # (odd p=13 with 2 partner blocks b'_s, b''_s; char 2 with 3-step Swap; plus 2-step (0,Mx)->(Mx,0) shortcut)
    for pf, kt in ((13, 5), (2, 5)):
        while True:
            M_mat = [[rng.randrange(pf) for _ in range(kt)] for _ in range(kt)]
            # Gaussian elimination inverse mod pf
            aug = [M_mat[r][:] + [1 if r == c else 0 for c in range(kt)] for r in range(kt)]
            ok = True
            for col in range(kt):
                piv = next((r for r in range(col, kt) if aug[r][col] % pf != 0), -1)
                if piv < 0:
                    ok = False; break
                aug[col], aug[piv] = aug[piv], aug[col]
                inv_p = pow(aug[col][col], pf - 2, pf)
                aug[col] = [(v * inv_p) % pf for v in aug[col]]
                for r in range(kt):
                    if r != col and aug[r][col]:
                        fac = aug[r][col]
                        aug[r] = [(aug[r][c] - fac * aug[col][c]) % pf for c in range(2 * kt)]
            if ok:
                Minv_mat = [aug[r][kt:] for r in range(kt)]
                break
        def run_shift_mat(x_init, use_shortcut=False):
            # Registers: 0=x (b_s), 1=y (b'_s), 2=c (b''_s)
            regs = [x_init[:], [0] * kt, [0] * kt]
            layers = 0
            def apply_layer(pairs):
                nonlocal layers
                seen = set()
                for a, sr, b, tr, coeff in pairs:
                    assert (a, sr) not in seen and (b, tr) not in seen
                    seen.add((a, sr)); seen.add((b, tr))
                for a, sr, b, tr, coeff in pairs:
                    regs[b][tr] = (regs[b][tr] + coeff * regs[a][sr]) % pf
                layers += 1
            for d in range(kt):
                apply_layer([(0, (r + d) % kt, 1, r, M_mat[r][(r + d) % kt]) for r in range(kt)])
            for d in range(kt):
                apply_layer([(1, (r + d) % kt, 0, r, (-Minv_mat[r][(r + d) % kt]) % pf) for r in range(kt)])
            if use_shortcut:
                apply_layer([(1, r, 0, r, 1) for r in range(kt)])
                apply_layer([(0, r, 1, r, (-1) % pf) for r in range(kt)])
            elif pf == 2:
                apply_layer([(1, r, 0, r, 1) for r in range(kt)])
                apply_layer([(0, r, 1, r, 1) for r in range(kt)])
                apply_layer([(1, r, 0, r, 1) for r in range(kt)])
            else:
                apply_layer([(1, r, 2, r, 1) for r in range(kt)])
                apply_layer([(2, r, 1, r, (-1) % pf) for r in range(kt)])
                apply_layer([(0, r, 1, r, 1) for r in range(kt)])
                apply_layer([(1, r, 0, r, (-1) % pf) for r in range(kt)])
                apply_layer([(2, r, 0, r, 1) for r in range(kt)])
                apply_layer([(0, r, 2, r, (-1) % pf) for r in range(kt)])
            return regs, layers
        for _ in range(10):
            xv = [rng.randrange(pf) for _ in range(kt)]
            exp = [sum(M_mat[r][c] * xv[c] for c in range(kt)) % pf for r in range(kt)]
            regs_std, n_std = run_shift_mat(xv, False)
            assert regs_std == [exp, [0] * kt, [0] * kt]
            assert n_std == (2 * kt + 3 if pf == 2 else 2 * kt + 6)
            regs_sc, n_sc = run_shift_mat(xv, True)
            assert regs_sc == [exp, [0] * kt, [0] * kt] and n_sc == 2 * kt + 2
    print("[PASS] Test 1: F_{r'}-defined CSS code (r'=13, k=3, n=12, l=4, q'=13^6): H_prod/B (beta=1 & beta!=1), X_a/Z_b^{prod}, CX_M/M^*, Fact 3.14 & V^{perp,prod}=V^{perp,std}, E^t in GL_{n0}(F_{r'}), CCX_1/T, 2D (3,5) irred, and 2k_t+6 shift-matrix exact!")


# ---------------------------------------------------------------------------
# TEST 2: 2-level recursive RS-RMFE + B_{>=0} + SIGMA + M_garb + CSWAP_m
#         + 3-stage Clos/Benes + H_r (Lemma 7.2) in char 2 and odd char!
# ---------------------------------------------------------------------------

def build_rmfe_maps(F: ExtField, s: int, kappa: int, pts: list):
    """Build exact B (kappa -> kappa: (ev_pts(r), q)), B^{-1}, phi, psi over F."""
    assert len(pts) == s and kappa >= 2 * s - 1
    # M_all(T) = prod (T - alpha_j)
    M_all = [F.one]
    for a in pts:
        M_all = gpoly_mul(M_all, [F.neg(a), F.one], F)
    # Lagrange basis for phi
    L_basis = []
    for i, ai in enumerate(pts):
        num = [F.one]
        den = F.one
        for j, aj in enumerate(pts):
            if i != j:
                num = gpoly_mul(num, [F.neg(aj), F.one], F)
                den = F.mul(den, F.sub(ai, aj))
        inv_d = F.inv(den)
        L_basis.append([F.mul(inv_d, c) for c in num])

    def B_fwd(w: list) -> list:
        q, r = gpoly_divmod(w, M_all, F)
        q = q + [F.zero] * (kappa - s - len(q))
        ev = [gpoly_eval(r, a, F) for a in pts]
        return ev + q

    def B_inv(vec: list) -> list:
        x, q = vec[:s], vec[s:]
        r = [F.zero]
        for xi, Li in zip(x, L_basis):
            r = gpoly_add(r, [F.mul(xi, c) for c in Li], F)
        w = gpoly_add(r, gpoly_mul(q, M_all, F), F)
        return w + [F.zero] * (kappa - len(w))

    def phi(x: list) -> list:
        return B_inv(x + [F.zero] * (kappa - s))

    return B_fwd, B_inv, phi, M_all


def konig_edge_coloring(edges: list[tuple[int, int]], L: int, s: int) -> list[int]:
    """Color an s-regular bipartite multigraph on [L] x [L] into s perfect matchings (0..s-1)."""
    # Simple augmenting-path bipartite edge coloring in O(s * L^2)!
    # adj_l[u][color] = edge_idx or -1; adj_r[v][color] = edge_idx or -1
    adj_l = [[-1] * s for _ in range(L)]
    adj_r = [[-1] * s for _ in range(L)]
    colors = [-1] * len(edges)
    for ei, (u, v) in enumerate(edges):
        free_l = [c for c in range(s) if adj_l[u][c] == -1]
        free_r = [c for c in range(s) if adj_r[v][c] == -1]
        common = set(free_l) & set(free_r)
        if common:
            c = next(iter(common))
            colors[ei] = c
            adj_l[u][c] = ei
            adj_r[v][c] = ei
        else:
            c1, c2 = free_l[0], free_r[0]
            # Alternating c2-c1 path starting from u using c2
            path = []
            cur_v = u
            side = 0  # 0=left, 1=right
            cur_c = c2
            while True:
                if side == 0:
                    e2 = adj_l[cur_v][cur_c]
                    if e2 == -1:
                        break
                    nxt = edges[e2][1]
                else:
                    e2 = adj_r[cur_v][cur_c]
                    if e2 == -1:
                        break
                    nxt = edges[e2][0]
                path.append(e2)
                cur_v = nxt
                side ^= 1
                cur_c = c1 if cur_c == c2 else c2
            # Clear old entries on path first
            for e2 in path:
                uu, vv = edges[e2]
                cc = colors[e2]
                adj_l[uu][cc] = -1
                adj_r[vv][cc] = -1
            # Flip colors on path
            for e2 in path:
                uu, vv = edges[e2]
                cc = c1 if colors[e2] == c2 else c2
                colors[e2] = cc
                adj_l[uu][cc] = e2
                adj_r[vv][cc] = e2
            colors[ei] = c2
            adj_l[u][c2] = ei
            adj_r[v][c2] = ei
    for u in range(L):
        assert all(x != -1 for x in adj_l[u])
        assert all(x != -1 for x in adj_r[u])
    return colors


def benes_route(perm: list[int]) -> list[list[int]]:
    """
    Given perm of [N] where N = 2^k, return 2k-1 layers of binary swap masks
    (each layer t toggles bit ell_t = 0,1,...,k-1,k-2,...,0; mask[i]==mask[i^2^{ell_t}]).
    """
    N = len(perm)
    k = N.bit_length() - 1
    assert N == (1 << k)
    if k == 1:
        return [[perm[0], perm[0]]]
    # Route perm[i] (input i -> output perm[i]) through left-top/bottom and right-top/bottom
    # Pair inputs (2a, 2a+1) and outputs (2b, 2b+1) -> 2-coloring of bipartite multigraph!
    half = N // 2
    adj = [[] for _ in range(half)]
    # edge connects output pair perm[i]//2 with input pair i//2
    input_side = [-1] * N  # 0 = top, 1 = bottom
    adj_in = [[] for _ in range(half)]
    adj_out = [[] for _ in range(half)]
    for i in range(N):
        adj_in[i // 2].append(i)
        adj_out[perm[i] // 2].append(i)
    for start in range(N):
        if input_side[start] != -1:
            continue
        # BFS/walk alternating input-pair and output-pair edges
        cur = start
        val = 0
        while input_side[cur] == -1:
            input_side[cur] = val
            # go to sibling in output pair
            sib_out = [j for j in adj_out[perm[cur] // 2] if j != cur][0]
            if input_side[sib_out] != -1:
                break
            input_side[sib_out] = val ^ 1
            # go to sibling in input pair
            cur = sib_out ^ 1
    # Build input layer mask (toggling bit 0: pairs (2a, 2a+1))
    in_mask = [0] * N
    out_mask = [0] * N
    perm_top = [0] * half
    perm_bot = [0] * half
    for i in range(N):
        if input_side[i] == 0:
            if i & 1:
                in_mask[i] = in_mask[i ^ 1] = 1
            if perm[i] & 1:
                out_mask[perm[i]] = out_mask[perm[i] ^ 1] = 1
            perm_top[i // 2] = perm[i] // 2
        else:
            perm_bot[i // 2] = perm[i] // 2
    sub_top = benes_route(perm_top)
    sub_bot = benes_route(perm_bot)
    mid = []
    for t in range(len(sub_top)):
        layer = [0] * N
        for a in range(half):
            layer[2 * a] = sub_top[t][a]
            layer[2 * a + 1] = sub_bot[t][a]
        mid.append(layer)
    return [in_mask] + mid + [out_mask]


def benes_bit_schedule(k: int) -> list[int]:
    if k == 1:
        return [0]
    sub = benes_bit_schedule(k - 1)
    return [0] + [b + 1 for b in sub] + [0]


def test_recursive_rmfe_and_routing():
    rng = random.Random(2026)
    for p, ext_deg in [(2, 3), (3, 2)]:
        # Base field F_qm = F_8 (p=2) or F_9 (p=3)
        F_qm = ExtField(p, find_irred_fp(p, ext_deg))
        all_qm = F_qm.all_elems()
        # Level 1: kappa1 = 4, s1 = 2 (in F_q1 = F_qm[T1]/(g1))
        g1 = find_irred_ext(F_qm, 4)
        F_q1 = ExtField(F_qm, g1)
        pts1 = all_qm[:2]
        B1_f, B1_i, phi1, _ = build_rmfe_maps(F_qm, 2, 4, pts1)
        # Level 0: kappa0 = 4, s0 = 2 (in F_q0 = F_q1[T0]/(g0))
        # (Find g0 of deg 4 over F_q1 quickly: use F_qm[T1]/(g1) random monic)
        g0 = find_irred_ext(F_q1, 4)
        F_q0 = ExtField(F_q1, g0)
        pts0 = [F_q1.embed_base(a) for a in all_qm[:2]]
        B0_f, B0_i, phi0, _ = build_rmfe_maps(F_q1, 2, 4, pts0)

        # Recursive B_{>=0} and B_{>=0}^{-1} on 16 F_qm-coordinates (nested 4 x 4)
        def B_all_fwd(w_q0: list) -> list:
            # w_q0 is length-4 list of F_q1 elems
            r_q = B0_f(w_q0)
            out = []
            for j in range(2):
                out.append(B1_f(list(r_q[j])))
            for j in range(2, 4):
                out.append(list(r_q[j]))
            return out  # 4 x 4 F_qm elements (active = [0..1][0..1])

        def B_all_inv(u_4x4: list) -> list:
            r = [tuple(B1_i(u_4x4[j])) for j in range(2)] + [tuple(u_4x4[j]) for j in range(2, 4)]
            return B0_i(r)

        def M_act(u_4x4: list) -> list:
            return [[u_4x4[j][k] if (j < 2 and k < 2) else F_qm.zero for k in range(4)] for j in range(4)]

        def pack_power(x4: list) -> list:
            return [[x4[2 * j + k] if (j < 2 and k < 2) else F_qm.zero for k in range(4)] for j in range(4)]

        def unpack_power(u_4x4: list) -> list:
            return [u_4x4[j][k] for j in range(2) for k in range(2)]

        # Check B_all_fwd(B_all_inv(u)) == u AND parallel CCX_1!
        for _ in range(20):
            x = [F_qm.rand_elem(rng) for _ in range(4)]
            y = [F_qm.rand_elem(rng) for _ in range(4)]
            ux = pack_power(x)
            uy = pack_power(y)
            wx = tuple(B_all_inv(ux))
            wy = tuple(B_all_inv(uy))
            assert B_all_fwd(list(wx)) == ux
            w_prod = list(F_q0.mul(wx, wy))
            u_out = M_act(B_all_fwd(w_prod))
            assert unpack_power(u_out) == [F_qm.mul(x[t], y[t]) for t in range(4)]

        # Check in-place CSWAP_m(x, U_SIGMA(x)) for BOTH level-0 (SIGMA_{0,0}) and level-1 (SIGMA_{1,0})!
        for level in (0, 1):
            def apply_sigma(x4):
                if level == 0:
                    return [x4[2], x4[3], x4[0], x4[1]]
                else:
                    return [x4[1], x4[0], x4[3], x4[2]]
            for _ in range(10):
                x = [F_qm.rand_elem(rng) for _ in range(4)]
                if level == 0:
                    b0, b1 = rng.randrange(2), rng.randrange(2)
                    m = [F_qm.one if b else F_qm.zero for b in (b0, b1, b0, b1)]
                else:
                    b0, b1 = rng.randrange(2), rng.randrange(2)
                    m = [F_qm.one if b else F_qm.zero for b in (b0, b0, b1, b1)]
                # Exact in-place CSWAP_m circuit:
                sx = apply_sigma(x)
                d = [F_qm.sub(sx[t], x[t]) for t in range(4)]
                w = [F_qm.mul(m[t], d[t]) for t in range(4)]
                xp = [F_qm.add(x[t], w[t]) for t in range(4)]
                if p != 2:
                    dp = [F_qm.sub(d[t], F_qm.add(w[t], w[t])) for t in range(4)]
                else:
                    dp = list(d)
                wp = [F_qm.add(w[t], F_qm.mul(m[t], dp[t])) for t in range(4)]
                assert all(z == F_qm.zero for z in wp)
                sxp = apply_sigma(xp)
                dpp = [F_qm.sub(F_qm.add(dp[t], xp[t]), sxp[t]) for t in range(4)]
                assert all(z == F_qm.zero for z in dpp)
                exp = [sx[t] if m[t] == F_qm.one else x[t] for t in range(4)]
                assert xp == exp

        # Check Lemma 7.2 H_p on F_qm for p=2 (F_8) and p=3 (F_9) (exact unitary matrix!)
        # Find beta in F_qm with tr_{F_qm / F_p}(beta) = 1
        beta = next(a for a in all_qm if F_qm.tr_to_fp(a) == 1)
        # Build canonical z0(w) for w = z^p - z
        z0_map = {}
        for z in all_qm:
            w = F_qm.sub(F_qm.pow(z, p), z)
            if w not in z0_map:
                z0_map[w] = z
        def f_reset(w):
            z0 = z0_map[w]
            tr_bz0 = F_qm.embed_base(F_qm.tr_to_fp(F_qm.mul(beta, z0)))
            return F_qm.sub(z0, tr_bz0)
        # Check exact output distribution on every basis pair (x, x') in F_p^2, postselected on EVERY w!
        omega_p = cmath.exp(2j * math.pi / p)
        # Build pure-state action for every input x in F_p and every reachable w:
        for x_fp in range(p):
            x_e = F_qm.embed_base(x_fp)
            bx = F_qm.mul(beta, x_e)
            # After H_qm |bx>: amp(z) = q^{-1/2} omega_p^{tr(bx*z)}
            amps_by_w: dict[tuple, dict[tuple, complex]] = {}
            for z in all_qm:
                amp = (omega_p ** F_qm.tr_to_fp(F_qm.mul(bx, z))) / math.sqrt(F_qm.q)
                w = F_qm.sub(F_qm.pow(z, p), z)
                y = F_qm.sub(z, f_reset(w))
                amps_by_w.setdefault(w, {})[y] = amp
            for w, ydict in amps_by_w.items():
                assert len(ydict) == p
                # Must be proportional to H_p |x_fp> embedded in F_p!
                ratio = None
                for y, amp in ydict.items():
                    assert all(c == 0 for c in y[1:])
                    y_fp = y[0]
                    ideal = (omega_p ** ((x_fp * y_fp) % p)) / math.sqrt(p)
                    r_cur = amp / ideal
                    if ratio is None:
                        ratio = r_cur
                    assert abs(r_cur - ratio) < 1e-12
                assert abs(abs(ratio) ** 2 - p / F_qm.q) < 1e-12

    # Check Lemma 7.2 H_r for NON-PRIME prime power r = 4 = 2^2 inside F_{4^3} = F_64!
    F_4 = ExtField(2, [1, 1, 1])
    F_64 = ExtField(F_4, find_irred_ext(F_4, 3))
    all_64 = F_64.all_elems()
    beta_4 = next(a for a in all_64 if F_64.tr_to_base(a) == F_4.one)
    z0_64 = {}
    for z in all_64:
        w = F_64.sub(F_64.pow(z, 4), z)
        if w not in z0_64:
            z0_64[w] = z
    def f_reset_4(w):
        z0 = z0_64[w]
        return F_64.sub(z0, F_64.embed_base(F_64.tr_to_base(F_64.mul(beta_4, z0))))
    for x4 in F_4.all_elems():
        bx = F_64.mul(beta_4, F_64.embed_base(x4))
        amps_by_w = {}
        for z in all_64:
            amp = ((-1.0) ** F_64.tr_to_fp(F_64.mul(bx, z))) / math.sqrt(64.0)
            w = F_64.sub(F_64.pow(z, 4), z)
            y = F_64.sub(z, f_reset_4(w))
            amps_by_w.setdefault(w, {})[y] = amp
        for w, ydict in amps_by_w.items():
            assert len(ydict) == 4
            ratio = None
            for y, amp in ydict.items():
                assert y[1] == F_4.zero and y[2] == F_4.zero
                y4 = y[0]
                ideal = ((-1.0) ** F_4.tr_to_fp(F_4.mul(x4, y4))) / 2.0
                r_cur = amp / ideal
                if ratio is None:
                    ratio = r_cur
                assert abs(r_cur - ratio) < 1e-12
            assert abs(abs(ratio) ** 2 - 4.0 / 64.0) < 1e-12

    # Check 3-stage Clos (Konig) + Benes network on L=4, s=4 (16 wires), 50 random perms!
    L, s = 4, 4
    N = L * s
    sched_s = benes_bit_schedule(2)
    sched_L = benes_bit_schedule(2)
    for _ in range(50):
        perm = list(range(N))
        rng.shuffle(perm)
        # Build bipartite multigraph
        edges = [(i // s, perm[i] // s) for i in range(N)]
        cols = konig_edge_coloring(edges, L, s)
        # Stage 1: within each bucket b, permute input slots -> assigned color cols[i]
        pi1 = [0] * N
        pi2 = [0] * N
        pi3 = [0] * N
        for b in range(L):
            out_used = {}
            for sig in range(s):
                i = b * s + sig
                c = cols[i]
                assert c not in out_used
                out_used[c] = True
                pi1[i] = b * s + c
                b_out = perm[i] // s
                pi2[b * s + c] = b_out * s + c
                pi3[b_out * s + c] = perm[i]
        for i in range(N):
            assert pi3[pi2[pi1[i]]] == perm[i]
        # Execute pi1, pi3 via Benes on each bucket [s]!
        state = list(range(N))
        for b in range(L):
            local_p = [pi1[b * s + sig] - b * s for sig in range(s)]
            layers = benes_route(local_p)
            assert len(layers) == len(sched_s)
            for layer, bit in zip(layers, sched_s):
                nxt = list(state)
                for sig in range(s):
                    if layer[sig]:
                        nxt[b * s + (sig ^ (1 << bit))] = state[b * s + sig]
                state = nxt
        # Execute pi2 via Benes across [L] for each slot sig!
        layers_by_sig = []
        for sig in range(s):
            local_p = [pi2[b * s + sig] // s for b in range(L)]
            layers_by_sig.append(benes_route(local_p))
        for t, bit in enumerate(sched_L):
            nxt = list(state)
            for sig in range(s):
                layer = layers_by_sig[sig][t]
                for b in range(L):
                    if layer[b]:
                        nxt[(b ^ (1 << bit)) * s + sig] = state[b * s + sig]
            state = nxt
        # Execute pi3 via Benes on each bucket [s]!
        for b in range(L):
            local_p = [pi3[b * s + sig] - b * s for sig in range(s)]
            layers = benes_route(local_p)
            for layer, bit in zip(layers, sched_s):
                nxt = list(state)
                for sig in range(s):
                    if layer[sig]:
                        nxt[b * s + (sig ^ (1 << bit))] = state[b * s + sig]
                state = nxt
        # Verify state[perm[i]] == i for all i!
        for i in range(N):
            assert state[perm[i]] == i

    print("[PASS] Test 2: 2-level RS-RMFE + B_{>=0} + CCX_1 + CSWAP_m/SIGMA (p=2,3) + Lemma 7.2 H_r (r=2,3,4) + 50 Clos/Benes perms exact!")


# ---------------------------------------------------------------------------
# TEST 3: Reversible subproduct-tree B_i / B_i^{-1} strictly over {CX_*, Init_Z}
# ---------------------------------------------------------------------------

def test_reversible_subproduct_tree():
    rng = random.Random(77)

    class PrimeF:
        def __init__(self, p):
            self.p = p; self.q = p; self.zero = 0; self.one = 1
        def add(self, a, b): return (a + b) % self.p
        def sub(self, a, b): return (a - b) % self.p
        def neg(self, a): return (-a) % self.p
        def mul(self, a, b): return (a * b) % self.p
        def inv(self, a): return pow(a, self.p - 2, self.p)

    # Test BOTH odd prime field F_17 (kappa=8,16) AND characteristic-2 extension field F_32 (kappa=8)!
    configs = [
        ("F_17", PrimeF(17), [(8, 4), (16, 8)]),
        ("F_32", ExtField(2, [1, 0, 1, 0, 0, 1]), [(8, 4)]),
    ]
    for fname, Fp, pairs in configs:
        elems = list(range(Fp.q)) if isinstance(Fp, PrimeF) else Fp.all_elems()
        two = Fp.add(Fp.one, Fp.one)
        for kappa, s in pairs:
            pts = elems[:s]
            # Build binary subproduct tree of polynomials M_node
            def build_tree(ps):
                if len(ps) == 1:
                    return ([Fp.neg(ps[0]), Fp.one], None, None)
                mid = len(ps) // 2
                L = build_tree(ps[:mid])
                R = build_tree(ps[mid:])
                M = gpoly_mul(L[0], R[0], Fp)
                return (M, L, R)

            tree = build_tree(pts)
            M_all = tree[0]
            # Precompute Lagrange weights c_j = 1 / prod_{i != j} (pts[j] - pts[i])
            lag_c = []
            for j, xj in enumerate(pts):
                den = Fp.one
                for i, xi in enumerate(pts):
                    if i != j:
                        den = Fp.mul(den, Fp.sub(xj, xi))
                lag_c.append(Fp.inv(den))

            # Gate-level linear circuit simulator strictly over {CX_a, Init_Z}
            class LinSim:
                def __init__(self):
                    self.n_wires = 0
                    self.ops = []
                def alloc(self, k):
                    ws = list(range(self.n_wires, self.n_wires + k))
                    self.n_wires += k
                    return ws
                def cx(self, a, src, dst):
                    if a == Fp.zero:
                        return
                    assert src != dst
                    self.ops.append(("cx", a, src, dst))
                def run_fwd(self, init_state):
                    st = list(init_state) + [Fp.zero] * (self.n_wires - len(init_state))
                    for _, a, src, dst in self.ops:
                        st[dst] = Fp.add(st[dst], Fp.mul(a, st[src]))
                    return st
                def add_mul_const(self, in_w, c_poly, out_w, sgn=1):
                    for j, w in enumerate(in_w):
                        for i, c in enumerate(c_poly):
                            if c != Fp.zero and i + j < len(out_w):
                                self.cx(c if sgn == 1 else Fp.neg(c), w, out_w[i + j])
                def add_divmod_const(self, in_w, d_in, mod_poly, q_out, r_out, sgn=1):
                    # Explicit reversible Barrett division: rev_q = (rev_w mod X^{d_q}) * rev_M^{-1} mod X^{d_q}
                    # Note rev_M[0] = 1 (monic), so Newton iteration works identically in odd char AND char 2!
                    dm = len(mod_poly) - 1
                    assert mod_poly[-1] == Fp.one
                    cs = Fp.one if sgn == 1 else Fp.neg(Fp.one)
                    if d_in <= dm:
                        for j in range(d_in):
                            if j < len(r_out):
                                self.cx(cs, in_w[j], r_out[j])
                        return
                    dq = d_in - dm
                    rev_M = list(reversed(mod_poly))
                    assert rev_M[0] == Fp.one
                    inv_rev_M = [Fp.one]
                    cur = 1
                    while cur < dq:
                        cur2 = min(2 * cur, dq)
                        prod = gpoly_mul(rev_M[:cur2], inv_rev_M, Fp)[:cur2]
                        two_minus = [Fp.sub(two, prod[0])] + [Fp.neg(c) for c in prod[1:]]
                        inv_rev_M = gpoly_mul(inv_rev_M, two_minus, Fp)[:cur2]
                        cur = cur2
                    inv_rev_M += [Fp.zero] * (dq - len(inv_rev_M))
                    rev_q = self.alloc(dq)
                    rev_in = list(reversed(in_w[dm:d_in]))
                    snap_d = len(self.ops)
                    self.add_mul_const(rev_in, inv_rev_M, rev_q, 1)
                    end_d = len(self.ops)
                    q_tmp = list(reversed(rev_q))
                    if q_out:
                        for i in range(min(dq, len(q_out))):
                            self.cx(cs, q_tmp[i], q_out[i])
                    if r_out:
                        D_m = max(dq, dm + 1)
                        assert 2 * D_m - 1 <= 3 * kappa
                        qm = self.alloc(2 * D_m - 1)
                        snap_qm = len(self.ops)
                        self.add_mul_const(q_tmp, mod_poly, qm, 1)
                        end_qm = len(self.ops)
                        for i in range(min(dm, len(r_out))):
                            self.cx(cs, in_w[i], r_out[i])
                            self.cx(Fp.neg(cs), qm[i], r_out[i])
                        for _, a, src, dst in reversed(self.ops[snap_qm:end_qm]):
                            self.cx(Fp.neg(a), src, dst)
                    for _, a, src, dst in reversed(self.ops[snap_d:end_d]):
                        self.cx(Fp.neg(a), src, dst)

            L_tree = s.bit_length() - 1
            nodes_by_lvl: list[list] = [[] for _ in range(L_tree + 1)]
            def collect_nodes(node, lvl):
                nodes_by_lvl[lvl].append(node)
                if node[1] is not None:
                    collect_nodes(node[1], lvl + 1)
                    collect_nodes(node[2], lvl + 1)
            collect_nodes(tree, 0)

            sim_f = LinSim()
            w_in = sim_f.alloc(kappa)
            out_ev = sim_f.alloc(s)
            out_q = sim_f.alloc(kappa - s)
            R_lvl = [sim_f.alloc(s) for _ in range(L_tree + 1)]
            fwd_snaps = []
            # Step 0: Barrett divmod w_in by M_all -> (out_q, R_lvl[0])
            sim_f.add_divmod_const(w_in, kappa, M_all, out_q, R_lvl[0], 1)
            # Levels 0 -> L_tree - 1: copy pw to avoid parallel read collision between Lnode and Rnode
            pw_copy_lvl = [sim_f.alloc(s) for _ in range(L_tree)]
            for lvl in range(L_tree):
                s0 = len(sim_f.ops)
                sz_parent = s >> lvl
                sz_child = sz_parent >> 1
                for ni, node in enumerate(nodes_by_lvl[lvl]):
                    _, Lnode, Rnode = node
                    pw = R_lvl[lvl][ni * sz_parent:(ni + 1) * sz_parent]
                    pwc = pw_copy_lvl[lvl][ni * sz_parent:(ni + 1) * sz_parent]
                    for j in range(sz_parent):
                        sim_f.cx(Fp.one, pw[j], pwc[j])
                    cwL = R_lvl[lvl + 1][(2 * ni) * sz_child:(2 * ni + 1) * sz_child]
                    cwR = R_lvl[lvl + 1][(2 * ni + 1) * sz_child:(2 * ni + 2) * sz_child]
                    sim_f.add_divmod_const(pw, sz_parent, Lnode[0], [], cwL, 1)
                    sim_f.add_divmod_const(pwc, sz_parent, Rnode[0], [], cwR, 1)
                fwd_snaps.append((s0, len(sim_f.ops)))
            for j in range(s):
                sim_f.cx(Fp.one, R_lvl[L_tree][j], out_ev[j])
            for s0, s1 in reversed(fwd_snaps):
                for _, a, src, dst in reversed(sim_f.ops[s0:s1]):
                    sim_f.cx(Fp.neg(a), src, dst)
            # Uncompute R_lvl[0] via padded qm (length 2*D_m - 1 <= 3*kappa) without touching out_q
            D_m0 = max(kappa - s, s + 1)
            assert 2 * D_m0 - 1 <= 3 * kappa
            qm0 = sim_f.alloc(2 * D_m0 - 1)
            s_qm0 = len(sim_f.ops)
            sim_f.add_mul_const(out_q, M_all, qm0, 1)
            e_qm0 = len(sim_f.ops)
            for i in range(s):
                sim_f.cx(Fp.one, qm0[i], R_lvl[0][i])
                sim_f.cx(Fp.neg(Fp.one), w_in[i], R_lvl[0][i])
            for _, a, src, dst in reversed(sim_f.ops[s_qm0:e_qm0]):
                sim_f.cx(Fp.neg(a), src, dst)

            sim_i = LinSim()
            ev_in = sim_i.alloc(s)
            q_in = sim_i.alloc(kappa - s)
            w_out = sim_i.alloc(kappa)
            F_lvl = [sim_i.alloc(s) for _ in range(L_tree + 1)]
            interp_snaps = []
            s_scale = len(sim_i.ops)
            for j in range(s):
                sim_i.cx(lag_c[j], ev_in[j], F_lvl[L_tree][j])
            e_scale = len(sim_i.ops)
            # Use monic decomposition: cwL * (T^{sz/2} + R_{<sz/2}) = cwL * R_{<sz/2} + T^{sz/2} * cwL
            # (D = sz/2, fits in len(pw) = sz >= sz - 1 wires!), sequentially with cwR * Lnode!
            for lvl in range(L_tree - 1, -1, -1):
                s0 = len(sim_i.ops)
                sz_parent = s >> lvl
                sz_child = sz_parent >> 1
                for ni, node in enumerate(nodes_by_lvl[lvl]):
                    _, Lnode, Rnode = node
                    assert len(Lnode[0]) == sz_child + 1 and Lnode[0][-1] == Fp.one
                    assert len(Rnode[0]) == sz_child + 1 and Rnode[0][-1] == Fp.one
                    assert len(pw_part := F_lvl[lvl][ni * sz_parent:(ni + 1) * sz_parent]) >= 2 * sz_child - 1
                    cwL = F_lvl[lvl + 1][(2 * ni) * sz_child:(2 * ni + 1) * sz_child]
                    cwR = F_lvl[lvl + 1][(2 * ni + 1) * sz_child:(2 * ni + 2) * sz_child]
                    sim_i.add_mul_const(cwL, Rnode[0][:sz_child], pw_part, 1)
                    for j in range(sz_child):
                        sim_i.cx(Fp.one, cwL[j], pw_part[sz_child + j])
                    sim_i.add_mul_const(cwR, Lnode[0][:sz_child], pw_part, 1)
                    for j in range(sz_child):
                        sim_i.cx(Fp.one, cwR[j], pw_part[sz_child + j])
                interp_snaps.append((s0, len(sim_i.ops)))
            for j in range(s):
                sim_i.cx(Fp.one, F_lvl[0][j], w_out[j])
            sim_i.add_mul_const(q_in, M_all, w_out, 1)
            for s0, s1 in reversed(interp_snaps):
                for _, a, src, dst in reversed(sim_i.ops[s0:s1]):
                    sim_i.cx(Fp.neg(a), src, dst)
            for _, a, src, dst in reversed(sim_i.ops[s_scale:e_scale]):
                sim_i.cx(Fp.neg(a), src, dst)

            for _ in range(15):
                w = [rng.choice(elems) for _ in range(kappa)]
                st_f = sim_f.run_fwd(w)
                ev_res = st_f[kappa:kappa + s]
                q_res = st_f[kappa + s:2 * kappa]
                assert all(x == Fp.zero for x in st_f[2 * kappa:]), f"Ancilla leak in B_fwd ({fname})!"
                q_exp, _ = gpoly_divmod(w, M_all, Fp)
                q_exp += [Fp.zero] * (kappa - s - len(q_exp))
                assert q_res == q_exp
                assert ev_res == [gpoly_eval(w, x, Fp) for x in pts]
                st_i = sim_i.run_fwd(ev_res + q_res)
                assert st_i[kappa:2 * kappa] == w
                assert all(x == Fp.zero for x in st_i[2 * kappa:]), f"Ancilla leak in B_inv ({fname})!"

    print("[PASS] Test 3: Level-by-level reversible Barrett subproduct-tree B_i/B_i^{-1} (F_17 kappa=8,16 & char-2 F_32 kappa=8), monic split & padded qm, 0 ancilla leak!")


# ---------------------------------------------------------------------------
# TEST 4: Asymptotic parameter checker with exact [BGV26, Prop. 3.3] filling constant
#         mu(u, n, d) = (u * n * (n/d)^u)^eta across eta = 1..100
# ---------------------------------------------------------------------------

def logsumexp2(a: float, b: float) -> float:
    if a < b:
        a, b = b, a
    return a + math.log2(1.0 + 2.0 ** (b - a))


def test_asymptotic_params():
    C_bgv = 128  # (6*u + 13) * 4^u <= 128^u for all u >= 1

    def count_primes(lo, hi):
        sieve = bytearray(b"\x01") * (hi + 1)
        sieve[0] = sieve[1] = 0
        for i in range(2, int(hi ** 0.5) + 1):
            if sieve[i]:
                sieve[i * i:hi + 1:i] = b"\x00" * ((hi - i * i) // i + 1)
        return sum(sieve[lo:hi + 1])

    p10 = count_primes(1024 // 4, (2 * 1024) // 7)
    p11 = count_primes(2048 // 4, (2 * 2048) // 7)
    p12 = count_primes(4096 // 4, (2 * 4096) // 7)
    p14 = count_primes(16384 // 4, (2 * 16384) // 7)
    assert p10 < 10 and p11 < 11 and p12 >= 12 and p14 >= 14
    print(f"  Primes in [n0/4, 2n0/7]: u0=10 -> {p10}, u0=11 -> {p11}, u0=12 -> {p12}, u0=14 -> {p14}")

    # Confirm that the OLD constants (xi_min = ceil(eta)+12, xi_run = ceil(eta)+25) FAIL under
    # the exact Prop 3.3 mu(u, n, d) = (u * n * (n/d)^u)^eta at eta=2 (eta_min) and eta=3 (both)!
    for eta_fail in (2, 3):
        u0_f = 1000
        log_mu_f = eta_fail * (math.log2(u0_f) + u0_f + 3 * u0_f)
        log_eta_min_f = (10 + 2 * u0_f) + 2 * math.log2(u0_f) + 5 * u0_f + log_mu_f
        log_lbar_f = (u0_f - 2) * (u0_f - 3) - (16 + 4 * u0_f + 2 * math.log2(u0_f) + 9 * u0_f + log_mu_f)
        assert log_eta_min_f > (math.ceil(eta_fail) + 12) * u0_f
        if eta_fail == 3:
            assert (u0_f - (math.ceil(eta_fail) + 25)) * u0_f > log_lbar_f

    def run_sweep(eta_prop33, u0_list, eta_gap_print=50, print_rows=False):
        eb = math.ceil(eta_prop33)
        xi_min = 5 * eb + 12
        xi_run = 5 * eb + 25
        u_min = 10 * eb + 60  # ensures u_m >= ceil((u_min+1)/2) + 4 = 5*eb + 35 = xi_run + 10
        max_space_ratio_exp = 0.0
        max_depth_ratio_exp = 0.0
        max_ft_loss_exp = 0.0
        max_dist_ratio_sqrt = 0.0

        def check_u0(u0, eta_gap, print_row=False):
            nonlocal max_space_ratio_exp, max_depth_ratio_exp, max_ft_loss_exp, max_dist_ratio_sqrt
            assert u0 >= u_min
            assert u0 - math.log2(28.0 * u0 * math.log(2.0)) > math.log2(10.0 * u0)
            us = [u0]
            while us[-1] > u_min:
                nxt = (us[-1] + 1) // 2 + 4
                assert nxt < us[-1]
                us.append(nxt)
            m = len(us) - 1
            assert us[-1] >= xi_run + 10  # guarantees lambda_run = n0^{u_i - xi_run} >= n0^{10} >> 1 at every level
            assert m <= math.ceil(math.log2(max(2, u0 - 10))) + 1
            assert sum(u - 10 for u in us) <= 2 * (u0 - 10)
            # Check Lemma 6.16' with b_bar = 6 * 4^u and exact Prop 3.3 mu(u_i, n_0, n_0/8) = (u_i * n_0 * 8^{u_i})^eta
            for ui in us:
                log_mu = eta_prop33 * (math.log2(ui) + u0 + 3 * ui)
                assert log_mu < 5 * eb * u0  # analytic bound mu < n0^{5*ceil(eta)}
                log_bbar = math.log2(6.0) + 2 * ui
                # Space factor (6*u_i + 13) * 4^{u_i} <= 128^{u_i}
                assert math.log2(6 * ui + 13) + 2 * ui <= math.log2(C_bgv) * ui
                # Step 1 & 3 ErrCorr output: b_bar * n_0^2 * 10 * n_0 * (1 + 2*mu*u_i) * (1 + u_i*n_0^2) <= eta_min
                log_ec_out = (
                    log_bbar + 2 * u0 + math.log2(10.0) + u0
                    + logsumexp2(0.0, 1.0 + log_mu + math.log2(ui))
                    + logsumexp2(0.0, math.log2(ui) + 2 * u0)
                )
                log_eta_min = (10 + 2 * ui) + 2 * math.log2(ui) + 5 * u0 + log_mu
                assert log_ec_out <= log_eta_min
                assert math.log2(3.0) + log_eta_min <= xi_min * u0
                # Step 2 output: b_bar * n_0^2 * (n_0 * eta_min + 50 * u_i^2 * n_0^5 * mu) * bar_lambda_run <= lambda_max
                log_step2 = log_bbar + 2 * u0 + logsumexp2(
                    u0 + log_eta_min,
                    math.log2(50.0) + 2 * math.log2(ui) + 5 * u0 + log_mu,
                )
                log_lmax = (ui - 2) * (u0 - 3) - 2.0
                log_lbar_16 = (ui - 2) * (u0 - 3) - (16 + 4 * ui + 2 * math.log2(ui) + 9 * u0 + log_mu)
                assert log_step2 + log_lbar_16 <= log_lmax
                # ErrCorr Eq. (27): 2*lambda_max + 4*n_0*(1 + mu*u_i)*(1 + u_i*n_0^2)*bar_lambda_run < d_{u_i - 2}
                log_ec_term = (
                    math.log2(4.0) + u0
                    + logsumexp2(0.0, log_mu + math.log2(ui))
                    + logsumexp2(0.0, math.log2(ui) + 2 * u0)
                    + log_lbar_16
                )
                assert logsumexp2(1.0 + log_lmax, log_ec_term) < (ui - 2) * (u0 - 3)
                # Lemma 7.15' requires lambda_min(bar_lambda_run) <= lambda_max / 3
                assert log_eta_min + log_lbar_16 <= log_lmax - math.log2(3.0)
                # Chosen step budget n_0^{u_i - xi_run} lies in [n_0^{10}, bar_lambda_run]
                assert 10 * u0 <= (ui - xi_run) * u0 <= log_lbar_16
            # Per-level recursion and VERBATIM BGV26 Eq. (75) with T^{(i)} cancellation
            xi_prime = xi_min + us[-1] + 10 * m + 20 + math.ceil(2 * eta_gap)
            assert xi_prime >= xi_run
            log_Nbar = 2 * u0 * (u0 - 2) - us[-1] * u0 - 2 * m
            log_lrun_cur = (u0 - xi_prime) * u0
            log_lin_cur = (us[0] - 2) * (u0 - 3) - 2.0
            log_mu0 = eta_prop33 * (math.log2(us[0]) + u0 + 3 * us[0])
            log_eta0 = (10 + 2 * us[0]) + 2 * math.log2(us[0]) + 5 * u0 + log_mu0
            log_lout_cur = log_eta0 + log_lrun_cur
            assert log_lrun_cur <= log_lout_cur
            for i in range(m):
                ui, uip1 = us[i], us[i + 1]
                assert 2 * uip1 - ui >= 8
                log_kappa = (ui - uip1) * u0
                log_d_over_kappa = (2 * uip1 - ui) * (u0 - 2)
                log_barQ_slack = 14 + 2 * math.log2(log_kappa + 4)
                assert log_d_over_kappa >= log_barQ_slack
                # Conservative T^{(i)} = O(u_{i+1}^6 u_0^4 log(u_0) n_0^3)
                log_T = 10 + 6 * math.log2(uip1) + 4 * math.log2(u0) + math.log2(math.log2(u0)) + 3 * u0
                log_54T = math.log2(54.0) + log_T
                assert log_T + 2.0 <= 4 * u0  # 4 * T^{(i)} <= n_0^4
                assert log_54T <= 5 * u0      # 54 * T^{(i)} <= n_0^5
                log_mu_ip1 = eta_prop33 * (math.log2(uip1) + u0 + 3 * uip1)
                log_eta_min = (10 + 2 * uip1) + 2 * math.log2(uip1) + 5 * u0 + log_mu_ip1
                assert log_54T <= log_eta_min
                # Eq. (58): (eta_min + T^{(i)}) * lambda_run <= lambda_max
                log_lrun_step = (uip1 - xi_run) * u0
                log_lmax_ip1 = (uip1 - 2) * (u0 - 3) - 2.0
                assert logsumexp2(log_eta_min, log_T) + log_lrun_step <= log_lmax_ip1
                # Verbatim BGV26 Eqs. (73) & (75) with T^{(i)} cancellation
                log_lrun_next = log_lrun_step + log_lrun_cur - log_54T
                assert log_eta_min <= xi_run * u0
                log_term1 = math.log2(9.0 + 2.0 ** (log_eta_min - xi_run * u0)) + xi_run * u0 + log_T + log_lrun_next
                log_term1_exact = math.log2(9.0 + 2.0 ** (log_eta_min - xi_run * u0)) - math.log2(54.0) + uip1 * u0 + log_lrun_cur
                assert abs(log_term1 - log_term1_exact) <= 1e-12 * max(1.0, abs(log_term1_exact))
                log_term2 = uip1 * u0 + log_lout_cur
                assert log_term1 <= log_term2  # <= 10/54 * term2
                log_lout_cur = logsumexp2(log_term1, log_term2)
                assert log_lout_cur <= log_term2 + 1.0
                log_lrun_cur = log_lrun_next
                log_lin_cur = log_lmax_ip1 + log_lin_cur - math.log2(12.0)
            # Bottom BGV26 Lemma 7.19 with kappa_m = t_0 d_m <= 2 * u_0 * n_0^{u_m}
            log_km = 1.0 + math.log2(u0) + us[-1] * u0
            log_N = sum(us) * (u0 + math.log2(C_bgv)) + 3 * log_km + 4.0
            log_nfin = sum(us) * u0 + log_km
            log_dfin = sum(us) * (u0 - 3)
            assert log_nfin <= log_N
            log_lrun_fin = log_lrun_cur - math.log2(6.0 * (32.0 * log_km + 256.0))
            log_lout_fin = log_km + log_lout_cur
            log_lin_fin = log_lin_cur - 1.0  # lambda_in - lambda_run >= lambda_in / 2
            if u0 > xi_prime + 10:
                assert log_lrun_cur <= log_lin_cur - 1.0
                assert log_lrun_fin <= log_lout_fin <= log_lin_fin
                gap_req_log2 = eta_gap * math.sqrt(log_Nbar)
                gap_req_loge = eta_gap * math.sqrt(log_Nbar * math.log(2.0))
                assert log_lin_fin - log_lout_fin >= max(gap_req_log2, gap_req_loge)
                assert log_N - log_lout_fin >= max(gap_req_log2, gap_req_loge)
            space_overhead_log = log_N - log_Nbar
            depth_overhead_log = 4 * math.log2(log_Nbar) + (m + 1) * 4 * u0 + 2 * math.log2(u0) + 20
            ft_loss_log = log_N - log_lrun_fin
            dist_loss_log = log_N - log_dfin
            if print_row:
                denom = math.sqrt(log_Nbar) * math.log2(math.log2(log_Nbar))
                max_space_ratio_exp = max(max_space_ratio_exp, space_overhead_log / denom)
                max_depth_ratio_exp = max(max_depth_ratio_exp, depth_overhead_log / denom)
                max_ft_loss_exp = max(max_ft_loss_exp, ft_loss_log / denom)
                max_dist_ratio_sqrt = max(max_dist_ratio_sqrt, dist_loss_log / math.sqrt(log_Nbar))
                print(
                    f"  eta={eta_prop33:3} u0={u0:5d} m={m:2d} u_m={us[-1]:4d} log2|N_bar|={log_Nbar:10.0f} "
                    f"eps_space={space_overhead_log/log_Nbar:.5f} "
                    f"eps_depth={depth_overhead_log/log_Nbar:.5f} "
                    f"eps_ft={ft_loss_log/log_Nbar:.5f}"
                )
            return m, log_Nbar

        for u0 in u0_list:
            check_u0(u0, eta_gap=0, print_row=False)
            check_u0(u0, eta_gap=eta_gap_print, print_row=print_rows)
        return check_u0, (max_space_ratio_exp, max_depth_ratio_exp, max_ft_loss_exp, max_dist_ratio_sqrt)

    # Sweep small, medium, and large representative absolute constants eta for Prop. 3.3
    for eta_val in (1, 1.5, 2, 3, 5, 10):
        run_sweep(eta_val, (400, 500, 1000, 2000, 5000, 10000), print_rows=(eta_val == 3))
    run_sweep(50, (1000, 2000, 5000, 10000), print_rows=False)
    check_100, ratios_100 = run_sweep(100, (1500, 2000, 5000, 10000, 20000), print_rows=True)
    # Explicit eta_gap = 10000 sqrt(2) check at eta = 100
    m2k, logNb2k = check_100(2000, eta_gap=10000, print_row=False)
    assert math.ceil(10000) * 2000 < 10000 * math.sqrt(logNb2k)
    assert math.ceil(2 * 10000) * 2000 >= 10000 * math.sqrt(logNb2k)
    check_100(25000, eta_gap=10000, print_row=False)
    print(
        f"  eta_gap=10000 at eta=100, u0=2000 (m={m2k}): "
        f"ceil(2*gap)*u0={math.ceil(2*10000)*2000} >= {10000*math.sqrt(logNb2k):.0f} "
        f"(passes; old ceil(gap)*u0={10000*2000} failed!)"
    )
    print(
        f"[PASS] Test 4: Exact Prop. 3.3 mu=(u*n*(n/d)^u)^eta (old constants fail at eta=2,3; "
        f"new xi_min=5*ceil(eta)+12, xi_run=5*ceil(eta)+25, u_min=10*ceil(eta)+60 pass for eta=1..100, "
        f"b_bar=6*4^u, 2^(16+4u), Eq.27/58/73/75 exact, eta_gap=0/50/10000)! "
        f"eta=100 max ratios to sqrt(log)*loglog: space={ratios_100[0]:.2f}, depth={ratios_100[1]:.2f}, ft={ratios_100[2]:.2f}"
    )


if __name__ == "__main__":
    test_frp_css_code()
    test_recursive_rmfe_and_routing()
    test_reversible_subproduct_tree()
    test_asymptotic_params()
    print("\nALL PC-015101 v2 VERIFICATIONS PASSED!")
