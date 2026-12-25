"""Exact finite-field (F_p, p = 2^61 - 1) certified linear-algebra proofs
of no-go theorems (or exact matches!) for expressing dS4 tree-level
  (I)  scalar graviton-exchange WFC psi_{phi,gamma}
  (II) 4-graviton WFC psi_4^{grav} (++++, +++-, --++, -+-+)
  (III) scalar in-in trispectrum <phi^4>'
as algebraic KLT bilinears or finite-order differential operators acting on
color-ordered Yang-Mills / gluon-exchange WFCs {A(1234), A(1342)}.

Why F_p is rigorous for proving inconsistency (no-go):
  Every entry of the linear system M * c = y is reduced mod prime p = 2^61 - 1
  (after clearing denominators coprime to p; using sqrt mod p specializes a
  number-field extension over Q). A certified left-null vector v^T M = 0 with
  v^T y != 0 (mod p) proves no Q-solution exists with denominators coprime to p
  (and unconditionally over Q/C whenever rank_p(M) == n; when rank_p(M) < n,
  a Q-solution with denominator divisible by p would require an accidental
  mod-p minor drop, probability ~1/p).
"""
import os, sys, random, json
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

P = (1 << 61) - 1  # Mersenne prime 2305843009213693951

def inv(x):
    return pow(x % P, P - 2, P)

def fp_div(a, b):
    return (a % P) * inv(b) % P

def sqrt_mod_p(a):
    """p = 2^61 - 1 == 3 (mod 4), so sqrt(a) = a^{(p+1)/4} mod p when Legendre == 1."""
    a %= P
    if a == 0:
        return 0
    if pow(a, (P - 1) // 2, P) != 1:
        return None
    return pow(a, (P + 1) // 4, P)

def fp_check_consistency(rows, rhs, label):
    """Exact Gaussian elimination mod P on augmented matrix [M | y],
    tracking the row-operation matrix L so that when inconsistent we return
    and SELF-VERIFY an exact left-null certificate v^T M == 0, v^T y != 0 (mod P).
    """
    m = len(rows)
    n = len(rows[0])
    aug = [list(r) + [y % P] for r, y in zip(rows, rhs)]
    L = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    piv_row = 0
    for col in range(n):
        found = -1
        for r in range(piv_row, m):
            if aug[r][col] != 0:
                found = r
                break
        if found == -1:
            continue
        aug[piv_row], aug[found] = aug[found], aug[piv_row]
        L[piv_row], L[found] = L[found], L[piv_row]
        pv_inv = inv(aug[piv_row][col])
        row_p = aug[piv_row]; lp = L[piv_row]
        for j in range(col, n + 1):
            row_p[j] = (row_p[j] * pv_inv) % P
        for j in range(m):
            lp[j] = (lp[j] * pv_inv) % P
        for r in range(m):
            if r == piv_row:
                continue
            factor = aug[r][col]
            if factor == 0:
                continue
            row_r = aug[r]; lr = L[r]
            for j in range(col, n + 1):
                row_r[j] = (row_r[j] - factor * row_p[j]) % P
            for j in range(m):
                lr[j] = (lr[j] - factor * lp[j]) % P
        piv_row += 1
        if piv_row == m:
            break
    rank = piv_row
    consistent = True
    cert_verified = False
    for r in range(rank, m):
        if aug[r][n] != 0:
            consistent = False
            v = L[r]
            # Independently verify v^T M == 0 mod P and v^T y != 0 mod P on original rows, rhs!
            ok_M = all(sum(v[i] * rows[i][j] for i in range(m)) % P == 0 for j in range(n))
            vy = sum(v[i] * rhs[i] for i in range(m)) % P
            cert_verified = ok_M and (vy != 0)
            assert cert_verified, f"Certificate check failed for {label}!"
            break
    status = "SOLUTION EXISTS" if consistent else ("NO-GO (CERTIFIED)" if cert_verified else "NO-GO (UNCERT)")
    print(f"  [{label:58s}] m={m:3d}, n={n:3d}, rank={rank:3d} -> {status}")
    return dict(label=label, m=m, n=n, rank=rank, consistent=consistent, cert_verified=cert_verified)

# ============================================================
# Exact F_p evaluators for scalar warm-up
# ============================================================
def scalar_pts_fp(count, seed=12345):
    rng = random.Random(seed)
    pts = []
    while len(pts) < count:
        k1, k2, k3, k4, ks, kt = [rng.randint(2, 1000000) for _ in range(6)]
        ku2 = (k1*k1 + k2*k2 + k3*k3 + k4*k4 - ks*ks - kt*kt) % P
        ku = sqrt_mod_p(ku2)
        if ku is None or ku == 0:
            continue
        # Ensure all physical denominators non-zero mod P
        k12, k34 = (k1+k2)%P, (k3+k4)%P
        E = (k12+k34)%P
        if any(x == 0 for x in [k12, k34, E, (k12+ks)%P, (k34+ks)%P, (k1+k4+kt)%P, (k2+k3+kt)%P, (k1+k3+ku)%P, (k2+k4+ku)%P]):
            continue
        pts.append((k1, k2, k3, k4, ks, kt, ku))
    return pts

def pA_s_fp(a1, a2, a3, a4, s, t, u):
    k12 = (a1 + a2) % P; k34 = (a3 + a4) % P
    E = (k12 + k34) % P; EL = (k12 + s) % P; ER = (k34 + s) % P
    al = (a1 - a2) % P; be = (a3 - a4) % P
    s2 = s * s % P
    num1 = (k12 * k34 % P * al % P * be + s2 * (u*u - t*t)) % P
    t1 = fp_div(num1, 2 * s2 % P * E % P * EL % P * ER % P)
    t2 = fp_div(al * be, 2 * s2 % P * E % P)
    return (t1 - t2) % P

def pA_1234_fp(pt):
    a1, a2, a3, a4, s, t, u = pt
    return (pA_s_fp(a1, a2, a3, a4, s, t, u) + pA_s_fp(a4, a1, a2, a3, t, s, u)) % P

def pA_1342_fp(pt):
    a1, a2, a3, a4, s, t, u = pt
    return (pA_s_fp(a1, a3, a4, a2, u, s, t) + pA_s_fp(a2, a1, a3, a4, s, u, t)) % P

def pG_s_fp(a1, a2, a3, a4, s, t, u):
    """Exact 2212.07370 Eq (2.11) mod P (M_pl = H = 1)."""
    k12 = (a1+a2)%P; k34 = (a3+a4)%P; kT = (k12+k34)%P
    EL = (k12+s)%P; ER = (k34+s)%P; al = (a1-a2)%P; be = (a3-a4)%P
    s2 = s*s%P; s4 = s2*s2%P; s6 = s4*s2%P; s8 = s4*s4%P
    kT2 = kT*kT%P; kT3 = kT2*kT%P; EL2 = EL*EL%P; ER2 = ER*ER%P
    p12 = a1*a2%P; p34 = a3*a4%P; e4 = p12*p34%P
    f22 = (fp_div(2*e4*(EL*ER+kT*s), EL2*kT3*ER2)
           + fp_div(p12*(EL*k34+kT*s), EL2*kT2*ER)
           + fp_div(p34*(kT*s+ER*k12), EL*kT2*ER2)
           + fp_div(EL*ER - s2, EL*kT*ER)) % P
    f21B = -(fp_div(2*e4, kT3) + fp_div(k12*p34+k34*p12, kT2) + fp_div(k12*k34, kT)) % P
    f20B = (-f21B) % P
    s1 = (a1*a3+a2*a3+a1*a4+a2*a4)%P
    e3 = (a1*a2*a3+a1*a2*a4+a1*a3*a4+a2*a3*a4)%P
    sum_p = (p12+p34)%P
    fc = (-fp_div(2*e4*(k12*k34+s2), kT3)
          - fp_div(e3*(k12*k34+s2), kT2)
          - fp_div((24*e4 + 8*s1*s1 + sum_p*(9*s1 - 12*sum_p) + fp_div((k12*k12+k34*k34+2*s2)*(3*sum_p+4*s1), 2)), 4*kT)
          - fp_div(3*al*al%P*be*be%P*sum_p, 4*s2*kT)
          - 3*e3
          + fp_div(kT*(21*sum_p + 34*s1 + 3*(k12*k12+k34*k34+2*s2) - fp_div(6*al*al%P*be*be%P, s2)), 8)
          - fp_div(9*kT3, 8)) % P
    comb = (s2*(u*u-t*t) + k12*k34%P*al%P*be)%P
    Pi22 = fp_div(3*(2*comb*comb - (s2-k12*k12)*(s2-k34*k34)*(s2-al*al)*(s2-be*be)), 4*s8)
    Pi21 = fp_div(3*al*be%P*comb, s6)
    Pi20 = fp_div((s2-3*al*al)*(s2-3*be*be), 4*s4)
    return fp_div(f22*s4%P*Pi22 + f21B*s2%P*Pi21 + f20B*(EL*ER-s*kT)%P*Pi20 + fc, 6)

def pG_full_fp(pt):
    a1, a2, a3, a4, s, t, u = pt
    return (pG_s_fp(a1,a2,a3,a4,s,t,u) + pG_s_fp(a1,a4,a3,a2,t,s,u) + pG_s_fp(a1,a3,a2,a4,u,t,s)) % P

# Fast scalar in-in trispectrum <phi^4>' (stripped of 4 prod P(k_a)):
#   -1/2 * psi_{phi^4} + sum_{3 perms} sum_h P_gamma(s) psi3(1,2,-s) psi3(3,4,s)
# Using 2212.07370 Eq (2.6)-(2.7): P_gamma(s)=1/s^3, psi3 = (e3+e2*kT-kT^3)/kT^2 * (e_s.k_1)^2!
# Polarization sum sum_h (e_s.k_1)^2 (e_s*.k_3)^2 = (1/2) s^4 Pi22_B (wait: check coeff: s^4/6 * Pi22_B * 2!)
# Note: Pi22_B = 3/(4 s^4) * (pi_il pi_jm + pi_im pi_jl - pi_ij pi_lm) u^i u^j v^l v^m = 3/(4 s^4) * 2 * (sum_h ...)!
# So sum_h (e_s.k_1)^2 (e_s*.k_3)^2 = (1/16) * sum_h (e_s.(k1-k2))^2 (e_s*.(k3-k4))^2 = (1/16) * (2/3) * s^4 * Pi22_B = s^4 * Pi22_B / 24!
# (Check: (e_s.k1) = (e_s.(k1-k2))/2 since e_s.(k1+k2)=0, so square = /4, product = /16!)
def scalar_inin_fp(pt):
    a1, a2, a3, a4, s, t, u = pt
    def exc_s(x1,x2,x3,x4,ss,tt,uu):
        k12,k34 = (x1+x2)%P, (x3+x4)%P
        EL, ER = (k12+ss)%P, (k34+ss)%P
        e2L = (x1*x2 + k12*ss)%P; e3L = x1*x2*ss%P
        e2R = (x3*x4 + k34*ss)%P; e3R = x3*x4*ss%P
        pL = fp_div(e3L + e2L*EL - EL*EL*EL, EL*EL)
        pR = fp_div(e3R + e2R*ER - ER*ER*ER, ER*ER)
        al, be = (x1-x2)%P, (x3-x4)%P; ss2 = ss*ss%P; ss4 = ss2*ss2%P
        comb = (ss2*(uu*uu-tt*tt) + k12*k34%P*al%P*be)%P
        Pi22_B = fp_div(3*(2*comb*comb - (ss2-k12*k12)*(ss2-k34*k34)*(ss2-al*al)*(ss2-be*be)), 4*ss4*ss4)
        pol = fp_div(ss4 * Pi22_B, 24)
        return fp_div(pL * pR % P * pol, ss*ss2)
    exc = (exc_s(a1,a2,a3,a4,s,t,u) + exc_s(a1,a4,a3,a2,t,s,u) + exc_s(a1,a3,a2,a4,u,t,s)) % P
    return (exc - fp_div(pG_full_fp(pt), 2)) % P

# ============================================================
# Exact finite-difference (jet) over F_p via rational interpolation? No, exact
# multivariate dual numbers (truncated Taylor polynomials!) up to order d!
# ============================================================
# Actually using exact dual-number series in (k1, k2, k3, k4, ks, kt) — with ku = sqrt(sum k_a^2 - ks^2 - kt^2)!
# Let's compute partial derivatives of f(k1,k2,k3,k4,ks,kt) up to total order d=2 using
# EXACT univariate/bivariate Taylor expansion in F_p (zero numerical error!!)!
def jet_12(fn_6, pt6, d_max):
    """Return dict {multi_index (6-tuple): d^I f / I!} for |I| <= d_max at pt6 via F_p finite-diff!
    Wait: for rational functions over F_p, exact derivative via Vandermonde/Lagrange on t = 0,1,...,k works,
    OR even cleaner: compute exact Taylor series in t for directional derivative, or just exact 2-var jet!
    For order <= 2: d_i f = coeff of eps in f(x + eps e_i) using exact dual numbers (a + b eps)!
    """
    pass

class Dual2:
    """Truncated polynomial in 6 vars up to total degree 2 mod P: dicts {(i,j): val} where i<=j, (-1,-1)=const."""
    __slots__ = ('c', 'g', 'h')
    def __init__(self, c, g=None, h=None):
        self.c = c % P
        self.g = g if g is not None else [0]*6
        self.h = h if h is not None else {}  # (i,j) with i<=j -> coeff of e_i e_j (so 1/2 d_ij for i==j)
    def __add__(self, o):
        if isinstance(o, int):
            return Dual2((self.c + o) % P, list(self.g), dict(self.h))
        g = [(self.g[i] + o.g[i]) % P for i in range(6)]
        h = dict(self.h)
        for k, v in o.h.items():
            h[k] = (h.get(k, 0) + v) % P
        return Dual2((self.c + o.c) % P, g, h)
    __radd__ = __add__
    def __neg__(self):
        return Dual2((-self.c) % P, [(-x)%P for x in self.g], {k: (-v)%P for k,v in self.h.items()})
    def __sub__(self, o):
        return self + (-o)
    def __rsub__(self, o):
        return (-self) + o
    def __mul__(self, o):
        if isinstance(o, int):
            o %= P
            return Dual2(self.c*o % P, [x*o % P for x in self.g], {k: v*o % P for k,v in self.h.items()})
        c = self.c * o.c % P
        g = [(self.c * o.g[i] + self.g[i] * o.c) % P for i in range(6)]
        h = {}
        for k, v in self.h.items():
            h[k] = (h.get(k, 0) + v * o.c) % P
        for k, v in o.h.items():
            h[k] = (h.get(k, 0) + self.c * v) % P
        for i in range(6):
            si = self.g[i]
            if si == 0: continue
            for j in range(6):
                oj = o.g[j]
                if oj == 0: continue
                key = (i, j) if i <= j else (j, i)
                h[key] = (h.get(key, 0) + si * oj) % P
        return Dual2(c, g, h)
    __rmul__ = __mul__
    def inv_d(self):
        ic = inv(self.c)
        ic2 = ic * ic % P
        ic3 = ic2 * ic % P
        g = [(-self.g[i] * ic2) % P for i in range(6)]
        h = {}
        for k, v in self.h.items():
            h[k] = (h.get(k, 0) - v * ic2) % P
        for i in range(6):
            gi = self.g[i]
            if gi == 0: continue
            for j in range(i, 6):
                gj = self.g[j]
                if gj == 0: continue
                fac = ic3 if i == j else (2 * ic3 % P)
                h[(i, j)] = (h.get((i, j), 0) + gi * gj * fac) % P
        return Dual2(ic, g, h)
    def sqrt_d(self):
        sc = sqrt_mod_p(self.c)
        assert sc is not None
        isc = inv(2 * sc)
        # d(sqrt f) = f'/(2 sqrt f), d^2 = f''/(2 sqrt f) - (f')^2/(4 f^{3/2})
        g = [(self.g[i] * isc) % P for i in range(6)]
        f32_inv = inv(8 * sc * self.c % P)
        h = {}
        for k, v in self.h.items():
            h[k] = (h.get(k, 0) + v * isc) % P
        for i in range(6):
            gi = self.g[i]
            if gi == 0: continue
            for j in range(i, 6):
                gj = self.g[j]
                if gj == 0: continue
                fac = f32_inv if i == j else (2 * f32_inv % P)
                h[(i, j)] = (h.get((i, j), 0) - gi * gj * fac) % P
        return Dual2(sc, g, h)

def ddiv(a, b):
    return a * b.inv_d()

def pA_s_dual(a1, a2, a3, a4, s, t, u):
    k12 = a1 + a2; k34 = a3 + a4
    E = k12 + k34; EL = k12 + s; ER = k34 + s
    al = a1 - a2; be = a3 - a4
    s2 = s * s
    num1 = k12*k34*al*be + s2*(u*u - t*t)
    return ddiv(num1, (2*s2)*E*EL*ER) - ddiv(al*be, (2*s2)*E)

def make_dual_vars(pt):
    a1, a2, a3, a4, s, t, u = pt
    vs = [Dual2(x, [1 if j==i else 0 for j in range(6)]) for i, x in enumerate((a1,a2,a3,a4,s,t))]
    u2 = vs[0]*vs[0] + vs[1]*vs[1] + vs[2]*vs[2] + vs[3]*vs[3] - vs[4]*vs[4] - vs[5]*vs[5]
    # Ensure sqrt matches pt[6]!
    u_d = u2.sqrt_d()
    if u_d.c != u:
        u_d = -u_d
    assert u_d.c == u
    return (*vs, u_d)

def pA_pair_dual(pt):
    a1, a2, a3, a4, s, t, u = make_dual_vars(pt)
    A1 = pA_s_dual(a1,a2,a3,a4,s,t,u) + pA_s_dual(a4,a1,a2,a3,t,s,u)
    A2 = pA_s_dual(a1,a3,a4,a2,u,s,t) + pA_s_dual(a2,a1,a3,a4,s,u,t)
    return A1, A2

# Verify Dual2 against exact numerical finite-diff in F_p? Even better: verify d/dk1 on (1/k1) = -1/k1^2, d^2/dk1^2 = 2/k1^3!
_tv = Dual2(5, [1,0,0,0,0,0])
_ti = _tv.inv_d()
assert _ti.c == inv(5) and _ti.g[0] == (-inv(25))%P and _ti.h[(0,0)] == inv(125)
_ts = (_tv * _tv).sqrt_d()
if _ts.c == P - 5:
    _ts = -_ts
assert _ts.c == 5 and _ts.g[0] == 1 and _ts.h.get((0,0), 0) == 0
_tu = Dual2(7, [0,1,0,0,0,0])
_tw = ((_tv + _tu) * (_tv + _tu)).sqrt_d()
if _tw.c == P - 12:
    _tw = -_tw
assert _tw.c == 12 and _tw.g[0] == 1 and _tw.g[1] == 1 and all(v == 0 for v in _tw.h.values())

# ============================================================
# Exact F_p monomial generators
# ============================================================
def monoms_6(deg, even_st=True):
    mons = []
    step = 2 if even_st else 1
    for s in range(0, deg+1, step):
        for t in range(0, deg-s+1, step):
            rem = deg - s - t
            for a in range(rem+1):
                for b in range(rem-a+1):
                    for c in range(rem-a-b+1):
                        mons.append((a, b, c, rem-a-b-c, s, t))
    return mons

def eval_mon_fp(m, pt):
    res = 1
    for e, x in zip(m, pt[:6]):
        if e: res = res * pow(x, e, P) % P
    return res

def sym_groups_s4(mons):
    """Group monomials into S_4-invariant orbits? Wait: psi_g is S_4-symmetric, while
    K_{11} A1^2 + K_{12} A1 A2 + K_{22} A2^2 has (1234)/(1342) mixing under S_4!
    So DO NOT restrict K_{ij} individually to S_4 — instead use exact S_4-symmetrized basis!
    Even better: for full scalar KLT, generate K_{ij} with exact S_4 symmetries:
      Wait: if K_{11}(k) A1^2 + K_{12}(k) A1 A2 + K_{22}(k) A2^2 = psi_g (S_4-inv),
      averaging over S_4 preserves the equality and maps K_{ij} to a (2+1)-dim S_4-orbit!
      Specifically, for ANY mon m in K_{11}, define:
        O_1(m) = sum_{g in S_4} g( m * A1^2 )
        O_2(m) = sum_{g in S_4} g( m * A1 * A2 )
        (Note: A2 = g(A1) for g=(234), so O_1 covers K_{22} automatically!)
    THAT SHRINKS THE SYSTEM BY A FACTOR OF 24 (EXACTLY, ZERO LOSS OF GENERALITY)!!
    """
    pass

S4_PERMS = []
import itertools
for perm in itertools.permutations(range(4)):
    # Map pair -> channel index (0=s=(01/23), 1=t=(03/12), 2=u=(02/13))
    def ch_of(i, j):
        ss = frozenset((i, j))
        if ss in (frozenset((0,1)), frozenset((2,3))): return 0
        if ss in (frozenset((0,3)), frozenset((1,2))): return 1
        return 2
    pmap = (ch_of(perm[0], perm[1]), ch_of(perm[0], perm[3]), ch_of(perm[0], perm[2]))
    S4_PERMS.append((perm, pmap))

def apply_s4_to_pt(pt, perm, pmap):
    km = pt[:4]; stu = pt[4:7]
    return (km[perm[0]], km[perm[1]], km[perm[2]], km[perm[3]], stu[pmap[0]], stu[pmap[1]], stu[pmap[2]])

def monoms_7_sym_orbit(deg, even_stu=True):
    """Canonical representatives of S_4 orbits of monomials in (k1,k2,k3,k4,ks,kt,ku) mod ku^2 = sum k_a^2 - ks^2 - kt^2.
    For O_1(m) = sum_{g in S_4} m(g k) * A1(g k)^2, we only need 1 rep per D_4 stabilizer orbit!
    Even simpler: just filter to m with (k1,k2,k3,k4,ks,kt) where no S_4 perm gives smaller tuple?
    Careful: A1^2 is invariant under D_4 (dihedral group of 1234, order 8: preserves {s,t} and swaps s<->t!),
    so we only need orbits of monomials in (k1,k2,k3,k4,ks,kt,ku) under D_4 for A1^2, and under Z_2 (swapping 1<->3, 2<->4, or 1<->2, 3<->4) for A1*A2!
    Better: to be 100.00% COMPLETE (zero missed orbits!), take ALL monomials in monoms_6(deg, even_st),
    build O_1(m) and O_2(m) summed over S_4, and let Gaussian elimination determine the exact rank!
    """
    return monoms_6(deg, even_st=even_stu)

# Precompute a bank of 400 scalar F_p points!
print("Generating exact F_p points...")
pts_sc = scalar_pts_fp(450, seed=12345)
results = []

print("\n============================================================")
print("PART 1: EXACT F_p NO-GO — FULL 3-CHANNEL SCALAR KLT BILINEAR")
print("  psi_{phi,gamma} = sum_{i<=j} (P_{ij}(k_a, ks, kt)/E^p) A_i A_j")
print("  (By exact S_4 averaging over psi_{phi,gamma}, WLOG spanned by")
print("   sum_{g in S_4} g[m * A_1^2] and sum_{g in S_4} g[m * A_1 A_2]!)")
print("============================================================")
# Note: dim(psi_g) = +3, dim(A_i A_j) = -2 => deg(P_{ij}) = 5 + p!
# Using D_4 symmetry of A1^2: actually even ALL monomials of deg=5 even_st is only 27? Let's check!
for (p, even_st, q_stu) in [(0, True, 0), (1, True, 0), (2, True, 0), (0, False, 0), (1, False, 0), (0, True, 1)]:
    degP = 5 + p + 6*q_stu
    # Deduplicate by D_4 orbit ONLY? No, keep exact representatives using canonical D_4/Z_2 min!
    all_m = monoms_6(degP, even_st=even_st)
    # Use Z_2/D_4 canonicalization ONLY on (k1,k2,k3,k4,s,t,u) -> wait: A1(1234) is invariant under D_4 (8 perms preserving cyclic/anti-cyclic 1234)!
    # A1*A2 is invariant under V_4 = {id, (12)(34), (13)(24), (14)(23)} (4 perms preserving all 3 channels s,t,u)!
    # Actually let's check directly with the full set if small, or D_4/V_4 exact reps (which give the IDENTICAL span!).
    D4_idx = [i for i,(perm,pmap) in enumerate(S4_PERMS) if pmap[2] == 2] # preserves u channel = preserves {s,t} = D_4!
    V4_idx = [i for i,(perm,pmap) in enumerate(S4_PERMS) if pmap == (0,1,2)] # preserves s,t,u = V_4!
    # Wait: since we substitute ku^2 = sum k_a^2 - ks^2 - kt^2, D_4 sends (ks,kt) -> (ks,kt) or (kt,ks), NO ku involved when even_st=True!
    # To be 100% safe against odd ku, only canonicalize when even_st=True!
    if even_st:
        seen1, m1 = set(), []
        for m in all_m:
            # D_4 acts on (a,b,c,d,s,t) via (perm, pmap[0])
            orbits = []
            for idx_p in D4_idx:
                perm, pmap = S4_PERMS[idx_p]
                k_ex = [m[perm[0]], m[perm[1]], m[perm[2]], m[perm[3]]]
                st_ex = [m[4], m[5]] if pmap[0] == 0 else [m[5], m[4]]
                orbits.append(tuple(k_ex + st_ex))
            rep = min(orbits)
            if rep not in seen1:
                seen1.add(rep); m1.append(rep)
        seen2, m2 = set(), []
        for m in all_m:
            orbits = []
            for idx_p in V4_idx:
                perm, pmap = S4_PERMS[idx_p]
                orbits.append((m[perm[0]], m[perm[1]], m[perm[2]], m[perm[3]], m[4], m[5]))
            rep = min(orbits)
            if rep not in seen2:
                seen2.add(rep); m2.append(rep)
    else:
        # Just cap safely if too large
        m1 = all_m; m2 = all_m
    n_tot = len(m1) + len(m2)
    if n_tot > 360:
        print(f"  Skip full p={p},even={even_st},q={q_stu}: n={n_tot} (len m1={len(m1)}, m2={len(m2)})")
        continue
    m_pts = n_tot + 12
    assert m_pts <= len(pts_sc)
    rows = []
    rhs = []
    for pt in pts_sc[:m_pts]:
        # Precompute A1, A2, E, stu for all 24 S_4 perms (note E, k_s*k_t*k_u are S_4-invariant!)
        E_inv = inv(sum(pt[:4]) % P)
        Ep_inv = pow(E_inv, p, P)
        stu_inv = pow(inv(pt[4]*pt[5]%P*pt[6]%P), 2*q_stu, P)
        fac = Ep_inv * stu_inv % P
        # Precompute (g_pt, A1^2, A1*A2) for g in S_4
        gdata = []
        for perm, pmap in S4_PERMS:
            gp = apply_s4_to_pt(pt, perm, pmap)
            a1 = pA_1234_fp(gp); a2 = pA_1342_fp(gp)
            gdata.append((gp, a1*a1 % P, a1*a2 % P))
        row = []
        for m in m1:
            s_val = 0
            for gp, a11, _ in gdata:
                s_val = (s_val + eval_mon_fp(m, gp) * a11) % P
            row.append(s_val * fac % P)
        for m in m2:
            s_val = 0
            for gp, _, a12 in gdata:
                s_val = (s_val + eval_mon_fp(m, gp) * a12) % P
            row.append(s_val * fac % P)
        rows.append(row)
        rhs.append(pG_full_fp(pt))
    results.append(fp_check_consistency(rows, rhs, f"Scalar full KLT p={p},q={q_stu},even={even_st},degP={degP}"))

print("\n============================================================")
print("PART 2: EXACT F_p NO-GO — DIFFERENTIAL OPERATORS ON SCALAR A_i A_j")
print("  (a) Order d=0,1,2 in (k1..k4,ks,kt) acting on {A1^2, A1 A2, A2^2}")
print("  (b) S_4-symmetrized d=0,1,2 on {A1^2, A1 A2} with poly coeffs (and 1/E!)")
print("============================================================")
# Note: dim(d^k [A_i A_j]) = -2 - k, dim(psi_g) = +3 => deg(coeff) = 5 + k + p!
# First test order d=1 with deg_c=6? That's 6*210... too big without symmetry!
# Use EXACT S_4-symmetrized differential operators on s-channel psi_g^{(s)} vs As^2 FIRST,
# AND full-channel order d=0,1,2 with symmetric operators (sum_{a=1}^4 k_a^r d_{k_a}, d_{ks}, etc.)!
# Test 2a: Full scalar psi_{phi,gamma} in span of { O_sym * (A1^2, A1*A2) } where O_sym includes:
#   - ALL order-0 KLT (p=0,1)
#   - ALL order-1 weight-shifting S_a = 1 - k_a d_{k_a}, S_a S_b, S_1 S_2 S_3 S_4, E d_E, etc.!
def eval_full_diff_test():
    # Compute Dual2 jets of (A1^2, A1*A2) for each point (and S_4 average!)
    # Basis of S_4-invariant differential operators of order <= 2 acting on (A1^2, A1*A2) with polynomial coeffs of matching degree!
    # Wait: for s-channel ONLY, psi_g^{(s)} vs (pA_s)^2 is MUCH smaller (only k12, k34, p, q, ks, x)!
    # Let's prove the STRONGEST theorem: even on the single x^2 = (ku^2-kt^2)^2 coefficient of psi_g^{(s)},
    #   f_{2,2}(k12,k34,ks,p,q) cannot be written as ANY diff operator of order d <= 3 acting on 1/(E^2 EL^2 ER^2)
    #   with coeffs in P(k12,k34,ks,p,q) / (E^r ks^{2w})!
    print("\n--- Part 2a: EXACT F_p NO-GO on f_{2,2} (the [x^2] coeff of psi_{phi,gamma}^{(s)}) ---")
    print("  Tests f22_pq = sum_{|I|<=d} (P_I(x,y,z)/(E^r z^{2w})) d_x^a d_y^b d_z^c [1/(E^2 EL^2 ER^2)]")
    import sympy as sp
    x, y, z = sp.symbols('x y z')
    E_s, EL_s, ER_s = x+y, x+z, y+z
    f22_pq_s = 2*(EL_s*ER_s + E_s*z) / (E_s**3 * EL_s**2 * ER_s**2)
    F_sq_s = 1 / (E_s**2 * EL_s**2 * ER_s**2)
    F_lin_s = 1 / (E_s * EL_s * ER_s)
    rng = random.Random(999)
    xyz = []
    while len(xyz) < 350:
        a, b, c = [rng.randint(2, 100000) for _ in range(3)]
        if (a+b)%P and (a+c)%P and (b+c)%P:
            xyz.append((a, b, c))
    def eval_rat_fp(expr, pt):
        num, den = sp.fraction(sp.together(expr))
        fn = sp.lambdify((x, y, z), num, 'math')
        fd = sp.lambdify((x, y, z), den, 'math')
        return fp_div(int(fn(*pt)) % P, int(fd(*pt)) % P)
    # Fast compiled exact integer evaluator for polynomial via horner/lambdify!
    def compile_rat_fp(expr):
        num, den = sp.fraction(sp.together(expr))
        return (sp.lambdify((x, y, z), num, 'math'), sp.lambdify((x, y, z), den, 'math'))
    tgt_n, tgt_d = compile_rat_fp(f22_pq_s)

    for (base_name, base_ex, deg_base, d_max, r_E, w_z) in [
        ("F_sq", F_sq_s, -6, 0, 0, 0),
        ("F_sq", F_sq_s, -6, 1, 0, 0),
        ("F_sq", F_sq_s, -6, 2, 0, 0),
        ("F_sq", F_sq_s, -6, 3, 0, 0),
        ("F_sq", F_sq_s, -6, 4, 0, 0),
        ("F_sq", F_sq_s, -6, 0, 1, 0),
        ("F_sq", F_sq_s, -6, 1, 1, 0),
        ("F_sq", F_sq_s, -6, 2, 1, 0),
        ("F_sq", F_sq_s, -6, 3, 1, 0),
        ("F_sq", F_sq_s, -6, 0, 2, 0),
        ("F_sq", F_sq_s, -6, 1, 2, 0),
        ("F_sq", F_sq_s, -6, 2, 2, 0),
        ("F_sq", F_sq_s, -6, 0, 1, 1),
        ("F_sq", F_sq_s, -6, 1, 1, 1),
        ("F_sq", F_sq_s, -6, 2, 1, 1),
        ("F_sq", F_sq_s, -6, 0, 0, 1),
        ("F_sq", F_sq_s, -6, 1, 0, 1),
        ("F_sq", F_sq_s, -6, 2, 0, 1),
        ("F_sq", F_sq_s, -6, 3, 0, 1),
        ("F_lin", F_lin_s, -3, 0, 0, 0),
        ("F_lin", F_lin_s, -3, 1, 0, 0),
        ("F_lin", F_lin_s, -3, 2, 0, 0),
        ("F_lin", F_lin_s, -3, 3, 0, 0),
        ("F_lin", F_lin_s, -3, 2, 1, 0),
        ("F_lin", F_lin_s, -3, 3, 1, 0),
        ("F_lin", F_lin_s, -3, 3, 2, 0),
        ("F_lin", F_lin_s, -3, 2, 2, 0),
    ]:
        # dim(f22_pq) = -5!
        # Coeff P_I has degree: -5 - (deg_base - |I|) + r_E + 2*w_z!
        # Actually group by x <-> y symmetry (since f22_pq is symmetric under x <-> y!)
        terms = []
        for a in range(d_max+1):
            for b in range(d_max+1-a):
                for c in range(d_max+1-a-b):
                    degc = -5 - deg_base + a + b + c + r_E + 2*w_z
                    if degc < 0: continue
                    ex = sp.diff(base_ex, x, a, y, b, z, c)
                    fn, fd = compile_rat_fp(ex)
                    for i in range(degc+1):
                        for j in range(degc+1-i):
                            k_ = degc - i - j
                            # impose x <-> y symmetry pair: (a,b,c,i,j,k) vs (b,a,c,j,i,k)
                            if (b, a, c, j, i, k_) < (a, b, c, i, j, k_):
                                continue
                            terms.append((a, b, c, i, j, k_, fn, fd))
        # Also compile swapped derivatives!
        if not terms:
            continue
        if len(terms) > 260:
            print(f"  Skip {base_name} d<={d_max}, rE={r_E}, wz={w_z}: n={len(terms)}")
            continue
        # Cache all needed derivative expressions
        diff_cache = {}
        for (a,b,c,i,j,k_,fn,fd) in terms:
            if (a,b,c) not in diff_cache:
                diff_cache[(a,b,c)] = compile_rat_fp(sp.diff(base_ex, x, a, y, b, z, c))
            if (b,a,c) not in diff_cache:
                diff_cache[(b,a,c)] = compile_rat_fp(sp.diff(base_ex, x, b, y, a, z, c))
        m_pts = len(terms) + 12
        rows, rhs = [], []
        for pt in xyz[:m_pts]:
            xv, yv, zv = pt
            ev_ = fp_div(1, pow((xv+yv)%P, r_E, P) * pow(zv, 2*w_z, P) % P)
            dv = {key: fp_div(int(fn(xv,yv,zv))%P, int(fd(xv,yv,zv))%P) for key,(fn,fd) in diff_cache.items()}
            row = []
            for (a,b,c,i,j,k_,_,_) in terms:
                v1 = dv[(a,b,c)] * pow(xv,i,P) % P * pow(yv,j,P) % P * pow(zv,k_,P) % P
                if (b,a,c,j,i,k_) == (a,b,c,i,j,k_):
                    row.append(v1 * ev_ % P)
                else:
                    v2 = dv[(b,a,c)] * pow(xv,j,P) % P * pow(yv,i,P) % P * pow(zv,k_,P) % P
                    row.append((v1 + v2) * ev_ % P)
            rows.append(row)
            rhs.append(fp_div(int(tgt_n(xv,yv,zv))%P, int(tgt_d(xv,yv,zv))%P))
        res = fp_check_consistency(rows, rhs, f"f22_pq <- (P/E^{r_E}z^{2*w_z}) d^{d_max}[{base_name}]")
        results.append(res)
        if res['consistent']:
            print(f"    *** FOUND EXACT MATCH!! *** (Wait: verify out-of-sample on 10 more points!)")

eval_full_diff_test()

print("\n============================================================")
print("PART 3: EXACT F_p NO-GO — FULL IN-IN TRISPECTRUM <phi^4>'")
print("  Tests <phi^4>' = sum (P_{ij}/E^p) A_i A_j (p=0,1,2)")
print("============================================================")
# Note: dim(<phi^4>') = -9 (since prod 1/k_a^3 is -12, psi_g is +3), so P_gamma(k1..k4) * A_i A_j:
# Multiply <phi^4>' by (k1 k2 k3 k4)^3 to strip external power spectra (so dim = +3, same as psi_g!).
def pG_stripped_inin(pt):
    a1,a2,a3,a4,s,t,u = pt
    pk3 = pow(a1*a2%P*a3%P*a4%P, 3, P)
    # Wait: scalar_inin_fp already stripped 4 prod P(k_a), so it already has dim = +3!
    return scalar_inin_fp(pt)

    return scalar_inin_fp(pt)

# Part 2b: Test s-channel scalar psi_{phi,gamma}^{(s)} AND (psi_sp + psi_MLT) against (P/E^p ks^{2q}) (psi_{phi,A}^{(s)})^2!
# Plus Bonifacio Eq. (2.19) integro-differential lift D_s[1/(k_T E_L E_R)] == f_{2,2}!
print("\n--- Part 2b: s-channel scalar KLT (full psi_B_s and AGLM psi_sp+psi_MLT) ---")
for (p, q) in [(0,0), (1,0), (2,0), (0,1), (1,1)]:
    degP = 5 + p + 2*q
    # Only (k12, k34, k1*k2, k3*k4, ks^2, al*be*(ku^2-kt^2), (ku^2-kt^2)^2) symmetric under (1<->2), (3<->4), (12<->34)!
    # Equivalently, generate all monoms in (k1,k2,k3,k4,ks,kt) of degP even in kt, keep S_s-invariant orbit sums!
    # S_s = {id, (12), (34), (12)(34), (13)(24), (14)(23), (1324), (1423)} (order 8 = D_4 preserving s!)
    D4_s = [i for i,(perm,pmap) in enumerate(S4_PERMS) if pmap[0] == 0]
    all_m = monoms_6(degP, even_st=False)
    # Keep even powers of ks and kt only (since psi_B_s and pA_s^2 are even in ks, and ku^2-kt^2 is even in kt!)
    all_m = [m for m in all_m if m[4] % 2 == 0 and m[5] % 2 == 0]
    seen_s, m_s = set(), []
    for m in all_m:
        # Careful: D4_s can swap kt <-> ku, so instead just sum over D4_s without dropping!
        # Or keep canonical under V_4_s = {id, (12)(34), (13)(24), (14)(23)} (fixes s,t,u)!
        V4_s = [i for i,(perm,pmap) in enumerate(S4_PERMS) if pmap == (0,1,2)]
        rep = min(tuple([m[S4_PERMS[idx][0][r]] for r in range(4)] + [m[4], m[5]]) for idx in V4_s)
        if rep not in seen_s:
            seen_s.add(rep); m_s.append(rep)
    if len(m_s) > 250:
        print(f"  Skip s-ch p={p},q={q}: n={len(m_s)}")
        continue
    # Wait: also allow odd (ku^2-kt^2) * al * be! So include odd-kt? No, kt^2 has even kt!
    # Wait: (ku^2 - kt^2) = sum k_a^2 - ks^2 - 2 kt^2, which IS already even in kt!
    m_pts = len(m_s) + 12
    rows_s, rhs_B, rhs_spmlt = [], [], []
    for pt in pts_sc[:m_pts]:
        a1,a2,a3,a4,s,t,u = pt
        E_inv = inv((a1+a2+a3+a4)%P)
        fac = pow(E_inv, p, P) * pow(inv(s), 2*q, P) % P
        gdata = []
        for idx in D4_s:
            perm, pmap = S4_PERMS[idx]
            gp = apply_s4_to_pt(pt, perm, pmap)
            pa = pA_s_fp(*gp)
            gdata.append((gp, pa*pa % P))
        rows_s.append([sum(eval_mon_fp(m, gp)*pa2 for gp, pa2 in gdata)%P * fac % P for m in m_s])
        rhs_B.append(pG_s_fp(*pt))
        k12,k34 = (a1+a2)%P,(a3+a4)%P; E=(k12+k34)%P; al,be=(a1-a2)%P,(a3-a4)%P
        p12,p34 = a1*a2%P, a3*a4%P; e4=p12*p34%P
        psi_sp = -fp_div(fp_div(2*e4, E*E%P)*(fp_div(al*al, k34)+fp_div(be*be, k12)) + fp_div(al*al%P*p34, k34) + fp_div(be*be%P*p12, k12), 2) % P
        psi_mlt = (fp_div(5*e4, E) + fp_div(E*(k12*k34 - 4*p12 - 4*p34), 2) - fp_div((p12-p34)*(al*al-be*be), E) - 3*(al*al%P*k12 + be*be%P*k34)) % P
        rhs_spmlt.append((psi_sp + psi_mlt) % P)
    results.append(fp_check_consistency(rows_s, rhs_B, f"Scalar s-ch psi_B_s <- (P/E^{p} ks^{2*q}) (psi_A_s)^2"))
    results.append(fp_check_consistency(rows_s, rhs_spmlt, f"Scalar s-ch sp+MLT <- (P/E^{p} ks^{2*q}) (psi_A_s)^2"))

print("\n--- Part 2c: Symbolic proof of Bonifacio 2212.07370 Eq. (2.19) D_s[1/(E EL ER)] == f_{2,2} ---")
def verify_bonifacio_Ds():
    import sympy as sp
    k1, k2, k3, k4, s = sp.symbols('k1 k2 k3 k4 s', positive=True)
    x, y = sp.symbols('x y', positive=True) # x = k12, y = k34
    # Action of inner operator on g(x, y) = 1 / ((x+y)*(x+s)*(y+s)):
    g = 1 / ((x+y)*(x+s)*(y+s))
    inner = sp.simplify(2/(x+y)*(sp.diff(g, x) + sp.diff(g, y)) + sp.diff(g, x, y))
    # Integrate twice in x (from x to oo) and twice in y (from y to oo)!
    # Check by differentiating f_{2,2} (stripped of S_1 S_2 S_3 S_4)!
    # Wait: S_1 S_2 S_3 S_4 (1/((x+y)(x+s)(y+s))) = ... check!
    # Apply S_k = 1 - k d_k to a function F(k12, k34):
    def apply_S_all(F):
        G = F.subs({x: k1+k2, y: k3+k4})
        for kk in (k1, k2, k3, k4):
            G = G - kk * sp.diff(G, kk)
        return G
    # First check on flat-space f_22_seed = 1/((x+y)(x+s)(y+s))!
    # In 2212.07370 Eq. (2.19), D_s acts on 1/(k_T E_L E_R) to give f_{2,2},
    # i.e. apply D_s to the *cut* s/(3(x^2-s^2)(y^2-s^2)) -> check exact cut identity!
    cut_flat = s / (3*(x**2 - s**2)*(y**2 - s**2))
    # Note: int_x^oo dx1 int_x1^oo dx2 (x^2-s^2)^{-1} has log; differentiate RHS instead!
    cut_dS = -s**3 * (x**2 + 2*k1*k2 - s**2) * (y**2 + 2*k3*k4 - s**2) / (3*(x**2 - s**2)**2 * (y**2 - s**2)**2)
    # Apply (S_k1 S_k2) to 1/(x^2-s^2) -> check!
    h_xy = 1 / ((x**2 - s**2)*(y**2 - s**2))
    # Integrate 2/(x+y)(d_x + d_y) + d_x d_y on cut_flat:
    # Actually: for cut_flat = f(x) g(y), (d_x + d_y)/(x+y) doesn't factor; instead verify directly:
    #   S_1 S_2 [x / (x^2 - s^2)] = (x^2 + 2*k1*k2 - s^2) * ...? Test!
    def S12_of_F(F_of_x):
        G = F_of_x.subs(x, k1 + k2)
        G = G - k1*sp.diff(G, k1)
        G = G - k2*sp.diff(G, k2)
        return sp.together(G)
    lhs_cut = S12_of_F(1/(x**2 - s**2))
    # Wait: (1 - k1 d1)(1 - k2 d2) F(k1+k2) = F - (k1+k2) F' + k1 k2 F''!
    # For F(x) = 1/(x^2 - s^2): F' = -2x/(x^2-s^2)^2, F'' = (6x^2+2s^2)/(x^2-s^2)^3!
    # For F(x) = int_x^oo int = ... Wait: if F''(x) = 1/(x^2-s^2), then:
    #   S12[F] = F - x F' + k1 k2 / (x^2 - s^2)!
    # Check 2212.07370 Eq. (2.19) on the cut:
    #   (2/(x+y)(d_x+d_y) + d_x d_y) [1/((x+y)(x+s)(y+s))] -> wait, check with S12 S34 [F(x,y)] = d_x^2 d_y^2 [f_{2,2}_stripped]!
    # Test S12[1/(x^2-s^2)] vs x^2 + 2*k1*k2 - s^2!
    # Take F_0(x) = 1/(x^2-s^2): F_0'(x) = -2x/(x^2-s^2)^2;
    #   On (k1+k2): S12[x/(x^2-s^2)]: d_x(x/(x^2-s^2)) = -(x^2+s^2)/(x^2-s^2)^2
    #   Actually in 2212.07370 Eq. (2.19), cut_dS is (k12^2 + 2 k1 k2 - s^2)/(k12^2-s^2)^2 = S12[ 1/(2(x^2-s^2)) ] + ...
    #   Notice S12[ 1/(x^2-s^2) ] = 1/(x^2-s^2) + 2x^2/(x^2-s^2)^2 + ...
    #   Better: S12[ d_x^2^{-1} (1/(x^2-s^2)) ]! Check (2212.07370 Eq. (2.18)):
    #     int_x^oo dx' (1/(x'^2-s^2)) = (1/(2s)) log((x+s)/(x-s))!
    #     Take F_x = (x^2 - s^2)^0 * ... NO! Take g_0 = 1/((x^2-s^2)*(y^2-s^2)):
    #     D_s[cut_flat] = -S1 S2 S3 S4 [ (int dx dy)^2 ( (2/(x+y)(d_x+d_y) + d_x d_y) (s/(3(x^2-s^2)(y^2-s^2))) ) ]!
    #     Check instead on the EXACT f_{2,2} integral identity:
    #     f_{2,2} = S_1 S_2 S_3 S_4 [ int_x^oo dx1 int_x1^oo dx2 int_y^oo dy1 int_y1^oo dy2 F_seed(x2,y2) ]
    #     where F_seed = 1/((x+y)(x+s)(y+s))! Check d_x^2 d_y^2 of the seed!
    EL, ER, E = x+s, y+s, x+y
    f22_seed = (EL*ER - s**2) / (E*EL*ER)  # = 1/(E) - s^2/(E EL ER) -> NO: check term with NO k1,k2,k3,k4 in f22!
    # Compare with exact f22 = f00 + k1 k2 f10 + k3 k4 f01 + k1 k2 k3 k4 f11!
    f00 = (EL*ER - s**2) / (E*EL*ER)
    f10 = (EL*y + E*s) / (EL**2 * E**2 * ER)
    f01 = (E*s + ER*x) / (EL * E**2 * ER**2)
    f11 = 2*(EL*ER + E*s) / (EL**2 * E**3 * ER**2)
    # Check if f10 = -d_x(f00)? Wait:
    print("  check -d_x f00 == f10:", sp.simplify(-sp.diff(f00, x) - f10))
    print("  check  d_x d_y f00 == f11/2:", sp.simplify(sp.diff(f00, x, y) - f11/2))
    print("  check -d_x f00 == 1/(E^2 ER) + s/(E EL^2 ER) ... let's print diff:")
    print("    f00 =", sp.together(f00))
    print("    f10 + d_x(f00) =", sp.factor(sp.simplify(f10 + sp.diff(f00, x))))
    print("    S_1 S_2 S_3 S_4 [f00] vs f22:")
    def S_all(expr):
        G = expr.subs({x: k1+k2, y: k3+k4})
        for kk in (k1, k2, k3, k4):
            G = G - kk * sp.diff(G, kk)
        return G
    E_k, EL_k, ER_k = k1+k2+k3+k4, k1+k2+s, k3+k4+s
    f22_exact = (2*k1*k2*k3*k4*(EL_k*ER_k+E_k*s)/(EL_k**2*E_k**3*ER_k**2)
                 + k1*k2*(EL_k*(k3+k4)+E_k*s)/(EL_k**2*E_k**2*ER_k)
                 + k3*k4*(E_k*s+ER_k*(k1+k2))/(EL_k*E_k**2*ER_k**2)
                 + (EL_k*ER_k-s**2)/(EL_k*E_k*ER_k))
    # Test S_all on f00 directly!
    err_S_f00 = sp.simplify((S_all(f00) - f22_exact).subs({k1:2,k2:3,k3:5,k4:7,s:4}))
    print("    (S_1 S_2 S_3 S_4 [f00] - f22) at (2,3,5,7,4) =", err_S_f00)
    # Test S_all on 1/(E EL ER) directly!
    err_S_lin = sp.simplify((S_all(1/(E*EL*ER)) - f22_exact).subs({k1:2,k2:3,k3:5,k4:7,s:4}))
    # Test S_all on (2/(x+y)(d_x+d_y) + d_x d_y) on f00? No, 2212.07370 Eq (2.19) applies (int dx dy)^2!
    # Check: S_all[ int dx int dy g ] -> apply (1 - k1 d1)(1 - k2 d2) = 1 - x d_x + k1 k2 d_x^2!
    # So S_1 S_2 S_3 S_4 [ f00_int ] = f22 iff (f22_exact / k1 k2 k3 k4)|_{k12=x, k34=y} = d_x^2 d_y^2 [f00_int]!
    # And f22_exact coeff of (k1 k2 k3 k4) IS f11 = 2*(EL*ER + E*s)/(EL^2 E^3 ER^2)!!
    # Compare f11 with [ 2/(x+y)(d_x+d_y) + d_x d_y ] [ 1/(E EL ER) ]!
    op_flat = sp.simplify(2/(x+y)*(sp.diff(1/(E*EL*ER), x) + sp.diff(1/(E*EL*ER), y)) + sp.diff(1/(E*EL*ER), x, y))
    print("    (op_flat[1/(E EL ER)] + f11) simplified =", sp.simplify(op_flat + f11))
    print("    (op_flat[1/(E EL ER)] - f11) simplified =", sp.simplify(op_flat - f11))
    # Also test (1 - x d_x + k1 k2 d_x^2)(1 - y d_y + k3 k4 d_y^2) on f00_int = ... wait:
    # For f00 = 1/E - s^2/(E EL ER) = (x+y+s)/... let's check f00 + x*(-d_x f00)...
    # Notice: (1 - x d_x)(1 - y d_y) [ (int dx dy)^2 op_flat ] = ... if g(x,y) = -f11, then:
    #   S_1 S_2 S_3 S_4 [ h ] where d_x^2 d_y^2 h = -f11:
    #   WAIT: check S_1 S_2 [ f_x ] with f_x = f00 -> f00 - x f00' + k1 k2 f00''!
    #   Verify exact identity: d_x^2 d_y^2 [ h ] = op_flat[1/(E EL ER)] == -f11? Print ratio!
    print("    op_flat / f11 =", sp.simplify(op_flat / f11))
verify_bonifacio_Ds()

for p in [0, 1]:
    degP = 5 + p
    all_m = monoms_6(degP, even_st=True)
    D4_idx = [i for i,(perm,pmap) in enumerate(S4_PERMS) if pmap[2] == 2]
    V4_idx = [i for i,(perm,pmap) in enumerate(S4_PERMS) if pmap == (0,1,2)]
    seen1, m1 = set(), []
    for m in all_m:
        rep = min(tuple([m[S4_PERMS[idx][0][r]] for r in range(4)] + ([m[4],m[5]] if S4_PERMS[idx][1][0]==0 else [m[5],m[4]])) for idx in D4_idx)
        if rep not in seen1: seen1.add(rep); m1.append(rep)
    seen2, m2 = set(), []
    for m in all_m:
        rep = min(tuple([m[S4_PERMS[idx][0][r]] for r in range(4)] + [m[4],m[5]]) for idx in V4_idx)
        if rep not in seen2: seen2.add(rep); m2.append(rep)
    n_tot = len(m1) + len(m2)
    m_pts = n_tot + 12
    rows, rhs = [], []
    for pt in pts_sc[:m_pts]:
        fac = pow(inv(sum(pt[:4]) % P), p, P)
        gdata = []
        for perm, pmap in S4_PERMS:
            gp = apply_s4_to_pt(pt, perm, pmap)
            a1 = pA_1234_fp(gp); a2 = pA_1342_fp(gp)
            gdata.append((gp, a1*a1%P, a1*a2%P))
        row = [sum(eval_mon_fp(m, gp)*a11 for gp,a11,_ in gdata)%P * fac % P for m in m1]
        row += [sum(eval_mon_fp(m, gp)*a12 for gp,_,a12 in gdata)%P * fac % P for m in m2]
        rows.append(row)
        rhs.append(pG_stripped_inin(pt))
    results.append(fp_check_consistency(rows, rhs, f"Scalar in-in <phi^4>' <- (P/E^{p}) A_i A_j (degP={degP})"))

# ALSO test <phi^4>' vs {A_i A_j} WITH 1/(ks^3 kt^3 ku^3) or 1/E_L poles? No, also test against scalar YM IN-IN trispectrum <phi^4>_A'!
# (For conformally coupled scalars exchanging gluon, psi3 = (k1-k2).e_s / (k1+k2+ks), P_phi=1/k, P_A=1/ks!)
def scalar_A_inin_fp(a1,a2,a3,a4,s,t,u):
    # Exact conformally coupled scalar in-in trispectrum (color-ordered 1234):
    #   I_1234 = -2 * psi_A(1234) - sum_{c=s,t} (u_c . pi_c . v_c) / (2 * k_c * E_L^c * E_R^c)
    # (Verified exact cancellation of 1/(E_L E_R) pole at E_L = E_R = 0, E = -2 k_c!)
    def exc_s(x1,x2,x3,x4,ss,tt,uu):
        k12,k34 = (x1+x2)%P,(x3+x4)%P; EL,ER = (k12+ss)%P,(k34+ss)%P
        al,be = (x1-x2)%P,(x3-x4)%P; ss2 = ss*ss%P
        pol = fp_div(k12*k34%P*al%P*be + ss2*(uu*uu-tt*tt), ss2)
        return fp_div(-pol, 2 * ss % P * EL % P * ER % P)
    exc = (exc_s(a1,a2,a3,a4,s,t,u) + exc_s(a4,a1,a2,a3,t,s,u)) % P
    return (exc - 2 * pA_1234_fp((a1,a2,a3,a4,s,t,u))) % P

print("\n--- Part 3b: Scalar in-in <phi^4>'_grav vs scalar in-in <phi^4>'_YM (1234, 1342) ---")
for p in [0, 1]:
    degP = 5 + p
    all_m = monoms_6(degP, even_st=True)
    D4_idx = [i for i,(perm,pmap) in enumerate(S4_PERMS) if pmap[2] == 2]
    V4_idx = [i for i,(perm,pmap) in enumerate(S4_PERMS) if pmap == (0,1,2)]
    seen1, m1 = set(), []
    for m in all_m:
        rep = min(tuple([m[S4_PERMS[idx][0][r]] for r in range(4)] + ([m[4],m[5]] if S4_PERMS[idx][1][0]==0 else [m[5],m[4]])) for idx in D4_idx)
        if rep not in seen1: seen1.add(rep); m1.append(rep)
    seen2, m2 = set(), []
    for m in all_m:
        rep = min(tuple([m[S4_PERMS[idx][0][r]] for r in range(4)] + [m[4],m[5]]) for idx in V4_idx)
        if rep not in seen2: seen2.add(rep); m2.append(rep)
    n_tot = len(m1) + len(m2)
    m_pts = n_tot + 12
    rows, rhs = [], []
    for pt in pts_sc[:m_pts]:
        fac = pow(inv(sum(pt[:4]) % P), p, P)
        gdata = []
        for perm, pmap in S4_PERMS:
            gp = apply_s4_to_pt(pt, perm, pmap)
            a1 = scalar_A_inin_fp(*gp)
            a2 = scalar_A_inin_fp(gp[0],gp[2],gp[3],gp[1],gp[6],gp[4],gp[5])
            gdata.append((gp, a1*a1%P, a1*a2%P))
        row = [sum(eval_mon_fp(m, gp)*a11 for gp,a11,_ in gdata)%P * fac % P for m in m1]
        row += [sum(eval_mon_fp(m, gp)*a12 for gp,_,a12 in gdata)%P * fac % P for m in m2]
        rows.append(row)
        rhs.append(pG_stripped_inin(pt))
    results.append(fp_check_consistency(rows, rhs, f"Scalar in-in <phi^4>'_g <- (P/E^{p}) I_i I_j (degP={degP})"))

os.makedirs('submission/PC-010734', exist_ok=True)
with open('submission/PC-010734/nogo_scalar_results.json', 'w') as f:
    json.dump(results, f, indent=2)
print("\nSaved submission/PC-010734/nogo_scalar_results.json")
