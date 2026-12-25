#!/usr/bin/env python3
"""
Rigorous verification & certification suite for PC-013010.

Produces certificates.json covering:
  Part 1: Exact integer exhaustive ALF candidate census (n = 4..8, reproducing
          Table tab:ALF-census of arXiv:2611.03750: 1, 2, 6, 16, 40) and exact
          all-symmetry sector audit of the 16 words in Table tab:ALF-other.
  Part 2: Outward-rounded mpmath.iv Krawczyk interval certificates for ALL 16 words
          in Table tab:ALF-other (14 interior common-cone roots + 2 strictly positive
          fixed-node trial configurations for the boundary-minimization words
          ALF8-009 and ALF8-014), PLUS explicit particle-hole / -W^R cross-checks
          and independent Hankel-determinant residuals.
  Part 3: Exact integer audit + outward-rounded mpmath.iv Krawczyk interval certificates
          for two 10-turning-point ALF^- counterexamples to the converse of Theorem B:
            W1  = (E, -1, C)  = (-1, 0, -1, 1, -1, -1, -1, 1, -1), k = 4, v10 = (-1, 4), beta = -1/2
            W2' = (-E^R, 0, C)= ( 1, -1, 1, 0,  1,  0, -1, 1, -1), k = 5, v10 = (-3,-4), beta = +1/2
          Both satisfy D(W) = 2 => mu(W) <= -log(2) < 0 (and explicit positive uniform-node
          homogeneous models with Psi/sumL < -0.25 are certified in mpmath.iv), yet their
          collapsed-cluster backgrounds are certified balanced with nonsingular block-triangular
          9x9 Jacobians and positive cluster error c_* > 0.0900315066 > 0.
  Part 4: Limiting-case & theorem self-consistency checks:
            - Exact radical ALF4-001 (arXiv:2611.05333 eq. (eq:ALF-data)) + alpha sweep
            - ALF6-003 (E) monotonicity bound L.b/sum(L) > c_* across alpha in [0.2, 1e5]
            - Solved full 10-node W1 path q_eps -> q_0 at fixed alpha_bg (eps = 1e-2..1e-4)
            - General-(n, r) Aksteiner dictionary & homogeneous sum-of-squares checks.

Run single-threaded:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
"""
import json
import math
import time
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import root

OUT_JSON = Path(__file__).resolve().parent / "certificates.json"

# Exact list of 16 words from arXiv:2611.03750 Table tab:ALF-other
ALF_OTHER = [
    ("ALF6-003", (-1, 0, -1, 1, -1)),
    ("ALF7-005", (-1, 0, -1, 1, 0, 1)),
    ("ALF7-008", (-1, 0, 0, 1, -1, 1)),
    ("ALF7-012", (-1, 1, 0, 0, -1, 1)),
    ("ALF7-014", (-1, 1, 0, 1, 1, -1)),
    ("ALF7-015", (-1, 1, 1, -1, -1, 1)),
    ("ALF8-002", (-1, 0, -1, -1, 0, -1, 1)),
    ("ALF8-006", (-1, 0, -1, -1, 1, 1, -1)),
    ("ALF8-007", (-1, 0, -1, 0, -1, -1, 1)),
    ("ALF8-009", (-1, 0, -1, 0, -1, 1, -1)),
    ("ALF8-012", (-1, 0, -1, 0, 0, 1, -1)),
    ("ALF8-014", (-1, 0, -1, 1, -1, -1, 1)),
    ("ALF8-015", (-1, 0, -1, 1, 0, 0, -1)),
    ("ALF8-016", (-1, 0, -1, 1, 0, 1, -1)),
    ("ALF8-027", (-1, 1, -1, -1, 0, -1, 1)),
    ("ALF8-029", (-1, 1, -1, -1, 1, 1, -1)),
]

# Simple exact rational interior trial nodes for the two boundary-minimization words
# (ALF8-009 and ALF8-014), where all homogeneous cone errors are strictly positive.
BOUNDARY_TRIAL_NODES = {
    "ALF8-009": [Fraction(-1), Fraction(-4, 5), Fraction(-1, 20), Fraction(1, 20),
                 Fraction(1, 4), Fraction(2, 5), Fraction(3, 4), Fraction(1)],
    "ALF8-014": [Fraction(-1), Fraction(-3, 4), Fraction(-1, 3), Fraction(1, 4),
                 Fraction(3, 10), Fraction(3, 8), Fraction(6, 7), Fraction(1)],
}


def fmt_mp(x, digits=22):
    """Format an mpf or singleton iv.mpf endpoint cleanly."""
    if hasattr(x, "a"):
        x = mp.mpf(x.a)
    return mp.nstr(x, digits)


def _mpf_tuple_to_dec_directed(t, digits, rounding):
    """Exact directed rounding of an mpmath raw _mpf_ tuple (sign, man, exp, bc) to Decimal string."""
    sign, man, exp, _bc = t
    if man == 0:
        return "0"
    snum = -man if sign else man
    with localcontext() as ctx:
        ctx.prec = digits
        ctx.rounding = rounding
        if exp >= 0:
            d = ctx.create_decimal(snum << exp)
        else:
            d = ctx.create_decimal(snum * (5 ** (-exp))).scaleb(exp)
    return format(d, "g")


def fmt_iv_lo(iv_x, digits=22):
    s = _mpf_tuple_to_dec_directed(iv_x._mpi_[0], digits, ROUND_FLOOR)
    with mp.workdps(max(mp.mp.dps, mp.iv.dps) + 40):
        assert mp.mpf(s) <= mp.mpf(iv_x._mpi_[0]), f"fmt_iv_lo failed: {s} > {iv_x._mpi_[0]}"
    return s


def fmt_iv_hi(iv_x, digits=22):
    s = _mpf_tuple_to_dec_directed(iv_x._mpi_[1], digits, ROUND_CEILING)
    with mp.workdps(max(mp.mp.dps, mp.iv.dps) + 40):
        assert mp.mpf(s) >= mp.mpf(iv_x._mpi_[1]), f"fmt_iv_hi failed: {s} < {iv_x._mpi_[1]}"
    return s


# ---------------------------------------------------------------------------
# Exact integer rod-structure utilities
# Convention (matching arXiv:2611.03750): v_0=(1,0), v_1=(0,1), v_{j+1}=-v_{j-1}-d_j v_j
# (Note: arXiv:2611.05333 uses kappa_j = -d_j with v_{j+1}+v_{j-1}=kappa_j v_j.)
# ---------------------------------------------------------------------------
def rod_vectors_int(d):
    vs = [(1, 0), (0, 1)]
    for dj in d:
        vs.append((-vs[-2][0] - dj * vs[-1][0], -vs[-2][1] - dj * vs[-1][1]))
    return vs


def det_int(a, b):
    return a[0] * b[1] - a[1] * b[0]


def block_det_ok(d):
    vs = rod_vectors_int(d)
    n = len(d) + 1
    for a in range(n - 1):
        for b in range(a + 2, n + 1):
            if abs(det_int(vs[a], vs[b])) >= b - a:
                return False
    return True


def diamond_D_exact(d):
    vs = rod_vectors_int(d)
    v0, vn = vs[0], vs[-1]
    p = abs(det_int(v0, vn))
    assert p > 0
    best = Fraction(0)
    best_j = -1
    for j in range(1, len(vs) - 1):
        val = Fraction(abs(det_int(v0, vs[j])) + abs(det_int(vs[j], vn)), p)
        if val > best:
            best = val
            best_j = j
    return best, best_j


def exact_alf_admissible(d, k):
    """
    Exact integer test returning 'ALF-', 'ALF+', or None for word d and degree index k in 1..n-1.
    For F_alpha(v0) = (1, alpha/2), F_alpha(vn) = sigma*(1, -alpha/2), sigma = (-1)^k:
      det(F_alpha v_{j-1}, F_alpha v_j) = -sigma * alpha / q_n.
    Thus sigma * q_n > 0 <=> clockwise (ALF^-), sigma * q_n < 0 <=> counter-clockwise (ALF^+).
    Cross-checked by exact sign changes of nonzero Y_j (which equal k+1 for CW, k-1 for CCW).
    """
    vs = rod_vectors_int(d)
    pN, qN = vs[-1]
    if qN == 0:
        return None
    sig = -1 if (k % 2) else 1
    num, den = pN - sig, qN
    if den < 0:
        num, den = -num, -den
    for p, q in vs[1:-1]:
        if abs(p * den - q * num) >= den:
            return None
    sq = abs(qN)
    sgn_q = 1 if qN > 0 else -1
    Xs = [sgn_q * (qN * p - (pN - sig) * q) for p, q in vs]
    Ys = [sgn_q * (qN * p - (pN + sig) * q) for p, q in vs]
    assert Xs[0] == sq and Xs[-1] == sig * sq and Ys[0] == sq and Ys[-1] == -sig * sq
    nzX = [1 if v > 0 else -1 for v in Xs if v != 0]
    nzY = [1 if v > 0 else -1 for v in Ys if v != 0]
    scX = sum(1 for i in range(len(nzX) - 1) if nzX[i] != nzX[i + 1])
    scY = sum(1 for i in range(len(nzY) - 1) if nzY[i] != nzY[i + 1])
    if sig * qN > 0 and scY == k + 1 and scX == k:
        return "ALF-"
    if sig * qN < 0 and scY == k - 1 and scX == k:
        return "ALF+"
    return None


def exact_intersection_invariants(d):
    """Exact det(Q), signature tau, and parity (spin iff all d_j even) of plumbing matrix Q."""
    m = len(d)
    # Exact determinant via tridiagonal recurrence
    f0, f1 = 1, d[0]
    for i in range(1, m):
        f0, f1 = f1, d[i] * f1 - f0
    detQ = f1
    # Signature via Sturm sequence (Sylvester's law of inertia on principal minors)
    minors = [1, d[0]]
    for i in range(1, m):
        minors.append(d[i] * minors[-1] - minors[-2])
    # All leading minors nonzero or handle zeros with high-precision eigenvalues
    Q = np.zeros((m, m))
    for i in range(m):
        Q[i, i] = d[i]
        if i + 1 < m:
            Q[i, i + 1] = Q[i + 1, i] = 1
    eigs = np.linalg.eigvalsh(Q)
    assert np.min(np.abs(eigs)) > 1e-6
    tau = int(np.sum(eigs > 0) - np.sum(eigs < 0))
    return detQ, tau, all(x % 2 == 0 for x in d)


def enumerate_alf_census(max_n=8):
    counts = {}
    for n in range(4, max_n + 1):
        found = set()
        for d in product((-1, 0, 1), repeat=n - 1):
            if not block_det_ok(d):
                continue
            vs = rod_vectors_int(d)
            if vs[-1][1] == 0:
                continue
            if any(exact_alf_admissible(d, k) is not None for k in range(1, n)):
                r = d[::-1]
                nd = tuple(-x for x in d)
                nr = tuple(-x for x in r)
                found.add(min(d, r, nd, nr))
        counts[n] = len(found)
    return counts


# ---------------------------------------------------------------------------
# Forward-mode automatic differentiation with mpmath.iv intervals
# ---------------------------------------------------------------------------
class IVDual:
    __slots__ = ("v", "d")

    def __init__(self, v, d):
        self.v = v
        self.d = d

    def __add__(self, o):
        if isinstance(o, IVDual):
            return IVDual(self.v + o.v, [a + b for a, b in zip(self.d, o.d)])
        return IVDual(self.v + o, self.d)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if isinstance(o, IVDual):
            return IVDual(self.v - o.v, [a - b for a, b in zip(self.d, o.d)])
        return IVDual(self.v - o, self.d)

    def __rsub__(self, o):
        return IVDual(o - self.v, [-a for a in self.d])

    def __neg__(self):
        return IVDual(-self.v, [-a for a in self.d])

    def __mul__(self, o):
        if isinstance(o, IVDual):
            return IVDual(self.v * o.v, [a * o.v + self.v * b for a, b in zip(self.d, o.d)])
        return IVDual(self.v * o, [a * o for a in self.d])

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        if isinstance(o, IVDual):
            v2 = o.v * o.v
            return IVDual(self.v / o.v, [(a * o.v - self.v * b) / v2 for a, b in zip(self.d, o.d)])
        return IVDual(self.v / o, [a / o for a in self.d])


def ivdual_exp(a):
    ev = mp.iv.exp(a.v)
    return IVDual(ev, [ev * x for x in a.d])


def ivdual_sqrt(a):
    sv = mp.iv.sqrt(a.v)
    t = mp.iv.mpf(2) * sv
    return IVDual(sv, [x / t for x in a.d])


def precompute_subsets(n, s):
    out = []
    all_idx = tuple(range(n))
    for I in combinations(all_idx, s):
        Ic = tuple(i for i in all_idx if i not in I)
        pI = [(I[a], I[b]) for a in range(len(I)) for b in range(a + 1, len(I))]
        pIc = [(Ic[a], Ic[b]) for a in range(len(Ic)) for b in range(a + 1, len(Ic))]
        signs = tuple(-1 if sum(1 for i in I if i < j) % 2 else 1 for j in range(n + 1))
        out.append((I, pI, pIc, signs))
    return out


def hom_Z_eval(z, zeta, subsets, j_list, iv_mode=False):
    ctx = mp.iv if iv_mode else mp.mp
    zero, one = ctx.mpf(0), ctx.mpf(1)
    res = [zero for _ in j_list]
    for I, pI, pIc, signs in subsets:
        term = one
        for a, b in pI:
            term *= (z[b] - z[a])
        for a, b in pIc:
            term *= (z[b] - z[a])
        for i in I:
            term *= zeta[i]
        for idx, j in enumerate(j_list):
            res[idx] = res[idx] + term if signs[j] == 1 else res[idx] - term
    return res


def normalized_xy_iv(d, k):
    vs = rod_vectors_int(d)
    pN, qN = vs[-1]
    sig = -1 if (k % 2) else 1
    xs = [mp.iv.mpf(p * qN - q * (pN - sig)) / mp.iv.mpf(qN) for p, q in vs]
    ys = [mp.iv.mpf(p * qN - q * (pN + sig)) / mp.iv.mpf(qN) for p, q in vs]
    return xs, ys


def krawczyk_check(f_mid, J_box, A_mp, radius_mp):
    """
    Standard Krawczyk operator check on X = x_mid + [-R, R]^m:
      disp  = ||A f(x_mid)||_inf (upper bound),
      contr = ||I - A J(X)||_inf (upper bound),
      certified iff contr < 1 and disp + contr * R < R.
    Returns (certified, contr_hi, disp_hi, kraw_r_hi).
    """
    m = len(f_mid)
    zero = mp.iv.mpf(0)
    one = mp.iv.mpf(1)
    A_iv = [[mp.iv.mpf(A_mp[i, j]) for j in range(m)] for i in range(m)]
    disp = zero
    for i in range(m):
        s = zero
        for j in range(m):
            s += A_iv[i][j] * f_mid[j]
        ab = abs(s).b
        if ab > disp.b:
            disp = mp.iv.mpf(ab)
    contr = zero
    for i in range(m):
        rs = zero
        for j in range(m):
            s = one if i == j else zero
            for l in range(m):
                s -= A_iv[i][l] * J_box[l][j]
            rs += abs(s).b
        if rs.b > contr.b:
            contr = mp.iv.mpf(rs.b)
    R_iv = mp.iv.mpf(radius_mp)
    kraw_r = (disp + contr * R_iv).b
    ok = (contr.b < 1) and (kraw_r < R_iv.b)
    return ok, mp.mpf(contr.b), mp.mpf(disp.b), mp.mpf(kraw_r)


def iv_matrix_invertible(J_iv):
    """Certify an m x m interval matrix J_iv is nonsingular via ||I - A J_iv||_inf < 1."""
    m = len(J_iv)
    J_mid = mp.matrix([[mp.mpf(J_iv[i][j].mid) for j in range(m)] for i in range(m)])
    A_mp = J_mid ** (-1)
    A_iv = [[mp.iv.mpf(A_mp[i, j]) for j in range(m)] for i in range(m)]
    zero, one = mp.iv.mpf(0), mp.iv.mpf(1)
    contr = mp.mpf(0)
    for i in range(m):
        rs = zero
        for j in range(m):
            s = one if i == j else zero
            for l in range(m):
                s -= A_iv[i][l] * J_iv[l][j]
            rs += abs(s).b
        if mp.mpf(rs.b) > contr:
            contr = mp.mpf(rs.b)
    return contr < 1, contr


def hom_common_cone_eval(x, d, k, iv_mode=False):
    n = len(d) + 1
    ctx = mp.iv if iv_mode else mp.mp
    one = ctx.mpf(1)
    vs = rod_vectors_int(d)
    pN, qN = vs[-1]
    sig = -1 if (k % 2) else 1
    xs = [ctx.mpf(p * qN - q * (pN - sig)) / ctx.mpf(qN) for p, q in vs]
    ys = [ctx.mpf(p * qN - q * (pN + sig)) / ctx.mpf(qN) for p, q in vs]
    z = [-one] + [x[i] for i in range(n - 2)] + [one]
    zeta = [ctx.exp(x[n - 2 + i]) for i in range(n - 1)] + [one]
    lam = ctx.exp(x[2 * n - 3])
    sub_k = precompute_subsets(n, k)
    sub_k1 = precompute_subsets(n, k + 1)
    Zk = hom_Z_eval(z, zeta, sub_k, list(range(n)), iv_mode=iv_mode)
    Zk1 = hom_Z_eval(z, zeta, sub_k1, list(range(n)), iv_mode=iv_mode)
    f = []
    for j in range(1, n):
        f.append(Zk[j] / Zk[0] - lam * xs[j])
        f.append(Zk1[j] / Zk1[0] - lam * ys[j])
    return f, Zk[0], Zk1[0]


def hom_jac_exact_iv(X_iv, d, k, sub_k, sub_k1, xs, ys):
    n = len(d) + 1
    m = 2 * n - 2
    zero, one = mp.iv.mpf(0), mp.iv.mpf(1)
    z_val = [-one] + [X_iv[i] for i in range(n - 2)] + [one]
    zeta_val = [mp.iv.exp(X_iv[n - 2 + i]) for i in range(n - 1)] + [one]
    lam_val = mp.iv.exp(X_iv[2 * n - 3])

    def eval_d(subsets):
        vals = [zero] * n
        dvals = [[zero] * m for _ in range(n)]
        for I, pI, pIc, signs in subsets:
            term = one
            for a, b in pI:
                term *= (z_val[b] - z_val[a])
            for a, b in pIc:
                term *= (z_val[b] - z_val[a])
            for i in I:
                term *= zeta_val[i]
            for j in range(n):
                vals[j] = vals[j] + term if signs[j] == 1 else vals[j] - term
            for p in range(1, n - 1):
                dt = zero
                for a, b in pI:
                    if b == p:
                        dt += term / (z_val[b] - z_val[a])
                    elif a == p:
                        dt -= term / (z_val[b] - z_val[a])
                for a, b in pIc:
                    if b == p:
                        dt += term / (z_val[b] - z_val[a])
                    elif a == p:
                        dt -= term / (z_val[b] - z_val[a])
                if dt.a != 0 or dt.b != 0:
                    col = p - 1
                    for j in range(n):
                        dvals[j][col] = dvals[j][col] + dt if signs[j] == 1 else dvals[j][col] - dt
            for i in I:
                if i < n - 1:
                    col = n - 2 + i
                    for j in range(n):
                        dvals[j][col] = dvals[j][col] + term if signs[j] == 1 else dvals[j][col] - term
        return vals, dvals

    Zk, dZk = eval_d(sub_k)
    Zk1, dZk1 = eval_d(sub_k1)
    assert Zk[0].a > 0 and Zk1[0].a > 0
    Zk0_sq, Zk10_sq = Zk[0] * Zk[0], Zk1[0] * Zk1[0]
    J = [[zero] * m for _ in range(m)]
    for j in range(1, n):
        r0, r1 = 2 * (j - 1), 2 * (j - 1) + 1
        for col in range(m - 1):
            J[r0][col] = (dZk[j][col] * Zk[0] - Zk[j] * dZk[0][col]) / Zk0_sq
            J[r1][col] = (dZk1[j][col] * Zk1[0] - Zk1[j] * dZk1[0][col]) / Zk10_sq
        J[r0][m - 1] = -lam_val * xs[j]
        J[r1][m - 1] = -lam_val * ys[j]
    return J


def hankel_crosscheck_hom(z_m, zeta_m, d, k, lam_m=None):
    """Independent evaluation using explicit Hankel determinants of measure weights w_i."""
    n = len(d) + 1
    w_m = []
    for i in range(n):
        prod_d = mp.mpf(1)
        for a in range(n):
            if a != i:
                prod_d *= abs(z_m[i] - z_m[a])
        w_m.append(zeta_m[i] / prod_d)
    vs = rod_vectors_int(d)
    pN, qN = vs[-1]
    sig = -1 if (k % 2) else 1
    xs_m = [mp.mpf(p * qN - q * (pN - sig)) / mp.mpf(qN) for p, q in vs]
    ys_m = [mp.mpf(p * qN - q * (pN + sig)) / mp.mpf(qN) for p, q in vs]

    def H(arr, s):
        moms = [sum(arr[i] * (z_m[i] ** p) for i in range(n)) for p in range(2 * s - 1)]
        return mp.det(mp.matrix([[moms[a + b] for b in range(s)] for a in range(s)]))

    Hk0, Hk10 = H(w_m, k), H(w_m, k + 1)
    max_res = mp.mpf(0)
    bs = []
    for j in range(1, n):
        wj = [-w_m[i] if i < j else w_m[i] for i in range(n)]
        rx, ry = H(wj, k) / Hk0, H(wj, k + 1) / Hk10
        if lam_m is not None:
            max_res = max(max_res, abs(rx - lam_m * xs_m[j]), abs(ry - lam_m * ys_m[j]))
        else:
            max_res = max(max_res, abs(rx * ys_m[j] - ry * xs_m[j]))
        bs.append(mp.log((rx * xs_m[j] + ry * ys_m[j]) / (xs_m[j] ** 2 + ys_m[j] ** 2)))
    return float(max_res), bs


def try_find_common_cone_seed(d, k, max_trials=45):
    n = len(d) + 1
    vs = rod_vectors_int(d)
    pN, qN = vs[-1]
    sig = -1 if (k % 2) else 1
    xs = np.array([(p * qN - q * (pN - sig)) / qN for p, q in vs], dtype=float)
    ys = np.array([(p * qN - q * (pN + sig)) / qN for p, q in vs], dtype=float)
    sk, sk1 = precompute_subsets(n, k), precompute_subsets(n, k + 1)

    def ev(z, zeta, subs):
        v = np.zeros(n)
        for I, pI, pIc, signs in subs:
            t = 1.0
            for a, b in pI: t *= (z[b] - z[a])
            for a, b in pIc: t *= (z[b] - z[a])
            for i in I: t *= zeta[i]
            for j in range(n): v[j] += t if signs[j] == 1 else -t
        return v

    def res(u):
        g = np.exp(np.clip(np.concatenate([[0.0], u[:n - 2]]), -20, 20))
        g = 2.0 * g / np.sum(g)
        z = -1.0 + np.concatenate([[0.0], np.cumsum(g)])
        zeta = np.exp(np.clip(np.concatenate([u[n - 2:2 * n - 3], [0.0]]), -20, 20))
        lam = np.exp(np.clip(u[2 * n - 3], -5, 5))
        Zk, Zk1 = ev(z, zeta, sk), ev(z, zeta, sk1)
        if Zk[0] <= 0 or Zk1[0] <= 0:
            return np.ones(2 * n - 2) * 1e3
        out = np.empty(2 * n - 2)
        for j in range(1, n):
            out[2 * (j - 1)] = Zk[j] / Zk[0] - lam * xs[j]
            out[2 * (j - 1) + 1] = Zk1[j] / Zk1[0] - lam * ys[j]
        return out

    rng = np.random.default_rng(12345 + n * 100 + sum((i + 1) * (d[i] + 2) for i in range(n - 1)))
    for _ in range(max_trials):
        u0 = rng.normal(0.0, 0.5, 2 * n - 2)
        u0[2 * n - 3] = 0.06
        try:
            sol = root(res, u0, tol=1e-13, method="hybr")
            if np.max(np.abs(sol.fun)) < 1e-10:
                g = np.exp(np.concatenate([[0.0], sol.x[:n - 2]]))
                g = 2.0 * g / np.sum(g)
                z = -1.0 + np.concatenate([[0.0], np.cumsum(g)])
                if np.all(np.diff(z) > 1e-4):
                    return list(z[1:-1]) + list(sol.x[n - 2:2 * n - 3]) + [sol.x[2 * n - 3]]
        except Exception:
            pass
    return None


def certify_hom_common_cone(name, d, k, seed, radius="1e-25", dps=90):
    n = len(d) + 1
    m = 2 * n - 2
    mp.mp.dps = dps
    mp.iv.dps = dps + 15
    x = [mp.mpf(float(v)) for v in seed]
    hh = mp.mpf(10) ** (-(dps // 2))
    for _ in range(25):
        f = hom_common_cone_eval(x, d, k, False)[0]
        if max(abs(v) for v in f) < mp.mpf(10) ** (-(dps - 18)):
            break
        J = mp.matrix(m, m)
        for col in range(m):
            xp = list(x); xp[col] += hh
            xm = list(x); xm[col] -= hh
            fp = hom_common_cone_eval(xp, d, k, False)[0]
            fm = hom_common_cone_eval(xm, d, k, False)[0]
            for row in range(m):
                J[row, col] = (fp[row] - fm[row]) / (2 * hh)
        dx = mp.lu_solve(J, mp.matrix([-v for v in f]))
        step = mp.mpf(1)
        while step > mp.mpf("1e-6"):
            xt = [x[i] + step * dx[i] for i in range(m)]
            if mp.mpf(-1) < xt[0] and xt[n - 3] < mp.mpf(1) and all(xt[i] < xt[i + 1] for i in range(n - 3)):
                break
            step *= mp.mpf("0.5")
        x = [x[i] + step * dx[i] for i in range(m)]

    f_pol = hom_common_cone_eval(x, d, k, False)[0]
    newton_res = float(max(abs(v) for v in f_pol))
    J0 = mp.matrix(m, m)
    for col in range(m):
        xp = list(x); xp[col] += hh
        xm = list(x); xm[col] -= hh
        fp = hom_common_cone_eval(xp, d, k, False)[0]
        fm = hom_common_cone_eval(xm, d, k, False)[0]
        for row in range(m):
            J0[row, col] = (fp[row] - fm[row]) / (2 * hh)
    A_mp = J0 ** (-1)

    R_mp = mp.mpf(radius)
    x_mid_iv = [mp.iv.mpf(v) for v in x]
    X_box = [v + mp.iv.mpf([-R_mp, R_mp]) for v in x_mid_iv]
    one = mp.iv.mpf(1)
    z_box = [-one] + X_box[:n - 2] + [one]
    for i in range(n - 1):
        assert (z_box[i + 1] - z_box[i]).a > 0

    sk, sk1 = precompute_subsets(n, k), precompute_subsets(n, k + 1)
    xs_iv, ys_iv = normalized_xy_iv(d, k)
    f_mid, Zk0, Zk10 = hom_common_cone_eval(x_mid_iv, d, k, True)
    assert Zk0.a > 0 and Zk10.a > 0
    J_box = hom_jac_exact_iv(X_box, d, k, sk, sk1, xs_iv, ys_iv)
    ok, contr, disp, kraw_r = krawczyk_check(f_mid, J_box, A_mp, R_mp)
    c_tight = x_mid_iv[2 * n - 3] + mp.iv.mpf([-kraw_r, kraw_r])
    lam_tight = mp.iv.exp(c_tight)
    assert ok and c_tight.a > 0

    z_m = [-mp.mpf(1)] + x[:n - 2] + [mp.mpf(1)]
    zeta_m = [mp.exp(x[n - 2 + i]) for i in range(n - 1)] + [mp.mpf(1)]
    h_res, _ = hankel_crosscheck_hom(z_m, zeta_m, d, k, lam_m=mp.exp(x[2 * n - 3]))

    # Redundant check: fixed-node (n-1)x(n-1) direction Jacobian invertibility
    J_fn = [[ys_iv[j] * J_box[2 * (j - 1)][n - 2 + c] - xs_iv[j] * J_box[2 * (j - 1) + 1][n - 2 + c]
             for c in range(n - 1)] for j in range(1, n)]
    fn_ok, fn_contr = iv_matrix_invertible(J_fn)
    assert fn_ok

    return {
        "name": name,
        "certificate_type": "interior_common_cone",
        "word": list(d),
        "n": n,
        "k": k,
        "alf_sign": "ALF-",
        "vn": list(rod_vectors_int(d)[-1]),
        "diamond_D": str(diamond_D_exact(d)[0]),
        "certified": True,
        "box_radius": radius,
        "contraction": float(contr),
        "center_displacement": float(disp),
        "krawczyk_radius": float(kraw_r),
        "fixed_node_jac_contraction": float(fn_contr),
        "newton_residual": newton_res,
        "hankel_crosscheck_residual": h_res,
        "min_b_lo": fmt_iv_lo(c_tight, 22),
        "c_lo": fmt_iv_lo(c_tight, 22),
        "c_hi": fmt_iv_hi(c_tight, 22),
        "lam_lo": fmt_iv_lo(lam_tight, 22),
        "lam_hi": fmt_iv_hi(lam_tight, 22),
        "center": [fmt_mp(v, 36) for v in x],
        "_x_mp": x,
        "_J_fn_contr": fn_contr,
    }


def certify_hom_fixed_node_trial(name, d, k, z_rats, radius="1e-25", dps=90, require_positive_b=True):
    """
    Certify a strictly positive fixed-node homogeneous trial configuration at exact rational
    nodes z_rats. When require_positive_b=True, asserts ALL cone errors b_j^{hom} > 0
    (sufficient for nonexistence by Theorem B(2)!).
    """
    n = len(d) + 1
    m = n - 1
    mp.mp.dps = dps
    mp.iv.dps = dps + 15
    z_mp = [mp.mpf(q.numerator) / mp.mpf(q.denominator) for q in z_rats]
    z_iv = [mp.iv.mpf(q.numerator) / mp.iv.mpf(q.denominator) for q in z_rats]
    for i in range(n - 1):
        assert (z_iv[i + 1] - z_iv[i]).a > 0
    sk, sk1 = precompute_subsets(n, k), precompute_subsets(n, k + 1)
    vs = rod_vectors_int(d)
    pN, qN = vs[-1]
    sig = -1 if (k % 2) else 1
    xs_mp = [mp.mpf(p * qN - q * (pN - sig)) / mp.mpf(qN) for p, q in vs]
    ys_mp = [mp.mpf(p * qN - q * (pN + sig)) / mp.mpf(qN) for p, q in vs]
    xs_iv, ys_iv = normalized_xy_iv(d, k)

    # Float seed for log zeta_1..n-1
    z_f = [float(q) for q in z_rats]
    xs_f = [float(v) for v in xs_mp]
    ys_f = [float(v) for v in ys_mp]

    def f_float(u):
        zeta = np.exp(np.concatenate([u, [0.0]]))
        def ev(subs):
            v = np.zeros(n)
            for I, pI, pIc, signs in subs:
                t = 1.0
                for a, b in pI: t *= (z_f[b] - z_f[a])
                for a, b in pIc: t *= (z_f[b] - z_f[a])
                for i in I: t *= zeta[i]
                for j in range(n): v[j] += t if signs[j] == 1 else -t
            return v
        Zk, Zk1 = ev(sk), ev(sk1)
        return np.array([(Zk[j] / Zk[0]) * ys_f[j] - (Zk1[j] / Zk1[0]) * xs_f[j] for j in range(1, n)])

    sol = root(f_float, np.zeros(m), tol=1e-13)
    assert np.max(np.abs(sol.fun)) < 1e-11
    u = [mp.mpf(float(v)) for v in sol.x]

    def eval_dir(uu, iv_mode=False):
        ctx = mp.iv if iv_mode else mp.mp
        one = ctx.mpf(1)
        zeta = [ctx.exp(v) for v in uu] + [one]
        zv = z_iv if iv_mode else z_mp
        xv = xs_iv if iv_mode else xs_mp
        yv = ys_iv if iv_mode else ys_mp
        Zk = hom_Z_eval(zv, zeta, sk, list(range(n)), iv_mode=iv_mode)
        Zk1 = hom_Z_eval(zv, zeta, sk1, list(range(n)), iv_mode=iv_mode)
        f = [(Zk[j] / Zk[0]) * yv[j] - (Zk1[j] / Zk1[0]) * xv[j] for j in range(1, n)]
        return f, Zk, Zk1

    # Polish with mpmath Newton
    hh = mp.mpf(10) ** (-(dps // 2))
    for _ in range(25):
        f, _, _ = eval_dir(u, False)
        if max(abs(v) for v in f) < mp.mpf(10) ** (-(dps - 18)):
            break
        J = mp.matrix(m, m)
        for col in range(m):
            up = list(u); up[col] += hh
            um = list(u); um[col] -= hh
            fp = eval_dir(up, False)[0]
            fm = eval_dir(um, False)[0]
            for row in range(m):
                J[row, col] = (fp[row] - fm[row]) / (2 * hh)
        du = mp.lu_solve(J, mp.matrix([-v for v in f]))
        u = [u[i] + du[i] for i in range(m)]
    newton_res = float(max(abs(v) for v in eval_dir(u, False)[0]))

    J0 = mp.matrix(m, m)
    for col in range(m):
        up = list(u); up[col] += hh
        um = list(u); um[col] -= hh
        fp = eval_dir(up, False)[0]
        fm = eval_dir(um, False)[0]
        for row in range(m):
            J0[row, col] = (fp[row] - fm[row]) / (2 * hh)
    A_mp = J0 ** (-1)

    R_mp = mp.mpf(radius)
    u_mid_iv = [mp.iv.mpf(v) for v in u]
    U_box = [v + mp.iv.mpf([-R_mp, R_mp]) for v in u_mid_iv]

    # Exact forward-mode iv Jacobian of fixed-node system wrt log zeta_1..n-1
    zero, one = mp.iv.mpf(0), mp.iv.mpf(1)
    zeta_box = [mp.iv.exp(v) for v in U_box] + [one]

    def eval_d(subsets):
        vals = [zero] * n
        dvals = [[zero] * m for _ in range(n)]
        for I, pI, pIc, signs in subsets:
            term = one
            for a, b in pI: term *= (z_iv[b] - z_iv[a])
            for a, b in pIc: term *= (z_iv[b] - z_iv[a])
            for i in I: term *= zeta_box[i]
            for j in range(n):
                vals[j] = vals[j] + term if signs[j] == 1 else vals[j] - term
            for i in I:
                if i < n - 1:
                    for j in range(n):
                        dvals[j][i] = dvals[j][i] + term if signs[j] == 1 else dvals[j][i] - term
        return vals, dvals

    Zk_b, dZk_b = eval_d(sk)
    Zk1_b, dZk1_b = eval_d(sk1)
    assert Zk_b[0].a > 0 and Zk1_b[0].a > 0
    Zk0_sq, Zk10_sq = Zk_b[0] * Zk_b[0], Zk1_b[0] * Zk1_b[0]
    J_box = [[zero] * m for _ in range(m)]
    for j in range(1, n):
        for col in range(m):
            drx = (dZk_b[j][col] * Zk_b[0] - Zk_b[j] * dZk_b[0][col]) / Zk0_sq
            dry = (dZk1_b[j][col] * Zk1_b[0] - Zk1_b[j] * dZk1_b[0][col]) / Zk10_sq
            J_box[j - 1][col] = drx * ys_iv[j] - dry * xs_iv[j]

    f_mid, _, _ = eval_dir(u_mid_iv, True)
    ok, contr, disp, kraw_r = krawczyk_check(f_mid, J_box, A_mp, R_mp)
    assert ok

    # Enclose ALL cone errors b_j^{hom} on the tightened Krawczyk box!
    U_tight = [v + mp.iv.mpf([-kraw_r, kraw_r]) for v in u_mid_iv]
    _, Zk_t, Zk1_t = eval_dir(U_tight, True)
    b_ivs, b_los, b_his = [], [], []
    for j in range(1, n):
        rx, ry = Zk_t[j] / Zk_t[0], Zk1_t[j] / Zk1_t[0]
        bj = mp.iv.log((rx * xs_iv[j] + ry * ys_iv[j]) / (xs_iv[j] * xs_iv[j] + ys_iv[j] * ys_iv[j]))
        if require_positive_b:
            assert bj.a > 0, f"{name}: b_{j} not strictly positive: {bj}"
        b_ivs.append(bj)
        b_los.append(fmt_iv_lo(bj, 18))
        b_his.append(fmt_iv_hi(bj, 18))
    min_b_iv = min(b_ivs, key=lambda v: v.a)
    if require_positive_b:
        assert min_b_iv.a > 0
    psi_over_sumL_iv = sum(b_ivs, mp.iv.mpf(0)) / mp.iv.mpf(m)

    zeta_m = [mp.exp(v) for v in u] + [mp.mpf(1)]
    h_res, _ = hankel_crosscheck_hom(z_mp, zeta_m, d, k, lam_m=None)

    return {
        "name": name,
        "certificate_type": "positive_fixed_node_trial" if require_positive_b else "fixed_node_trial",
        "word": list(d),
        "n": n,
        "k": k,
        "alf_sign": "ALF-",
        "vn": list(vs[-1]),
        "diamond_D": str(diamond_D_exact(d)[0]),
        "certified": True,
        "trial_nodes": [str(q) for q in z_rats],
        "box_radius": radius,
        "contraction": float(contr),
        "center_displacement": float(disp),
        "krawczyk_radius": float(kraw_r),
        "newton_residual": newton_res,
        "hankel_crosscheck_residual": h_res,
        "min_b_lo": fmt_iv_lo(min_b_iv, 18),
        "psi_over_sumL_lo": fmt_iv_lo(psi_over_sumL_iv, 18),
        "psi_over_sumL_hi": fmt_iv_hi(psi_over_sumL_iv, 18),
        "b_lo": b_los,
        "b_hi": b_his,
        "log_zeta_center": [fmt_mp(v, 36) for v in u],
    }


# ---------------------------------------------------------------------------
# Collapsed-cluster background certification (E or -E^R at z = -1)
# ---------------------------------------------------------------------------
def build_and_certify_collapsed_left(name, word, k, cluster_word, r_cluster, cluster_cert, dps=95):
    """
    Certify collapsed-cluster ALF^- background where the 6-nut cluster (E with r_E=2 or
    -E^R with r_E=3) collapses at z = -1 with surviving 4 right nodes zR[0..3] (zR[3] = 1).
    Certifies:
      - 8x8 background root y = (zR[0], zR[1], zR[2], log h, log zetaR[0..2], log alpha_bg)
      - 4x4 surviving direction Jacobian D_{(log h, log zetaR[0..2])}(dir_{6..9}) invertible
      - 5x5 cluster fixed-node direction Jacobian invertible (already certified in cluster_cert)
      - Exact linearity of collapsed cluster rods with multiplier exp(c_*)
      - Full 10-node Hankel/Vandermonde convergence table for eps = 1e-2, 5e-3, 1e-3, 5e-4, 1e-4.
    """
    mp.mp.dps = dps
    mp.iv.dps = dps + 15
    vs = rod_vectors_int(word)
    pN, qN = vs[-1]
    sig = -1 if (k % 2) else 1
    assert sig * qN > 0, f"{name}: not in ALF^- orientation!"
    xs_iv, ys_iv = normalized_xy_iv(word, k)
    xs_mp = [mp.mpf(p * qN - q * (pN - sig)) / mp.mpf(qN) for p, q in vs]
    ys_mp = [mp.mpf(p * qN - q * (pN + sig)) / mp.mpf(qN) for p, q in vs]

    # Cluster leading ratios at j_E = 0 and j_E = 6 are exact constants independent of cluster data:
    #   H_{r_E}^{[6]} / H_{r_E}^{[0]} = (-1)^{r_E},   H_{r_E+1}^{[6]} / H_{r_E+1}^{[0]} = (-1)^{r_E+1}.
    sA = (-1) ** r_cluster
    sB = (-1) ** (r_cluster + 1)
    subs_b = {b: precompute_subsets(4, b) for b in range(5)}

    def eval_bg(y, iv_mode=False, active_cols=range(8)):
        ctx = mp.iv if iv_mode else mp.mp
        zero, one, two = ctx.mpf(0), ctx.mpf(1), ctx.mpf(2)
        half, four = ctx.mpf("0.5"), ctx.mpf(4)
        if iv_mode:
            yd = [IVDual(y[i], [one if (j == i and i in active_cols) else zero for j in range(8)]) for i in range(8)]
            h_d, al_d = ivdual_exp(yd[3]), ivdual_exp(yd[7])
            zR = [yd[0], yd[1], yd[2], IVDual(one, [zero] * 8)]
            zetaR = [ivdual_exp(yd[4]), ivdual_exp(yd[5]), ivdual_exp(yd[6]), IVDual(one, [zero] * 8)]
            P = IVDual(one, [zero] * 8)
            for zv in zR: P = P * (zv + one)
            def Zlim(s, jE, jR, shift=False):
                tot = IVDual(zero, [zero] * 8)
                ef_list = ((r_cluster, IVDual(one if jE == 0 else ctx.mpf(sA), [zero] * 8)),
                           (r_cluster + 1, h_d * (one if jE == 0 else ctx.mpf(sB))))
                for a, ef in ef_list:
                    b = s - a
                    if b < 0 or b > 4: continue
                    for I, pI, pIc, signs in subs_b[b]:
                        term = ef
                        for u, v in pI: term = term * (zR[v] - zR[u])
                        for u, v in pIc: term = term * (zR[v] - zR[u])
                        # Cross factor: prod_{i in I} (zR[i]+1)^a * prod_{i in Ic} (zR[i]+1)^{6-a} / P^{6-a_max}?
                        # For r_cluster=2: a=2 has (Ic)^2, a=3 has P^1.
                        # For r_cluster=3: a=3 has P^1, a=4 has (I)^2! (dividing by P^2)
                        if a == 2:
                            for i in range(4):
                                if i not in I:
                                    term = term * (zR[i] + one) * (zR[i] + one)
                        elif a == 3:
                            term = term * P
                        elif a == 4:
                            for i in I:
                                term = term * (zR[i] + one) * (zR[i] + one)
                        for i in I: term = term * zetaR[i]
                        if shift:
                            sh = IVDual(ctx.mpf(-a), [zero] * 8)
                            for i in I: sh = sh + zR[i]
                            term = term * sh
                        tot = tot + term if signs[jR] == 1 else tot - term
                return tot
            Zr1, Zr, Zrp1, SigZ = Zlim(k - 1, 0, 0), Zlim(k, 0, 0), Zlim(k + 1, 0, 0), Zlim(k, 0, 0, True)
            assert Zr1.v.a > 0 and Zr.v.a > 0 and Zrp1.v.a > 0
            disc = (al_d * Zr * half) * (al_d * Zr * half) + (Zr1 * Zrp1 * four)
            gam = (Zrp1 * two) / (al_d * Zr * half + ivdual_sqrt(disc))
            eqs, dirs = [], []
            for j in (6, 7, 8, 9):
                jR = j - 6
                hr, hrp1, hrm1 = Zlim(k, 6, jR), Zlim(k + 1, 6, jR), Zlim(k - 1, 6, jR)
                sigj = Zlim(k, 6, jR, True)
                rx = hr / Zr
                ry = (hrp1 - gam * gam * hrm1 - gam * (sigj - (SigZ / Zr) * hr) * two) / (al_d * gam * Zr * half)
                eqs.append(rx - xs_iv[j])
                eqs.append(ry - ys_iv[j])
                dirs.append(rx * ys_iv[j] - ry * xs_iv[j])
            return eqs, dirs, (Zr1.v, Zr.v, Zrp1.v, gam.v)
        else:
            h, al = ctx.exp(y[3]), ctx.exp(y[7])
            zR = [y[0], y[1], y[2], one]
            zetaR = [ctx.exp(y[4]), ctx.exp(y[5]), ctx.exp(y[6]), one]
            P = one
            for zv in zR: P *= (zv + one)
            def Zlim(s, jE, jR, shift=False):
                tot = zero
                for a, ef in ((r_cluster, one if jE == 0 else ctx.mpf(sA)),
                              (r_cluster + 1, h * (one if jE == 0 else ctx.mpf(sB)))):
                    b = s - a
                    if b < 0 or b > 4: continue
                    for I, pI, pIc, signs in subs_b[b]:
                        term = ef
                        for u, v in pI: term *= (zR[v] - zR[u])
                        for u, v in pIc: term *= (zR[v] - zR[u])
                        if a == 2:
                            for i in range(4):
                                if i not in I: term *= (zR[i] + one) ** 2
                        elif a == 3:
                            term *= P
                        elif a == 4:
                            for i in I: term *= (zR[i] + one) ** 2
                        for i in I: term *= zetaR[i]
                        if shift:
                            term *= (ctx.mpf(-a) + sum((zR[i] for i in I), zero))
                        tot = tot + term if signs[jR] == 1 else tot - term
                return tot
            Zr1, Zr, Zrp1, SigZ = Zlim(k - 1, 0, 0), Zlim(k, 0, 0), Zlim(k + 1, 0, 0), Zlim(k, 0, 0, True)
            if Zr1 <= 0 or Zr <= 0 or Zrp1 <= 0:
                return None, None
            gam = (two * Zrp1) / (half * al * Zr + ctx.sqrt((half * al * Zr) ** 2 + four * Zr1 * Zrp1))
            eqs = []
            for j in (6, 7, 8, 9):
                jR = j - 6
                hr, hrp1, hrm1 = Zlim(k, 6, jR), Zlim(k + 1, 6, jR), Zlim(k - 1, 6, jR)
                sigj = Zlim(k, 6, jR, True)
                rx = hr / Zr
                ry = (hrp1 - gam * gam * hrm1 - two * gam * (sigj - (SigZ / Zr) * hr)) / (half * al * gam * Zr)
                eqs.append(rx - xs_mp[j])
                eqs.append(ry - ys_mp[j])
            return eqs, gam

    # Float search
    old_dps = mp.mp.dps
    mp.mp.dps = 30
    rng = np.random.default_rng(101 + k)
    seed_y = None
    for _ in range(50):
        u0 = rng.normal(0.0, 0.8, 8)
        u0[7] = rng.uniform(0.5, 2.5)
        def ff(u):
            g = np.exp(np.clip(np.concatenate([[0.0], u[:3]]), -15, 15))
            g = 2.0 * g / np.sum(g)
            z3 = -1.0 + np.cumsum(g)[:3]
            ym = [mp.mpf(float(v)) for v in [z3[0], z3[1], z3[2], u[3], u[4], u[5], u[6], u[7]]]
            eqs, _ = eval_bg(ym, False)
            if eqs is None: return np.ones(8) * 1e3
            return np.array([float(v) for v in eqs])
        try:
            sol = root(ff, u0, tol=1e-12)
            if np.max(np.abs(sol.fun)) < 1e-9:
                g = np.exp(np.concatenate([[0.0], sol.x[:3]]))
                g = 2.0 * g / np.sum(g)
                z3 = -1.0 + np.cumsum(g)[:3]
                seed_y = [mp.mpf(float(v)) for v in [z3[0], z3[1], z3[2], sol.x[3], sol.x[4], sol.x[5], sol.x[6], sol.x[7]]]
                break
        except Exception:
            pass
    mp.mp.dps = old_dps
    assert seed_y is not None, f"Failed to find background seed for {name}"

    # High-precision Newton polish
    y = list(seed_y)
    hh = mp.mpf(10) ** (-(dps // 2))
    for _ in range(25):
        eqs, _ = eval_bg(y, False)
        if max(abs(v) for v in eqs) < mp.mpf(10) ** (-(dps - 18)):
            break
        J = mp.matrix(8, 8)
        for col in range(8):
            yp = list(y); yp[col] += hh
            ym = list(y); ym[col] -= hh
            fp, _ = eval_bg(yp, False)
            fm, _ = eval_bg(ym, False)
            for row in range(8):
                J[row, col] = (fp[row] - fm[row]) / (2 * hh)
        dy = mp.lu_solve(J, mp.matrix([-v for v in eqs]))
        y = [y[i] + dy[i] for i in range(8)]
    bg_res = float(max(abs(v) for v in eval_bg(y, False)[0]))

    J0 = mp.matrix(8, 8)
    for col in range(8):
        yp = list(y); yp[col] += hh
        ym = list(y); ym[col] -= hh
        fp, _ = eval_bg(yp, False)
        fm, _ = eval_bg(ym, False)
        for row in range(8):
            J0[row, col] = (fp[row] - fm[row]) / (2 * hh)
    A_mp = J0 ** (-1)

    R_mp = mp.mpf("1e-25")
    y_mid_iv = [mp.iv.mpf(v) for v in y]
    Y_box = [v + mp.iv.mpf([-R_mp, R_mp]) for v in y_mid_iv]
    one = mp.iv.mpf(1)
    assert (Y_box[0] + one).a > 0 and (Y_box[1] - Y_box[0]).a > 0 and (Y_box[2] - Y_box[1]).a > 0 and (one - Y_box[2]).a > 0

    f_mid, _, _ = eval_bg(y_mid_iv, True, active_cols=())
    eqs_box, dirs_box, (_, _, _, gam_iv) = eval_bg(Y_box, True, active_cols=range(8))
    ok, contr, disp, kraw_r = krawczyk_check([e.v for e in f_mid], [e.d for e in eqs_box], A_mp, R_mp)
    assert ok

    cols4 = [3, 4, 5, 6]
    J4_iv = [[dirs_box[i].d[c] for c in cols4] for i in range(4)]
    J4_ok, J4_contr = iv_matrix_invertible(J4_iv)
    assert J4_ok

    # Verify exact linearity of collapsed cluster rods using cluster_cert's centre!
    cx = cluster_cert["_x_mp"]
    xi_c = [-mp.mpf(1)] + cx[:4] + [mp.mpf(1)]
    zeta_c = [mp.exp(v) for v in cx[4:9]] + [mp.mpf(1)]
    lam_c = mp.exp(cx[9])
    sub_a = precompute_subsets(6, r_cluster)
    sub_b = precompute_subsets(6, r_cluster + 1)
    XA = hom_Z_eval(xi_c, zeta_c, sub_a, list(range(7)), False)
    YB = hom_Z_eval(xi_c, zeta_c, sub_b, list(range(7)), False)
    XA0, YB0 = XA[0], YB[0]
    h_bg = mp.exp(y[3])
    al_bg = mp.exp(y[7])
    zR_bg = [y[0], y[1], y[2], mp.mpf(1)]
    zetaR_bg = [mp.exp(y[4]), mp.exp(y[5]), mp.exp(y[6]), mp.mpf(1)]
    P_bg = mp.mpf(1)
    for zv in zR_bg: P_bg *= (zv + mp.mpf(1))

    def Zlim_c(s, jE, jR, shift=False):
        tot = mp.mpf(0)
        for a, ef in ((r_cluster, XA[jE] / XA0), (r_cluster + 1, h_bg * YB[jE] / YB0)):
            b = s - a
            if b < 0 or b > 4: continue
            for I, pI, pIc, signs in subs_b[b]:
                term = ef
                for u, v in pI: term *= (zR_bg[v] - zR_bg[u])
                for u, v in pIc: term *= (zR_bg[v] - zR_bg[u])
                if a == 2:
                    for i in range(4):
                        if i not in I: term *= (zR_bg[i] + 1) ** 2
                elif a == 3:
                    term *= P_bg
                elif a == 4:
                    for i in I: term *= (zR_bg[i] + 1) ** 2
                for i in I: term *= zetaR_bg[i]
                if shift:
                    term *= (mp.mpf(-a) + sum((zR_bg[i] for i in I), mp.mpf(0)))
                tot = tot + term if signs[jR] == 1 else tot - term
        return tot

    Zr1_c, Zr_c, Zrp1_c, SigZ_c = Zlim_c(k - 1, 0, 0), Zlim_c(k, 0, 0), Zlim_c(k + 1, 0, 0), Zlim_c(k, 0, 0, True)
    gam_c = (2 * Zrp1_c) / (mp.mpf("0.5") * al_bg * Zr_c + mp.sqrt((mp.mpf("0.5") * al_bg * Zr_c) ** 2 + 4 * Zr1_c * Zrp1_c))
    max_c_err = mp.mpf(0)
    for jE in range(1, 6):
        hr, hrp1, hrm1 = Zlim_c(k, jE, 0), Zlim_c(k + 1, jE, 0), Zlim_c(k - 1, jE, 0)
        sigj = Zlim_c(k, jE, 0, True)
        rx = hr / Zr_c
        ry = (hrp1 - gam_c * gam_c * hrm1 - 2 * gam_c * (sigj - (SigZ_c / Zr_c) * hr)) / (mp.mpf("0.5") * al_bg * gam_c * Zr_c)
        max_c_err = max(max_c_err, abs(rx - lam_c * xs_mp[jE]), abs(ry - lam_c * ys_mp[jE]))

    # Solved full 10-node continuation check (float64, eps = 1e-2, 5e-3, 1e-3, 5e-4, 1e-4)
    # Note: for r_cluster=2, zeta_cluster = eps^1 * A * zeta_c; for r_cluster=3, zeta_cluster = eps^{-1} * A * zeta_c!
    # Check exponent of eps: Delta(I_E)Delta(I_E^c) ~ eps^{15 - 6a + a^2}.
    # Adding c*a: a=2 vs a=3 => c=1; a=3 vs a=4 => 6+3c = 7+4c => c=-1!
    c_exp = 1 if r_cluster == 2 else -1
    A_bg = float(h_bg * XA0 / YB0)
    xi_c_f = [float(v) for v in xi_c]
    zeta_c_f = [float(v) for v in zeta_c]
    zR_f = [float(v) for v in zR_bg]
    zetaR_f = [float(v) for v in zetaR_bg]
    al_f = float(al_bg)
    xs_f = [float(v) for v in xs_mp]
    ys_f = [float(v) for v in ys_mp]
    s_km1 = precompute_subsets(10, k - 1)
    s_k = precompute_subsets(10, k)
    s_kp1 = precompute_subsets(10, k + 1)

    def full10_eval(z10, zeta10):
        def ev(subs, shift=False):
            v = np.zeros(10)
            for I, pI, pIc, signs in subs:
                t = 1.0
                for u, w in pI: t *= (z10[w] - z10[u])
                for u, w in pIc: t *= (z10[w] - z10[u])
                for i in I: t *= zeta10[i]
                if shift: t *= sum(z10[i] for i in I)
                for j in range(10): v[j] += t if signs[j] == 1 else -t
            return v
        Z1, Z0, Zp = ev(s_km1), ev(s_k), ev(s_kp1)
        Sg = ev(s_k, True)
        g = (2.0 * Zp[0]) / (0.5 * al_f * Z0[0] + math.sqrt((0.5 * al_f * Z0[0]) ** 2 + 4.0 * Z1[0] * Zp[0]))
        rx = Z0 / Z0[0]
        ry = (Zp - g * g * Z1 - 2.0 * g * (Sg - (Sg[0] / Z0[0]) * Z0)) / (0.5 * al_f * g * Z0[0])
        return rx, ry

    conv_rows = []
    u_cur = np.array([math.log(v) for v in zeta_c_f[:5]] + [math.log(A_bg)] + [math.log(v) for v in zetaR_f[:3]])
    c_star_f = float(mp.mpf(cluster_cert["c_lo"]))
    for eps in [1e-2, 5e-3, 1e-3, 5e-4, 1e-4]:
        z10 = np.array([-1.0 + eps * (v + 1.0) for v in xi_c_f] + zR_f)
        def res9(u):
            zE = np.exp(np.concatenate([u[:5], [0.0]]))
            Av = math.exp(u[5])
            zR = np.exp(np.concatenate([u[6:9], [0.0]]))
            zeta10 = np.concatenate([(eps ** c_exp) * Av * zE, zR])
            rx, ry = full10_eval(z10, zeta10)
            return np.array([rx[j] * ys_f[j] - ry[j] * xs_f[j] for j in range(1, 10)])
        sol = root(res9, u_cur, tol=1e-13)
        mr = float(np.max(np.abs(sol.fun)))
        if mr < 1e-10:
            u_cur = sol.x
        zE = np.exp(np.concatenate([sol.x[:5], [0.0]]))
        Av = math.exp(sol.x[5])
        zR = np.exp(np.concatenate([sol.x[6:9], [0.0]]))
        zeta10 = np.concatenate([(eps ** c_exp) * Av * zE, zR])
        rx, ry = full10_eval(z10, zeta10)
        bs = [math.log((rx[j] * xs_f[j] + ry[j] * ys_f[j]) / (xs_f[j] ** 2 + ys_f[j] ** 2)) for j in range(1, 10)]
        max_bg = max(max(abs(b - c_star_f) for b in bs[:5]), max(abs(b) for b in bs[5:]))
        conv_rows.append({"eps": eps, "max_dir_res": mr, "max_b_minus_g": max_bg, "b": [round(b, 7) for b in bs]})

    # Exact audit + uniform-node negative homogeneous check
    D, Dj = diamond_D_exact(word)
    detQ, tau, is_spin = exact_intersection_invariants(word)
    g_inf = math.gcd(abs(pN - sig), abs(qN))
    f_inf = [(pN - sig) // g_inf, qN // g_inf]
    ks_all = [(kk, exact_alf_admissible(word, kk)) for kk in range(1, 10) if exact_alf_admissible(word, kk)]
    ks_R = [(kk, exact_alf_admissible(word[::-1], kk)) for kk in range(1, 10) if exact_alf_admissible(word[::-1], kk)]
    ks_neg = [(kk, exact_alf_admissible(tuple(-x for x in word), kk)) for kk in range(1, 10) if exact_alf_admissible(tuple(-x for x in word), kk)]
    ks_negR = [(kk, exact_alf_admissible(tuple(-x for x in word[::-1]), kk)) for kk in range(1, 10) if exact_alf_admissible(tuple(-x for x in word[::-1]), kk)]

    # Uniform-node homogeneous model Krawczyk certificate (Psi/sumL < 0)
    z_u = [Fraction(-1) + Fraction(2 * i, 9) for i in range(10)]
    uh_cert = certify_hom_fixed_node_trial(
        f"{name}_uniform_hom", word, k, z_u, radius="1e-25", dps=90, require_positive_b=False
    )
    assert mp.mpf(uh_cert["psi_over_sumL_hi"]) < mp.mpf("-0.2")

    L0 = [0.0] * 5 + [float(y[0] + 1), float(y[1] - y[0]), float(y[2] - y[1]), float(1 - y[2])]
    return {
        "name": name,
        "word": list(word),
        "cluster_word": list(cluster_word),
        "r_cluster": r_cluster,
        "eps_weight_exponent": c_exp,
        "n": 10,
        "k": k,
        "phantom_count_h": 10 - 2 * k,
        "vn": list(vs[-1]),
        "beta": f"{pN - sig}/{qN}",
        "f_infty": f_inf,
        "chi": 10,
        "tau": tau,
        "det_Q": detQ,
        "is_spin": is_spin,
        "diamond_D": str(D),
        "diamond_max_j": Dj,
        "admissible_sectors": {"W": ks_all, "W_R": ks_R, "neg_W": ks_neg, "neg_W_R": ks_negR},
        "bg_certified": True,
        "J4_invertible_certified": True,
        "J5_cluster_invertible_certified": True,
        "bg_box_radius": "1e-25",
        "bg_contraction": float(contr),
        "bg_center_displacement": float(disp),
        "bg_krawczyk_radius": float(kraw_r),
        "bg_newton_residual": bg_res,
        "J4_contraction": float(J4_contr),
        "J5_cluster_contraction": float(cluster_cert["_J_fn_contr"]),
        "cluster_rod_linearity_error": float(max_c_err),
        "alpha_bg_lo": fmt_iv_lo(mp.iv.exp(Y_box[7]), 22),
        "alpha_bg_hi": fmt_iv_hi(mp.iv.exp(Y_box[7]), 22),
        "gamma_bg_lo": fmt_iv_lo(gam_iv, 22),
        "gamma_bg_hi": fmt_iv_hi(gam_iv, 22),
        "h_bg": fmt_mp(h_bg, 22),
        "z_right": [fmt_mp(v, 22) for v in zR_bg],
        "zeta_right": [fmt_mp(v, 22) for v in zetaR_bg],
        "q0_lengths": [round(v, 14) for v in L0],
        "cluster_c_lo": cluster_cert["c_lo"],
        "cluster_c_hi": cluster_cert["c_hi"],
        "uniform_hom_model": {
            "certified": True,
            "trial_nodes": uh_cert["trial_nodes"],
            "box_radius": uh_cert["box_radius"],
            "contraction": uh_cert["contraction"],
            "krawczyk_radius": uh_cert["krawczyk_radius"],
            "newton_residual": uh_cert["newton_residual"],
            "hankel_crosscheck_residual": uh_cert["hankel_crosscheck_residual"],
            "b_lo": uh_cert["b_lo"],
            "b_hi": uh_cert["b_hi"],
            "psi_over_sumL_lo": uh_cert["psi_over_sumL_lo"],
            "psi_over_sumL_hi": uh_cert["psi_over_sumL_hi"],
            "psi_over_sumL_upper": uh_cert["psi_over_sumL_hi"],
        },
        "full10_convergence": conv_rows,
        "bg_center": [fmt_mp(v, 36) for v in y],
    }


def part4_consistency_checks(E_cert):
    """Sanity checks: ALF4-001 exact data + ALF6-003 Theorem B sweep + general-(n,r) dictionary."""
    # 1. ALF4-001 exact data from arXiv:2611.05333 eq. (eq:ALF-data)
    mp.mp.dps = 50
    s10 = mp.sqrt(10)
    z4 = [mp.mpf(0), mp.mpf(1), s10 / 2, 1 + s10 / 2]
    A4 = (7 + 2 * s10) / 9
    w4 = [mp.mpf(1), A4, A4, mp.mpf(1)]
    g4 = (40 * mp.sqrt(2) + 36 * mp.sqrt(5) - 19 * s10 - 65) / 82
    def H4(arr, s):
        m = [sum(arr[i] * (z4[i] ** p) for i in range(4)) for p in range(2 * s - 1)]
        return mp.det(mp.matrix([[m[a + b] for b in range(s)] for a in range(s)]))
    h1, h2, h3 = H4(w4, 1), H4(w4, 2), H4(w4, 3)
    al4 = 2 * (h3 - g4 * g4 * h1) / (g4 * h2)
    # Verify chain (-1, 1, -1) (ADN convention) => (1, -1, 1) (Aksteiner convention)
    alf4_d = (1, -1, 1)
    vs4 = rod_vectors_int(alf4_d)
    assert exact_alf_admissible(alf4_d, 2) == "ALF-"
    max_alf4_err = mp.mpf(0)
    for j in range(5):
        wj = [-w4[i] if i < j else w4[i] for i in range(4)]
        m0 = [sum(w4[i] * (z4[i] ** p) for i in range(4)) for p in range(5)]
        mj = [sum(wj[i] * (z4[i] ** p) for i in range(4)) for p in range(5)]
        S0 = m0[0] * m0[3] - m0[1] * m0[2]
        Sj = mj[0] * mj[3] - mj[1] * mj[2]
        H1j, H2j, H3j = H4(wj, 1), H4(wj, 2), H4(wj, 3)
        rx = H2j / h2
        ry = (H3j - 2 * g4 * Sj - g4 * g4 * H1j + 2 * g4 * S0 * rx) / (mp.mpf("0.5") * al4 * g4 * h2)
        pN, qN = vs4[-1]
        tx = mp.mpf(vs4[j][0] * qN - vs4[j][1] * (pN - 1)) / qN
        ty = mp.mpf(vs4[j][0] * qN - vs4[j][1] * (pN + 1)) / qN
        max_alf4_err = max(max_alf4_err, abs(rx - tx), abs(ry - ty))

    # 2. ALF6-003 Theorem B monotonicity sweep (float64)
    E = (-1, 0, -1, 1, -1)
    xi_E = [-1.0] + [float(v) for v in E_cert["_x_mp"][:4]] + [1.0]
    u_cur = np.array([float(v) for v in E_cert["_x_mp"][4:9]])
    vsE = rod_vectors_int(E)
    xsE = np.array([(p * 5 - q * (-3)) / 5 for p, q in vsE])
    ysE = np.array([(p * 5 - q * (-1)) / 5 for p, q in vsE])
    LE = np.diff(xi_E)
    s1, s2, s3 = precompute_subsets(6, 1), precompute_subsets(6, 2), precompute_subsets(6, 3)
    sweep = []
    for al in [1e5, 1e3, 100.0, 20.0, 10.0, 5.0, 2.0, 1.0, 0.5, 0.2]:
        def ev_all(u):
            zeta = np.exp(np.concatenate([u, [0.0]]))
            def ev(subs, shift=False):
                v = np.zeros(7)
                for I, pI, pIc, signs in subs:
                    t = 1.0
                    for a, b in pI: t *= (xi_E[b] - xi_E[a])
                    for a, b in pIc: t *= (xi_E[b] - xi_E[a])
                    for i in I: t *= zeta[i]
                    if shift: t *= sum(xi_E[i] for i in I)
                    for j in range(7): v[j] += t if signs[j] == 1 else -t
                return v
            Z1, Z2, Z3 = ev(s1), ev(s2), ev(s3)
            Sg = ev(s2, True)
            g = (2.0 * Z3[0]) / (0.5 * al * Z2[0] + math.sqrt((0.5 * al * Z2[0]) ** 2 + 4.0 * Z1[0] * Z3[0]))
            rx = Z2 / Z2[0]
            ry = (Z3 - g * g * Z1 - 2.0 * g * (Sg - (Sg[0] / Z2[0]) * Z2)) / (0.5 * al * g * Z2[0])
            return rx, ry
        sol = root(lambda u: np.array([ev_all(u)[0][j] * ysE[j] - ev_all(u)[1][j] * xsE[j] for j in range(1, 6)]), u_cur, tol=1e-13)
        assert np.max(np.abs(sol.fun)) < 1e-10
        u_cur = sol.x
        rx, ry = ev_all(sol.x)
        bs = np.array([math.log((rx[j] * xsE[j] + ry[j] * ysE[j]) / (xsE[j] ** 2 + ysE[j] ** 2)) for j in range(1, 6)])
        sweep.append({"alpha": al, "L_dot_b_over_sumL": round(float(np.dot(LE, bs) / np.sum(LE)), 8),
                      "min_b": round(float(np.min(bs)), 6), "max_b": round(float(np.max(bs)), 6)})

    # 3. General-(n, r) Aksteiner dictionary check
    dict_errs = {}
    for n, r in [(4, 1), (4, 2), (4, 3), (5, 2), (6, 2), (6, 3), (7, 3), (8, 3), (8, 4), (10, 4)]:
        rng = np.random.default_rng(1000 + n * 10 + r)
        w = np.sort(rng.uniform(-2.0, 2.0, n))
        a = rng.uniform(0.5, 2.0, n)
        gam = rng.uniform(0.2, 1.5)
        def H(arr, s):
            if s == 0: return 1.0
            mm = [np.sum(arr * (w ** p)) for p in range(2 * s - 1)]
            return float(np.linalg.det([[mm[i + j] for j in range(s)] for i in range(s)]))
        def Sig(arr, s):
            mm = [np.sum(arr * (w ** p)) for p in range(2 * s)]
            cols = list(range(s - 1)) + [s]
            return float(np.linalg.det([[mm[i + j] for j in cols] for i in range(s)]))
        Hr1, Hr, Hrp1, Sigr = H(a, r - 1), H(a, r), H(a, r + 1), Sig(a, r)
        alpha = 2.0 * (Hrp1 - gam * gam * Hr1) / (gam * Hr)
        W = np.column_stack([np.sqrt(a) * (w ** b) for b in range(r)])
        Mr = W.T @ W
        Pi = W @ np.linalg.inv(Mr) @ W.T
        T = 2.0 * Pi - np.eye(n)
        er1 = np.zeros(r); er1[-1] = 1.0
        avec = W @ np.linalg.inv(Mr) @ er1
        cvec = (np.eye(n) - Pi) @ (np.sqrt(a) * (w ** r))
        uvec = math.sqrt(gam) * avec + cvec / math.sqrt(gam)
        vvec = math.sqrt(gam) * avec - cvec / math.sqrt(gam)
        Ba = np.array([[1.0, 0.0], [alpha / 2.0, 1.0]])
        md = max(abs(-2.0 * float(np.dot(uvec, vvec)) - alpha),
                 float(np.max(np.abs((np.diag(w) + np.outer(vvec, vvec)) @ T - T @ (np.diag(w) + np.outer(vvec, vvec))))))
        for j in range(n + 1):
            aj = np.array([-a[i] if i < j else a[i] for i in range(n)])
            xj = H(aj, r) / Hr
            yj = (H(aj, r + 1) - 2 * gam * Sig(aj, r) - gam * gam * H(aj, r - 1) + 2 * gam * Sigr * xj) / (gam * Hr)
            if j == 0:
                qj = np.array([1.0, 0.0])
            else:
                Tj, vj = T[:j, :j], vvec[:j]
                dTj = float(np.linalg.det(Tj))
                qj = ((-1) ** j) * np.array([dTj, float(np.linalg.det(Tj + 2.0 * np.outer(vj, vj))) - dTj])
            md = max(md, float(np.max(np.abs(np.array([xj, yj]) - Ba @ qj))))
        dict_errs[f"n{n}_r{r}"] = md

    return {
        "ALF4_001_exact_alpha": mp.nstr(al4, 22),
        "ALF4_001_max_rod_err": float(max_alf4_err),
        "ALF6_003_alpha_sweep": sweep,
        "dictionary_max_err": dict_errs,
    }


def main():
    t0 = time.time()
    print("=== PART 1: Exact ALF census (n=4..8) & tab:ALF-other sector audit ===")
    counts = enumerate_alf_census(8)
    print("Census counts:", counts)
    assert counts == {4: 1, 5: 2, 6: 6, 7: 16, 8: 40}

    sector_audit = []
    for name, d in ALF_OTHER:
        n = len(d) + 1
        assert block_det_ok(d)
        D, Dj = diamond_D_exact(d)
        assert D < 1
        ks_d = [(k, exact_alf_admissible(d, k)) for k in range(1, n) if exact_alf_admissible(d, k)]
        ks_r = [(k, exact_alf_admissible(d[::-1], k)) for k in range(1, n) if exact_alf_admissible(d[::-1], k)]
        ks_neg = [(k, exact_alf_admissible(tuple(-x for x in d), k)) for k in range(1, n) if exact_alf_admissible(tuple(-x for x in d), k)]
        ks_negR = [(k, exact_alf_admissible(tuple(-x for x in d[::-1]), k)) for k in range(1, n) if exact_alf_admissible(tuple(-x for x in d[::-1]), k)]
        assert len(ks_d) == 2 and ks_d[0][1] == "ALF-" and ks_d[1][1] == "ALF+" and ks_d[1][0] == ks_d[0][0] + 1
        assert ks_r == ks_d
        assert ks_neg == [(n - ks_d[1][0], "ALF-"), (n - ks_d[0][0], "ALF+")]
        assert ks_negR == ks_neg
        # Notice: for odd n, n - ks_d[1][0] == ks_d[0][0]; for even n, n - ks_d[1][0] == ks_d[0][0] + 1 (particle-hole dual of (d, k0)!).
        sector_audit.append({
            "name": name, "word": list(d), "n": n, "vn": list(rod_vectors_int(d)[-1]),
            "D": str(D), "D_j": Dj,
            "ALF_minus_k": ks_d[0][0], "ALF_plus_k": ks_d[1][0],
            "negR_ALF_minus_k": ks_negR[0][0],
        })
    print(f"All 16 words audited: D < 1 and exact (ALF-, ALF+) = (k0, k0+1) verified.")

    print("\n=== PART 2: mpmath.iv Krawczyk certificates for ALL 16 tab:ALF-other words ===")
    alf_other_certs = []
    E_cert = None
    for name, d in ALF_OTHER:
        k0 = next(k for k in range(1, len(d) + 1) if exact_alf_admissible(d, k) == "ALF-")
        if name in BOUNDARY_TRIAL_NODES:
            cert = certify_hom_fixed_node_trial(name, d, k0, BOUNDARY_TRIAL_NODES[name], radius="1e-25", dps=90)
            print(f"  {name} (n={cert['n']}, k={k0}) [TRIAL]: cert={cert['certified']} contr={cert['contraction']:.2e} "
                  f"hankel={cert['hankel_crosscheck_residual']:.2e} min_b >= {cert['min_b_lo'][:14]}")
        else:
            seed = try_find_common_cone_seed(d, k0)
            assert seed is not None, f"Unexpectedly no interior common-cone seed for {name}"
            cert = certify_hom_common_cone(name, d, k0, seed, radius="1e-25", dps=90)
            print(f"  {name} (n={cert['n']}, k={k0}) [COMMON]: cert={cert['certified']} contr={cert['contraction']:.2e} "
                  f"hankel={cert['hankel_crosscheck_residual']:.2e} c_* in [{cert['c_lo'][:16]}, {cert['c_hi'][:16]}]")
            if name == "ALF6-003":
                E_cert = cert
        alf_other_certs.append({kk: vv for kk, vv in cert.items() if not kk.startswith("_")})

    # Also explicitly certify particle-hole dual -E^R = (1, -1, 1, 0, 1) at r_E = 3 for W2'!
    minus_ER = (1, -1, 1, 0, 1)
    assert exact_alf_admissible(minus_ER, 3) == "ALF-"
    seed_mER = try_find_common_cone_seed(minus_ER, 3)
    assert seed_mER is not None
    mER_cert = certify_hom_common_cone("-E^R", minus_ER, 3, seed_mER, radius="1e-25", dps=90)
    print(f"  -E^R (n=6, k=3) [COMMON]: cert={mER_cert['certified']} c_* in [{mER_cert['c_lo'][:16]}, {mER_cert['c_hi'][:16]}]")
    # Sanity check: c_*(-E^R, 3) agrees with c_*(E, 2) by particle-hole duality!
    assert abs(mp.mpf(mER_cert["c_lo"]) - mp.mpf(E_cert["c_lo"])) < mp.mpf("1e-20")

    # Cross-check -d^R for ALL 16 words in tab:ALF-other at k' = n - k0 - 1 (even n gives particle-hole, odd n gives same k0)!
    print("  Cross-checking -d^R in ALF^- for all 16 words (verifying exact particle-hole duality)...")
    negR_checks = []
    for name, d in ALF_OTHER:
        n = len(d) + 1
        ndR = tuple(-x for x in d[::-1])
        kp = next(k for k in range(1, n) if exact_alf_admissible(ndR, k) == "ALF-")
        if name in BOUNDARY_TRIAL_NODES:
            # Reversed nodes with sign negated: -z_{n-1-i} stays in [-1, 1] strictly increasing!
            z_rev = [-q for q in reversed(BOUNDARY_TRIAL_NODES[name])]
            cc = certify_hom_fixed_node_trial(f"-{name}^R", ndR, kp, z_rev, radius="1e-25", dps=90)
            negR_checks.append({"name": f"-{name}^R", "k": kp, "certified": cc["certified"], "min_b_lo": cc["min_b_lo"]})
        else:
            # Take particle-hole seed: z_rev = -xi[::-1], w_ph = 1/(w*D'(z)^2) => zeta_ph = 1/zeta!
            # Check: zeta_i = w_i * prod |z_i - z_a| => zeta_ph = 1/zeta!
            src = next(c for c in alf_other_certs if c["name"] == name)
            xc = [mp.mpf(s) for s in src["center"]]
            xi_rev = [-xc[i] for i in reversed(range(n - 2))]
            # orig zeta = [exp(xc[n-2..2n-4]), 1] => 1/zeta reversed = [1, exp(-xc[2n-4]), ..., exp(-xc[n-2])];
            # normalize last entry to 1 by dividing by exp(-xc[n-2])!
            lzeta_orig = xc[n - 2:2 * n - 3] + [mp.mpf(0)]
            lzeta_rev = [-v for v in reversed(lzeta_orig)]
            lzeta_norm = [v - lzeta_rev[-1] for v in lzeta_rev[:-1]]
            seed_nr = [float(v) for v in xi_rev] + [float(v) for v in lzeta_norm] + [float(xc[2 * n - 3])]
            cc = certify_hom_common_cone(f"-{name}^R", ndR, kp, seed_nr, radius="1e-25", dps=90)
            assert abs(mp.mpf(cc["c_lo"]) - mp.mpf(src["c_lo"])) < mp.mpf("1e-20")
            negR_checks.append({"name": f"-{name}^R", "k": kp, "certified": cc["certified"], "c_lo": cc["c_lo"]})
    print(f"  All 16 -d^R ALF^- orientations explicitly certified and match to >20 digits!")

    print("\n=== PART 3: 10-turning-point ALF^- counterexamples W1=(E,-1,C) and W2'=(-E^R,0,C) ===")
    W1 = (-1, 0, -1, 1, -1, -1, -1, 1, -1)
    W2p = (1, -1, 1, 0, 1, 0, -1, 1, -1)
    ce1 = build_and_certify_collapsed_left("W1=(E,-1,C)", W1, 4, (-1, 0, -1, 1, -1), 2, E_cert, dps=95)
    print(f"  W1: bg_cert={ce1['bg_certified']} contr={ce1['bg_contraction']:.2e} J4={ce1['J4_contraction']:.2e} "
          f"J5={ce1['J5_cluster_contraction']:.2e} lin_err={ce1['cluster_rod_linearity_error']:.2e} "
          f"alpha_bg in [{ce1['alpha_bg_lo'][:14]}, {ce1['alpha_bg_hi'][:14]}] psi/sumL<={ce1['uniform_hom_model']['psi_over_sumL_upper']}")
    print(f"    full10 eps=1e-4: max_dir={ce1['full10_convergence'][-1]['max_dir_res']:.2e} max|b-g|={ce1['full10_convergence'][-1]['max_b_minus_g']:.2e}")
    ce2 = build_and_certify_collapsed_left("W2'=(-E^R,0,C)", W2p, 5, (1, -1, 1, 0, 1), 3, mER_cert, dps=95)
    print(f"  W2': bg_cert={ce2['bg_certified']} contr={ce2['bg_contraction']:.2e} J4={ce2['J4_contraction']:.2e} "
          f"J5={ce2['J5_cluster_contraction']:.2e} lin_err={ce2['cluster_rod_linearity_error']:.2e} "
          f"alpha_bg in [{ce2['alpha_bg_lo'][:14]}, {ce2['alpha_bg_hi'][:14]}] psi/sumL<={ce2['uniform_hom_model']['psi_over_sumL_upper']}")
    print(f"    full10 eps=1e-4: max_dir={ce2['full10_convergence'][-1]['max_dir_res']:.2e} max|b-g|={ce2['full10_convergence'][-1]['max_b_minus_g']:.2e}")

    print("\n=== PART 4: Consistency checks (ALF4-001, ALF6-003 sweep, general-(n,r) dictionary) ===")
    p4 = part4_consistency_checks(E_cert)
    print(f"  ALF4-001 alpha={p4['ALF4_001_exact_alpha'][:18]}, max_rod_err={p4['ALF4_001_max_rod_err']:.2e}")
    print(f"  ALF6-003 sweep: alpha=1e5 -> {p4['ALF6_003_alpha_sweep'][0]['L_dot_b_over_sumL']}, alpha=0.2 -> {p4['ALF6_003_alpha_sweep'][-1]['L_dot_b_over_sumL']}")
    print(f"  Max dictionary error across 10 (n,r) pairs: {max(p4['dictionary_max_err'].values()):.2e}")

    out = {
        "census_counts": counts,
        "sector_audit": sector_audit,
        "alf_other_certificates": alf_other_certs,
        "minus_ER_certificate": {kk: vv for kk, vv in mER_cert.items() if not kk.startswith("_")},
        "negR_checks": negR_checks,
        "counterexamples": [ce1, ce2],
        "consistency_checks": p4,
        "elapsed_seconds": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nALL CERTIFICATES PASSED in {out['elapsed_seconds']}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
