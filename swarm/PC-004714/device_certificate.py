#!/usr/bin/env python3
"""Exact 128-bit integer Taylor-model continuum certificate for 1D-0, 1D-A, 1D-B
and exact 128-bit integer-interval certification of Theorem 1 (Eq. 16) on 1D-B.

Uses ONLY the Python standard library (zero floating-point operations in any
certified inequality). Proves rigorously over the entire continuous domain
[omega_1, omega_2] x [-k*NA, +k*NA] (with no discrete sampling gaps and an
explicit globally continuous piecewise-linear common amplitude alpha(omega))
that the three passive dielectric multilayer spaceplates 1D-0, 1D-A, and 1D-B
satisfy every hypothesis of Theorem 1, and proves that at 1D-B's exact certified
continuum parameters Theorem 1 excludes all fractional bandwidths b >= 0.23
(1D Dirichlet) and b >= 0.235 (2D periodic box for W <= lam_2 / (2 + NA)).

Saves device_certificate.json in this folder.
"""
import json
import math
import time
from fractions import Fraction
from pathlib import Path

OUTPUT = Path(__file__).resolve().parent

BITS = 128
S = 1 << BITS
HALF_S = 1 << (BITS - 1)


def round_div_S(z):
    """Nearest integer q to z / S, returning (q, |z - q * S|)."""
    q = (z + HALF_S) >> BITS
    return q, abs(z - (q << BITS))


def ceil_div_S(z):
    assert z >= 0
    return (z + S - 1) >> BITS


def ceil_div(num, den):
    assert num >= 0 and den > 0
    return (num + den - 1) // den


# =============================================================================
# Exact scaled-integer interval arithmetic representing [lo / S, hi / S]
# =============================================================================
def iv_from_int(n):
    return (n * S, n * S)


def iv_from_frac(num, den):
    assert den > 0
    q, r = divmod(num * S, den)
    return (q, q if r == 0 else q + 1)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a):
    return (-a[1], -a[0])


def iv_mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p) >> BITS, -((-max(p)) >> BITS))


def iv_sqr(a):
    if a[0] >= 0:
        return ((a[0] * a[0]) >> BITS, -((-(a[1] * a[1])) >> BITS))
    if a[1] <= 0:
        return ((a[1] * a[1]) >> BITS, -((-(a[0] * a[0])) >> BITS))
    m = max(-a[0], a[1])
    return (0, -((-(m * m)) >> BITS))


def iv_div(a, b):
    assert b[0] > 0 or b[1] < 0, f"iv_div by interval containing 0: {b}"
    S2 = S * S
    if b[0] > 0:
        inv_lo = S2 // b[1]
        q, r = divmod(S2, b[0])
        inv_hi = q if r == 0 else q + 1
    else:
        inv_lo = S2 // b[1]
        inv_hi = -((-S2) // b[0])
    return iv_mul(a, (inv_lo, inv_hi))


def iv_sqrt(a):
    assert a[0] >= 0, f"iv_sqrt of negative interval: {a}"
    lo = math.isqrt(a[0] << BITS)
    hi_sq = a[1] << BITS
    hi = math.isqrt(hi_sq)
    if hi * hi < hi_sq:
        hi += 1
    return (lo, hi)


def enclose_pi():
    """Exact rational Machin enclosure pi = 16*atan(1/5) - 4*atan(1/239)."""
    def atan_inv(m, terms):
        s = Fraction(0)
        for k in range(terms):
            s += Fraction((-1) ** k, (2 * k + 1) * (m ** (2 * k + 1)))
        rem = Fraction(1, (2 * terms + 1) * (m ** (2 * terms + 1)))
        return (s, s + rem) if terms % 2 == 0 else (s - rem, s)

    a_lo, a_hi = atan_inv(5, 34)
    b_lo, b_hi = atan_inv(239, 12)
    pi_lo = 16 * a_lo - 4 * b_hi
    pi_hi = 16 * a_hi - 4 * b_lo
    lo = (pi_lo.numerator * S) // pi_lo.denominator
    q, r = divmod(pi_hi.numerator * S, pi_hi.denominator)
    hi = q if r == 0 else q + 1
    assert hi - lo <= 2
    return (lo, hi)


PI_IV = enclose_pi()
TWO_PI_IV = (2 * PI_IV[0], 2 * PI_IV[1])
# Machine-check degree-42 Taylor remainder bounds for cos/sin on |x| <= 8/5:
assert (8 ** 44) * S < (5 ** 44) * math.factorial(44)
assert (8 ** 45) * S < (5 ** 45) * math.factorial(45)


def iv_cos_sin_point(x_int):
    """Exact enclosure of (cos(x), sin(x)) at x = x_int / S."""
    n = (x_int + PI_IV[0] // 2) // PI_IV[0]
    if n >= 0:
        xr = (x_int - n * PI_IV[1], x_int - n * PI_IV[0])
    else:
        xr = (x_int - n * PI_IV[0], x_int - n * PI_IV[1])
    assert max(abs(xr[0]), abs(xr[1])) * 5 <= 8 * S, "Reduced argument exceeds 1.6"
    xr2 = iv_sqr(xr)
    c = iv_from_int(1)
    for k in range(21, 0, -1):
        c = iv_sub(iv_from_int(1), iv_div(iv_mul(xr2, c), iv_from_int((2 * k - 1) * (2 * k))))
    s = iv_from_int(1)
    for k in range(21, 0, -1):
        s = iv_sub(iv_from_int(1), iv_div(iv_mul(xr2, s), iv_from_int((2 * k) * (2 * k + 1))))
    s = iv_mul(xr, s)
    c = (c[0] - 1, c[1] + 1)
    s = (s[0] - 1, s[1] + 1)
    if n % 2 != 0:
        c = iv_neg(c)
        s = iv_neg(s)
    return (max(-S, c[0]), min(S, c[1])), (max(-S, s[0]), min(S, s[1]))


def iv_log_point(x_int):
    """Exact enclosure of ln(x_int / S) for 1 <= x <= 256 via 4 square roots."""
    assert x_int >= S
    y = (x_int, x_int)
    for _ in range(4):
        y = iv_sqrt(y)
    t = iv_div(iv_sub(y, iv_from_int(1)), iv_add(y, iv_from_int(1)))
    assert t[0] >= 0 and t[1] * 2 < S
    t2 = iv_sqr(t)
    K = 36
    total = iv_from_int(0)
    tp = t
    for k in range(K):
        total = iv_add(total, iv_div(tp, iv_from_int(2 * k + 1)))
        tp = iv_mul(tp, t2)
    tail = iv_div(tp, iv_mul(iv_from_int(2 * K + 1), iv_sub(iv_from_int(1), t2)))
    total = (total[0], total[1] + tail[1])
    return (32 * total[0], 32 * total[1])


def iv_log(x_iv):
    assert x_iv[0] > 0
    if x_iv[0] >= S:
        return (iv_log_point(x_iv[0])[0], iv_log_point(x_iv[1])[1])
    if x_iv[1] <= S:
        inv = iv_div(iv_from_int(1), x_iv)
        return iv_neg(iv_log((max(S, inv[0]), max(S, inv[1]))))
    lo_inv = iv_div(iv_from_int(1), (x_iv[0], x_iv[0]))
    lo_ln = iv_neg(iv_log_point(max(S, lo_inv[1])))[0]
    hi_ln = iv_log_point(x_iv[1])[1]
    return (lo_ln, hi_ln)


def iv_arcsin_point_small(x_int):
    """Exact enclosure of arcsin(x_int / S) for 0 <= x <= 1/2."""
    assert 0 <= x_int and x_int * 2 <= S
    x = (x_int, x_int)
    x2 = iv_sqr(x)
    K = 70
    ak = iv_from_int(1)
    xp = x
    total = iv_from_int(0)
    for k in range(K):
        total = iv_add(total, iv_div(iv_mul(ak, xp), iv_from_int(2 * k + 1)))
        ak = iv_div(iv_mul(ak, iv_from_int(2 * k + 1)), iv_from_int(2 * k + 2))
        xp = iv_mul(xp, x2)
    tail = iv_div(xp, iv_mul(iv_from_int(2 * K + 1), iv_sub(iv_from_int(1), x2)))
    return (total[0], total[1] + tail[1])


def iv_arcsin_point(x_int):
    """Exact enclosure of arcsin(x_int / S) for all 0 <= x < 1 via two exact
    half-angle reductions sin(theta/2) = sin(theta)/sqrt(2*(1+cos(theta)))."""
    assert 0 <= x_int < S
    if x_int * 2 <= S:
        return iv_arcsin_point_small(x_int)
    x = (x_int, x_int)
    for _ in range(2):
        c = iv_sqrt(iv_sub(iv_from_int(1), iv_sqr(x)))
        den = iv_sqrt(iv_mul(iv_from_int(2), iv_add(iv_from_int(1), c)))
        x = iv_div(x, den)
    return (4 * iv_arcsin_point_small(x[0])[0], 4 * iv_arcsin_point_small(x[1])[1])


def iv_arcsin(x_iv):
    assert 0 <= x_iv[0] and x_iv[1] < S
    return (iv_arcsin_point(x_iv[0])[0], iv_arcsin_point(x_iv[1])[1])


# =============================================================================
# 1st-order Taylor Models: T = (c, a, b, r) with exact invariant
#   |f(u, v) - (c + a*u + b*v) / S| <= r / S   for all (u, v) in [-1, 1]^2
# =============================================================================
def tm_const_iv(iv):
    c = (iv[0] + iv[1]) >> 1
    r = iv[1] - c
    assert c - r <= iv[0] and c + r >= iv[1]
    return (c, 0, 0, r)


def tm_const_int(n):
    return (n * S, 0, 0, 0)


def tm_const_frac(num, den):
    return tm_const_iv(iv_from_frac(num, den))


def tm_var_u_exact(lo, hi):
    assert hi >= lo and ((hi - lo) & 1) == 0
    c = (lo + hi) >> 1
    a = (hi - lo) >> 1
    assert c - a == lo and c + a == hi
    return (c, a, 0, 0)


def tm_var_v_exact(lo, hi):
    assert hi >= lo and ((hi - lo) & 1) == 0
    c = (lo + hi) >> 1
    b = (hi - lo) >> 1
    assert c - b == lo and c + b == hi
    return (c, 0, b, 0)


def tm_bounds(T):
    c, a, b, r = T
    rad = abs(a) + abs(b) + r
    return (c - rad, c + rad)


def tm_add(T1, T2):
    return (T1[0] + T2[0], T1[1] + T2[1], T1[2] + T2[2], T1[3] + T2[3])


def tm_sub(T1, T2):
    return (T1[0] - T2[0], T1[1] - T2[1], T1[2] - T2[2], T1[3] + T2[3])


def tm_neg(T):
    return (-T[0], -T[1], -T[2], T[3])


def tm_scale_int(T, m):
    return (m * T[0], m * T[1], m * T[2], abs(m) * T[3])


def tm_mul(T1, T2):
    c1, a1, b1, r1 = T1
    c2, a2, b2, r2 = T2
    c, ec = round_div_S(c1 * c2)
    a, ea = round_div_S(c1 * a2 + c2 * a1)
    b, eb = round_div_S(c1 * b2 + c2 * b1)
    quad = abs(a1 * a2) + abs(b1 * b2) + abs(a1 * b2 + a2 * b1)
    cross = r1 * (abs(c2) + abs(a2) + abs(b2)) + r2 * (abs(c1) + abs(a1) + abs(b1)) + r1 * r2
    r = ceil_div_S(ec + ea + eb + quad + cross)
    return (c, a, b, r)


def tm_sqr(T):
    c1, a1, b1, r1 = T
    c, ec = round_div_S(c1 * c1)
    a, ea = round_div_S(2 * c1 * a1)
    b, eb = round_div_S(2 * c1 * b1)
    ab = abs(a1) + abs(b1)
    quad = ab * ab
    cross = 2 * r1 * (abs(c1) + ab) + r1 * r1
    r = ceil_div_S(ec + ea + eb + quad + cross)
    return (c, a, b, r)


def tm_inv(T):
    """Exact 1/T via 1/(c/S + d) = S/c - (S/c^2)*d + (S*d^2)/(c^2*(c+d))."""
    c, a, b, r = T
    R = abs(a) + abs(b) + r
    ac = abs(c)
    assert ac > R, f"tm_inv: 0 in range (|c|={ac}, R={R})"
    S2 = S * S
    c_out = (S2 + (c >> 1)) // c if c > 0 else -((S2 + (ac >> 1)) // ac)
    ec_num = abs(S2 - c_out * c)
    c2 = c * c
    na = -S2 * a
    a_out = (na + (c2 >> 1)) // c2 if na >= 0 else -((-na + (c2 >> 1)) // c2)
    ea_num = abs(na - a_out * c2)
    nb = -S2 * b
    b_out = (nb + (c2 >> 1)) // c2 if nb >= 0 else -((-nb + (c2 >> 1)) // c2)
    eb_num = abs(nb - b_out * c2)
    err1 = ceil_div(ec_num, ac)
    err2 = ceil_div(ea_num + eb_num + S2 * r, c2)
    err3 = ceil_div(S2 * R * R, c2 * (ac - R))
    return (c_out, a_out, b_out, err1 + err2 + err3)


def tm_sqrt(T):
    """Exact sqrt(T) via 1st-order Taylor expansion with Lagrange remainder."""
    c, a, b, r = T
    R = abs(a) + abs(b) + r
    m = c - R
    assert m > 0, f"tm_sqrt: nonpositive lower bound m={m}"
    c_out = math.isqrt(c << BITS)
    assert c_out > 0
    two_c = 2 * c_out
    na = a << BITS
    a_out = (na + c_out) // two_c if na >= 0 else -((-na + c_out) // two_c)
    ea_num = abs(na - a_out * two_c)
    nb = b << BITS
    b_out = (nb + c_out) // two_c if nb >= 0 else -((-nb + c_out) // two_c)
    eb_num = abs(nb - b_out * two_c)
    m_sqrt = math.isqrt(m << BITS)
    assert m_sqrt > 0
    err_lin = ceil_div(ea_num + eb_num + (r << BITS), two_c)
    err_slope = ceil_div((abs(a) + abs(b)) << BITS, 2 * c_out * c_out)
    err_quad = ceil_div((R * R) << BITS, 8 * m * m_sqrt)
    return (c_out, a_out, b_out, 1 + err_lin + err_slope + err_quad)


def tm_cos_sin(T):
    """Exact (cos(T), sin(T)) via Taylor expansion at center with |f''| <= 1."""
    c, a, b, r = T
    R = abs(a) + abs(b) + r
    c_iv, s_iv = iv_cos_sin_point(c)
    c0 = (c_iv[0] + c_iv[1]) >> 1
    ec0 = c_iv[1] - c0
    s0 = (s_iv[0] + s_iv[1]) >> 1
    es0 = s_iv[1] - s0

    ac, eac = round_div_S(-s0 * a)
    bc, ebc = round_div_S(-s0 * b)
    quad_num = (R * R + 1) >> 1
    rc_extra = ceil_div_S(eac + ebc + es0 * (abs(a) + abs(b)) + (abs(s0) + es0) * r + quad_num)
    T_cos = (c0, ac, bc, ec0 + rc_extra)

    as_, eas = round_div_S(c0 * a)
    bs_, ebs = round_div_S(c0 * b)
    rs_extra = ceil_div_S(eas + ebs + ec0 * (abs(a) + abs(b)) + (abs(c0) + ec0) * r + quad_num)
    T_sin = (s0, as_, bs_, es0 + rs_extra)
    return T_cos, T_sin


def mat2_mul_tm(A, B):
    return (
        (tm_add(tm_mul(A[0][0], B[0][0]), tm_mul(A[0][1], B[1][0])),
         tm_add(tm_mul(A[0][0], B[0][1]), tm_mul(A[0][1], B[1][1]))),
        (tm_add(tm_mul(A[1][0], B[0][0]), tm_mul(A[1][1], B[1][0])),
         tm_add(tm_mul(A[1][0], B[0][1]), tm_mul(A[1][1], B[1][1]))),
    )


def mat2_pow_cheb_tm(P, k):
    """Exact Chebyshev power P^k = U_{k-1}(x) P - U_{k-2}(x) I for det(P) = 1."""
    if k == 0:
        z, o = tm_const_int(0), tm_const_int(1)
        return ((o, z), (z, o))
    if k == 1:
        return P
    two_x = tm_add(P[0][0], P[1][1])
    u_prev = tm_const_int(0)
    u_curr = tm_const_int(1)
    for _ in range(1, k):
        u_next = tm_sub(tm_mul(two_x, u_curr), u_prev)
        u_prev, u_curr = u_curr, u_next
    return (
        (tm_sub(tm_mul(u_curr, P[0][0]), u_prev), tm_mul(u_curr, P[0][1])),
        (tm_mul(u_curr, P[1][0]), tm_sub(tm_mul(u_curr, P[1][1]), u_prev)),
    )


def tmm_1d_tm(k_end, k_mid, w_tm, sig_tm):
    """Taylor model of (t_re, t_im, |t|^2, cos(theta)) for 3-cavity Bragg stack.

    Layer stack: [H(LH)^k_end] [cav] [H(LH)^k_mid] [cav] [H(LH)^k_mid] [cav] [H(LH)^k_end]
    with eps_H = 4 (n_H = 2, d_H = 1/8), eps_L = 1 (n_L = 1, d_L = 1/4, d_c = 1/2).
    Because the Helmholtz equation in a 1D slab depends on transverse momentum p
    only through p^2 = w^2 * sigma (sigma = (p/w)^2 in [0, NA^2]), t_{RL}(p, w) =
    t_{LR}(p, w) = t(w, sigma) is an exact even function of p.
    """
    cos_t = tm_sqrt(tm_sub(tm_const_int(1), sig_tm))
    kz0 = tm_mul(w_tm, cos_t)
    kzH = tm_mul(w_tm, tm_sqrt(tm_sub(tm_const_int(4), sig_tm)))

    dH_tm = tm_const_frac(1, 8)
    dL_tm = tm_const_frac(1, 4)
    dc_tm = tm_const_frac(1, 2)

    def layer_mat(kz, d_tm):
        c, s = tm_cos_sin(tm_mul(kz, d_tm))
        inv_kz = tm_inv(kz)
        return ((c, tm_mul(s, inv_kz)), (tm_neg(tm_mul(kz, s)), c))

    MH = layer_mat(kzH, dH_tm)
    ML = layer_mat(kz0, dL_tm)
    Mcav = layer_mat(kz0, dc_tm)
    P = mat2_mul_tm(ML, MH)

    M_end = mat2_mul_tm(MH, mat2_pow_cheb_tm(P, k_end))
    M_mid = mat2_mul_tm(MH, mat2_pow_cheb_tm(P, k_mid))

    M_left = mat2_mul_tm(mat2_mul_tm(M_end, Mcav), M_mid)
    M_right = mat2_mul_tm(mat2_mul_tm(M_mid, Mcav), M_end)
    M = mat2_mul_tm(mat2_mul_tm(M_left, Mcav), M_right)

    # Exact unimodular transmission formula: t = 2 / ((M00+M11) - i*(kz0*M01 - M10/kz0))
    D_re = tm_add(M[0][0], M[1][1])
    D_im = tm_neg(tm_sub(tm_mul(kz0, M[0][1]), tm_mul(M[1][0], tm_inv(kz0))))
    denom = tm_add(tm_sqr(D_re), tm_sqr(D_im))
    inv_denom = tm_inv(denom)
    pow_tm = tm_scale_int(inv_denom, 4)
    t_re = tm_scale_int(tm_mul(D_re, inv_denom), 2)
    t_im = tm_scale_int(tm_neg(tm_mul(D_im, inv_denom)), 2)
    return t_re, t_im, pow_tm, cos_t


def min_enclosing_circle_center(pts):
    """Heuristic small-set minimum enclosing circle center in 2D.
    Used solely to choose candidate rational nodes alpha_i; never trusted by the proof."""
    def in_circle(c, r2, p):
        return (p[0] - c[0]) ** 2 + (p[1] - c[1]) ** 2 <= r2 + 1e-18

    def circle2(a, b):
        cx, cy = 0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])
        return (cx, cy), (a[0] - cx) ** 2 + (a[1] - cy) ** 2

    def circle3(a, b, c):
        ax, ay = a
        bx, by = b
        cx, cy = c
        d = 2.0 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
        if abs(d) < 1e-24:
            return None
        ux = ((ax * ax + ay * ay) * (by - cy) + (bx * bx + by * by) * (cy - ay) + (cx * cx + cy * cy) * (ay - by)) / d
        uy = ((ax * ax + ay * ay) * (cx - bx) + (bx * bx + by * by) * (ax - cx) + (cx * cx + cy * cy) * (bx - ax)) / d
        return (ux, uy), (ax - ux) ** 2 + (ay - uy) ** 2

    c, r2 = pts[0], 0.0
    for i in range(1, len(pts)):
        p = pts[i]
        if not in_circle(c, r2, p):
            c, r2 = p, 0.0
            for j in range(i):
                q = pts[j]
                if not in_circle(c, r2, q):
                    c, r2 = circle2(p, q)
                    for k in range(j):
                        r = pts[k]
                        if not in_circle(c, r2, r):
                            c3 = circle3(p, q, r)
                            if c3 is not None:
                                c, r2 = c3
    return c


def certify_1d_device(name, k_end, k_mid, w_num, w_den, R_num, R_den,
                      NA_num, NA_den, b_num, b_den, nw, ns):
    t0 = time.time()
    # Exact total slab thickness in design units: 2*M_end + 2*M_mid + 3*cav
    L_frac = Fraction(3 * (k_end + k_mid) + 8, 4)
    L_over_lamc_frac = L_frac * Fraction(w_num, w_den)
    n_layers = 4 * (k_end + k_mid) + 7

    w_op = iv_mul(iv_from_frac(w_num, w_den), TWO_PI_IV)
    b_iv = iv_from_frac(b_num, b_den)
    half_b = (b_iv[0] >> 1, -((-b_iv[1]) >> 1))
    w1 = iv_mul(w_op, iv_sub(iv_from_int(1), half_b))
    w2 = iv_mul(w_op, iv_add(iv_from_int(1), half_b))
    # Outward-round domain endpoints to even scaled integers so every sub-box has exact r=0
    W_LO = w1[0] & ~1
    W_HI = (w2[1] + 1) & ~1
    assert W_LO <= w1[0] and W_HI >= w2[1]

    NA_iv = iv_from_frac(NA_num, NA_den)
    SIG_HI = (iv_sqr(NA_iv)[1] + 1) & ~1
    assert SIG_HI >= iv_sqr(NA_iv)[1]
    RL_frac = Fraction(R_num, R_den) * L_frac
    RL_tm = tm_const_frac(RL_frac.numerator, RL_frac.denominator)

    W_nodes = [W_LO] + [((W_LO + ((W_HI - W_LO) * i) // nw) & ~1) for i in range(1, nw)] + [W_HI]
    S_nodes = [0] + [(((SIG_HI * j) // ns) & ~1) for j in range(1, ns)] + [SIG_HI]
    for i in range(nw):
        assert W_nodes[i + 1] > W_nodes[i] and ((W_nodes[i + 1] - W_nodes[i]) & 1) == 0
    for j in range(ns):
        assert S_nodes[j + 1] > S_nodes[j] and ((S_nodes[j + 1] - S_nodes[j]) & 1) == 0

    # Construct explicit globally continuous piecewise-linear alpha(w) with even scaled-integer nodes
    alpha_nodes = []
    for wi in W_nodes:
        w_pt = tm_var_u_exact(wi, wi)
        pts = []
        for j in range(ns + 1):
            s_pt = tm_var_v_exact(S_nodes[j], S_nodes[j])
            t_re, t_im, _, cos_t = tmm_1d_tm(k_end, k_mid, w_pt, s_pt)
            phase = tm_mul(RL_tm, tm_mul(w_pt, cos_t))
            cu, su = tm_cos_sin(phase)
            g_re = tm_add(tm_mul(t_re, cu), tm_mul(t_im, su))
            g_im = tm_sub(tm_mul(t_im, cu), tm_mul(t_re, su))
            pts.append((g_re[0] / S, g_im[0] / S))
        cx, cy = min_enclosing_circle_center(pts)
        ar = (int(round(cx * 10**12)) * S // 10**12) & ~1
        ai = (int(round(cy * 10**12)) * S // 10**12) & ~1
        alpha_nodes.append((ar, ai))

    min_pow_lo = 2 * S
    max_err_hi = 0
    max_rem_g = 0

    for i in range(nw):
        w_tm = tm_var_u_exact(W_nodes[i], W_nodes[i + 1])
        ar0, ai0 = alpha_nodes[i]
        ar1, ai1 = alpha_nodes[i + 1]
        alpha_re_tm = ((ar0 + ar1) >> 1, (ar1 - ar0) >> 1, 0, 0)
        alpha_im_tm = ((ai0 + ai1) >> 1, (ai1 - ai0) >> 1, 0, 0)
        assert alpha_re_tm[0] - alpha_re_tm[1] == ar0 and alpha_re_tm[0] + alpha_re_tm[1] == ar1
        assert alpha_im_tm[0] - alpha_im_tm[1] == ai0 and alpha_im_tm[0] + alpha_im_tm[1] == ai1

        for j in range(ns):
            sig_tm = tm_var_v_exact(S_nodes[j], S_nodes[j + 1])
            t_re, t_im, pow_tm, cos_t = tmm_1d_tm(k_end, k_mid, w_tm, sig_tm)
            pow_lo, _ = tm_bounds(pow_tm)
            if pow_lo < min_pow_lo:
                min_pow_lo = pow_lo

            phase = tm_mul(RL_tm, tm_mul(w_tm, cos_t))
            cu, su = tm_cos_sin(phase)
            g_re = tm_add(tm_mul(t_re, cu), tm_mul(t_im, su))
            g_im = tm_sub(tm_mul(t_im, cu), tm_mul(t_re, su))
            max_rem_g = max(max_rem_g, g_re[3], g_im[3])

            dr = tm_sub(g_re, alpha_re_tm)
            di = tm_sub(g_im, alpha_im_tm)
            err2_lo, err2_hi = tm_bounds(tm_add(tm_sqr(dr), tm_sqr(di)))
            err_hi = iv_sqrt((max(0, err2_lo), max(0, err2_hi)))[1]
            if err_hi > max_err_hi:
                max_err_hi = err_hi

    assert min_pow_lo > 0
    assert 4 * ((max_err_hi * max_err_hi + S - 1) >> BITS) < min_pow_lo

    eta_m = (min_pow_lo * 1000000) // S
    eps_m = (max_err_hi * 1000000 + S - 1) // S
    assert eta_m * S <= min_pow_lo * 1000000
    assert eps_m * S >= max_err_hi * 1000000
    assert 4 * eps_m * eps_m < eta_m * 1000000

    dt = time.time() - t0
    print(f"  {name} ({n_layers} layers, {nw}x{ns} boxes, {dt:.2f}s): "
          f"CERTIFIED CONTINUUM eta >= {eta_m/1e6:.6f}, eps <= {eps_m/1e6:.6f} "
          f"(< sqrt(eta)/2 = {math.sqrt(eta_m/1e6)/2:.5f}), max_rem={max_rem_g/S:.2e}")
    return {
        "name": name,
        "n_layers": n_layers,
        "k_end": k_end,
        "k_mid": k_mid,
        "L_over_lamc_exact": f"{L_over_lamc_frac.numerator}/{L_over_lamc_frac.denominator}",
        "L_over_lamc": float(L_over_lamc_frac),
        "R": float(Fraction(R_num, R_den)),
        "NA": float(Fraction(NA_num, NA_den)),
        "b_achieved": float(Fraction(b_num, b_den)),
        "boxes": [nw, ns],
        "eta_cert_num": eta_m,
        "eta_cert_den": 1000000,
        "eta_cert": eta_m / 1e6,
        "eps_cert_num": eps_m,
        "eps_cert_den": 1000000,
        "eps_cert": eps_m / 1e6,
        "max_tm_remainder": max_rem_g / S,
    }


def certify_theorem1(L_over_lamc_num, L_over_lamc_den, R_num, R_den,
                     NA_num, NA_den, eta_num, eta_den, eps_num, eps_den,
                     b_test_num, b_test_den, qa_num, qa_den, use_1d_dirichlet=True):
    """Exact 128-bit integer-interval evaluation of LHS - RHS in Theorem 1 Eq. (16)
    at qa = (qa_num / qa_den) * qb, b = b_test_num / b_test_den."""
    L_lam = iv_from_frac(L_over_lamc_num, L_over_lamc_den)
    L = iv_mul(TWO_PI_IV, L_lam)
    R = iv_from_frac(R_num, R_den)
    NA = iv_from_frac(NA_num, NA_den)
    eta = iv_from_frac(eta_num, eta_den)
    eps = iv_from_frac(eps_num, eps_den)
    b = iv_from_frac(b_test_num, b_test_den)
    half_b = iv_from_frac(b_test_num, 2 * b_test_den)

    k1 = iv_sub(iv_from_int(1), half_b)
    k2 = iv_add(iv_from_int(1), half_b)
    qb = iv_mul(k1, NA)
    qa = iv_mul(iv_from_frac(qa_num, qa_den), qb)
    dq = iv_sub(qb, qa)
    assert dq[0] > 0

    sqrt_eta = iv_sqrt(eta)
    denom_phi = iv_sub(sqrt_eta, eps)
    assert denom_phi[0] > 0
    ratio_phi = iv_div(eps, denom_phi)
    assert ratio_phi[1] * 2 < S
    delta_phi = iv_arcsin(ratio_phi)

    def int_sqrt_k2_minus_q2(q):
        q2 = iv_sqr(q)
        s2 = iv_sqrt(iv_sub(iv_sqr(k2), q2))
        s1 = iv_sqrt(iv_sub(iv_sqr(k1), q2))
        if q[1] == 0:
            return b
        lg = iv_log(iv_div(iv_add(k2, s2), iv_add(k1, s1)))
        return iv_mul(iv_from_frac(1, 2), iv_sub(iv_sub(iv_mul(k2, s2), iv_mul(k1, s1)), iv_mul(q2, lg)))

    diff_int = iv_sub(int_sqrt_k2_minus_q2(qa), int_sqrt_k2_minus_q2(qb))
    lhs = iv_sub(
        iv_mul(iv_mul(iv_from_int(2), iv_mul(R, L)), diff_int),
        iv_mul(iv_from_int(4), iv_mul(delta_phi, b))
    )

    def antideriv_sqrt_iv(h, q):
        if q[1] == 0:
            return iv_from_int(0)
        h2 = iv_sqr(h)
        sq = iv_sqrt(iv_sub(h2, iv_sqr(q)))
        ang = iv_arcsin(iv_div(q, h))
        return iv_mul(iv_from_frac(1, 2), iv_add(iv_mul(q, sq), iv_mul(h2, ang)))

    h2 = iv_mul(iv_from_int(2), k2)
    h1 = k1
    i2 = iv_sub(antideriv_sqrt_iv(h2, qb), antideriv_sqrt_iv(h2, qa))
    i1 = iv_sub(antideriv_sqrt_iv(h1, qb), antideriv_sqrt_iv(h1, qa))

    if use_1d_dirichlet:
        rhs_phase = iv_add(
            iv_mul(iv_from_int(2), iv_mul(L, iv_sub(i2, i1))),
            iv_mul(iv_from_int(6), iv_mul(PI_IV, dq))
        )
    else:
        pi_over_L = iv_div(PI_IV, L)
        h1_eff2 = iv_sub(iv_sqr(h1), iv_sqr(pi_over_L))
        assert h1_eff2[0] > iv_sqr(qb)[1]
        rhs_phase = iv_add(
            iv_mul(iv_from_int(2), iv_mul(L, iv_sub(i2, i1))),
            iv_mul(iv_from_int(8), iv_mul(PI_IV, dq))
        )

    sqrt_1_eta = iv_sqrt(iv_sub(iv_from_int(1), eta))
    log_bdry = iv_log(iv_div(iv_mul(k2, iv_add(k1, qb)), iv_mul(k1, iv_add(k2, qb))))
    bdry = iv_mul(iv_from_int(2), iv_mul(sqrt_1_eta, iv_mul(dq, log_bdry)))

    rhs = iv_add(rhs_phase, bdry)
    margin = iv_sub(lhs, rhs)
    label = "1D Dirichlet" if use_1d_dirichlet else "2D periodic box"
    print(f"  Theorem 1 ({label}, qa={qa_num}/{qa_den} qb) at b={b_test_num}/{b_test_den} ({b_test_num/b_test_den:.4f}): "
          f"LHS-RHS in [{margin[0]/S:+.6e}, {margin[1]/S:+.6e}] -> VIOLATED={margin[0] > 0}")
    return {
        "mode": "1d_dirichlet" if use_1d_dirichlet else "2d_periodic_box",
        "b_test_exact": f"{b_test_num}/{b_test_den}",
        "b_test": b_test_num / b_test_den,
        "qa_over_qb_exact": f"{qa_num}/{qa_den}",
        "lhs_minus_rhs_lo": margin[0] / S,
        "lhs_minus_rhs_hi": margin[1] / S,
        "violated": bool(margin[0] > 0),
    }


def certify_thick_16c(R_num, R_den, NA_num, NA_den, b_num, b_den):
    """Exact 128-bit integer-interval evaluation of Eq. (16c) (n_max = 2, n_min = 1)."""
    R = iv_from_frac(R_num, R_den)
    NA = iv_from_frac(NA_num, NA_den)
    half_b = iv_from_frac(b_num, 2 * b_den)
    xm = iv_sub(iv_from_int(1), half_b)
    xp = iv_add(iv_from_int(1), half_b)
    qb = iv_mul(NA, xm)
    qb2 = iv_sqr(qb)
    num = iv_add(xp, iv_sqrt(iv_sub(iv_sqr(xp), qb2)))
    den = iv_mul(xm, iv_add(iv_from_int(1), iv_sqrt(iv_sub(iv_from_int(1), iv_sqr(NA)))))
    lhs = iv_mul(iv_mul(R, qb), iv_log(iv_div(num, den)))
    rhs = iv_sub(
        iv_sqrt(iv_sub(iv_mul(iv_from_int(4), iv_sqr(xp)), qb2)),
        iv_mul(iv_sqrt(iv_sub(iv_from_int(1), iv_sqr(NA))), xm),
    )
    margin = iv_sub(lhs, rhs)
    print(f"  Eq. (16c) R={R_num}/{R_den}, NA={NA_num}/{NA_den}, b={b_num}/{b_den}: "
          f"LHS-RHS in [{margin[0]/S:+.6e}, {margin[1]/S:+.6e}] -> VIOLATED={margin[0] > 0}")
    return {
        "R": R_num / R_den,
        "NA": NA_num / NA_den,
        "b_test_exact": f"{b_num}/{b_den}",
        "b_test": b_num / b_den,
        "lhs_minus_rhs_lo": margin[0] / S,
        "lhs_minus_rhs_hi": margin[1] / S,
        "violated": bool(margin[0] > 0),
    }


def certify_thick_16b_W060(b_num, b_den):
    """Exact 128-bit integer-interval evaluation of Eq. (16b) at R=100, NA=0.5,
    W=0.60*lam_c (n_max=2, n_min=1), proving only m=0 and m=-1 enter the box."""
    R = iv_from_int(100)
    NA = iv_from_frac(1, 2)
    W_inv = iv_from_frac(5, 3)  # lam_c / W = 1 / 0.60 = 5/3
    half_b = iv_from_frac(b_num, 2 * b_den)
    xm = iv_sub(iv_from_int(1), half_b)
    xp = iv_add(iv_from_int(1), half_b)
    qb = iv_mul(NA, xm)
    qb2 = iv_sqr(qb)
    num = iv_add(xp, iv_sqrt(iv_sub(iv_sqr(xp), qb2)))
    den = iv_mul(xm, iv_add(iv_from_int(1), iv_sqrt(iv_sub(iv_from_int(1), iv_sqr(NA)))))
    lhs = iv_mul(iv_mul(R, qb), iv_log(iv_div(num, den)))
    h2 = iv_mul(iv_from_int(2), xp)
    # Machine-check that |qb + 5/3| > 2*xp and |qb - 10/3| > 2*xp (so only m=0, -1 contribute)
    # and |qb - 5/3| > xm (so m=-1 contributes 0 to the n_min=1 term).
    p_p1 = iv_add(qb, W_inv)
    p_m2 = iv_sub(iv_mul(iv_from_int(2), W_inv), qb)
    p_m1 = iv_sub(W_inv, qb)
    assert p_p1[0] > h2[1] and p_m2[0] > h2[1] and p_m1[0] > xm[1]
    rhs_m0 = iv_sub(
        iv_sqrt(iv_sub(iv_sqr(h2), qb2)),
        iv_mul(iv_sqrt(iv_sub(iv_from_int(1), iv_sqr(NA))), xm),
    )
    rhs_m1 = iv_sqrt(iv_sub(iv_sqr(h2), iv_sqr(p_m1)))
    margin = iv_sub(lhs, iv_add(rhs_m0, rhs_m1))
    print(f"  Eq. (16b) R=100, NA=1/2, W=0.60, b={b_num}/{b_den}: "
          f"LHS-RHS in [{margin[0]/S:+.6e}, {margin[1]/S:+.6e}] -> VIOLATED={margin[0] > 0}")
    return {
        "R": 100.0,
        "NA": 0.5,
        "W_over_lamc": 0.6,
        "b_test_exact": f"{b_num}/{b_den}",
        "b_test": b_num / b_den,
        "lhs_minus_rhs_lo": margin[0] / S,
        "lhs_minus_rhs_hi": margin[1] / S,
        "violated": bool(margin[0] > 0),
    }


def main():
    print("=== Exact 128-bit Integer Taylor-Model Continuum Certificates (Stdlib Only) ===")
    c0 = certify_1d_device("1D-0", 1, 3, 10083, 10000, 38, 10, 16, 100, 5, 1000, 24, 18)
    cA = certify_1d_device("1D-A", 4, 9, 1000125, 1000000, 103, 1, 2, 100, 9, 100000, 36, 24)
    cB = certify_1d_device("1D-B", 7, 15, 1000002, 1000000, 4185, 1, 26, 10000, 14, 10000000, 64, 40)

    print("\n=== Exact 128-bit Integer-Interval Certification of Theorem 1 on 1D-B ===")
    # By band-containment monotonicity, a strict violation at b_test rules out ALL b >= b_test.
    L_frac = Fraction(cB["L_over_lamc_exact"])
    t1_1d = certify_theorem1(
        L_frac.numerator, L_frac.denominator, 4185, 1, 26, 10000,
        cB["eta_cert_num"], cB["eta_cert_den"], cB["eps_cert_num"], cB["eps_cert_den"],
        23, 100, 13, 20, use_1d_dirichlet=True
    )
    assert t1_1d["violated"], "1D Dirichlet Theorem 1 certificate failed!"

    t1_2d = certify_theorem1(
        L_frac.numerator, L_frac.denominator, 4185, 1, 26, 10000,
        cB["eta_cert_num"], cB["eta_cert_den"], cB["eps_cert_num"], cB["eps_cert_den"],
        235, 1000, 13, 20, use_1d_dirichlet=False
    )
    assert t1_2d["violated"], "2D periodic-box Theorem 1 certificate failed!"

    # Consistency check: at 1D-B's achieved bandwidth b = 1.4e-6, LHS < RHS (non-contradictory)
    t1_ok = certify_theorem1(
        L_frac.numerator, L_frac.denominator, 4185, 1, 26, 10000,
        cB["eta_cert_num"], cB["eta_cert_den"], cB["eps_cert_num"], cB["eps_cert_den"],
        14, 10000000, 13, 20, use_1d_dirichlet=True
    )
    assert not t1_ok["violated"] and t1_ok["lhs_minus_rhs_hi"] < 0.0

    print("\n=== Exact 128-bit Integer-Interval Bracket Certificates for Section 6.2 (R=100, n in [1,2]) ===")
    b5_lo = certify_thick_16c(100, 1, 1, 2, 19298, 1000000)
    b5_hi = certify_thick_16c(100, 1, 1, 2, 19299, 1000000)
    assert (not b5_lo["violated"]) and b5_lo["lhs_minus_rhs_hi"] < 0.0 and b5_hi["violated"]

    b8_lo = certify_thick_16c(100, 1, 4, 5, 9481, 1000000)
    b8_hi = certify_thick_16c(100, 1, 4, 5, 9482, 1000000)
    assert (not b8_lo["violated"]) and b8_lo["lhs_minus_rhs_hi"] < 0.0 and b8_hi["violated"]
    # Exact integer proof that 9482/10^6 < B_SM(u=1, NA=0.8) = 3/(2*sqrt(3)*79) = sqrt(3)/158:
    assert (9482 * 158) ** 2 < 3 * (10 ** 12)

    bw_lo = certify_thick_16b_W060(50601, 1000000)
    bw_hi = certify_thick_16b_W060(50602, 1000000)
    assert (not bw_lo["violated"]) and bw_lo["lhs_minus_rhs_hi"] < 0.0 and bw_hi["violated"]

    print("\n=== Exact 128-bit Integer-Interval Certificates for Finite-L, Finite-Tolerance Headline Bounds (L=10, R=100, eta=0.70, eps=0.15) ===")
    fl5 = certify_theorem1(10, 1, 100, 1, 1, 2, 7, 10, 15, 100, 23564, 1000000, 98, 100, use_1d_dirichlet=False)
    assert fl5["violated"]
    fl8 = certify_theorem1(10, 1, 100, 1, 4, 5, 7, 10, 15, 100, 11243, 1000000, 992, 1000, use_1d_dirichlet=False)
    assert fl8["violated"]

    out = {
        "precision_bits": BITS,
        "devices_1d_certified": [c0, cA, cB],
        "theorem1_1d_B_certified": {
            "device": "1D-B",
            "eta_cert": f"{cB['eta_cert_num']}/{cB['eta_cert_den']}",
            "eps_cert": f"{cB['eps_cert_num']}/{cB['eps_cert_den']}",
            "cutoff_1d_dirichlet": t1_1d,
            "cutoff_2d_periodic_box": t1_2d,
            "consistency_at_achieved_b": t1_ok,
        },
        "section62_thick_R100_certified": {
            "NA_0.5_bracket": [b5_lo, b5_hi],
            "NA_0.8_bracket": [b8_lo, b8_hi],
            "NA_0.5_W0.60_bracket": [bw_lo, bw_hi],
            "NA_0.8_strictly_below_SM_u1": True,
        },
        "section62_finite_L10_R100_certified": {
            "NA_0.5_eta0.70_eps0.15": fl5,
            "NA_0.8_eta0.70_eps0.15": fl8,
        },
    }
    (OUTPUT / "device_certificate.json").write_text(json.dumps(out, indent=2) + "\n")
    print("\nAll exact integer-interval continuum and benchmark certificates passed.")


if __name__ == "__main__":
    main()
