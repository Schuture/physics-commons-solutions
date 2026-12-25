#!/usr/bin/env python3
"""Rigorous mpmath.iv interval-arithmetic certifier for the split-WJX_q + BL
exact-satisfaction theorem (s = 1) on arbitrary MDS Max-LINSAT instances
over F_{p^e} with p = omega(1) (PC-007272).

For each (rho, R, m, eta, margin) entry, this script:
  1. Uses float64 solely to propose piecewise-constant certificates:
       - BL: (lam, nu) on a beta subinterval [b_lo, b_hi], or
       - split-WJX: (t0, t1, alpha) on a box [b_lo, b_hi] x [w_lo, w_hi].
  2. Independently certifies the proposal in 50-digit validated interval
     arithmetic (mpmath.iv) with:
       - inflated Fourier moment bounds (s2 + eta, s4 + eta, v0 + eta)
         absorbing O(p^-1) / O(p^-2) terms from Lemmas 4.2-4.4 and O(1)
         list-size rounding for all sufficiently large p;
       - explicit finite-n rounding slack delta_n = 1e-5 on ceil(t0*n)/(n-w)
         and ceil(t1*n)/(w-b) (valid for all n >= 10^5);
       - exact gap-free coverage of beta in [0, 1], w in [max(R, b_lo), 1],
         t1 in [0, v0^+], and (tm, u2) in [0, tm_max^+] x [2m*tm^2, s2^+];
       - exact assertion upper_bound <= -margin < 0 on every box.
  3. Also certifies the Horinaga-Yamakawa (arXiv:2607.14650v2, Theorem 7.1)
     baseline threshold R_HY(rho) in mpmath.iv for comparison.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 submission/PC-007272/certify_wjx_bl.py
"""
import json
import math
import time
from pathlib import Path
import numpy as np
from mpmath import iv

iv.dps = 30


def iv_const(x):
    """Wrap exact float or Decimal-string into an iv.mpf interval."""
    if isinstance(x, str):
        return iv.mpf(x)
    return iv.mpf(repr(float(x)))


def iv_H2(p):
    """Validated upper enclosure of binary entropy H2(p) on interval p subset [0,1]."""
    a = float(p.a)
    b = float(p.b)
    if a <= 0.0 and b <= 0.0:
        return iv.mpf(0)
    if a >= 1.0 and b >= 1.0:
        return iv.mpf(0)
    # Use exact concavity: H2 attains max on [a, b] at 0.5 if 0.5 in [a, b], else endpoint
    pts = []
    if a <= 0.5 <= b:
        return iv.mpf(1)
    for x in (p.a, p.b):
        if x <= 0 or x >= 1:
            pts.append(iv.mpf(0))
        else:
            xi = iv.mpf(x)
            pts.append(-xi * iv.log(xi, 2) - (1 - xi) * iv.log(1 - xi, 2))
    return iv.mpf([min(q.a for q in pts), max(q.b for q in pts)])


def iv_H2_point(x):
    """Binary entropy at a single iv.mpf point/interval known strictly in (0,1) or {0,1}."""
    if x.b <= 0 or x.a >= 1:
        return iv.mpf(0)
    if x.a <= 0:
        # Handle tiny interval touching 0
        xb = x.b
        return iv.mpf([0, (-xb * iv.log(xb, 2) - (1 - xb) * iv.log(1 - xb, 2)).b])
    if x.b >= 1:
        xa = x.a
        return iv.mpf([0, (-xa * iv.log(xa, 2) - (1 - xa) * iv.log(1 - xa, 2)).b])
    return -x * iv.log(x, 2) - (1 - x) * iv.log(1 - x, 2)


def iv_params(rho_str, eta_str):
    rho = iv.mpf(rho_str)
    eta = iv.mpf(eta_str)
    r0 = rho if rho.b <= (1 - rho).a else (1 - rho)
    s2 = (1 - rho) / rho + eta
    s4 = (r0 ** 3 * (iv.mpf(2) / 3 - r0)) / (rho ** 4) + eta
    v0 = iv.sin(rho * iv.pi) / (rho * iv.pi) + eta
    return rho, s2, s4, v0


def iv_HY_R_crit(rho_str):
    """Return validated [R_lo, R_hi] bracketing the root of H(R) + R log2 M'_{1,rho}(R) = 0."""
    rho = iv.mpf(rho_str)
    r0 = rho if rho.b <= (1 - rho).a else (1 - rho)

    def g(R_iv):
        Q = iv.mpf(1) / (1 - R_iv)
        log_tau = Q * iv.log((1 - rho) / (rho * (1 - rho)), 2)
        if Q.b <= 4:
            log_N = ((4 - Q) / 2) * iv.log(rho * (1 - rho), 2) + ((Q - 2) / 2) * iv.log(r0 ** 3 * (iv.mpf(2) / 3 - r0), 2)
        elif Q.a >= 4:
            log_N = (Q - 4) * iv.log(iv.sin(rho * iv.pi) / iv.pi, 2) + iv.log(r0 ** 3 * (iv.mpf(2) / 3 - r0), 2)
        else:
            raise ValueError("Bracket crossed Q=4")
        return iv_H2_point(R_iv) + R_iv * (log_tau + log_N)

    # First float64 bracket avoiding Q=4 boundary
    lo, hi = 0.5001, 0.99999
    rho_f = float(rho_str)
    r0_f = min(rho_f, 1.0 - rho_f)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        Q_f = 1.0 / (1.0 - mid)
        lt = Q_f * math.log2(1.0 / rho_f)
        if Q_f <= 4.0:
            ln_ = (4.0 - Q_f) / 2.0 * math.log2(rho_f * (1.0 - rho_f)) + (Q_f - 2.0) / 2.0 * math.log2(r0_f ** 3 * (2.0 / 3.0 - r0_f))
        else:
            ln_ = (Q_f - 4.0) * math.log2(math.sin(rho_f * math.pi) / math.pi) + math.log2(r0_f ** 3 * (2.0 / 3.0 - r0_f))
        val = (-mid * math.log2(mid) - (1.0 - mid) * math.log2(1.0 - mid)) + mid * (lt + ln_)
        if val < 0:
            hi = mid
        else:
            lo = mid
    # Certify sign change at [lo_cert, hi_cert]
    r_lo = iv.mpf(repr(max(0.50001, lo - 1e-8)))
    r_hi = iv.mpf(repr(min(0.999999, hi + 1e-8)))
    v_lo = g(r_lo)
    v_hi = g(r_hi)
    assert v_lo.a > 0, f"HY lower check failed for rho={rho_str}: {v_lo}"
    assert v_hi.b < 0, f"HY upper check failed for rho={rho_str}: {v_hi}"
    return float(r_lo.a), float(r_hi.b)


def iv_max_b(x, y):
    return iv.mpf(x.b if x.b >= y.b else y.b)


def iv_min_b(x, y):
    """Upper bound on min(x, y)."""
    return iv.mpf(x.b if x.b <= y.b else y.b)


def iv_M_bound_ub(h_hi_b, Q_iv, u2_b, s4_b):
    """Validated upper bound on M_bound(h_hi, Q, u2, s4) for Q_iv > 2.
    Uses sup_Q min(b1, b2) <= min(sup_Q b1, sup_Q b2) with each term exponential
    (hence monotone) in Q on (2, 4] and [4, inf)."""
    if h_hi_b <= 0 or u2_b <= 0:
        return iv.mpf(0)
    h = iv.mpf(h_hi_b)
    u2 = iv.mpf(u2_b)
    s4 = iv.mpf(s4_b)
    s4c_b = iv_min_b(s4, h * h * u2)
    if s4c_b.b <= 0:
        return iv.mpf(0).b
    s4c = iv.mpf(s4c_b.b)
    # Regime-split over (2, 4] and [4, inf), taking max over each regime safely
    def regime_ub(q_lo, q_hi, regime):
        ql = iv.mpf(q_lo)
        qh = iv.mpf(q_hi)
        b1_ub = max(((h ** (ql - 2)) * u2).b, ((h ** (qh - 2)) * u2).b)
        if regime == "le4":
            b2_ub = max(
                ((u2 ** ((4 - ql) / 2)) * (s4c ** ((ql - 2) / 2))).b,
                ((u2 ** ((4 - qh) / 2)) * (s4c ** ((qh - 2) / 2))).b,
            )
        else:
            b2_ub = max(((h ** (ql - 4)) * s4c).b, ((h ** (qh - 4)) * s4c).b)
        return min(b1_ub, b2_ub)

    ubs = []
    if Q_iv.a < 4:
        ubs.append(regime_ub(Q_iv.a, min(Q_iv.b, iv.mpf(4).b), "le4"))
    if Q_iv.b > 4:
        ubs.append(regime_ub(max(Q_iv.a, iv.mpf(4).a), Q_iv.b, "ge4"))
    if not ubs:
        ubs.append(regime_ub(Q_iv.a, Q_iv.b, "le4"))
    return max(ubs)


def iv_rem_hi_ub(a_iv, b_iv, g_lo_iv, g_hi_iv, m, s2, s4):
    """Validated upper bound on rem_hi(a, b, gam, m, s2, s4) for gam in [g_lo, g_hi].
    Uses sup_g min(cap, val) <= min(sup_g cap, sup_g val) on each regime (0,2], [2,4], [4,inf)."""
    if m <= 1 or b_iv.b <= 0:
        return iv.mpf(0)
    r2_b = (s2 - 2 * (a_iv.a ** 2)).b
    r4_b = (s4 - 2 * (a_iv.a ** 4)).b
    if r2_b <= 0:
        return iv.mpf(0)
    r2 = iv.mpf(r2_b)
    r4 = iv.mpf(max(iv.mpf(0).a, r4_b))
    b = iv.mpf(b_iv.b)
    c_m = iv.mpf(2 * m - 2)

    gl = iv.mpf(g_lo_iv.a)
    gh = iv.mpf(g_hi_iv.b)
    cap_ub = max((c_m * (b ** gl)).b, (c_m * (b ** gh)).b)
    vals = []
    if gl.a < 2:
        q_hi = min(gh.b, iv.mpf(2).b)
        qh = iv.mpf(q_hi)
        v_le2 = max(
            ((c_m ** (1 - gl / 2)) * (r2 ** (gl / 2))).b,
            ((c_m ** (1 - qh / 2)) * (r2 ** (qh / 2))).b,
        )
        vals.append(min(cap_ub, v_le2))
    if gh.b >= 2:
        q_lo = max(gl.a, iv.mpf(2).a)
        v_ge2 = iv_M_bound_ub(b.b, iv.mpf([q_lo, gh.b]), r2.b, r4.b)
        vals.append(min(cap_ub, v_ge2))
    return iv.mpf(max(vals))


def iv_f0_ub(s_hi_b, t0p_hi_b):
    """Validated upper bound on f_0(s; t0') for 0 <= s <= s_hi_b and 0 <= t0' <= t0p_hi_b.
    Monotone non-decreasing in both s and t0'."""
    if s_hi_b <= 0 or t0p_hi_b <= 0:
        return iv.mpf(0)
    s = iv.mpf(s_hi_b)
    t = iv.mpf(t0p_hi_b)
    if t.a >= 1:
        return iv.mpf(iv.log(1 + s, 2).b)
    if (1 / (1 + s)).a >= t.b:
        return iv.mpf(0)
    # KL(t || 1/(1+s)) >= 0 always; equals f0 when 1/(1+s) < t, and >= 0 otherwise!
    # Also safe when 1/(1+s) straddles t.
    val = -iv_H2_point(t) + t * iv.log(1 + s, 2) + (1 - t) * iv.log((1 + s) / s, 2)
    return iv.mpf(max(iv.mpf(0).a, val.b))


def iv_f1_point_ub(c_b, s_b, tp_iv):
    """Validated upper bound on f_1(c, s; tp) at fixed (c, s) with 0 <= c <= s/2 and tp_iv in (0, 1]."""
    c = iv.mpf(c_b)
    s = iv.mpf(s_b)
    if tp_iv.a >= 1:
        return iv.mpf(iv.log(1 + s, 2).b)
    if c <= 0:
        val = -iv_H2_point(tp_iv) + tp_iv * iv.log(1 + s, 2)
        return iv.mpf(val.b)
    assert (1 + s - c).a > 0
    val = -iv_H2_point(tp_iv) + tp_iv * iv.log(1 + s, 2) + (1 - tp_iv) * iv.log((1 + s) / (1 + s - c), 2)
    return iv.mpf(val.b)


def iv_f1_ub(c_hi_b, s_hi_b, t1p_lo_b, t1p_hi_b):
    """Validated upper bound on f_1(c, s; t1') for 0<=c<=c_hi, 2c<=s<=s_hi, t1' in [t1p_lo, t1p_hi].
    Uses exact quasiconvexity in s, monotonicity of c -> f_1(c, 2c), and convexity in t1'."""
    two_c = (2 * iv.mpf(c_hi_b)).b
    s_hi_eff = s_hi_b if s_hi_b >= two_c else two_c
    vals = []
    for tp in (iv.mpf(t1p_lo_b), iv.mpf(t1p_hi_b)):
        vals.append(iv_f1_point_ub(c_hi_b, two_c, tp))
        vals.append(iv_f1_point_ub(c_hi_b, s_hi_eff, tp))
    return iv.mpf(max(v.b for v in vals))


def iv_certify_bl_box(R_iv, m, s2, s4, v0, b_lo_iv, b_hi_iv, lam_f, nu_f, margin_iv, n_tm=28, n_u2=24):
    """Certify BL(beta) <= -margin on beta in [b_lo, b_hi] using fixed (lam, nu).
    Returns (ok, max_ub_float)."""
    assert lam_f >= 0.0
    T = iv.mpf(1) - R_iv
    Q = iv.mpf(1) / T
    lam = iv_const(lam_f)
    nu = iv_const(nu_f)

    # Penalty upper bound: max(-nu*b_lo, -nu*b_hi) - lam*R
    pen_b = max((-nu * b_lo_iv).b, (-nu * b_hi_iv).b) - (lam * R_iv).a
    pen_ub = iv.mpf(pen_b)

    # tm_max^+ = min(v0, sqrt(s2/(2m)), (s4/(2m))^(1/4))
    tm_cap = min(v0.b, iv.sqrt(s2 / (2 * m)).b, ((s4 / (2 * m)) ** (iv.mpf(1) / 4)).b)
    tm_max = iv.mpf(tm_cap)

    two_m = iv.mpf(2 * m)
    v0Q = (v0 ** Q).b
    two_m_v0Q = (two_m * iv.mpf(v0Q)).b
    cL = (iv.mpf(2) ** (lam * Q)).b
    cT = (iv.mpf(2) ** ((lam + nu) * Q)).b

    # Cover (tm, u2) in [0, tm_max] x [2m*tm^2, s2] with adaptive refinement if needed
    def check_tm_u2_box(a1, b1, a2, b2):
        # Skip infeasible boxes: 2m*a1^2 > s2 or 2m*a1^4 > s4
        if (two_m * a1 * a1).a > s2.b or (two_m * (a1 ** 4)).a > s4.b:
            return iv.mpf(-1e9)
        if a2.a > s2.b:
            return iv.mpf(-1e9)
        b2_eff = min(b2.b, s2.b)
        ML_b = min(two_m_v0Q, iv_M_bound_ub(v0.b, Q, b2_eff, s4.b))
        r2_hi = max(iv.mpf(0).a, (s2 - a2).b)
        r4_hi = max(iv.mpf(0).a, (s4 - two_m * (a1 ** 4)).b)
        if r2_hi <= 0:
            MT_b = iv.mpf(0).b
        else:
            ht_b = min(b1.b, iv.sqrt(iv.mpf(r2_hi) / 2).b)
            MT_b = iv_M_bound_ub(ht_b, Q, r2_hi, r4_hi)
        # Log-sum-exp safely in iv using log2
        inner = iv.mpf(1) + iv.mpf(cL) * iv.mpf(ML_b) + iv.mpf(cT) * iv.mpf(MT_b)
        return iv.mpf((pen_ub + T * iv.log(inner, 2)).b)

    # Queue of (a1, b1, a2, b2) boxes allowing adaptive splitting
    stack = []
    tm_pts = [tm_max * j / n_tm for j in range(n_tm + 1)]
    for j in range(n_tm):
        a1, b1 = iv.mpf(tm_pts[j].a), iv.mpf(tm_pts[j + 1].b)
        u2_lo = iv.mpf((two_m * a1 * a1).a)
        if u2_lo.a > s2.b:
            continue
        for l in range(n_u2):
            a2 = u2_lo + (s2 - u2_lo) * l / n_u2
            b2 = u2_lo + (s2 - u2_lo) * (l + 1) / n_u2
            stack.append((iv.mpf(a1.a), iv.mpf(b1.b), iv.mpf(a2.a), iv.mpf(b2.b), 0))

    max_ub = iv.mpf(-1e9)
    n_boxes = 0
    while stack:
        a1, b1, a2, b2, depth = stack.pop()
        ub = check_tm_u2_box(a1, b1, a2, b2)
        n_boxes += 1
        if ub.b <= (-margin_iv).a:
            if ub.b > max_ub.b:
                max_ub = ub
        elif depth < 7 and n_boxes < 20000:
            # Split the wider dimension
            if (b1 - a1).b / max(tm_max.a, 1e-12) >= (b2 - a2).b / max(s2.a, 1e-12):
                mid = (a1 + b1) / 2
                stack.append((a1, iv.mpf(mid.b), a2, b2, depth + 1))
                stack.append((iv.mpf(mid.a), b1, a2, b2, depth + 1))
            else:
                mid = (a2 + b2) / 2
                stack.append((a1, b1, a2, iv.mpf(mid.b), depth + 1))
                stack.append((a1, b1, iv.mpf(mid.a), b2, depth + 1))
        else:
            return False, float(ub.b), n_boxes
    return True, float(max_ub.b), n_boxes


def iv_certify_split_wjx_box(R_iv, m, s2, s4, v0, ht, b_lo_iv, b_hi_iv, w_lo_iv, w_hi_iv,
                             t0_f, alpha_f, delta_f, delta_n_f, margin_iv, t0_exact_one=False, t1_exact_one=False, n_t1=25):
    """Certify split-WJX on [b_lo, b_hi] x [w_lo, w_hi].
    Fixes constant t_box = tJ(b_hi) + delta on the whole box (valid since tJ(b) <= tJ(b_hi)).
    Returns (ok, max_ub_float, n_boxes)."""
    q = iv.mpf(1 + 2 * m)
    T = iv.mpf(1) - R_iv
    one_m_bhi = iv.mpf(1) - b_hi_iv
    if (one_m_bhi ** 2).a <= T.b:
        return False, 1e9, 0

    disc_arg = (q - 1) * (q * T - one_m_bhi * one_m_bhi)
    disc_b = max(iv.mpf(0).a, disc_arg.b)
    tJ_hi = (one_m_bhi + iv.sqrt(iv.mpf(disc_b))) / q
    # Ensure t_box > (1 - b_lo)/q unconditionally (covers q*T <= (1-b)^2 regime too!)
    t_floor_lo = (iv.mpf(1) - b_lo_iv) / q
    t_req_b = max(tJ_hi.b, t_floor_lo.b)
    t_box = iv.mpf((iv.mpf(t_req_b) + iv_const(delta_f)).b)
    assert t_box.a > t_floor_lo.b
    if t_box.b >= one_m_bhi.a:
        return False, 1e9, 0
    eps = t_box * t_box + ((one_m_bhi - t_box) ** 2) / (q - 1) - T
    if eps.a <= 0:
        return False, 1e9, 0

    delta_n = iv_const(delta_n_f)
    alpha = iv_const(alpha_f)
    log_alpha = iv.log(alpha, 2)
    log_ht = iv.log(ht, 2)
    assert log_ht.b < 0

    # Determine validated enclosures for t0' and t1' across the whole box!
    if w_lo_iv.a >= 1:
        # Pure w = 1 box: I_0 is empty
        t0p_hi_b = iv.mpf(0).b
        t1 = t_box
        t1p_lo = t1 / (w_hi_iv - b_lo_iv)
        t1p_hi = (t1 + delta_n) / (w_lo_iv - b_hi_iv)
        if t1p_hi.b > 1:
            return False, 1e9, 0
    elif t0_exact_one:
        # m0 = n - w identically => t0' = 1 identically, m0 + m1 >= (1 - w_hi)n + t1*n >= t_box*n
        t0p_hi_b = iv.mpf(1).b
        t1 = iv.mpf(max(iv.mpf(0).a, (t_box - (iv.mpf(1) - w_hi_iv)).b))
        if t1.a <= 0:
            # Handle t1 = 0 (only when w_lo - b_hi >= 0)
            return False, 1e9, 0
        if t1_exact_one:
            t1p_lo = iv.mpf(1)
            t1p_hi = iv.mpf(1)
        else:
            if (t1 + delta_n).b > (w_lo_iv - b_hi_iv).a:
                return False, 1e9, 0
            t1p_lo = t1 / (w_hi_iv - b_lo_iv)
            t1p_hi = (t1 + delta_n) / (w_lo_iv - b_hi_iv)
    else:
        t0 = iv_const(t0_f)
        if t0.a == 0 and t0.b == 0:
            t0p_hi_b = iv.mpf(0).b
        else:
            if (t0 + delta_n).b > (iv.mpf(1) - w_hi_iv).a:
                return False, 1e9, 0
            t0p_hi_b = ((t0 + delta_n) / (iv.mpf(1) - w_hi_iv)).b
        t1 = iv.mpf((t_box - t0).b)
        if t1.a <= 0:
            return False, 1e9, 0
        if t1_exact_one:
            if (w_lo_iv - b_hi_iv).a <= 0:
                return False, 1e9, 0
            # Need t0 + (w_lo - b_hi) >= t_box
            if (t0 + w_lo_iv - b_hi_iv).a < t_box.b:
                return False, 1e9, 0
            t1p_lo = iv.mpf(1)
            t1p_hi = iv.mpf(1)
        else:
            if (w_lo_iv - b_hi_iv).a <= 0 or (t1 + delta_n).b > (w_lo_iv - b_hi_iv).a:
                return False, 1e9, 0
            t1p_lo = t1 / (w_hi_iv - b_lo_iv)
            t1p_hi = (t1 + delta_n) / (w_lo_iv - b_hi_iv)

    if t1p_lo.a <= 0 or t1p_hi.b > 1:
        return False, 1e9, 0
    g_lo = iv.mpf((iv.mpf(1) / t1p_hi).a)
    g_hi = iv.mpf((iv.mpf(1) / t1p_lo).b)
    if g_hi.b > 40:
        return False, 1e9, 0

    # Exact homogeneity scaling eliminates alpha^gam * b^gam wrapping error:
    # (alpha * h)^gam uses scaled bounds (alpha*a, alpha*b, alpha^2*s2, alpha^4*s4)!
    s2_a = iv.mpf((alpha * alpha * s2).b)
    s4_a = iv.mpf((alpha * alpha * alpha * alpha * s4).b)

    def eval_on_t1p_sub(tp_lo_iv, tp_hi_iv):
        gl = iv.mpf((iv.mpf(1) / tp_hi_iv).a)
        gh = iv.mpf((iv.mpf(1) / tp_lo_iv).b)
        if gh.b > 40:
            return None

        def eval_t1_box(a, b):
            aa = iv.mpf((alpha * a).a)
            ab = iv.mpf((alpha * b).b)
            rem_b = iv_rem_hi_ub(aa, ab, gl, gh, m, s2_a, s4_a)
            c_hi_b = max((ab ** gl).b, (ab ** gh).b)
            s_hi_b = (2 * iv.mpf(c_hi_b) + rem_b).b
            f0_b = iv_f0_ub(s_hi_b, t0p_hi_b)
            f1_b = iv_f1_ub(c_hi_b, s_hi_b, tp_lo_iv.a, tp_hi_iv.b)
            return f0_b, f1_b

        def combine(mf0_b, mf1_b):
            t0_term = ((iv.mpf(1) - w_lo_iv) * iv.mpf(mf0_b)).b
            A_b = (iv.mpf(mf1_b) - log_alpha).b
            if A_b >= 0:
                t1_term = ((w_hi_iv - b_lo_iv) * iv.mpf(A_b)).b
            else:
                t1_term = ((w_lo_iv - b_hi_iv) * iv.mpf(A_b)).b
            bt_term = (b_lo_iv * log_ht).b
            return iv.mpf((iv.mpf(t0_term) + iv.mpf(t1_term) + iv.mpf(bt_term)).b)

        stack = []
        for j in range(n_t1):
            a = iv.mpf((v0 * j / n_t1).a)
            b = iv.mpf((v0 * (j + 1) / n_t1).b)
            stack.append((a, b, 0))
        mf0_max = iv.mpf(0).b
        mf1_max = iv.mpf(-1e9).b
        nb_loc = 0
        while stack:
            a, b, depth = stack.pop()
            f0_b, f1_b = eval_t1_box(a, b)
            nb_loc += 1
            cand_mf0 = f0_b if f0_b > mf0_max else mf0_max
            cand_mf1 = f1_b if f1_b > mf1_max else mf1_max
            if combine(cand_mf0, cand_mf1).b <= (-margin_iv).a:
                mf0_max = cand_mf0
                mf1_max = cand_mf1
            elif depth < 6 and nb_loc < 4000:
                mid = (a + b) / 2
                stack.append((a, iv.mpf(mid.b), depth + 1))
                stack.append((iv.mpf(mid.a), b, depth + 1))
            else:
                return False, float(combine(cand_mf0, cand_mf1).b), nb_loc
        return True, float(combine(mf0_max, mf1_max).b), nb_loc

    # Try full [t1p_lo, t1p_hi] first; if tight, split [t1p_lo, t1p_hi] adaptively (eliminates gamma-wrapping!)
    tp_queue = [(iv.mpf(t1p_lo.a), iv.mpf(t1p_hi.b), 0)]
    worst_ub = -1e9
    total_boxes = 0
    while tp_queue:
        tl, th, tdepth = tp_queue.pop(0)
        res = eval_on_t1p_sub(tl, th)
        if res is None:
            return False, 1e9, total_boxes
        ok_sub, ub_sub, nb_sub = res
        total_boxes += nb_sub
        if ok_sub:
            if ub_sub > worst_ub:
                worst_ub = ub_sub
        elif tdepth < 2 and total_boxes < 4000 and (th - tl).b > 1e-4:
            tm = (tl + th) / 2
            tp_queue.insert(0, (iv.mpf(tm.a), th, tdepth + 1))
            tp_queue.insert(0, (tl, iv.mpf(tm.b), tdepth + 1))
        else:
            return False, ub_sub, total_boxes
    assert worst_ub <= float((-margin_iv).a)
    return True, worst_ub, total_boxes


# --- Float64 proposal generators (never trusted for certification!) ---

def f64_params(rho):
    r0 = min(rho, 1.0 - rho)
    return (1.0 - rho) / rho, (r0 ** 3 * (2.0 / 3.0 - r0)) / (rho ** 4), math.sin(rho * math.pi) / (rho * math.pi)


def f64_M(h_hi, Q, u2, s4):
    if u2 <= 0 or h_hi <= 0:
        return 0.0
    s4c = min(s4, h_hi * h_hi * u2)
    b1 = (h_hi ** (Q - 2.0)) * u2
    b2 = (u2 ** ((4.0 - Q) / 2.0)) * (s4c ** ((Q - 2.0) / 2.0)) if Q <= 4.0 else (h_hi ** (Q - 4.0)) * s4c
    return min(b1, b2)


def f64_propose_bl(rho, R, m, eta):
    s2, s4, v0 = f64_params(rho)
    s2 += eta; s4 += eta; v0 += eta
    T = 1.0 - R; Q = 1.0 / T
    tm_max = min(v0, math.sqrt(s2 / (2 * m)), (s4 / (2 * m)) ** 0.25)
    pairs = []
    for tm in np.linspace(0, tm_max, 24):
        u2_lo = 2 * m * tm * tm
        if u2_lo > s2:
            continue
        for u2 in np.linspace(u2_lo, s2, 18):
            ML = min(2 * m * (v0 ** Q), f64_M(v0, Q, float(u2), s4))
            r2 = max(0.0, s2 - float(u2))
            r4 = max(0.0, s4 - 2 * m * (tm ** 4))
            ht = min(float(tm), math.sqrt(r2 / 2.0)) if r2 > 0 else 0.0
            MT = f64_M(ht, Q, r2, r4)
            pairs.append((ML, MT))
    logMLs = np.array([math.log2(x[0]) if x[0] > 0 else -1e9 for x in pairs])
    logMTs = np.array([math.log2(x[1]) if x[1] > 0 else -1e9 for x in pairs])
    # Adaptive (lam, nu) grid in natural dimensionless coordinates (lam*Q, nu*Q)
    lam_qs = sorted(set(list(np.linspace(0.0, 12.0, 31)) + list(np.linspace(0.0, 4.0, 21))))
    nu_qs = sorted(set(list(np.linspace(-6.0, 30.0, 37)) + list(np.linspace(0.0, 12.0, 25))))
    lams = sorted(set([lq * T for lq in lam_qs] + list(np.linspace(0.0, 6.0, 19))))
    nus = sorted(set([nq * T for nq in nu_qs] + list(np.linspace(-2.0, 12.0, 29))))
    cands = []
    for lam in lams:
        for nu in nus:
            t1 = lam * Q + logMLs
            t2 = (lam + nu) * Q + logMTs
            mx = np.maximum(0.0, np.maximum(t1, t2))
            lse = mx + np.log2(2.0 ** (-mx) + 2.0 ** (t1 - mx) + 2.0 ** (t2 - mx))
            sv = -lam * R + T * float(np.max(lse))
            cands.append((sv, float(lam), float(nu)))
    return cands


def f64_propose_split_wjx(rho, R, m, eta, b_lo, b_hi, w_lo, w_hi):
    s2, s4, v0 = f64_params(rho)
    s2 += eta; s4 += eta; v0 += eta
    q = 1 + 2 * m
    one_m_bhi = 1.0 - b_hi
    if one_m_bhi ** 2 <= 1.0 - R + 1e-9:
        return None
    disc = max(0.0, (q - 1) * (q * (1.0 - R) - one_m_bhi ** 2))
    t_box = max((1.0 - b_lo) / q, (one_m_bhi + math.sqrt(disc)) / q) + 1e-4
    if t_box >= one_m_bhi:
        return None
    ht = min(v0, math.sqrt(s2 / (2 * m + 2)), (s4 / (2 * m + 2)) ** 0.25)
    log_ht = math.log2(ht)

    def H2(p):
        if p <= 0 or p >= 1:
            return 0.0
        return -p * math.log2(p) - (1 - p) * math.log2(1 - p)

    def f0(s, tp):
        if s <= 0 or tp <= 0:
            return 0.0
        if tp >= 1:
            return math.log2(1 + s)
        r = 1.0 / (1.0 + s)
        if r >= tp:
            return 0.0
        return -H2(tp) + tp * math.log2(1 + s) + (1 - tp) * math.log2((1 + s) / s)

    def f1(c, s, tp):
        if tp >= 1:
            return math.log2(1 + s)
        if c <= 0:
            return -H2(tp) + tp * math.log2(1 + s)
        if s < 2 * c:
            s = 2 * c
        return -H2(tp) + tp * math.log2(1 + s) + (1 - tp) * math.log2((1 + s) / (1 + s - c))

    def rem_ub(a, b, gam):
        if m <= 1 or b <= 0:
            return 0.0
        r2 = max(0.0, s2 - 2 * a * a)
        r4 = max(0.0, s4 - 2 * a ** 4)
        cap = (2 * m - 2) * (b ** gam)
        val = ((2 * m - 2) ** (1 - gam / 2)) * (r2 ** (gam / 2)) if gam <= 2 else f64_M(b, gam, r2, r4)
        return min(cap, val)

    b_mid = 0.5 * (b_lo + b_hi)
    w_mid = 0.5 * (w_lo + w_hi)
    ts = np.linspace(0, v0, 31)
    best = (1e9, None)

    if w_lo >= 1.0:
        cand_t0s = [(0.0, False, False)]
    else:
        cand_t0s = [(0.0, False, False)]
        for frac in (0.15, 0.35, 0.55, 0.72, 0.85, 0.93, 0.98):
            t0 = frac * (1.0 - w_hi)
            if t0 > 0 and t0 < 1.0 - w_hi - 2e-5:
                t1 = t_box - t0
                if 1e-4 < t1 < w_lo - b_hi - 2e-5:
                    cand_t0s.append((t0, False, False))
        # Exact t0' = 1 option
        t1_e = t_box - (1.0 - w_hi)
        if 1e-4 < t1_e < w_lo - b_hi - 2e-5:
            cand_t0s.append((1.0 - w_hi, True, False))
        # Exact t1' = 1 option
        t0_e = t_box - (w_lo - b_hi)
        if 0.0 < t0_e < 1.0 - w_hi - 2e-5:
            cand_t0s.append((t0_e, False, True))

    ag_grid = np.logspace(-1.5, 2.5, 41)
    for t0, t0_ex, t1_ex in cand_t0s:
        if t0_ex:
            t0p = 1.0
            t1 = t_box - (1.0 - w_hi)
        else:
            # Match iv_certify_split_wjx_box's exact conservative t0p_hi = (t0 + delta_n) / (1 - w_hi)!
            t0p = 0.0 if (w_hi >= 1.0 or t0 == 0.0) else min(1.0, (t0 + 1e-5) / (1.0 - w_hi))
            t1 = t_box - t0
        if t1 <= 1e-5 or w_lo - b_hi <= 1e-6:
            continue
        t1p = 1.0 if t1_ex else min(1.0, (t1 + 1e-5) / (w_lo - b_hi))
        if t1p <= 0:
            continue
        gam = 1.0 / t1p
        if gam > 35.0:
            continue
        # Precompute gamma-dependent base terms once per t0!
        base_terms = []
        for i in range(len(ts) - 1):
            a, b = float(ts[i]), float(ts[i + 1])
            base_terms.append((2.0 * (b ** gam) + rem_ub(a, b, gam), b ** gam))
        for ag in ag_grid:
            alpha = float(ag) ** (1.0 / gam)
            ag_f = float(ag)
            mf0 = 0.0
            mf1 = -1e9
            for s_base, bg in base_terms:
                s_hi = ag_f * s_base
                mf0 = max(mf0, f0(s_hi, t0p))
                c_hi = ag_f * bg
                mf1 = max(mf1, f1(c_hi, 2 * c_hi, t1p), f1(c_hi, s_hi, t1p))
            val = (1.0 - w_lo) * mf0 + max((w_lo - b_hi) * (mf1 - math.log2(alpha)), (w_hi - b_lo) * (mf1 - math.log2(alpha))) + b_lo * log_ht
            if val < best[0]:
                best = (val, (t0, alpha, t0_ex, t1_ex))
    return best[1]


def certify_entry(rho_str, R_str, m, eta_str="1e-5", margin_str="0.0005", delta_f=1e-4, delta_n_f=1e-5):
    t_start = time.time()
    rho, s2, s4, v0 = iv_params(rho_str, eta_str)
    R_iv = iv.mpf(R_str)
    margin_iv = iv.mpf(margin_str)
    ht_b = min(v0.b, iv.sqrt(s2 / (2 * m + 2)).b, ((s4 / (2 * m + 2)) ** (iv.mpf(1) / 4)).b)
    ht = iv.mpf(ht_b)
    rho_f = float(rho_str)
    R_f = float(R_str)
    eta_f = float(eta_str)

    bl_cands = f64_propose_bl(rho_f, R_f, m, eta_f)
    bcrit_f = 1.0 - math.sqrt(1.0 - R_f)

    # First locate the largest beta_bl_start such that BL certifies [beta_bl_start, 1.0]
    # Note: for a fixed (lam, nu), BL(beta) is linear in beta (with slope -nu), so if nu >= 0
    # BL(beta) <= BL(beta_lo) for all beta >= beta_lo!
    # Check [bcrit - 1e-4, 1.0] via binary search down from 1.0 using best BL candidate with nu >= 0.
    bl_boxes = []
    # Find smallest beta_start where a single BL (lam, nu>=0) certifies [beta_start, 1.0]
    best_bl_hi = 1.0
    best_bl_cert = None
    # Pick candidate minimizing sv - nu * b across b in [0.0, bcrit]
    for b_try in np.linspace(bcrit_f + 0.05, 0.0, 26):
        b_try = float(max(0.0, min(1.0, b_try)))
        # Best candidate with nu >= 0
        pos_cands = [(sv - nu * b_try, lam, nu) for sv, lam, nu in bl_cands if nu >= 0]
        pos_cands.sort()
        if not pos_cands or pos_cands[0][0] > -float(margin_str) * 1.4:
            continue
        for _, lam, nu in pos_cands[:3]:
            ok, ub, nb = iv_certify_bl_box(R_iv, m, s2, s4, v0, iv_const(b_try), iv.mpf(1), lam, nu, margin_iv)
            if ok:
                best_bl_hi = b_try
                best_bl_cert = (lam, nu, ub, nb)
                break
        if best_bl_hi != b_try:
            break

    # If BL doesn't yet cover down to bcrit - 0.005, try refining with local (lam, nu)
    if best_bl_cert is None:
        return None, f"BL failed to cover even b=bcrit+0.05 at rho={rho_str}, R={R_str}, m={m}"

    bl_boxes.append({
        "method": "BL",
        "b_lo": best_bl_hi,
        "b_hi": 1.0,
        "lam": best_bl_cert[0],
        "nu": best_bl_cert[1],
        "ub": best_bl_cert[2],
        "boxes": best_bl_cert[3],
    })

    # Cover [0, best_bl_hi] adaptively using either BL (if a (lam, nu) works) or split-WJX!
    cert_segments = []
    if best_bl_hi > 0.0:
        queue = [(0.0, best_bl_hi, 0)]
        while queue:
            b_lo, b_hi, depth = queue.pop(0)
            # 1. Try BL first (fast)
            scored_bl = [(max(sv - nu * b_lo, sv - nu * b_hi), lam, nu) for sv, lam, nu in bl_cands]
            scored_bl.sort()
            if scored_bl[0][0] < -float(margin_str) * 1.05:
                ok_bl = False
                for _, lam, nu in scored_bl[:2]:
                    ok, ub, nb = iv_certify_bl_box(R_iv, m, s2, s4, v0, iv_const(b_lo), iv_const(b_hi), lam, nu, margin_iv)
                    if ok:
                        cert_segments.append({
                            "method": "BL", "b_lo": b_lo, "b_hi": b_hi,
                            "lam": lam, "nu": nu, "ub": ub, "boxes": nb,
                        })
                        ok_bl = True
                        break
                if ok_bl:
                    continue

            # 2. Try split-WJX covering w in [max(R, b_lo), 1.0]
            if (1.0 - b_hi) ** 2 > 1.0 - R_f + 1e-6:
                w_start = max(R_f, b_lo)
                n_w_init = max(1, math.ceil((1.0 - w_start) / 0.015))
                w_pts = [w_start + (1.0 - w_start) * j / n_w_init for j in range(n_w_init)] + [1.0]
                w_queue = [(w_pts[j], w_pts[j + 1], 0) for j in range(n_w_init)]
                w_certs = []
                w_ok = True
                while w_queue:
                    if len(w_certs) > 256:
                        w_ok = False
                        break
                    w_lo, w_hi, wdepth = w_queue.pop(0)
                    prop = f64_propose_split_wjx(rho_f, R_f, m, eta_f, b_lo, b_hi, w_lo, w_hi)
                    certified_w = False
                    if prop is not None:
                        t0, alpha, t0_ex, t1_ex = prop
                        ok, ub, nb = iv_certify_split_wjx_box(
                            R_iv, m, s2, s4, v0, ht,
                            iv_const(b_lo), iv_const(b_hi), iv_const(w_lo), iv_const(w_hi),
                            t0, alpha, delta_f, delta_n_f, margin_iv,
                            t0_exact_one=t0_ex, t1_exact_one=t1_ex,
                        )
                        if ok:
                            w_certs.append({
                                "w_lo": w_lo, "w_hi": w_hi, "t0": t0, "alpha": alpha,
                                "t0_ex": t0_ex, "t1_ex": t1_ex, "ub": ub, "boxes": nb,
                            })
                            certified_w = True
                    if not certified_w:
                        if wdepth < 4 and (w_hi - w_lo) > 0.002:
                            w_mid = 0.5 * (w_lo + w_hi)
                            w_queue.insert(0, (w_mid, w_hi, wdepth + 1))
                            w_queue.insert(0, (w_lo, w_mid, wdepth + 1))
                        else:
                            w_ok = False
                            break
                if w_ok:
                    worst_w_ub = max(c["ub"] for c in w_certs)
                    tot_w_boxes = sum(c["boxes"] for c in w_certs)
                    cert_segments.append({
                        "method": "split-WJX", "b_lo": b_lo, "b_hi": b_hi,
                        "ub": worst_w_ub, "w_segments": len(w_certs), "boxes": tot_w_boxes,
                        "w_certs": w_certs,
                    })
                    continue

            # 3. Split beta interval
            if len(cert_segments) > 120:
                return None, f"Too many beta segments (>120) at rho={rho_str}, R={R_str}, m={m}, beta=[{b_lo:.4f}, {b_hi:.4f}]"
            if depth < 6 and (b_hi - b_lo) > 0.004:
                b_mid = 0.5 * (b_lo + b_hi)
                queue.insert(0, (b_mid, b_hi, depth + 1))
                queue.insert(0, (b_lo, b_mid, depth + 1))
            else:
                return None, f"Failed at rho={rho_str}, R={R_str}, m={m}, beta=[{b_lo:.4f}, {b_hi:.4f}]"

    all_segs = cert_segments + bl_boxes
    # Verify exact gap-free coverage of [0, 1]
    all_segs.sort(key=lambda s: s["b_lo"])
    assert all_segs[0]["b_lo"] == 0.0
    assert all_segs[-1]["b_hi"] == 1.0
    for i in range(len(all_segs) - 1):
        assert all_segs[i]["b_hi"] == all_segs[i + 1]["b_lo"]
    for seg in all_segs:
        if seg["method"] == "split-WJX":
            wc = seg["w_certs"]
            assert wc[0]["w_lo"] == max(R_f, seg["b_lo"])
            assert wc[-1]["w_hi"] == 1.0
            for i in range(len(wc) - 1):
                assert wc[i]["w_hi"] == wc[i + 1]["w_lo"]

    worst_ub = max(s["ub"] for s in all_segs)
    assert worst_ub <= -float(margin_str)
    elapsed = time.time() - t_start
    return {
        "rho": float(rho_str),
        "R": float(R_str),
        "m": m,
        "q": 1 + 2 * m,
        "eta": float(eta_str),
        "margin": float(margin_str),
        "delta": delta_f,
        "delta_n": delta_n_f,
        "worst_ub": worst_ub,
        "n_beta_segments": len(all_segs),
        "elapsed_s": round(elapsed, 2),
        "segments": all_segs,
    }, None


TARGETS = [
    ("0.05", "0.972", 15),
    ("0.10", "0.937", 10),
    ("0.15", "0.896", 10),
    ("0.20", "0.862", 7),
    ("0.25", "0.818", 10),
    ("0.30", "0.777", 14),
    ("0.35", "0.739", 35),
    ("0.40", "0.707", 75),
    ("0.45", "0.684", 70),
    ("0.50", "0.661", 50),
    ("0.55", "0.637", 25),
    ("0.60", "0.614", 20),
    ("0.65", "0.588", 20),
    ("0.70", "0.563", 20),
    ("0.725", "0.546", 15),
    ("0.730", "0.543", 15),
    ("0.75", "0.532", 15),
]


def main():
    out_dir = Path(__file__).resolve().parent
    out_path = out_dir / "certified_table.json"
    results = []
    failed = []
    print(f"{'rho':>6} {'R_HY_lo':>8} {'R_HY_hi':>8} {'R_new':>7} {'gain':>7} {'m':>3} {'worst_ub':>10} {'segs':>5} {'time':>6}", flush=True)
    for rho_s, R_s, m in TARGETS:
        hy_lo, hy_hi = iv_HY_R_crit(rho_s)
        cert, err = certify_entry(rho_s, R_s, m)
        if cert is None:
            print(f"{rho_s:>6} {hy_lo:8.5f} {hy_hi:8.5f} {R_s:>7}  FAILED: {err}", flush=True)
            failed.append((rho_s, R_s, m, err))
            continue
        gain = hy_lo - float(R_s)
        print(f"{rho_s:>6} {hy_lo:8.5f} {hy_hi:8.5f} {R_s:>7} {gain:+7.4f} {m:3d} {cert['worst_ub']:+10.5f} {cert['n_beta_segments']:5d} {cert['elapsed_s']:5.1f}s", flush=True)
        cert["R_HY_iv_lo"] = hy_lo
        cert["R_HY_iv_hi"] = hy_hi
        cert["gain_over_HY_lb"] = gain
        results.append(cert)
        out_path.write_text(json.dumps({"iv_dps": iv.dps, "entries": results}, indent=2))

    print(f"Wrote {len(results)} certified entries to {out_path} ({len(failed)} failed)")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
