#!/usr/bin/env python3
"""
Rigorous, solver-free interval-arithmetic verification of the continuous dual
certificate spec_dual_q05.json for the special-branch infimum V_inf^spec(P_{1/20}).

Theorem (weak duality for the special branch p(S)1 = 0):
For any finite exact realization (alpha, beta, L, t) on the special branch p(S)1 = 0
with exits t_i in [0, H_q], q = 1/20, r = (1+q)/3, b = 2q/(1+q),
  sigma >= r * (mu0 + b * mu1)
provided:
  (B) For all t in (0, H_q]: Phi(u_bd(t), v_bd(t)) <= 0,
      where u_bd(t) = mu0 + mu1*t + phi(t), v_bd(t) = -phi(t) - psi(t)*p(t)/t;
      and psi(0) > 0 (so at t=0, alpha_i=0 for finite sigma and -psi(0)*c*beta_i <= 0).
  (I) For all t, t' in [0, H_q): Phi(u_in(t, t'), v_in(t, t')) <= 0,
      where u_in(t, t') = phi(t') - phi(t) + psi(t)*(t' - t), v_in(t, t') = u_in(t', t).
      (Note t_i = H_q is impossible in an irreducible realization since p(H_q)=0 forces L_{ij}=0.)
Here Phi(u, v) = sup_{k > 0} [u*k + v - (k-1)*log(k)].
"""
import json, math, sys, os
from fractions import Fraction as Fr
import numpy as np
from mpmath import iv, mp

iv.dps = 30
mp.dps = 30

def iv_lo(x): return mp.make_mpf(iv.mpf(x)._mpi_[0])
def iv_hi(x): return mp.make_mpf(iv.mpf(x)._mpi_[1])

def iv_frac(s):
    f = Fr(s)
    return iv.mpf(f.numerator) / iv.mpf(f.denominator)

def bracket_w_single(r_val):
    r_iv = iv.mpf(r_val)
    if r_val > 5:
        w0 = r_val - mp.log(r_val)
    elif r_val < 0:
        w0 = mp.exp(r_val)
    else:
        w0 = mp.mpf(1)
    w = mp.mpf(w0)
    for _ in range(25):
        fw = mp.log(w) + w - r_val
        w_new = w - fw / (1/w + 1)
        w = w * mp.mpf('0.5') if w_new <= 0 else w_new
        if abs(fw) < mp.mpf('1e-14') * max(mp.mpf(1), abs(r_val)):
            break
    eps = mp.mpf('1e-10') * max(mp.mpf(1), abs(w))
    w_lo = w * mp.mpf('0.5') if w - eps <= 0 else w - eps
    w_hi = w + eps
    while iv_hi(iv.log(iv.mpf(w_lo)) + iv.mpf(w_lo)) > iv_lo(r_iv):
        eps *= 10
        w_lo = w * mp.mpf('0.5') if w - eps <= 0 else w - eps
        if w_lo < eps * mp.mpf('1e-5'): w = w_lo
    eps_hi = max(eps, mp.mpf('1e-10') * max(mp.mpf(1), abs(w)))
    while iv_lo(iv.log(iv.mpf(w_hi)) + iv.mpf(w_hi)) < iv_hi(r_iv):
        eps_hi *= 10
        w_hi = w + eps_hi
    return iv.mpf([w_lo, w_hi])

def k_star_iv(u_lo, u_hi):
    """Rigorous enclosure of k*(u) = 1/W_0(e^{1-u}) = dPhi/du for u in [u_lo, u_hi].
    Since w = W_0(e^{1-u}) is strictly decreasing in u, k* = 1/w is strictly increasing in u."""
    w_at_lo = bracket_w_single(iv_hi(iv.mpf(1) - iv.mpf(u_lo)))
    w_at_hi = bracket_w_single(iv_lo(iv.mpf(1) - iv.mpf(u_hi)))
    return iv.mpf([iv_lo(iv.mpf(1) / iv.mpf(iv_hi(w_at_lo))),
                   iv_hi(iv.mpf(1) / iv.mpf(iv_lo(w_at_hi)))])

def phi_upper(u_hi, v_hi):
    """Rigorous upper bound on Phi(u, v) for all u <= u_hi, v <= v_hi.
    Since Phi(u, v) = u + v + w + 1/w - 2 where w = W_0(exp(1 - u)) satisfies
    log(w) + w = 1 - u, we bound w in an interval [w_lo, w_hi] using monotone f(w) = log(w)+w."""
    u = iv.mpf(u_hi)
    v = iv.mpf(v_hi)
    if u_hi <= 0 and v_hi < 0:
        return iv_hi(v)
    rhs = 1 - u
    r_lo, r_hi = iv_lo(rhs), iv_hi(rhs)
    w1 = bracket_w_single(r_lo)
    w_iv = w1 if r_lo == r_hi else iv.mpf([min(iv_lo(w1), iv_lo(bracket_w_single(r_hi))),
                                           max(iv_hi(w1), iv_hi(bracket_w_single(r_hi)))])
    return iv_hi(u + v + w_iv + 1 / w_iv - 2)

def diag_C4_iv(Y_max):
    """Rigorous upper bound C4 on (e^y + e^{-y} - 2 - u(y)^2/4 - u(y)^3/16) / u(y)^4
    for all |y| <= Y_max (with u(y) = 1 + y - e^{-y}, Y_max <= 0.15).
    Proof: h(y) = e^y + e^{-y} - 2 - u^2/4 - u^3/16 satisfies h(0)=h'(0)=h''(0)=h'''(0)=0,
    so by Lagrange remainder h(y) = (y^4/24) h''''(zeta) for some zeta in [-Y_max, Y_max].
    And |u(y)/y| >= 2 - Y_max/2 >= 1.8 for |y| <= 0.15."""
    y = iv.mpf([-Y_max, Y_max])
    em = iv.exp(-y)
    ep = iv.exp(y)
    u = 1 + y - em
    u1 = 1 + em
    u2 = -em
    u3 = em
    u4 = -em
    # f'''' = e^y + e^{-y}
    # (u^2)'''' = 2*(u*u4 + 4*u1*u3 + 3*u2^2)
    d4_u2 = 2 * (u * u4 + 4 * u1 * u3 + 3 * u2 * u2)
    # (u^3)' = 3*u^2*u1
    # (u^3)'' = 6*u*u1^2 + 3*u^2*u2
    # (u^3)''' = 6*u1^3 + 18*u*u1*u2 + 3*u^2*u3
    # (u^3)'''' = 36*u1^2*u2 + 18*u1^2*u2 + 18*u*u2^2 + 18*u*u1*u3 + 6*u*u1*u3 + 3*u^2*u4
    #           = 54*u1^2*u2 + 18*u*u2^2 + 24*u*u1*u3 + 3*u^2*u4
    d4_u3 = 54 * u1 * u1 * u2 + 18 * u * u2 * u2 + 24 * u * u1 * u3 + 3 * u * u * u4
    h4 = (ep + em) - d4_u2 / 4 - d4_u3 / 16
    assert Y_max <= mp.mpf('0.15')
    assert iv_lo(1 + iv.mpf(Y_max) - iv.exp(-iv.mpf(Y_max))) >= mp.mpf('1.8') * Y_max
    assert iv_hi(1 - iv.mpf(Y_max) - iv.exp(iv.mpf(Y_max))) <= -mp.mpf('1.8') * Y_max
    return iv_hi(iv.mpf(iv_hi(h4)) / 24 / (iv.mpf('1.8') ** 4))

def phi_taylor_diag_check(t_lo, t_hi, cov_lo, cov_hi, eps_max, C4,
                          psi_fn, dpsi_fn, d2psi_fn, d3psi_fn,
                          dphi_fn, d2phi_fn, d3phi_fn):
    """Rigorous 3rd-order Taylor check proving Phi_in(t, t+Delta) <= 0 for all
    t in [t_lo, t_hi] and |Delta| <= eps_max with t+Delta in [cov_lo, cov_hi]."""
    It = iv.mpf([t_lo, t_hi])
    Ic = iv.mpf([cov_lo, cov_hi])
    A_iv = dphi_fn(It) + psi_fn(It)
    B_iv = d2phi_fn(It) * iv.mpf('0.5')
    dpsi_iv = dpsi_fn(It)
    d2psi_iv = d2psi_fn(It)
    Eu_hi = max(abs(iv_lo(d3phi_fn(Ic))), abs(iv_hi(d3phi_fn(Ic)))) / 6
    Ep_hi = max(abs(iv_lo(d3psi_fn(Ic))), abs(iv_hi(d3psi_fn(Ic)))) / 6
    A_hi = max(abs(iv_lo(A_iv)), abs(iv_hi(A_iv)))
    B_hi = max(abs(iv_lo(B_iv)), abs(iv_hi(B_iv)))
    r_hi = B_hi + eps_max * Eu_hi
    U2 = eps_max * (A_hi + eps_max * r_hi)
    if U2 > mp.mpf('0.27'):
        return False, float(-U2)
    # Centered enclosure for c0(t) = psi'(t) - A(t)^2 / 4 (avoids dependency loss between psi' and A!)
    tm = iv.mpf(mp.mpf('0.5') * (t_lo + t_hi))
    hw = iv.mpf(mp.mpf('0.5') * (t_hi - t_lo))
    A_m = dphi_fn(tm) + psi_fn(tm)
    c0_m = dpsi_fn(tm) - A_m * A_m / 4
    dA_iv = d2phi_fn(It) + dpsi_iv
    dc0_iv = d2psi_iv - A_iv * dA_iv / 2
    c0_lo = iv_lo(c0_m) - iv_hi(hw) * max(abs(iv_lo(dc0_iv)), abs(iv_hi(dc0_iv)))
    c1_iv = -d2psi_iv / 2 + A_iv * B_iv / 2 + (A_iv * A_iv * A_iv) / 16
    c1_hi = max(abs(iv_lo(c1_iv)), abs(iv_hi(c1_iv)))
    R2 = (Ep_hi
          + (r_hi * r_hi) / 4 + A_hi * Eu_hi / 2
          + (3 * A_hi * A_hi * r_hi + 3 * A_hi * eps_max * r_hi * r_hi + eps_max * eps_max * r_hi ** 3) / 16
          + C4 * (A_hi + eps_max * r_hi) ** 4)
    slack = c0_lo - eps_max * c1_hi - eps_max * eps_max * R2
    return (slack > 0), float(slack)

def _iv_add(a, b): return (a[0] + b[0] - 1e-14 * (np.abs(a[0]) + np.abs(b[0]) + 1e-300),
                           a[1] + b[1] + 1e-14 * (np.abs(a[1]) + np.abs(b[1]) + 1e-300))
def _iv_sub(a, b): return (a[0] - b[1] - 1e-14 * (np.abs(a[0]) + np.abs(b[1]) + 1e-300),
                           a[1] - b[0] + 1e-14 * (np.abs(a[1]) + np.abs(b[0]) + 1e-300))
def _iv_mul(a, b):
    p1 = a[0] * b[0]; p2 = a[0] * b[1]; p3 = a[1] * b[0]; p4 = a[1] * b[1]
    lo = np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))
    hi = np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))
    pad = 1e-14 * (np.maximum(np.abs(lo), np.abs(hi)) + 1e-300)
    return (lo - pad, hi + pad)
def _iv_div(a, b):
    # Requires b[0] > 0 or b[1] < 0 elementwise
    inv = (1.0 / b[1] - 1e-14 * (np.abs(1.0 / b[1]) + 1e-300),
           1.0 / b[0] + 1e-14 * (np.abs(1.0 / b[0]) + 1e-300))
    return _iv_mul(a, inv)
def _iv_exp(a):
    lo = np.exp(np.clip(a[0], -700, 700)); hi = np.exp(np.clip(a[1], -700, 700))
    return (lo * (1.0 - 1e-13), hi * (1.0 + 1e-13))
def _iv_log(a):
    lo = np.log(a[0]); hi = np.log(a[1])
    return (lo - 1e-13 * (1.0 + np.abs(lo)), hi + 1e-13 * (1.0 + np.abs(hi)))

def _iv_poly(coeffs_iv, I):
    # Horner interval evaluation with outward rounding from exact midpoint shift
    # coeffs_iv is list of (lo, hi) pairs
    m = 0.5 * (I[0] + I[1])
    h = np.maximum(m - I[0], I[1] - m)
    M_iv = (m, m)
    H_iv = (-h, h)
    # Build centered Taylor coeffs vectorized over arrays
    n = len(coeffs_iv)
    b = [(np.broadcast_to(c[0], m.shape).copy(), np.broadcast_to(c[1], m.shape).copy()) for c in coeffs_iv]
    tay = [None] * n
    for k in range(n):
        for j in range(n - 2, k - 1, -1):
            b[j] = _iv_add(b[j], _iv_mul(M_iv, b[j + 1]))
        tay[k] = b[k]
    res = tay[0]
    hp = H_iv
    for k in range(1, n):
        res = _iv_add(res, _iv_mul(tay[k], hp))
        if k + 1 < n:
            hp = _iv_mul(hp, H_iv)
    return res

def _iv_kstar_np(u_lo, u_hi):
    # Outward-rounded enclosure of k*(u) = 1/W_0(e^{1-u}) for u in [u_lo, u_hi]
    def bracket_arr(r_lo, r_hi):
        # Solve log(w) + w = r_hi for w_lo, and log(w) + w = r_lo for w_hi
        def solve_r(r):
            w = np.where(r > 5.0, r - np.log(np.maximum(r, 1e-300)),
                         np.where(r < 0.0, np.exp(np.clip(r, -700, 0)), 1.0))
            for _ in range(18):
                fw = np.log(w) + w - r
                wn = w - fw / (1.0 / w + 1.0)
                w = np.where(wn <= 0, 0.5 * w, wn)
            return w
        wl = solve_r(r_hi) * (1.0 - 1e-10)
        wh = solve_r(r_lo) * (1.0 + 1e-10)
        # Rigorous outward loop to guarantee log(wl)+wl <= r_lo and log(wh)+wh >= r_hi
        for _ in range(40):
            bad_l = (np.log(wl) + wl + 1e-13 * (1.0 + np.abs(np.log(wl) + wl))) > r_lo
            bad_h = (np.log(wh) + wh - 1e-13 * (1.0 + np.abs(np.log(wh) + wh))) < r_hi
            if not (np.any(bad_l) or np.any(bad_h)):
                break
            wl = np.where(bad_l, wl * (1.0 - 1e-8), wl)
            wh = np.where(bad_h, wh * (1.0 + 1e-8), wh)
        assert not (np.any((np.log(wl) + wl + 1e-13 * (1.0 + np.abs(np.log(wl) + wl))) > r_lo) or
                    np.any((np.log(wh) + wh - 1e-13 * (1.0 + np.abs(np.log(wh) + wh))) < r_hi))
        return wl, wh
    # w is decreasing in u: w_min = w(u_hi), w_max = w(u_lo)
    # Wait: r = 1 - u, so r_lo(u_hi) = 1 - u_hi - pad, r_hi(u_hi) = 1 - u_hi + pad
    pad_hi = 1e-13 * (1.0 + np.abs(u_hi))
    pad_lo = 1e-13 * (1.0 + np.abs(u_lo))
    wl_at_uhi, _ = bracket_arr(1.0 - u_hi - pad_hi, 1.0 - u_hi + pad_hi)
    _, wh_at_ulo = bracket_arr(1.0 - u_lo - pad_lo, 1.0 - u_lo + pad_lo)
    # Note k* = 1/w, so k_lo = 1/wh_at_ulo, k_hi = 1/wl_at_uhi
    # Also for Phi(u_hi, v_hi), we need w_iv = [wl_at_uhi, wh_at_uhi]
    return (1.0 / wh_at_ulo * (1.0 - 1e-13), 1.0 / wl_at_uhi * (1.0 + 1e-13))

def _iv_phi_upper_np(u_hi, v_hi):
    r_lo = 1.0 - u_hi - 1e-13 * (1.0 + np.abs(u_hi))
    r_hi = 1.0 - u_hi + 1e-13 * (1.0 + np.abs(u_hi))
    w = np.where(r_lo > 5.0, r_lo - np.log(np.maximum(r_lo, 1e-300)),
                 np.where(r_lo < 0.0, np.exp(np.clip(r_lo, -700, 0)), 1.0))
    for _ in range(18):
        fw = np.log(w) + w - 0.5 * (r_lo + r_hi)
        wn = w - fw / (1.0 / w + 1.0)
        w = np.where(wn <= 0, 0.5 * w, wn)
    wl = w * (1.0 - 1e-10); wh = w * (1.0 + 1e-10)
    for _ in range(40):
        bad_l = (np.log(wl) + wl + 1e-13 * (1.0 + np.abs(np.log(wl) + wl))) > r_lo
        bad_h = (np.log(wh) + wh - 1e-13 * (1.0 + np.abs(np.log(wh) + wh))) < r_hi
        if not (np.any(bad_l) or np.any(bad_h)):
            break
        wl = np.where(bad_l, wl * (1.0 - 1e-8), wl)
        wh = np.where(bad_h, wh * (1.0 + 1e-8), wh)
    assert not (np.any((np.log(wl) + wl + 1e-13 * (1.0 + np.abs(np.log(wl) + wl))) > r_lo) or
                np.any((np.log(wh) + wh - 1e-13 * (1.0 + np.abs(np.log(wh) + wh))) < r_hi))
    # w + 1/w - 2 <= wh + 1/wl - 2
    res = u_hi + v_hi + wh + 1.0 / wl - 2.0
    pad = 1e-12 * (1.0 + np.abs(u_hi) + np.abs(v_hi) + np.abs(wh) + np.abs(1.0 / wl))
    return res + pad

def bulk_check_iv_np(c_phi, c_dphi, c_d2phi, c_psi0, c_dpsi0, c_d2psi0, Hq_iv, t_end, t_split, t_corner_lo, eps_diag, eps_diag2, corner_lo_glob):
    """Vectorized IEEE-754 outward-rounded interval branch-and-bound on [0, t_end]^2.
    Covers every box not already certified by Corner 2a, Diag1, or Diag2.
    Uses exact 2nd-order centered Taylor on Phi_in(a, b) with exact Hessian via
    dPhi/du = k*(u), dPhi/dv = 1, dk*/du = k*^2/(1+k*).
    Conservative outward margin >= 1e-13 per op (> 400x float64 rounding) and 1e-12 on Phi."""
    to_iv_arr = lambda lst: [(float(iv_lo(x)), float(iv_hi(x))) for x in lst]
    cp = to_iv_arr(c_phi); cdp = to_iv_arr(c_dphi); cd2p = to_iv_arr(c_d2phi)
    cps = to_iv_arr(c_psi0); cdps = to_iv_arr(c_dpsi0); cd2ps = to_iv_arr(c_d2psi0)
    Hq_f = (float(iv_lo(Hq_iv)), float(iv_hi(Hq_iv)))
    def psi_np(I): return _iv_add(_iv_div((4.0, 4.0), _iv_sub(Hq_f, I)), _iv_poly(cps, I))
    def dpsi_np(I):
        d = _iv_sub(Hq_f, I)
        return _iv_add(_iv_div((4.0, 4.0), _iv_mul(d, d)), _iv_poly(cdps, I))
    def d2psi_np(I):
        d = _iv_sub(Hq_f, I); d2 = _iv_mul(d, d)
        return _iv_add(_iv_div((8.0, 8.0), _iv_mul(d2, d)), _iv_poly(cd2ps, I))
    t_end_f = float(t_end); t_sp_f = float(t_split); t_cl_f = float(t_corner_lo)
    ed1 = float(eps_diag); ed2 = float(eps_diag2); cg = float(corner_lo_glob)
    n0 = 64
    edges = np.linspace(0.0, t_end_f, n0 + 1)
    A0, B0 = np.meshgrid(edges[:-1], edges[:-1], indexing='ij')
    A1, B1 = np.meshgrid(edges[1:], edges[1:], indexing='ij')
    a0 = A0.ravel(); a1 = A1.ravel(); b0 = B0.ravel(); b1 = B1.ravel()
    total_checked = 0; max_phi = -np.inf; depth = 0
    while len(a0) > 0:
        eps_box = np.maximum(np.abs(b1 - a0), np.abs(b0 - a1))
        skip = (a0 >= cg) & (b0 >= cg)
        skip |= (a1 <= t_sp_f) & (eps_box <= ed1)
        skip |= (a0 >= t_cl_f) & (b0 >= t_cl_f) & (eps_box <= ed2)
        keep = ~skip
        a0, a1, b0, b1 = a0[keep], a1[keep], b0[keep], b1[keep]
        if len(a0) == 0:
            break
        Ia = (a0, a1); Ib = (b0, b1)
        am = 0.5 * (a0 + a1); bm = 0.5 * (b0 + b1)
        ha = np.maximum(am - a0, a1 - am); hb = np.maximum(bm - b0, b1 - bm)
        Am = (am, am); Bm = (bm, bm)
        # Value & gradient at midpoint (am, bm)
        phi_Am = _iv_poly(cp, Am); phi_Bm = _iv_poly(cp, Bm)
        psi_Am = psi_np(Am); psi_Bm = psi_np(Bm)
        dphi_Am = _iv_poly(cdp, Am); dphi_Bm = _iv_poly(cdp, Bm)
        dpsi_Am = dpsi_np(Am); dpsi_Bm = dpsi_np(Bm)
        dm = _iv_sub(Bm, Am)
        u_m = _iv_add(_iv_sub(phi_Bm, phi_Am), _iv_mul(psi_Am, dm))
        v_m = _iv_sub(_iv_sub(phi_Am, phi_Bm), _iv_mul(psi_Bm, dm))
        phi_m_hi = _iv_phi_upper_np(u_m[1], v_m[1])
        k_m = _iv_kstar_np(u_m[0], u_m[1])
        ua_m = _iv_add(_iv_sub((0.0, 0.0), _iv_add(dphi_Am, psi_Am)), _iv_mul(dpsi_Am, dm))
        ub_m = _iv_add(dphi_Bm, psi_Am)
        va_m = _iv_add(dphi_Am, psi_Bm)
        vb_m = _iv_sub(_iv_sub((0.0, 0.0), _iv_add(dphi_Bm, psi_Bm)), _iv_mul(dpsi_Bm, dm))
        fa_m = _iv_add(_iv_mul(k_m, ua_m), va_m)
        fb_m = _iv_add(_iv_mul(k_m, ub_m), vb_m)
        # Exact Hessian upper bound on Ia x Ib
        dphi_a = _iv_poly(cdp, Ia); dphi_b = _iv_poly(cdp, Ib)
        d2phi_a = _iv_poly(cd2p, Ia); d2phi_b = _iv_poly(cd2p, Ib)
        psi_a = psi_np(Ia); psi_b = psi_np(Ib)
        dpsi_a = dpsi_np(Ia); dpsi_b = dpsi_np(Ib)
        d2psi_a = d2psi_np(Ia); d2psi_b = d2psi_np(Ib)
        dt = _iv_sub(Ib, Ia); neg_dt = _iv_sub(Ia, Ib)
        ua = _iv_add(_iv_sub((0.0, 0.0), _iv_add(dphi_a, psi_a)), _iv_mul(dpsi_a, dt))
        ub = _iv_add(dphi_b, psi_a)
        u_err = (1.0 + 1e-12) * (ha * np.maximum(np.abs(ua[0]), np.abs(ua[1])) + hb * np.maximum(np.abs(ub[0]), np.abs(ub[1]))) + 1e-14
        k_box = _iv_kstar_np(u_m[0] - u_err, u_m[1] + u_err)
        kp_box = _iv_div(_iv_mul(k_box, k_box), _iv_add((1.0, 1.0), k_box))
        uaa = _iv_add(_iv_sub(_iv_sub((0.0, 0.0), d2phi_a), _iv_mul((2.0, 2.0), dpsi_a)), _iv_mul(d2psi_a, dt))
        vbb = _iv_add(_iv_sub(_iv_sub((0.0, 0.0), d2phi_b), _iv_mul((2.0, 2.0), dpsi_b)), _iv_mul(d2psi_b, neg_dt))
        faa = _iv_add(_iv_add(_iv_mul(kp_box, _iv_mul(ua, ua)), _iv_mul(k_box, uaa)), d2phi_a)
        fab = _iv_add(_iv_add(_iv_mul(kp_box, _iv_mul(ua, ub)), _iv_mul(k_box, dpsi_a)), dpsi_b)
        fbb = _iv_add(_iv_add(_iv_mul(kp_box, _iv_mul(ub, ub)), _iv_mul(k_box, d2phi_b)), vbb)
        lin_err = (1.0 + 1e-12) * (ha * np.maximum(np.abs(fa_m[0]), np.abs(fa_m[1])) + hb * np.maximum(np.abs(fb_m[0]), np.abs(fb_m[1]))) + 1e-14
        quad_err = (0.5 + 1e-12) * (
            ha * ha * np.maximum(0.0, faa[1])
            + 2.0 * ha * hb * np.maximum(np.abs(fab[0]), np.abs(fab[1]))
            + hb * hb * np.maximum(0.0, fbb[1])
        ) + 1e-14
        val_t2 = phi_m_hi + lin_err + quad_err + 1e-13 * (1.0 + np.abs(phi_m_hi))
        # Direct bound (tightest for wide boxes far from diagonal)
        phi_Ia = _iv_poly(cp, Ia); phi_Ib = _iv_poly(cp, Ib)
        u_dir = _iv_add(_iv_sub(phi_Ib, phi_Ia), _iv_mul(psi_a, dt))
        v_dir = _iv_sub(_iv_sub(phi_Ia, phi_Ib), _iv_mul(psi_b, dt))
        val_dir = _iv_phi_upper_np(u_dir[1], v_dir[1])
        val = np.minimum(val_t2, val_dir)
        total_checked += len(a0)
        passed = val <= 0.0
        if np.any(passed):
            max_phi = max(max_phi, float(np.max(val[passed])))
        bad = ~passed
        a0, a1, b0, b1 = a0[bad], a1[bad], b0[bad], b1[bad]
        print(f"  [bulk d={depth}] checked={len(passed)}, remaining={len(a0)}" + (f", sample=[{a0[0]:.5f},{a1[0]:.5f}]x[{b0[0]:.5f},{b1[0]:.5f}] val={val[bad][0]:.3e}" if len(a0) > 0 else ""), flush=True)
        if len(a0) > 0:
            depth += 1
            if depth > 12 or len(a0) > 500000:
                raise AssertionError(f"Bulk failed at depth {depth} ({len(a0)} boxes), sample=[{a0[0]:.6f},{a1[0]:.6f}]x[{b0[0]:.6f},{b1[0]:.6f}]")
            am = 0.5 * (a0 + a1); bm = 0.5 * (b0 + b1)
            a0 = np.concatenate([a0, a0, am, am])
            a1 = np.concatenate([am, am, a1, a1])
            b0 = np.concatenate([b0, bm, b0, bm])
            b1 = np.concatenate([bm, b1, bm, b1])
    return total_checked, depth, max_phi

def poly_iv(coeffs, I):
    """Exact centered Taylor enclosure of sum_m coeffs[m]*x^m on interval I = [lo, hi].
    Eliminates cancellation wrapping from large alternating polynomial coefficients."""
    lo, hi = iv_lo(I), iv_hi(I)
    m = iv.mpf(mp.mpf('0.5') * (lo + hi))
    hw = iv.mpf(mp.mpf('0.5') * (hi - lo))
    if iv_hi(hw) == 0:
        acc = iv.mpf(0)
        for c in reversed(coeffs):
            acc = acc * m + c
        return acc
    # Synthetic division (exact Taylor coefficients at midpoint m)
    b = list(coeffs)
    n = len(b)
    taylor = [iv.mpf(0)] * n
    for k in range(n):
        for j in range(n - 2, k - 1, -1):
            b[j] = b[j] + m * b[j + 1]
        taylor[k] = b[k]
    h = iv.mpf([-iv_hi(hw), iv_hi(hw)])
    res = taylor[0]
    hp = h
    for k in range(1, n):
        res = res + taylor[k] * hp
        if k + 1 < n:
            hp = hp * h
    return res

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    d = json.load(open(os.path.join(here, 'spec_dual_q05.json')))
    q = iv_frac(d['q'])
    s = 1 + q; dd = 2*s; c = 1 + q + q*q; b = 2*q/s; r = s/3
    lq = s - iv.sqrt(q)
    Hq = s + iv.sqrt(q)
    mu0 = iv_frac(d['mu0']); mu1 = iv_frac(d['mu1']); phi0 = iv_frac(d['phi0'])
    a = [iv_frac(x) for x in d['a']]; M = len(a) - 1
    g = [iv_frac(x) for x in d['g']]; G = len(g) - 1

    # Precompute exact polynomial coefficient lists (ascending degree)
    c_psi0 = a
    c_dpsi0 = [m * a[m] for m in range(1, M + 1)]
    c_d2psi0 = [m * (m - 1) * a[m] for m in range(2, M + 1)]
    c_g = g
    c_dg = [m * g[m] for m in range(1, G + 1)]
    deg_phi = max(M + 1, G + 2)
    c_phi = [iv.mpf(0)] * (deg_phi + 1)
    c_phi[0] = phi0
    for m in range(M + 1):
        c_phi[m + 1] = c_phi[m + 1] - a[m] / (m + 1)
    for m in range(G + 1):
        c_phi[m + 1] = c_phi[m + 1] - g[m] * Hq / (m + 1)
        c_phi[m + 2] = c_phi[m + 2] + g[m] / (m + 2)
    c_dphi = [m * c_phi[m] for m in range(1, deg_phi + 1)]
    c_d2phi = [m * (m - 1) * c_phi[m] for m in range(2, deg_phi + 1)]
    c_d3phi = [m * (m - 1) * (m - 2) * c_phi[m] for m in range(3, deg_phi + 1)]
    c_d3psi0 = [m * (m - 1) * (m - 2) * a[m] for m in range(3, M + 1)]

    def psi0_fn(t): return poly_iv(c_psi0, t)
    def dpsi0_fn(t): return poly_iv(c_dpsi0, t)
    def d2psi0_fn(t): return poly_iv(c_d2psi0, t)
    def d3psi0_fn(t): return poly_iv(c_d3psi0, t)
    def g_fn(t): return poly_iv(c_g, t)
    def dg_fn(t): return poly_iv(c_dg, t)
    def phi_fn(t): return poly_iv(c_phi, t)
    def dphi_fn(t): return poly_iv(c_dphi, t)
    def d2phi_fn(t): return poly_iv(c_d2phi, t)
    def d3phi_fn(t): return poly_iv(c_d3phi, t)
    def psi_fn(t): return 4/(Hq - t) + psi0_fn(t)
    def dpsi_fn(t): return 4/(Hq - t)**2 + dpsi0_fn(t)
    def d2psi_fn(t): return 8/(Hq - t)**3 + d2psi0_fn(t)
    def d3psi_fn(t): return 24/(Hq - t)**4 + d3psi0_fn(t)
    def p_fn(t): return (t - lq)*(t - Hq)

    lb = r * (mu0 + b * mu1)
    print(f"Certificate objective r*(mu0 + b*mu1) in [{mp.nstr(iv_lo(lb), 14)}, {mp.nstr(iv_hi(lb), 14)}]")

    # 0. Check psi(0) > 0
    psi_0 = psi_fn(iv.mpf(0))
    assert iv_lo(psi_0) > 0, f"psi(0) not positive: {psi_0}"
    print(f"[PASS] psi(0) in [{float(iv_lo(psi_0)):.6f}, {float(iv_hi(psi_0)):.6f}] > 0")

    # 1. Boundary check on (0, H_q]
    t_zero = mp.mpf('0.005')
    I0 = iv.mpf([0, t_zero])
    u0_hi = iv_hi(mu0 + mu1*I0 + phi_fn(I0))
    psi_I0_lo = iv_lo(psi_fn(I0))
    assert psi_I0_lo > 0
    v0_hi = iv_hi(-phi_fn(I0)) - psi_I0_lo * iv_lo(p_fn(iv.mpf(t_zero))) / t_zero
    phi_z = phi_upper(u0_hi, v0_hi)
    assert phi_z < 0, f"Boundary near 0 failed: {phi_z}"
    print(f"[PASS] Boundary (0, 0.005]: max Phi <= {float(phi_z):.6e} < 0")

    Hq_lo, Hq_hi = iv_lo(Hq), iv_hi(Hq)
    def du_bd_fn(t): return mu1 + dphi_fn(t)
    def dv_bd_fn(t):
        return -dphi_fn(t) + 4*lq/(t*t) - dpsi0_fn(t)*(t - dd + c/t) - psi0_fn(t)*(1 - c/(t*t))
    bd_stack = [(t_zero + (Hq_hi - t_zero)*k/200, t_zero + (Hq_hi - t_zero)*(k+1)/200, 0) for k in range(200)]
    max_bd = mp.mpf('-inf'); n_bd = 0
    while bd_stack:
        ta, tb, dep = bd_stack.pop()
        tm = mp.mpf('0.5') * (ta + tb); hw = mp.mpf('0.5') * (tb - ta)
        I = iv.mpf([ta, tb]); Im = iv.mpf(tm)
        ph_m = phi_fn(Im)
        u_m = mu0 + mu1*Im + ph_m
        v_m = -ph_m + 4*(Im - lq)/Im - psi0_fn(Im)*(p_fn(Im)/Im)
        du_I = du_bd_fn(I); dv_I = dv_bd_fn(I)
        u_hi = iv_hi(u_m) + hw * max(abs(iv_lo(du_I)), abs(iv_hi(du_I)))
        v_hi = iv_hi(v_m) + hw * max(abs(iv_lo(dv_I)), abs(iv_hi(dv_I)))
        val = phi_upper(u_hi, v_hi)
        n_bd += 1
        if val < 0:
            if val > max_bd: max_bd = val
            continue
        if dep >= 22:
            raise AssertionError(f"Boundary [{float(ta):.6f}, {float(tb):.6f}] failed: val={float(val):.3e}")
        bd_stack.append((ta, tm, dep+1))
        bd_stack.append((tm, tb, dep+1))
    print(f"[PASS] Boundary [0.005, H_q] ({n_bd} adaptive intervals): max Phi <= {float(max_bd):.6e} < 0")

    # 2. Internal check on [0, H_q)^2
    # 2a. Corner [H_q - delta, H_q)^2: exact all-k>0 proof (no Taylor truncation needed!).
    # Write t = H_q - s, t' = H_q - s' with s, s' in (0, delta], D = t' - t = s - s', k = w^2 (w > 0).
    # Splitting psi(t) = 4/(H_q-t) + psi0(t) gives:
    #   u_in(t,t')*k + v_in(t,t') - (k-1)*log(k) = T_pole + T_rem,
    # where
    #   T_pole = 4*(w-1)^2 - 4*(w*s' - s)^2/(s*s') - (k-1)*log(k) <= -4*(w*s' - s)^2/(s*s')
    #            (since (e^{2x}-1)*2x - 4*(e^x-1)^2 = 4*(e^{2x}-1)*(x/2 - tanh(x/2)) >= 0),
    # and, with g in [g_min, g_max] and psi0' in [c_p, P_1] on [H_q - delta, H_q],
    #   u0 = -D * ((s+s')/2) * g_bar - (D^2/2) * p_bar,   u0 + v0 = -D^2 * p_tilde,
    #   T_rem = -(k-1)*D*((s+s')/2)*g_bar - D^2*(p_tilde + (k-1)*p_bar/2).
    # Conditions: g_min > 0, c_p > 0, 2*c_p >= P_1, g_max * delta^2 <= 4.
    # Then the quadratic term in D is always <= 0 (since p_tilde + (k-1)*p_bar/2 >= c_p - P_1/2 >= 0).
    # If (w-1)*D >= 0, the g_bar term is <= 0 too, so T_pole + T_rem <= 0.
    # If w > 1 and D < 0 (s' > s, |D| < s'):
    #   4*(w*s'-s)^2/(s*s') = 4*(w-1)^2*s'/s + 8*(w-1)*|D|/s + 4*D^2/(s*s'),
    #   while (w^2-1)*|D|*delta*g_max <= ((w-1)^2*s' + 2*(w-1)*|D|)*delta*g_max <= 4*(w-1)^2*s'/s + 8*(w-1)*|D|/s.
    # If 0 < w < 1 and D > 0 (s > s'):
    #   4*(s-w*s')^2/(s*s') = 4*(1-w)^2*s'/s + 8*(1-w)*D/s + 4*D^2/(s*s'),
    #   while (1-w^2)*D*delta*g_max <= 2*(1-w)*D*delta*g_max <= 8*(1-w)*D/s.
    delta = mp.mpf('0.04')
    n_corner = 500
    g_min = mp.mpf('inf'); g_max = mp.mpf('-inf')
    c_p = mp.mpf('inf'); P_1 = mp.mpf('-inf')
    for k in range(n_corner):
        ta = Hq_lo - delta + (Hq_hi - (Hq_lo - delta)) * k / n_corner
        tb = Hq_lo - delta + (Hq_hi - (Hq_lo - delta)) * (k + 1) / n_corner
        Ic = iv.mpf([ta, tb])
        g_I = g_fn(Ic); dp_I = dpsi0_fn(Ic)
        g_min = min(g_min, iv_lo(g_I)); g_max = max(g_max, iv_hi(g_I))
        c_p = min(c_p, iv_lo(dp_I)); P_1 = max(P_1, iv_hi(dp_I))
    assert g_min > 0, f"Corner g_min <= 0: {g_min}"
    assert c_p > 0 and 2*c_p >= P_1, f"Corner psi0' fail: c_p={c_p}, P_1={P_1}"
    delta_hi = Hq_hi - (Hq_lo - delta)
    assert g_max * delta_hi * delta_hi <= 4, f"Corner g_max*delta^2 > 4: {g_max*delta_hi**2}"
    print(f"[PASS] Internal Corner [H_q-{float(delta)}, H_q)^2 ({n_corner} slices): g in [{float(g_min):.4f}, {float(g_max):.4f}], psi0' in [{float(c_p):.4f}, {float(P_1):.4f}], 2*c_p-P_1={float(2*c_p-P_1):.4e} >= 0, g_max*del^2={float(g_max*delta_hi**2):.4e} <= 4")

    # 2b. Cross strips: [0, H_q-delta] x [H_q-delta/2, H_q) and its transpose (adaptive pair subdivision)
    # Note for t_b in [b0, b1] subset [t_near, H_q), H_q - t_b <= H_q - b0, so psi(t_b) >= 4/(H_q-b0) + min psi0([b0,b1]).
    t_cut = Hq_lo - delta
    t_near = Hq_lo - delta/2
    n_left, n_right = 60, 20
    max_cross = mp.mpf('-inf'); n_cross = 0
    cross_stack = []
    for i in range(n_left):
        a0, a1 = t_cut * i / n_left, t_cut * (i + 1) / n_left
        for j in range(n_right):
            b0 = t_near + (Hq_hi - t_near) * j / n_right
            b1 = t_near + (Hq_hi - t_near) * (j + 1) / n_right
            cross_stack.append((a0, a1, b0, b1, 0))
    while cross_stack:
        a0, a1, b0, b1, dep = cross_stack.pop()
        Ia = iv.mpf([a0, a1]); Ib = iv.mpf([b0, b1])
        phi_a = phi_fn(Ia); psi_a = psi_fn(Ia)
        phi_b = phi_fn(Ib); psi0_b = psi0_fn(Ib)
        s_b_hi = Hq_hi - b0
        psi_b_lo = iv_lo(iv.mpf(4) / iv.mpf(s_b_hi) + psi0_b)
        assert psi_b_lo >= 0, f"Cross strip psi_b_lo < 0: {psi_b_lo}"
        dt = Ib - Ia
        dt_lo = iv_lo(dt)
        assert dt_lo > 0
        u_hi = iv_hi(phi_b - phi_a + psi_a * dt)
        v_hi = iv_hi(phi_a - phi_b - iv.mpf(psi_b_lo) * iv.mpf(dt_lo))
        val_ab = phi_upper(u_hi, v_hi)
        val_ba = phi_upper(v_hi, u_hi)
        mval = max(val_ab, val_ba)
        n_cross += 1
        if mval < 0:
            if mval > max_cross:
                max_cross = mval
            continue
        if dep >= 14:
            raise AssertionError(f"Cross strip failed at depth {dep}: {mval} (u_hi={u_hi}, v_hi={v_hi}, Ia={Ia}, Ib={Ib})")
        if (a1 - a0) >= (b1 - b0):
            am = mp.mpf('0.5') * (a0 + a1)
            cross_stack.append((a0, am, b0, b1, dep + 1))
            cross_stack.append((am, a1, b0, b1, dep + 1))
        else:
            bm = mp.mpf('0.5') * (b0 + b1)
            cross_stack.append((a0, a1, b0, bm, dep + 1))
            cross_stack.append((a0, a1, bm, b1, dep + 1))
    print(f"[PASS] Internal Cross strips ({n_cross} boxes, gap >= {float(t_near-t_cut):.4f}): max Phi <= {float(max_cross):.6e} < 0")

    t_end = t_near
    eps_diag = mp.mpf('0.002')
    t_split = mp.mpf('1.11')
    t_corner_lo = mp.mpf('1.108')
    C4 = diag_C4_iv(mp.mpf('0.15'))
    # 2c-i. Diagonal band |t'-t| <= eps_diag on [0, t_split] via 3rd-order Taylor
    n_diag1 = 2000
    min_slack = mp.mpf('inf')
    for k in range(n_diag1):
        ta = t_split * k / n_diag1
        tb = t_split * (k + 1) / n_diag1
        cov_a = max(mp.mpf(0), ta - eps_diag)
        cov_b = min(t_end, tb + eps_diag)
        ok, sl = phi_taylor_diag_check(ta, tb, cov_a, cov_b, eps_diag, C4,
                                       psi_fn, dpsi_fn, d2psi_fn, d3psi_fn,
                                       dphi_fn, d2phi_fn, d3phi_fn)
        if not ok:
            print(f"[FAIL] Diag1 slice {k} [{float(ta):.4f},{float(tb):.4f}]: slack={sl}")
            sys.exit(1)
        if sl < min_slack: min_slack = sl
    print(f"[PASS] Internal Diag1 [0, {float(t_split):.5f}] (|t'-t|<={float(eps_diag)}, {n_diag1} slices, C4={float(C4):.4f}): min slack = {float(min_slack):.6e} > 0", flush=True)
    # 2c-ii. Diagonal band |t'-t| <= eps_diag2 on [t_corner_lo, t_end] via exact local Corner 2a lemma
    eps_diag2 = mp.mpf('0.006')
    n_diag2 = 100
    min_loc = mp.mpf('inf')
    for k in range(n_diag2):
        ta = t_corner_lo + (t_end - t_corner_lo) * k / n_diag2
        tb = t_corner_lo + (t_end - t_corner_lo) * (k + 1) / n_diag2
        cov_a = max(mp.mpf(0), ta - eps_diag2)
        cov_b = min(t_end, tb + eps_diag2)
        gm = mp.mpf('inf'); gM = mp.mpf('-inf'); cp = mp.mpf('inf'); P1 = mp.mpf('-inf')
        for ks in range(4):
            Is = iv.mpf([cov_a + (cov_b - cov_a) * ks / 4, cov_a + (cov_b - cov_a) * (ks + 1) / 4])
            g_s = g_fn(Is); dp_s = dpsi0_fn(Is)
            gm = min(gm, iv_lo(g_s)); gM = max(gM, iv_hi(g_s))
            cp = min(cp, iv_lo(dp_s)); P1 = max(P1, iv_hi(dp_s))
        s_hi = Hq_hi - cov_a
        assert gm > 0 and cp > 0 and 2 * cp >= P1 and gM * s_hi * s_hi <= 4, (
            f"Diag2 slice {k} [{float(cov_a):.5f},{float(cov_b):.5f}] fail: g=[{float(gm):.4f},{float(gM):.4f}], dp=[{float(cp):.4f},{float(P1):.4f}]")
        min_loc = min(min_loc, gm, 2 * cp - P1)
    print(f"[PASS] Internal Diag2 [{float(t_corner_lo):.5f}, {float(t_end):.5f}] (|t'-t|<={float(eps_diag2)}, {n_diag2} slices, exact pole-split): min margin = {float(min_loc):.6e} > 0", flush=True)

    n_checked, max_depth, max_bulk = bulk_check_iv_np(
        c_phi, c_dphi, c_d2phi, c_psi0, c_dpsi0, c_d2psi0, Hq,
        np.nextafter(float(t_end), np.inf),
        np.nextafter(float(t_split), -np.inf),
        np.nextafter(float(t_corner_lo), np.inf),
        np.nextafter(float(eps_diag), -np.inf),
        np.nextafter(float(eps_diag2), -np.inf),
        np.nextafter(float(Hq_lo - delta), np.inf),
    )
    print(f"[PASS] Internal Bulk [0, {float(t_end):.5f}]^2 (vectorized outward-rounded float64 intervals, >=1e-13/op): {n_checked} boxes, max_depth={max_depth}, max Phi <= {max_bulk:.6e} <= 0", flush=True)
    print(f"\nALL CHECKS PASSED: V_inf^spec(P_1/20) >= {mp.nstr(iv_lo(lb), 12)} (CERTIFIED: 30-digit mpmath.iv + outward-rounded float64 bulk)")

if __name__ == '__main__':
    main()
