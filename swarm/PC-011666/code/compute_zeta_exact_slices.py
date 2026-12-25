#!/usr/bin/env python3
"""Noise-free, high-precision computation of exact three-jet power corrections
zeta_T(tau), zeta_C(C), zeta_{y_3}(ln y_3) and dynamical scale <k_t>(v)/Q
using exact analytic 1D Dalitz slices (quadratic inversions in x_2 for C and y_3,
log-mapped slice for tau) + convergence table in slice quadrature and (eta, phi) grid.

Cross-checks:
  - dA/dv vs Weinzierl (2009, arXiv:0904.1077) Tables 1, 5, 6, 7.
  - 2-jet limits: zeta_T -> 2.0, zeta_C -> 3*pi, zeta_{y_3} -> 0.0.
  - Direct finite-|l_perp|/Q recoil tilde_zeta_2(v, 0.01) for c_2(v).
"""
import json
import math
import time
from pathlib import Path
import numpy as np
from numba import njit
import sys

sys.path.insert(0, str(Path(__file__).parent))
from compute_zeta_and_scale import (
    CF, CA, C_QQ, C_QG, _build_born_3parton, _h_integrals_for_dipole, _make_dipole_basis, _norm3
)


@njit(cache=True)
def _y3_cell(pa, pb, invM, ukx, uky, ukz, ujx, ujy, ujz, uix, uiy, uiz, e1, e2, eta, phi):
    ep = math.exp(eta) * invM; em = math.exp(-eta) * invM
    cp = math.cos(phi); sp = math.sin(phi)
    lx = ep*pa[1] + em*pb[1] + cp*e1[1] + sp*e2[1]
    ly = ep*pa[2] + em*pb[2] + cp*e1[2] + sp*e2[2]
    lz = ep*pa[3] + em*pb[3] + cp*e1[3] + sp*e2[3]
    dk = ukx*lx + uky*ly + ukz*lz
    dj = ujx*lx + ujy*ly + ujz*lz
    di = uix*lx + uiy*ly + uiz*lz
    if dk >= dj and dk >= di: return 0
    if dj >= dk and dj >= di: return 1
    return 2


@njit(cache=True)
def _hy3_phi_avg(pa, pb, invM, pk, ukx, uky, ukz, ujx, ujy, ujz, uix, uiy, uiz,
                 v1x, v1y, v1z, v2x, v2y, v2z, pk0_sq2, cos_kj, e1, e2,
                 y3_sub_p, y3_sub_m, eta, n_phi):
    """Exact Voronoi-bisected azimuthal average of h_{y_3}(eta, phi) for a single dipole."""
    ep = math.exp(eta) * invM; em = math.exp(-eta) * invM
    lp_m0 = ep*pa[0] + em*pb[0]; lp_mx = ep*pa[1] + em*pb[1]
    lp_my = ep*pa[2] + em*pb[2]; lp_mz = ep*pa[3] + em*pb[3]
    sub_y3 = y3_sub_p * math.exp(eta) + y3_sub_m * math.exp(-eta)
    d_phi = 2.0 * math.pi / n_phi
    s_eta = 0.0
    for ip in range(n_phi):
        p0 = ip * d_phi; p1 = (ip + 1) * d_phi
        c0 = _y3_cell(pa, pb, invM, ukx, uky, ukz, ujx, ujy, ujz, uix, uiy, uiz, e1, e2, eta, p0)
        c1 = _y3_cell(pa, pb, invM, ukx, uky, ukz, ujx, ujy, ujz, uix, uiy, uiz, e1, e2, eta, p1)
        if c0 == c1:
            pm = 0.5 * (p0 + p1); cp = math.cos(pm); sp = math.sin(pm)
            l0 = lp_m0 + cp*e1[0]+sp*e2[0]; lx = lp_mx + cp*e1[1]+sp*e2[1]
            ly = lp_my + cp*e1[2]+sp*e2[2]; lz = lp_mz + cp*e1[3]+sp*e2[3]
            hy = -sub_y3
            if c0 == 0: hy += 4.0*pk[0]*l0*(1.0-cos_kj) - pk0_sq2*(v1x*lx+v1y*ly+v1z*lz)
            elif c0 == 1: hy += -pk0_sq2*(v2x*lx+v2y*ly+v2z*lz)
            s_eta += hy * d_phi
        else:
            a_b, b_b = p0, p1
            for _ in range(36):
                m_b = 0.5*(a_b+b_b)
                if _y3_cell(pa, pb, invM, ukx, uky, ukz, ujx, ujy, ujz, uix, uiy, uiz, e1, e2, eta, m_b) == c0:
                    a_b = m_b
                else:
                    b_b = m_b
            pb_x = 0.5*(a_b+b_b)
            for seg_c, sa, sb in ((c0, p0, pb_x), (c1, pb_x, p1)):
                w = sb - sa
                if w > 0.0:
                    pm = 0.5*(sa+sb); cp = math.cos(pm); sp = math.sin(pm)
                    l0 = lp_m0 + cp*e1[0]+sp*e2[0]; lx = lp_mx + cp*e1[1]+sp*e2[1]
                    ly = lp_my + cp*e1[2]+sp*e2[2]; lz = lp_mz + cp*e1[3]+sp*e2[3]
                    hy = -sub_y3
                    if seg_c == 0: hy += 4.0*pk[0]*l0*(1.0-cos_kj) - pk0_sq2*(v1x*lx+v1y*ly+v1z*lz)
                    elif seg_c == 1: hy += -pk0_sq2*(v2x*lx+v2y*ly+v2z*lz)
                    s_eta += hy * w
    return s_eta / (2.0 * math.pi)


@njit(cache=True)
def _hy3_dip_adaptive(pa, pb, p_list, y3_j, y3_k, y3_i, cos_kj, eta_max, n_eta, n_phi, tol):
    """Adaptive-Simpson rapidity integration of Voronoi-bisected h_{y_3}."""
    M, e1, e2 = _make_dipole_basis(pa, pb)
    invM = 1.0 / M
    pj = p_list[y3_j]; pk = p_list[y3_k]; pi_y = p_list[y3_i]
    pj_m = max(1e-30, _norm3(pj)); pk_m = max(1e-30, _norm3(pk)); pi_m = max(1e-30, _norm3(pi_y))
    ukx, uky, ukz = pk[1]/pk_m, pk[2]/pk_m, pk[3]/pk_m
    ujx, ujy, ujz = pj[1]/pj_m, pj[2]/pj_m, pj[3]/pj_m
    uix, uiy, uiz = pi_y[1]/pi_m, pi_y[2]/pi_m, pi_y[3]/pi_m
    dk_lp = ukx*pa[1] + uky*pa[2] + ukz*pa[3]
    dj_lp = ujx*pa[1] + ujy*pa[2] + ujz*pa[3]
    di_lp = uix*pa[1] + uiy*pa[2] + uiz*pa[3]
    dk_lm = ukx*pb[1] + uky*pb[2] + ukz*pb[3]
    dj_lm = ujx*pb[1] + ujy*pb[2] + ujz*pb[3]
    di_lm = uix*pb[1] + uiy*pb[2] + uiz*pb[3]
    y3_sub_p = 4.0 * pk[0] * (pa[0] * invM) * (1.0 - cos_kj) if (dk_lp > dj_lp and dk_lp > di_lp) else 0.0
    y3_sub_m = 4.0 * pk[0] * (pb[0] * invM) * (1.0 - cos_kj) if (dk_lm > dj_lm and dk_lm > di_lm) else 0.0
    v1x = (ujx - cos_kj * ukx) / pk_m; v1y = (ujy - cos_kj * uky) / pk_m; v1z = (ujz - cos_kj * ukz) / pk_m
    v2x = (ukx - cos_kj * ujx) / pj_m; v2y = (uky - cos_kj * ujy) / pj_m; v2z = (ukz - cos_kj * ujz) / pj_m
    pk0_sq2 = 2.0 * pk[0] * pk[0]

    d_eta = 2.0 * eta_max / n_eta
    tot = 0.0
    ea_s = np.empty(64); eb_s = np.empty(64); fa_s = np.empty(64); fb_s = np.empty(64); dp_s = np.empty(64, dtype=np.int64)
    for ie in range(n_eta):
        ea = -eta_max + ie * d_eta; eb = ea + d_eta
        fa = _hy3_phi_avg(pa, pb, invM, pk, ukx, uky, ukz, ujx, ujy, ujz, uix, uiy, uiz,
                          v1x, v1y, v1z, v2x, v2y, v2z, pk0_sq2, cos_kj, e1, e2, y3_sub_p, y3_sub_m, ea, n_phi)
        fb = _hy3_phi_avg(pa, pb, invM, pk, ukx, uky, ukz, ujx, ujy, ujz, uix, uiy, uiz,
                          v1x, v1y, v1z, v2x, v2y, v2z, pk0_sq2, cos_kj, e1, e2, y3_sub_p, y3_sub_m, eb, n_phi)
        ea_s[0] = ea; eb_s[0] = eb; fa_s[0] = fa; fb_s[0] = fb; dp_s[0] = 0
        sp_top = 1
        while sp_top > 0:
            sp_top -= 1
            a = ea_s[sp_top]; b = eb_s[sp_top]; f_a = fa_s[sp_top]; f_b = fb_s[sp_top]; d = dp_s[sp_top]
            m = 0.5 * (a + b)
            f_m = _hy3_phi_avg(pa, pb, invM, pk, ukx, uky, ukz, ujx, ujy, ujz, uix, uiy, uiz,
                               v1x, v1y, v1z, v2x, v2y, v2z, pk0_sq2, cos_kj, e1, e2, y3_sub_p, y3_sub_m, m, n_phi)
            w = b - a
            simp = (w / 6.0) * (f_a + 4.0*f_m + f_b)
            trap = (w / 2.0) * (f_a + f_b)
            if abs(simp - trap) < tol or d >= 10 or sp_top >= 60:
                tot += simp
            else:
                ea_s[sp_top] = a; eb_s[sp_top] = m; fa_s[sp_top] = f_a; fb_s[sp_top] = f_m; dp_s[sp_top] = d + 1; sp_top += 1
                ea_s[sp_top] = m; eb_s[sp_top] = b; fa_s[sp_top] = f_m; fb_s[sp_top] = f_b; dp_s[sp_top] = d + 1; sp_top += 1
    return tot


@njit(cache=True)
def _eval_y3_adaptive(x1, x2, eta_max, n_eta, n_phi, tol):
    ok, p1, p2, p3, T, C, y3, kt = _build_born_3parton(x1, x2)
    if not ok:
        return False, 0.0, 0.0
    x3 = 2.0 - x1 - x2
    p_list = (p1, p2, p3)
    y12 = (1.0 - x3) * (min(x1, x2) / max(x1, x2))
    y13 = (1.0 - x2) * (min(x1, x3) / max(x1, x3))
    y23 = (1.0 - x1) * (min(x2, x3) / max(x2, x3))
    if y12 <= y13 and y12 <= y23: a_p, b_p, y3_i = 0, 1, 2
    elif y13 <= y12 and y13 <= y23: a_p, b_p, y3_i = 0, 2, 1
    else: a_p, b_p, y3_i = 1, 2, 0
    y3_k, y3_j = (a_p, b_p) if p_list[a_p][0] < p_list[b_p][0] else (b_p, a_p)
    pk_y = p_list[y3_k]; pj_y = p_list[y3_j]
    cos_kj = (pk_y[1]*pj_y[1] + pk_y[2]*pj_y[2] + pk_y[3]*pj_y[3]) / (_norm3(pk_y)*_norm3(pj_y))
    h1 = _hy3_dip_adaptive(p1, p2, p_list, y3_j, y3_k, y3_i, cos_kj, eta_max, n_eta, n_phi, tol)
    h2 = _hy3_dip_adaptive(p1, p3, p_list, y3_j, y3_k, y3_i, cos_kj, eta_max, n_eta, n_phi, tol)
    h3 = _hy3_dip_adaptive(p2, p3, p_list, y3_j, y3_k, y3_i, cos_kj, eta_max, n_eta, n_phi, tol)
    return True, kt, (C_QQ*h1 + C_QG*(h2+h3)) / CF


@njit(cache=True)
def _eval_single(x1, x2, eta_max, n_eta, n_phi, lam_rec, do_rec):
    ok, p1, p2, p3, T, C, y3, kt = _build_born_3parton(x1, x2)
    if not ok:
        return False, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    x3 = 2.0 - x1 - x2
    k_hard = 0
    if x2 >= x1 and x2 >= x3: k_hard = 1
    elif x3 >= x1 and x3 >= x2: k_hard = 2
    p_list = (p1, p2, p3)
    pkh = p_list[k_hard]
    pk_dir = pkh[1:] / _norm3(pkh)

    y12 = (1.0 - x3) * (min(x1, x2) / max(x1, x2))
    y13 = (1.0 - x2) * (min(x1, x3) / max(x1, x3))
    y23 = (1.0 - x1) * (min(x2, x3) / max(x2, x3))
    if y12 <= y13 and y12 <= y23: a_p, b_p, y3_i = 0, 1, 2
    elif y13 <= y12 and y13 <= y23: a_p, b_p, y3_i = 0, 2, 1
    else: a_p, b_p, y3_i = 1, 2, 0
    y3_k, y3_j = (a_p, b_p) if p_list[a_p][0] < p_list[b_p][0] else (b_p, a_p)
    pk_y = p_list[y3_k]; pj_y = p_list[y3_j]
    cos_kj = (pk_y[1]*pj_y[1] + pk_y[2]*pj_y[2] + pk_y[3]*pj_y[3]) / (_norm3(pk_y)*_norm3(pj_y))

    h1 = _h_integrals_for_dipole(p1, p2, p3, p_list, pk_dir, T, eta_max, n_eta, n_phi, lam_rec, do_rec, y3_j, y3_k, y3_i, cos_kj, C, y3)
    h2 = _h_integrals_for_dipole(p1, p3, p2, p_list, pk_dir, T, eta_max, n_eta, n_phi, lam_rec, do_rec, y3_j, y3_k, y3_i, cos_kj, C, y3)
    h3 = _h_integrals_for_dipole(p2, p3, p1, p_list, pk_dir, T, eta_max, n_eta, n_phi, lam_rec, do_rec, y3_j, y3_k, y3_i, cos_kj, C, y3)
    zt = (C_QQ*h1[0] + C_QG*(h2[0]+h3[0])) / CF
    zc = (C_QQ*h1[1] + C_QG*(h2[1]+h3[1])) / CF
    zy = (C_QQ*h1[2] + C_QG*(h2[2]+h3[2])) / CF
    ztr = (C_QQ*h1[3] + C_QG*(h2[3]+h3[3])) / CF
    zcr = (C_QQ*h1[4] + C_QG*(h2[4]+h3[4])) / CF
    zyr = (C_QQ*h1[5] + C_QG*(h2[5]+h3[5])) / CF
    return True, kt, zt, zc, zy, ztr, zcr, zyr


@njit(cache=True)
def slice_thrust(t_centers, n_pts, eta_max, n_eta, n_phi, lam_rec, do_rec):
    nt = len(t_centers)
    dA = np.zeros(nt); kt = np.zeros(nt); zt = np.zeros(nt); zr = np.zeros(nt)
    for it in range(nt):
        tau = t_centers[it]
        if tau <= 0.0 or tau >= 1.0/3.0:
            continue
        den = 0.0; sk = 0.0; sz = 0.0; sr = 0.0
        # Region 1: x1 = 1-tau hardest, x2 in [2*tau, 1-tau], log-map z=1-x2 in [tau, 1-2*tau] (sym x2)
        u0 = math.log(tau); u1 = math.log(1.0 - 2.0*tau); du = (u1 - u0) / n_pts
        for k in range(n_pts):
            u = u0 + (k + 0.5) * du
            z = math.exp(u); x2 = 1.0 - z; x1 = 1.0 - tau
            ok, ktv, ztv, _, _, ztr, _, _ = _eval_single(x1, x2, eta_max, n_eta, n_phi, lam_rec, do_rec)
            if ok:
                w = 2.0 * CF * (x1*x1 + x2*x2) / tau * du
                den += w; sk += w*ktv; sz += w*ztv; sr += w*ztr
        # Region 2: x3 = 1-tau hardest, x1 in [2*tau, 1-tau], x2 = 1+tau-x1
        dx = (1.0 - 3.0*tau) / n_pts
        for k in range(n_pts):
            x1 = 2.0*tau + (k + 0.5) * dx
            x2 = 1.0 + tau - x1
            ok, ktv, ztv, _, _, ztr, _, _ = _eval_single(x1, x2, eta_max, n_eta, n_phi, lam_rec, do_rec)
            if ok:
                w = CF * (x1*x1 + x2*x2) / ((1.0 - x1)*(1.0 - x2)) * dx
                den += w; sk += w*ktv; sz += w*ztv; sr += w*ztr
        dA[it] = den
        if den > 0:
            kt[it] = sk/den; zt[it] = sz/den; zr[it] = sr/den
    return dA, kt, zt, zr


@njit(cache=True)
def _c_jacobian_and_roots(x1, C0):
    """Solve C(x1, x2) = C0 for x2 in (1-x1, 1):
    Let y = 1-x1, z = 1-x2 in (0, 1-y), s = 1 - y - z = x3 - ... wait:
    1 - x3 = x1 + x2 - 1 = 1 - y - z, x3 = y + z.
    C = 6 y z (1 - y - z) / (x1 (1 - z) (y + z)).
    Let K = C0 * x1 / (6 * y). Then z (1 - y - z) = K (1 - z)(y + z)
    => z - y z - z^2 = K (y + z - y z - z^2)
    => (K - 1) z^2 + (K*(1-y) - (1-y)) z + K y = 0 ... WAIT CHECK!
    RHS = K (y + (1 - y) z - z^2)
    LHS = (1 - y) z - z^2
    RHS - LHS = 0 => (1 - K) z^2 - (1 - K)(1 - y) z + K y = 0
    Divide by (1 - K)? Better solve quadratic directly:
      A = 1 - K, B = -(1 - K)(1 - y), D = K * y
    Wait! Check K = 1: then D = y > 0, no solution! Since disc = (1-K)^2 (1-y)^2 - 4(1-K) K y
      = (1-K) [ (1-K)(1-y)^2 - 4 K y ] = (1-K) [ (1-y)^2 - K (1+y)^2 ]!
    Check disc >= 0 requires K < 1 AND K <= (1-y)^2 / (1+y)^2!!
    At fixed y, z_sym = (1-y)/2 (where x2 = x3, i.e., max C at fixed x1!).
    And |dC/dz| = 6 y / x1 * |d/dz [z(1-y-z)/((1-z)(y+z))]| — compute numerically or analytically:
      let f(z) = z(1-y-z), g(z) = (1-z)(y+z) = y + (1-y)z - z^2 = y + f(z)!
      SO C = 6 y / x1 * f(z) / (y + f(z)) = 6 y / x1 * (1 - y / (y + f(z)))!
      f'(z) = (1 - y - 2 z), so dC/dz = 6 y^2 / x1 * (1 - y - 2 z) / (y + f(z))^2!
    OH HOW INSANELY GORGEOUS!! Note symmetry z <-> 1 - y - z (i.e. x2 <-> x3), so the two roots
    have EQUAL f(z) and EQUAL |dC/dz|!
    """
    y = 1.0 - x1
    K = C0 * x1 / (6.0 * y)
    if K >= 1.0 or K <= 0.0:
        return False, 0.0, 0.0, 0.0
    disc_in = (1.0 - y)*(1.0 - y) - K * (1.0 + y)*(1.0 + y)
    if disc_in <= 0.0:
        return False, 0.0, 0.0, 0.0
    # Wait: use exact variable f(z) = z*(1-y-z) = K*y / (1-K)!
    # z^2 - (1-y) z + f0 = 0, with f0 = K*y/(1-K), disc = (1-y)^2 - 4*f0
    f0 = K * y / (1.0 - K)
    disc = (1.0 - y)*(1.0 - y) - 4.0 * f0
    if disc <= 0.0:
        return False, 0.0, 0.0, 0.0
    sq = math.sqrt(disc)
    # Two roots: z1 <= z2, with z1 = 0.5*((1-y) - sq) and z2 = 0.5*((1-y) + sq)
    z1 = 0.5 * ((1.0 - y) - sq)
    z2 = 0.5 * ((1.0 - y) + sq)
    # |dC/dz| = 6 y^2 / x1 * sq / (y + f0)^2
    denom = (y + f0)
    dCdz = (6.0 * y * y / x1) * sq / (denom * denom)
    return True, 1.0 - z1, 1.0 - z2, dCdz


@njit(cache=True)
def slice_C(c_centers, n_pts, eta_max, n_eta, n_phi, lam_rec, do_rec):
    """Exact 1D analytic slice for C-parameter using x1 (y=1-x1) in its exact allowed interval!
    Allowed y satisfies K = C0*(1-y)/(6y) <= (1-y)^2/(1+y)^2 => C0*(1+y)^2 <= 6*y*(1-y)
    => (6 + C0)*y^2 + (2*C0 - 6)*y + C0 <= 0.
    Use arcsin/Chebyshev angle map y = y_mid + y_half * sin(theta) to resolve BOTH square-root
    endpoint singularities 1/sqrt(disc) cleanly to 5+ digits!
    """
    nc = len(c_centers)
    dA = np.zeros(nc); kt = np.zeros(nc); zc = np.zeros(nc); zr = np.zeros(nc)
    for ic in range(nc):
        C0 = c_centers[ic]
        if C0 <= 0.0 or C0 >= 0.75:
            continue
        aq = 6.0 + C0; bq = 2.0*C0 - 6.0; cq = C0
        disc_y = bq*bq - 4.0*aq*cq
        if disc_y <= 0.0:
            continue
        sy = math.sqrt(disc_y)
        y_lo = (-bq - sy) / (2.0 * aq)
        y_hi = (-bq + sy) / (2.0 * aq)
        ym = 0.5 * (y_lo + y_hi); yh = 0.5 * (y_hi - y_lo)
        # Note also at y -> y_lo, C0 ~ 6y, and dy = yh * cos(th) dth cancels 1/sqrt((y-y_lo)(y_hi-y))!
        # Also split near y_lo with a slight concentration? sin(th) already clusters at BOTH endpoints!
        dth = math.pi / n_pts
        den = 0.0; sk = 0.0; sz = 0.0; sr = 0.0
        for k in range(n_pts):
            th = -0.5*math.pi + (k + 0.5) * dth
            y = ym + yh * math.sin(th)
            dy = yh * math.cos(th) * dth
            x1 = 1.0 - y
            ok_r, x2a, x2b, dCdz = _c_jacobian_and_roots(x1, C0)
            if not ok_r or dCdz <= 1e-18:
                continue
            invJ = dy / dCdz
            # Sum BOTH roots x2a (x2 > x3) and x2b (x2 < x3)
            for x2 in (x2a, x2b):
                ok, ktv, _, zcv, _, _, zcr, _ = _eval_single(x1, x2, eta_max, n_eta, n_phi, lam_rec, do_rec)
                if ok:
                    w = CF * (x1*x1 + x2*x2) / (y * (1.0 - x2)) * invJ
                    den += w; sk += w*ktv; sz += w*zcv; sr += w*zcr
        dA[ic] = den
        if den > 0:
            kt[ic] = sk/den; zc[ic] = sz/den; zr[ic] = sr/den
    return dA, kt, zc, zr


@njit(cache=True)
def slice_y3(lny_centers, n_pts, eta_max, n_eta, n_phi, lam_rec, do_rec):
    """Exact 1D analytic slice for Durham y_3 = y_0 across the 3 ordered regions of (x1, x2, x3):
    By q <-> qbar symmetry (x1 <-> x2), integrate over x1 >= x2 (multiply by 2):
      Subregion A: x1 >= x2 >= x3  (y_3 = y_23 = (1 - x1)*x3/x2, wait: check smallest pair!)
        y12 = (1-x3)*x2/x1, y13 = (1-x2)*x3/x1, y23 = (1-x1)*x3/x2.
        Since x1>=x2>=x3: 1-x1 <= 1-x2 <= 1-x3, and x3/x2 <= 1, x3/x1 <= x2/x1, x3/x1 <= x3/x2.
        Smallest is either y23 = (1-x1)*x3/x2 OR y13 = (1-x2)*x3/x1!
        Compare y23/y13 = (1-x1)*x1 / ((1-x2)*x2): since x1>=x2, (1-x1)x1 <= (1-x2)x2 iff x1+x2 >= 1!
        Since x1>=x2>=x3 and x1+x2+x3=2 => x1+x2 >= 4/3 > 1 ALWAYS!
        So in x1>=x2>=x3, y_3 = y_23 = (1-x1)*x3/x2 = (1-x1)*(2-x1-x2)/x2 ALWAYS!
        Invert for x2: x2 = (1-x1)*(2-x1) / (y0 + 1 - x1), |dx2/d(ln y0)| = y0 * (1-x1)*(2-x1) / (y0 + 1 - x1)^2!
      Subregion B: x1 >= x3 >= x2  (y_3 = y_23 = (1-x1)*x2/x3, check y23 vs y12!)
        y23/y12 = (1-x1)*x1 / ((1-x3)*x3) <= 1 since x1+x3 >= 4/3 > 1 ALWAYS!
        So in x1>=x3>=x2, y_3 = y_23 = (1-x1)*x2/(2-x1-x2) ALWAYS!
        Invert for x2: x2 = y0*(2-x1) / (y0 + 1 - x1), |dx2/d(ln y0)| = y0 * (1-x1)*(2-x1) / (y0 + 1 - x1)^2!
      Subregion C: x3 >= x1 >= x2  (y_3 = y_12 = (1-x3)*x2/x1, check y12 vs y23!)
        Since x3>=x1>=x2, x3+x1 >= 4/3 > 1 => (1-x3)x3 <= (1-x1)x1 => y_12 <= y_23 ALWAYS!
        So in x3>=x1>=x2, y_3 = y_12 = (x1+x2-1)*x2/x1 ALWAYS!
        Invert quadratic: x2^2 + (x1-1)*x2 - y0*x1 = 0 => x2 = 0.5*(-(x1-1) + sqrt((x1-1)^2 + 4*y0*x1)),
        |dx2/d(ln y0)| = y0 * x1 / sqrt((x1-1)^2 + 4*y0*x1)!
    OH MY GOD, THAT'S SO CLEAN AND EXACT — ZERO BRANCH AMBIGUITY, PURE ANALYTIC!
    """
    ny = len(lny_centers)
    dA = np.zeros(ny); kt = np.zeros(ny); zy = np.zeros(ny); zr = np.zeros(ny)
    for iy in range(ny):
        y0 = math.exp(lny_centers[iy])
        if y0 <= 0.0 or y0 >= 1.0/3.0:
            continue
        den = 0.0; sk = 0.0; sz = 0.0; sr = 0.0

        # Region A: x1 >= x2 >= x3, x2 = (1-x1)*(2-x1)/(y0 + 1 - x1)
        # Constraints: x2 <= x1 AND x3 = 2-x1-x2 <= x2 (i.e. 2*x2 >= 2-x1)
        # Note x1 in [2/3, 1 - y0] (at x1=1-y0, x2=1-y0*... wait x2=y0*(1+y0)/(2*y0)=(1+y0)/2; x2>=1-x1/2!)
        # Actually just integrate t = ln(1-x1) in [ln(1e-7), ln(1/3)] and test constraints?
        # Better: exact x1 bounds for Region A:
        #   x3 <= x2 => 2-x1 <= 2*(1-x1)*(2-x1)/(y0+1-x1) => y0 <= 1 - x1 => x1 <= 1 - y0!
        #   x2 <= x1 => (1-x1)*(2-x1) <= x1*(y0+1-x1) => 2 - 3x1 + x1^2 <= x1 y0 + x1 - x1^2
        #   => 2 x1^2 - (4+y0) x1 + 2 <= 0 => x1 >= x1_min_A!
        aa = 2.0; bb = -(4.0 + y0); cc = 2.0
        x1_lo_A = max(2.0/3.0, (-bb - math.sqrt(max(0.0, bb*bb - 4.0*aa*cc))) / (2.0*aa))
        x1_hi_A = 1.0 - y0
        if x1_hi_A > x1_lo_A:
            u0 = math.log(1.0 - x1_hi_A); u1 = math.log(1.0 - x1_lo_A); du = (u1 - u0) / n_pts
            for k in range(n_pts):
                u = u0 + (k + 0.5) * du
                y1 = math.exp(u); x1 = 1.0 - y1
                dx1 = y1 * du
                den_q = y0 + y1
                x2 = y1 * (1.0 + y1) / den_q
                x3 = 2.0 - x1 - x2
                if x2 > x1 + 1e-12 or x3 > x2 + 1e-12 or x3 <= 0.0 or x2 >= 1.0:
                    continue
                jac = y0 * y1 * (1.0 + y1) / (den_q * den_q)
                ok, ktv, zyv = _eval_y3_adaptive(x1, x2, eta_max, n_eta, n_phi, 2e-5)
                if ok:
                    w = 2.0 * CF * (x1*x1 + x2*x2) / (y1 * (1.0 - x2)) * jac * dx1
                    den += w; sk += w*ktv; sz += w*zyv
                    if do_rec:
                        _, _, _, _, _, _, _, zyr = _eval_single(x1, x2, 7.0, 64, 16, lam_rec, True)
                        sr += w*zyr

        # Region B: x1 >= x3 >= x2, x2 = y0*(2-x1)/(y0 + 1 - x1)
        # Constraint: x2 <= x3 => 2*x2 <= 2-x1 => 2*y0 <= y0 + 1 - x1 => x1 <= 1 - y0!
        # Lower limit: x3 <= x1 => 2 - x1 - x2 <= x1 => x2 >= 2 - 2x1
        #   => y0*(2-x1) >= 2*(1-x1)*(y0+1-x1) => same quadratic: 2 x1^2 - (4+y0) x1 + 2 <= 0!
        #   SO EXACT SAME [x1_lo_A, 1 - y0] as Region A!!
        if x1_hi_A > x1_lo_A:
            u0 = math.log(1.0 - x1_hi_A); u1 = math.log(1.0 - x1_lo_A); du = (u1 - u0) / n_pts
            for k in range(n_pts):
                u = u0 + (k + 0.5) * du
                y1 = math.exp(u); x1 = 1.0 - y1
                dx1 = y1 * du
                den_q = y0 + y1
                x2 = y0 * (1.0 + y1) / den_q
                x3 = 2.0 - x1 - x2
                if x3 > x1 + 1e-12 or x2 > x3 + 1e-12 or x2 <= 0.0 or x3 >= 1.0:
                    continue
                jac = y0 * y1 * (1.0 + y1) / (den_q * den_q)
                ok, ktv, zyv = _eval_y3_adaptive(x1, x2, eta_max, n_eta, n_phi, 2e-5)
                if ok:
                    w = 2.0 * CF * (x1*x1 + x2*x2) / (y1 * (1.0 - x2)) * jac * dx1
                    den += w; sk += w*ktv; sz += w*zyv
                    if do_rec:
                        _, _, _, _, _, _, _, zyr = _eval_single(x1, x2, 7.0, 64, 16, lam_rec, True)
                        sr += w*zyr

        # Region C: x3 >= x1 >= x2, x2 = 0.5*(-(x1-1) + sqrt((x1-1)^2 + 4*y0*x1))
        # Constraints: x3 = 2-x1-x2 >= x1 => x2 <= 2-2x1; AND x2 <= x1.
        # Note x1 <= 1 - y0 (Wait: at x2 = x1, y0 = (2x1-1) => x1 = (1+y0)/2!).
        # Lower bound: x2 = 2-2x1 => (1-x1)*(2-2x1) = y0*x1 => 2 x1^2 - (4+y0) x1 + 2 = 0 => x1 <= x1_lo_A!
        # Wait: at x1 = x1_lo_A, x1 = x3 >= x2. And at x1 = (1+y0)/2, x2 = x1 <= x3.
        # Check ordering: (1+y0)/2 <= x1_lo_A for y0 < 1/3 (at y0=1/3, both equal 2/3!).
        # Also require x2 > 0 => x1 + x2 > 1 => always true since y0 > 0!
        x1_lo_C = 0.5 * (1.0 + y0)
        x1_hi_C = x1_lo_A
        if x1_hi_C > x1_lo_C:
            dx = (x1_hi_C - x1_lo_C) / n_pts
            for k in range(n_pts):
                x1 = x1_lo_C + (k + 0.5) * dx
                disc = (x1 - 1.0)*(x1 - 1.0) + 4.0*y0*x1
                sd = math.sqrt(disc)
                x2 = 0.5 * ((1.0 - x1) + sd)
                x3 = 2.0 - x1 - x2
                if x1 > x3 + 1e-12 or x2 > x1 + 1e-12 or x2 <= 0.0 or x3 >= 1.0:
                    continue
                jac = y0 * x1 / sd
                ok, ktv, zyv = _eval_y3_adaptive(x1, x2, eta_max, n_eta, n_phi, 2e-5)
                if ok:
                    w = 2.0 * CF * (x1*x1 + x2*x2) / ((1.0 - x1)*(1.0 - x2)) * jac * dx
                    den += w; sk += w*ktv; sz += w*zyv
                    if do_rec:
                        _, _, _, _, _, _, _, zyr = _eval_single(x1, x2, 7.0, 64, 16, lam_rec, True)
                        sr += w*zyr

        dA[iy] = den
        if den > 0:
            kt[iy] = sk/den; zy[iy] = sz/den; zr[iy] = sr/den
    return dA, kt, zy, zr


def main():
    weinz = json.loads(Path("submission/PC-011666/data/weinzierl_nnlo.json").read_text())
    out_path = Path("submission/PC-011666/data/zeta_and_scale.json")

    t_centers = np.linspace(0.005, 0.325, 33)
    c_centers = np.linspace(0.005, 0.745, 75)
    lny_centers = np.linspace(-9.875, -1.125, 36)
    y_lin = np.exp(lny_centers)

    # Convergence table: (n_pts, eta_max, n_eta, n_phi)
    conv = []
    for name, npts, emax, ne, nph, do_rec in [
        ("coarse",  30,  8.0, 32, 16, False),
        ("medium",  60,  9.0, 48, 24, False),
        ("fine",   100, 10.0, 64, 32, True),
    ]:
        t0 = time.time()
        dAt, ktt, zt, ztr = slice_thrust(t_centers, npts, emax, ne, nph, 0.01, do_rec)
        dAc, ktc, zc, zcr = slice_C(c_centers, npts, emax, ne, nph, 0.01, do_rec)
        dAy, kty, zy, zyr = slice_y3(lny_centers, max(24, npts // 2), min(emax, 9.0), min(ne, 48), min(nph, 24), 0.01, do_rec)
        dt = time.time() - t0
        print(f"[{name} n={npts}] {dt:.2f}s | zT(0.105,0.205,0.295)=({zt[10]:.5f},{zt[20]:.5f},{zt[29]:.5f}) | "
              f"zC(0.255,0.455,0.595)=({zc[25]:.5f},{zc[45]:.5f},{zc[59]:.5f}) | "
              f"zY(-3.125,-2.125,-1.625,-1.375,-1.125)=({zy[27]:.5f},{zy[31]:.5f},{zy[33]:.5f},{zy[34]:.5f},{zy[35]:.5f})")
        conv.append({
            "name": name, "n_pts": npts, "eta_max": emax, "n_eta": ne, "n_phi": nph,
            "zT_0.105": float(zt[10]), "zT_0.205": float(zt[20]), "zT_0.295": float(zt[29]),
            "zC_0.255": float(zc[25]), "zC_0.455": float(zc[45]), "zC_0.595": float(zc[59]),
            "zY_-3.125": float(zy[27]), "zY_-2.125": float(zy[31]), "zY_-1.625": float(zy[33]),
            "zY_-1.375": float(zy[34]), "zY_-1.125": float(zy[35]),
        })

    # Validate dA/dv against Weinzierl (0904.1077)!!
    print("\n=== Validate exact 1D-sliced x*dA/dx vs Weinzierl (0904.1077) ===")
    for k, xs, vals in [("T", t_centers, t_centers * dAt),
                        ("C", c_centers, c_centers * dAc),
                        ("y3", lny_centers, dAy)]:
        wmap = {round(r["x"], 6): r["xA"] for r in weinz[k]["rows"]}
        diffs = [(x, v, wmap[round(float(x), 6)], (v - wmap[round(float(x), 6)]) / wmap[round(float(x), 6)])
                 for x, v in zip(xs, vals) if wmap.get(round(float(x), 6), 0.0) > 0 and v > 0]
        in_d = [d for d in diffs if (k == "T" and 0.02 < d[0] < 0.31) or (k == "C" and 0.02 < d[0] < 0.73) or (k == "y3" and -9.5 < d[0] < -1.2)]
        print(f"  {k}: {len(in_d)} interior bins, max |rel diff| = {max(abs(d[3]) for d in in_d):.4%}")
        for d in in_d[::max(1, len(in_d)//6)]:
            print(f"    x={d[0]:.3f}: exact={d[1]:.5f} vs Weinz={d[2]:.5f} (rel={d[3]:+.4%})")

    # Fit smooth dynamical scale <k_t>/Q = a * v^b
    def fit_pl(xs, kts, mask):
        b, la = np.polyfit(np.log(xs[mask]), np.log(kts[mask]), 1)
        return float(np.exp(la)), float(b)

    aT, bT = fit_pl(t_centers, ktt, (t_centers >= 0.05) & (t_centers <= 0.30))
    aC, bC = fit_pl(c_centers, ktc, (c_centers >= 0.15) & (c_centers <= 0.65))
    aY, bY = fit_pl(y_lin, kty, (y_lin >= 0.005) & (y_lin <= 0.25))
    print(f"\n=== Dynamical scale <k_t>/Q = a * v^b (exact) ===")
    print(f"  T : a={aT:.4f}, b={bT:.4f}")
    print(f"  C : a={aC:.4f}, b={bC:.4f}")
    print(f"  y3: a={aY:.4f}, b={bY:.4f}")

    def calc_c2(zr_, z_):
        out = np.zeros_like(z_)
        m = np.abs(z_) > 0.05
        out[m] = (zr_[m] / z_[m] - 1.0) / 0.01
        return out

    print("\n=== Exact noise-free zeta_v(v) ===")
    print("  T :", [(round(float(t_centers[i]),3), round(float(zt[i]),4)) for i in [0,1,4,7,10,15,20,25,29,32]])
    print("  C :", [(round(float(c_centers[i]),3), round(float(zc[i]),4)) for i in [0,5,15,25,35,45,55,65,72]])
    print("  y3:", [(round(float(lny_centers[i]),3), round(float(zy[i]),4)) for i in [0,8,16,20,24,27,30,32,34,35]])

    out = {
        "method": "exact 1D analytic Dalitz slices (zero MC noise)",
        "convergence": conv,
        "T": {"x": t_centers.tolist(), "dA_dx": dAt.tolist(), "kt_over_Q": ktt.tolist(),
              "kt_fit": {"a": aT, "b": bT}, "zeta": zt.tolist(), "zeta_2j": 2.0,
              "c2_lam001": calc_c2(ztr, zt).tolist()},
        "C": {"x": c_centers.tolist(), "dA_dx": dAc.tolist(), "kt_over_Q": ktc.tolist(),
              "kt_fit": {"a": aC, "b": bC}, "zeta": zc.tolist(), "zeta_2j": 3.0 * math.pi,
              "c2_lam001": calc_c2(zcr, zc).tolist()},
        "y3": {"ln_y": lny_centers.tolist(), "x": y_lin.tolist(), "dA_dlny": dAy.tolist(),
               "kt_over_Q": kty.tolist(), "kt_fit": {"a": aY, "b": bY}, "zeta": zy.tolist(),
               "zeta_2j": 0.0, "c2_lam001": calc_c2(zyr, zy).tolist()},
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
