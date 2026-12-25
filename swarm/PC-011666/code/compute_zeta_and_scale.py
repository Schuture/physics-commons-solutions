#!/usr/bin/env python3
"""Compute exact Born e+e- -> q qbar g distributions, dynamical scale mu_0(v) = <k_t>(v),
exact three-jet linear power-correction functions zeta_v(v) (Caola et al. 2022 / Nason-Zanderighi 2023,
arXiv:2301.03607), and finite-|l_perp|/Q recoil corrections tilde_zeta_{1,2} (Nason-Zanderighi 2025,
arXiv:2501.18173) for T (tau=1-T), C-parameter, and Durham y_3.

Uses exact log-Dalitz variables u = ln(1-x1), v = ln(1-x2) (which cancel the 1/((1-x1)(1-x2))
soft-collinear pole identically so weights are O(1) across 5 decades!) with deterministic
grid/MC refinement + exact 1D-sliced cross-check for thrust + Weinzierl (2009) validation.
"""
import json
import math
import time
from pathlib import Path
import numpy as np
from numba import njit

CF = 4.0 / 3.0
CA = 3.0
C_QQ = CF - 0.5 * CA   # -1/6
C_QG = 0.5 * CA        #  3/2


@njit(cache=True)
def _dot(a, b):
    return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3]


@njit(cache=True)
def _norm3(a):
    return math.sqrt(a[1]*a[1] + a[2]*a[2] + a[3]*a[3])


@njit(cache=True)
def _build_born_3parton(x1, x2):
    x3 = 2.0 - x1 - x2
    if x1 <= 0.0 or x2 <= 0.0 or x3 <= 0.0 or x1 >= 1.0 or x2 >= 1.0 or x3 >= 1.0:
        z = np.zeros(4)
        return False, z, z, z, 0.0, 0.0, 0.0, 0.0
    c12 = 1.0 - 2.0 * (1.0 - x3) / (x1 * x2)
    if c12 < -1.0 or c12 > 1.0:
        z = np.zeros(4)
        return False, z, z, z, 0.0, 0.0, 0.0, 0.0
    s12 = math.sqrt(max(0.0, 1.0 - c12 * c12))
    e1 = 0.5 * x1; e2 = 0.5 * x2; e3 = 0.5 * x3
    p1 = np.array([e1, 0.0, 0.0, e1])
    p2 = np.array([e2, e2 * s12, 0.0, e2 * c12])
    p3 = np.array([e3, -p2[1], 0.0, -p1[3] - p2[3]])
    T = x1
    if x2 > T: T = x2
    if x3 > T: T = x3
    C = 6.0 * (1.0 - x1) * (1.0 - x2) * (1.0 - x3) / (x1 * x2 * x3)
    y12 = (1.0 - x3) * (min(x1, x2) / max(x1, x2))
    y13 = (1.0 - x2) * (min(x1, x3) / max(x1, x3))
    y23 = (1.0 - x1) * (min(x2, x3) / max(x2, x3))
    y3 = min(y12, min(y13, y23))
    kt_wide = math.sqrt((1.0 - x1) * (1.0 - x2) * (1.0 - x3)) / T
    return True, p1, p2, p3, T, C, y3, kt_wide


@njit(cache=True)
def _make_dipole_basis(pa, pb):
    D0 = pa[0] + pb[0]; Dx = pa[1] + pb[1]; Dy = pa[2] + pb[2]; Dz = pa[3] + pb[3]
    M2 = max(1e-30, D0*D0 - Dx*Dx - Dy*Dy - Dz*Dz)
    M = math.sqrt(M2)
    b2 = (Dx*Dx + Dy*Dy + Dz*Dz) / (D0*D0)
    gamma = D0 / M
    fac = (gamma - 1.0) / (b2 * D0 * D0) if b2 > 1e-24 else 0.5 / (D0 * D0)
    pdotD = pa[1]*Dx + pa[2]*Dy + pa[3]*Dz
    c = fac * pdotD - (gamma / D0) * pa[0]
    nx = pa[1] + c*Dx; ny = pa[2] + c*Dy; nz = pa[3] + c*Dz
    nn = math.sqrt(nx*nx + ny*ny + nz*nz)
    nx /= nn; ny /= nn; nz /= nn
    if abs(ny) < 0.9:
        ux, uy, uz = 0.0, 1.0, 0.0
    else:
        ux, uy, uz = 1.0, 0.0, 0.0
    e1x = uy*nz - uz*ny; e1y = uz*nx - ux*nz; e1z = ux*ny - uy*nx
    e1n = math.sqrt(e1x*e1x + e1y*e1y + e1z*e1z)
    e1x /= e1n; e1y /= e1n; e1z /= e1n
    e2x = ny*e1z - nz*e1y; e2y = nz*e1x - nx*e1z; e2z = nx*e1y - ny*e1x
    e1d = e1x*Dx + e1y*Dy + e1z*Dz; c1 = fac * e1d
    e1 = np.array([e1d / M, e1x + c1*Dx, e1y + c1*Dy, e1z + c1*Dz])
    e2d = e2x*Dx + e2y*Dy + e2z*Dz; c2 = fac * e2d
    e2 = np.array([e2d / M, e2x + c2*Dx, e2y + c2*Dy, e2z + c2*Dz])
    return M, e1, e2


@njit(cache=True)
def _durham_y3_4p(p0, p1, p2, p3):
    E = (p0[0], p1[0], p2[0], p3[0])
    px = (p0[1], p1[1], p2[1], p3[1])
    py = (p0[2], p1[2], p2[2], p3[2])
    pz = (p0[3], p1[3], p2[3], p3[3])
    Evis = E[0] + E[1] + E[2] + E[3]
    invE2 = 1.0 / (Evis * Evis)
    pm = np.empty(4)
    for i in range(4):
        pm[i] = max(1e-30, math.sqrt(px[i]*px[i] + py[i]*py[i] + pz[i]*pz[i]))
    best_y = 1e30; bi = 0; bj = 1
    for i in range(4):
        for j in range(i+1, 4):
            c = (px[i]*px[j] + py[i]*py[j] + pz[i]*pz[j]) / (pm[i]*pm[j])
            if c > 1.0: c = 1.0
            elif c < -1.0: c = -1.0
            yij = 2.0 * min(E[i]*E[i], E[j]*E[j]) * (1.0 - c) * invE2
            if yij < best_y:
                best_y = yij; bi = i; bj = j
    E3 = np.empty(3); px3 = np.empty(3); py3 = np.empty(3); pz3 = np.empty(3); pm3 = np.empty(3)
    E3[0] = E[bi]+E[bj]; px3[0] = px[bi]+px[bj]; py3[0] = py[bi]+py[bj]; pz3[0] = pz[bi]+pz[bj]
    pm3[0] = max(1e-30, math.sqrt(px3[0]*px3[0] + py3[0]*py3[0] + pz3[0]*pz3[0]))
    idx = 1
    for i in range(4):
        if i != bi and i != bj:
            E3[idx]=E[i]; px3[idx]=px[i]; py3[idx]=py[i]; pz3[idx]=pz[i]; pm3[idx]=pm[i]; idx += 1
    y3 = 1e30
    for i in range(3):
        for j in range(i+1, 3):
            c = (px3[i]*px3[j] + py3[i]*py3[j] + pz3[i]*pz3[j]) / (pm3[i]*pm3[j])
            if c > 1.0: c = 1.0
            elif c < -1.0: c = -1.0
            yij = 2.0 * min(E3[i]*E3[i], E3[j]*E3[j]) * (1.0 - c) * invE2
            if yij < y3: y3 = yij
    return y3


@njit(cache=True)
def _thrust_4p(p0, p1, p2, p3):
    px = (p0[1], p1[1], p2[1], p3[1])
    py = (p0[2], p1[2], p2[2], p3[2])
    pz = (p0[3], p1[3], p2[3], p3[3])
    psum = 0.0
    for i in range(4):
        psum += math.sqrt(px[i]*px[i] + py[i]*py[i] + pz[i]*pz[i])
    best = 0.0
    for mask in range(8):
        sx = px[0]; sy = py[0]; sz = pz[0]
        if (mask & 1) == 0: sx += px[1]; sy += py[1]; sz += pz[1]
        else:               sx -= px[1]; sy -= py[1]; sz -= pz[1]
        if (mask & 2) == 0: sx += px[2]; sy += py[2]; sz += pz[2]
        else:               sx -= px[2]; sy -= py[2]; sz -= pz[2]
        if (mask & 4) == 0: sx += px[3]; sy += py[3]; sz += pz[3]
        else:               sx -= px[3]; sy -= py[3]; sz -= pz[3]
        val = math.sqrt(sx*sx + sy*sy + sz*sz)
        if val > best: best = val
    return best / psum


@njit(cache=True)
def _cparam_4p(p0, p1, p2, p3):
    ps = (p0, p1, p2, p3)
    psum = 0.0
    mags = np.empty(4)
    for i in range(4):
        m = max(1e-30, _norm3(ps[i]))
        mags[i] = m; psum += m
    s = 0.0
    for i in range(4):
        for j in range(i+1, 4):
            dot3 = ps[i][1]*ps[j][1] + ps[i][2]*ps[j][2] + ps[i][3]*ps[j][3]
            c = dot3 / (mags[i]*mags[j])
            if c > 1.0: c = 1.0
            elif c < -1.0: c = -1.0
            s += mags[i]*mags[j] * (1.0 - c*c)
    return 3.0 * s / (psum * psum)


@njit(cache=True)
def _h_integrals_for_dipole(pa, pb, pc, p_list, pk_dir, T0, eta_max, n_eta, n_phi,
                            lam_recoil, do_recoil, y3_j, y3_k, y3_i, cos_kj, C0, y30):
    M, e1, e2 = _make_dipole_basis(pa, pb)
    invM = 1.0 / M
    d_eta = 2.0 * eta_max / n_eta
    d_phi = math.pi / n_phi
    norm = d_eta * d_phi / math.pi

    pa_t = pa[1]*pk_dir[0] + pa[2]*pk_dir[1] + pa[3]*pk_dir[2]
    pb_t = pb[1]*pk_dir[0] + pb[2]*pk_dir[1] + pb[3]*pk_dir[2]
    abs_lp_t_base = abs(pa_t) * invM
    abs_lm_t_base = abs(pb_t) * invM

    c_sub_p = 0.0; c_sub_m = 0.0
    for idx in range(3):
        pi = p_list[idx]
        lap = _dot(pa, pi); lbp = _dot(pb, pi)
        c_sub_p += (lap * lap) / (pa[0] * pi[0]) * invM
        c_sub_m += (lbp * lbp) / (pb[0] * pi[0]) * invM

    pj = p_list[y3_j]; pk = p_list[y3_k]; pi_y = p_list[y3_i]
    pj_m = max(1e-30, _norm3(pj)); pk_m = max(1e-30, _norm3(pk)); pi_m = max(1e-30, _norm3(pi_y))
    dk_lp = 1.0 - (pk[1]*pa[1] + pk[2]*pa[2] + pk[3]*pa[3]) / (pk_m * pa[0])
    dj_lp = 1.0 - (pj[1]*pa[1] + pj[2]*pa[2] + pj[3]*pa[3]) / (pj_m * pa[0])
    di_lp = 1.0 - (pi_y[1]*pa[1] + pi_y[2]*pa[2] + pi_y[3]*pa[3]) / (pi_m * pa[0])
    dk_lm = 1.0 - (pk[1]*pb[1] + pk[2]*pb[2] + pk[3]*pb[3]) / (pk_m * pb[0])
    dj_lm = 1.0 - (pj[1]*pb[1] + pj[2]*pb[2] + pj[3]*pb[3]) / (pj_m * pb[0])
    di_lm = 1.0 - (pi_y[1]*pb[1] + pi_y[2]*pb[2] + pi_y[3]*pb[3]) / (pi_m * pb[0])

    y3_sub_p = 4.0 * pk[0] * (pa[0] * invM) * (1.0 - cos_kj) if (dk_lp < dj_lp and dk_lp < di_lp) else 0.0
    y3_sub_m = 4.0 * pk[0] * (pb[0] * invM) * (1.0 - cos_kj) if (dk_lm < dj_lm and dk_lm < di_lm) else 0.0

    ukx = pk[1]/pk_m; uky = pk[2]/pk_m; ukz = pk[3]/pk_m
    ujx = pj[1]/pj_m; ujy = pj[2]/pj_m; ujz = pj[3]/pj_m
    v1x = (ujx - cos_kj * ukx) / pk_m; v1y = (ujy - cos_kj * uky) / pk_m; v1z = (ujz - cos_kj * ukz) / pk_m
    v2x = (ukx - cos_kj * ujx) / pj_m; v2y = (uky - cos_kj * ujy) / pj_m; v2z = (ukz - cos_kj * ujz) / pj_m
    pk0_sq2 = 2.0 * pk[0] * pk[0]
    tau0 = 1.0 - T0

    sum_tau = 0.0; sum_C = 0.0; sum_y3 = 0.0
    sum_tau_r = 0.0; sum_C_r = 0.0; sum_y3_r = 0.0

    for ie in range(n_eta):
        eta = -eta_max + (ie + 0.5) * d_eta
        ep = math.exp(eta) * invM; em = math.exp(-eta) * invM
        lp0 = ep*pa[0]; lpx = ep*pa[1]; lpy = ep*pa[2]; lpz = ep*pa[3]
        lm0 = em*pb[0]; lmx = em*pb[1]; lmy = em*pb[2]; lmz = em*pb[3]
        lp_m0 = lp0+lm0; lp_mx = lpx+lmx; lp_my = lpy+lmy; lp_mz = lpz+lmz
        sub_tau = abs_lp_t_base * math.exp(eta) + abs_lm_t_base * math.exp(-eta)
        sub_C = 3.0 * (c_sub_p * math.exp(eta) + c_sub_m * math.exp(-eta))
        sub_y3 = y3_sub_p * math.exp(eta) + y3_sub_m * math.exp(-eta)

        for ip in range(n_phi):
            phi = (ip + 0.5) * d_phi
            cp = math.cos(phi); sp = math.sin(phi)
            lt0 = cp*e1[0]+sp*e2[0]; ltx = cp*e1[1]+sp*e2[1]; lty = cp*e1[2]+sp*e2[2]; ltz = cp*e1[3]+sp*e2[3]
            for sgn in (1.0, -1.0):
                l0 = lp_m0 + sgn*lt0; lx = lp_mx + sgn*ltx; ly = lp_my + sgn*lty; lz = lp_mz + sgn*ltz
                lt_dot = lx*pk_dir[0] + ly*pk_dir[1] + lz*pk_dir[2]
                sum_tau += 0.5 * (-abs(lt_dot) + sub_tau)
                cs = 0.0
                for idx in range(3):
                    p_i = p_list[idx]
                    d_li = l0*p_i[0] - lx*p_i[1] - ly*p_i[2] - lz*p_i[3]
                    cs += (d_li * d_li) / (l0 * p_i[0])
                sum_C += 0.5 * (-3.0 * cs + sub_C)
                lmag = max(1e-30, math.sqrt(lx*lx + ly*ly + lz*lz))
                dkl = 1.0 - (ukx*lx + uky*ly + ukz*lz) / lmag
                djl = 1.0 - (ujx*lx + ujy*ly + ujz*lz) / lmag
                dil = 1.0 - (pi_y[1]*lx + pi_y[2]*ly + pi_y[3]*lz) / (pi_m * lmag)
                hy = -sub_y3
                if dkl < djl and dkl < dil:
                    hy += 4.0 * pk[0] * l0 * (1.0 - cos_kj) - pk0_sq2 * (v1x*lx + v1y*ly + v1z*lz)
                elif djl < dkl and djl < dil:
                    hy += -pk0_sq2 * (v2x*lx + v2y*ly + v2z*lz)
                sum_y3 += 0.5 * hy

                if do_recoil:
                    P10 = pa[0] - lam_recoil*(lp0 + 0.5*sgn*lt0)
                    P20 = pb[0] - lam_recoil*(lm0 + 0.5*sgn*lt0)
                    if P10 > 0.0 and P20 > 0.0:
                        P1 = np.array([P10, pa[1]-lam_recoil*(lpx+0.5*sgn*ltx), pa[2]-lam_recoil*(lpy+0.5*sgn*lty), pa[3]-lam_recoil*(lpz+0.5*sgn*ltz)])
                        P2 = np.array([P20, pb[1]-lam_recoil*(lmx+0.5*sgn*ltx), pb[2]-lam_recoil*(lmy+0.5*sgn*lty), pb[3]-lam_recoil*(lmz+0.5*sgn*ltz)])
                        lv = np.array([lam_recoil*l0, lam_recoil*lx, lam_recoil*ly, lam_recoil*lz])
                        sum_tau_r += 0.5 * ((1.0 - _thrust_4p(P1, P2, pc, lv)) - tau0) / lam_recoil
                        sum_C_r   += 0.5 * (_cparam_4p(P1, P2, pc, lv) - C0) / lam_recoil
                        sum_y3_r  += 0.5 * (_durham_y3_4p(P1, P2, pc, lv) - y30) / lam_recoil

    return (sum_tau * norm, sum_C * norm, sum_y3 * norm,
            sum_tau_r * norm, sum_C_r * norm, sum_y3_r * norm)


@njit(cache=True)
def _eval_point_zeta(x1, x2, eta_max, n_eta, n_phi, lam_recoil, do_recoil):
    ok, p1, p2, p3, T, C, y3, kt_wide = _build_born_3parton(x1, x2)
    if not ok:
        return False, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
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

    h1 = _h_integrals_for_dipole(p1, p2, p3, p_list, pk_dir, T, eta_max, n_eta, n_phi, lam_recoil, do_recoil, y3_j, y3_k, y3_i, cos_kj, C, y3)
    h2 = _h_integrals_for_dipole(p1, p3, p2, p_list, pk_dir, T, eta_max, n_eta, n_phi, lam_recoil, do_recoil, y3_j, y3_k, y3_i, cos_kj, C, y3)
    h3 = _h_integrals_for_dipole(p2, p3, p1, p_list, pk_dir, T, eta_max, n_eta, n_phi, lam_recoil, do_recoil, y3_j, y3_k, y3_i, cos_kj, C, y3)
    zt = (C_QQ*h1[0] + C_QG*(h2[0]+h3[0])) / CF
    zc = (C_QQ*h1[1] + C_QG*(h2[1]+h3[1])) / CF
    zy = (C_QQ*h1[2] + C_QG*(h2[2]+h3[2])) / CF
    ztr = (C_QQ*h1[3] + C_QG*(h2[3]+h3[3])) / CF
    zcr = (C_QQ*h1[4] + C_QG*(h2[4]+h3[4])) / CF
    zyr = (C_QQ*h1[5] + C_QG*(h2[5]+h3[5])) / CF
    return True, 1.0 - T, C, y3, kt_wide, zt, zc, zy, ztr, zcr, zyr


@njit(cache=True)
def run_log_dalitz_mc(n_events, y_min, eta_max, n_eta, n_phi, lam_recoil, do_recoil, seed,
                      t_edges, c_edges, lny_edges):
    """Exact importance-sampled Born Dalitz integral using u=ln(1-x1), v=ln(1-x2) in [ln(y_min), 0].
    Since dx1 dx2 / ((1-x1)(1-x2)) = du dv, weights w = CF*(x1^2+x2^2) are O(1) everywhere!
    Exploits q <-> qbar symmetry (sample u >= v, multiply by 2).
    """
    nt = len(t_edges) - 1; nc = len(c_edges) - 1; ny = len(lny_edges) - 1
    A_t = np.zeros(nt); A2_t = np.zeros(nt); kt_t = np.zeros(nt); Z_t = np.zeros(nt); Zsq_t = np.zeros(nt); Z2_t = np.zeros(nt); cnt_t = np.zeros(nt)
    A_c = np.zeros(nc); A2_c = np.zeros(nc); kt_c = np.zeros(nc); Z_c = np.zeros(nc); Zsq_c = np.zeros(nc); Z2_c = np.zeros(nc); cnt_c = np.zeros(nc)
    A_y = np.zeros(ny); A2_y = np.zeros(ny); kt_y = np.zeros(ny); Z_y = np.zeros(ny); Zsq_y = np.zeros(ny); Z2_y = np.zeros(ny); cnt_y = np.zeros(ny)

    np.random.seed(seed)
    lu0 = math.log(y_min)
    span = -lu0
    # Full square area is span^2; triangle u >= v has area span^2/2, times sym=2 gives span^2!
    area_per_ev = (span * span) / n_events

    dt = t_edges[1] - t_edges[0]
    dc = c_edges[1] - c_edges[0]
    dly = lny_edges[1] - lny_edges[0]

    for ev in range(n_events):
        u = lu0 + np.random.random() * span
        v = lu0 + np.random.random() * span
        if u < v:
            tmp = u; u = v; v = tmp
        y = math.exp(u); z = math.exp(v)
        if y + z >= 1.0:
            continue
        x1 = 1.0 - y; x2 = 1.0 - z
        ok, p1, p2, p3, T, C, y3, kt_wide = _build_born_3parton(x1, x2)
        if not ok:
            continue
        tau = 1.0 - T
        if tau <= 0.0 or C <= 0.0 or y3 <= 0.0:
            continue
        w = CF * (x1*x1 + x2*x2) * area_per_ev

        it = int((tau - t_edges[0]) / dt) if (tau >= t_edges[0] and tau < t_edges[nt]) else -1
        ic = int((C - c_edges[0]) / dc) if (C >= c_edges[0] and C < c_edges[nc]) else -1
        lny = math.log(y3)
        iy = int((lny - lny_edges[0]) / dly) if (lny >= lny_edges[0] and lny < lny_edges[ny]) else -1

        # Always accumulate A (even fast!) and only compute h_v if inside any bin
        if it >= 0:
            A_t[it] += w; A2_t[it] += w*w; kt_t[it] += w*kt_wide; cnt_t[it] += 1
        if ic >= 0:
            A_c[ic] += w; A2_c[ic] += w*w; kt_c[ic] += w*kt_wide; cnt_c[ic] += 1
        if iy >= 0:
            A_y[iy] += w; A2_y[iy] += w*w; kt_y[iy] += w*kt_wide; cnt_y[iy] += 1

        if it < 0 and ic < 0 and iy < 0:
            continue

        # Only compute heavy dipole integrals if within fit-relevant range (avoid wasting time on tiny y_3<-10)
        # Note: all three ranges are already bounded by t_edges, c_edges, lny_edges!
        ok2, _, _, _, _, zt, zc, zy, ztr, zcr, zyr = _eval_point_zeta(
            x1, x2, eta_max, n_eta, n_phi, lam_recoil, do_recoil)
        if not ok2:
            continue
        if it >= 0:
            Z_t[it] += w*zt; Zsq_t[it] += w*zt*zt; Z2_t[it] += w*ztr
        if ic >= 0:
            Z_c[ic] += w*zc; Zsq_c[ic] += w*zc*zc; Z2_c[ic] += w*zcr
        if iy >= 0:
            Z_y[iy] += w*zy; Zsq_y[iy] += w*zy*zy; Z2_y[iy] += w*zyr

    return (A_t, A2_t, kt_t, Z_t, Zsq_t, Z2_t, cnt_t,
            A_c, A2_c, kt_c, Z_c, Zsq_c, Z2_c, cnt_c,
            A_y, A2_y, kt_y, Z_y, Zsq_y, Z2_y, cnt_y)


@njit(cache=True)
def run_born_fast_only(n_events, y_min, seed, t_edges, c_edges, lny_edges):
    """Ultra-fast pure Born histogram (10M events in ~1s) to cross-check Weinzierl A(v) to <0.1%."""
    nt = len(t_edges) - 1; nc = len(c_edges) - 1; ny = len(lny_edges) - 1
    A_t = np.zeros(nt); kt_t = np.zeros(nt)
    A_c = np.zeros(nc); kt_c = np.zeros(nc)
    A_y = np.zeros(ny); kt_y = np.zeros(ny)
    np.random.seed(seed)
    lu0 = math.log(y_min); span = -lu0
    area_per_ev = (span * span) / n_events
    dt = t_edges[1] - t_edges[0]; dc = c_edges[1] - c_edges[0]; dly = lny_edges[1] - lny_edges[0]
    for ev in range(n_events):
        u = lu0 + np.random.random() * span
        v = lu0 + np.random.random() * span
        if u < v: tmp = u; u = v; v = tmp
        y = math.exp(u); z = math.exp(v)
        if y + z >= 1.0: continue
        x1 = 1.0 - y; x2 = 1.0 - z; x3 = y + z
        if x3 >= 1.0: continue
        T = x1 if (x1 >= x2 and x1 >= x3) else (x2 if x2 >= x3 else x3)
        tau = 1.0 - T
        C = 6.0 * y * z * (1.0 - x3) / (x1 * x2 * x3)
        y12 = (1.0 - x3) * (min(x1, x2) / max(x1, x2))
        y13 = z * (min(x1, x3) / max(x1, x3))
        y23 = y * (min(x2, x3) / max(x2, x3))
        y3 = min(y12, min(y13, y23))
        kt = math.sqrt(y * z * (1.0 - x3)) / T
        w = CF * (x1*x1 + x2*x2) * area_per_ev
        if tau >= t_edges[0] and tau < t_edges[nt]:
            it = int((tau - t_edges[0]) / dt); A_t[it] += w; kt_t[it] += w*kt
        if C >= c_edges[0] and C < c_edges[nc]:
            ic = int((C - c_edges[0]) / dc); A_c[ic] += w; kt_c[ic] += w*kt
        lny = math.log(max(1e-30, y3))
        if lny >= lny_edges[0] and lny < lny_edges[ny]:
            iy = int((lny - lny_edges[0]) / dly); A_y[iy] += w; kt_y[iy] += w*kt
    return A_t, kt_t, A_c, kt_c, A_y, kt_y


@njit(cache=True)
def run_thrust_exact_slice(t_centers, n_pts, eta_max, n_eta, n_phi):
    """Exact 1D log-mapped Dalitz slice for thrust zeta_T(tau) as an independent check."""
    nt = len(t_centers)
    zt_out = np.zeros(nt)
    da_out = np.zeros(nt)
    for it in range(nt):
        tau = t_centers[it]
        if tau <= 0.0 or tau >= 1.0/3.0:
            continue
        num = 0.0; den = 0.0
        # Region 1: x1=1-tau hardest, x2 in [2*tau, 1-tau], map u = ln(1-x2) in [ln(tau), ln(1-2*tau)]
        u0 = math.log(tau); u1 = math.log(1.0 - 2.0*tau)
        du = (u1 - u0) / n_pts
        for k in range(n_pts):
            u = u0 + (k + 0.5) * du
            z = math.exp(u); x2 = 1.0 - z; x1 = 1.0 - tau
            ok, _, _, _, _, zt, _, _, _, _, _ = _eval_point_zeta(x1, x2, eta_max, n_eta, n_phi, 0.01, False)
            if ok:
                # 2 * CF * (x1^2+x2^2)/(tau*z) * z*du = 2 * CF * (x1^2+x2^2)/tau * du
                w = 2.0 * CF * (x1*x1 + x2*x2) / tau * du
                num += w * zt; den += w
        # Region 2: x3=1-tau hardest, x1 in [2*tau, 1-tau] (symmetric around (1+tau)/2)
        dx = (1.0 - 3.0*tau) / n_pts
        for k in range(n_pts):
            x1 = 2.0*tau + (k + 0.5) * dx
            x2 = 1.0 + tau - x1
            ok, _, _, _, _, zt, _, _, _, _, _ = _eval_point_zeta(x1, x2, eta_max, n_eta, n_phi, 0.01, False)
            if ok:
                w = CF * (x1*x1 + x2*x2) / ((1.0 - x1)*(1.0 - x2)) * dx
                num += w * zt; den += w
        da_out[it] = den
        zt_out[it] = num / den if den > 0 else 0.0
    return da_out, zt_out


def main():
    out_path = Path("submission/PC-011666/data/zeta_and_scale.json")
    weinz = json.loads(Path("submission/PC-011666/data/weinzierl_nnlo.json").read_text())

    t_edges = np.linspace(0.0, 0.34, 35)
    c_edges = np.linspace(0.0, 0.76, 77)
    lny_edges = np.linspace(-10.0, -1.0, 37)
    t_centers = 0.5 * (t_edges[:-1] + t_edges[1:])
    c_centers = 0.5 * (c_edges[:-1] + c_edges[1:])
    y_centers = 0.5 * (lny_edges[:-1] + lny_edges[1:])
    y_lin = np.exp(y_centers)

    # 1. Ultra-fast Born validation (10M events) vs Weinzierl 0904.1077
    t0 = time.time()
    At_f, ktt_f, Ac_f, ktc_f, Ay_f, kty_f = run_born_fast_only(8_000_000, 1e-5, 123, t_edges, c_edges, lny_edges)
    print(f"=== Born 8M MC ({time.time()-t0:.2f}s) vs Weinzierl (0904.1077) ===")
    for k, centers, vals in [("T", t_centers, t_centers * (At_f / 0.01)),
                             ("C", c_centers, c_centers * (Ac_f / 0.01)),
                             ("y3", y_centers, Ay_f / 0.25)]:
        wmap = {round(r["x"], 6): r["xA"] for r in weinz[k]["rows"]}
        diffs = [(x, v, wmap[round(float(x), 6)], (v - wmap[round(float(x), 6)]) / wmap[round(float(x), 6)])
                 for x, v in zip(centers, vals) if wmap.get(round(float(x), 6), 0.0) > 0 and v > 0]
        # exclude exact endpoint edge bins where bin straddles 1/3 or 3/4
        in_diffs = [d for d in diffs if (k == "T" and 0.01 < d[0] < 0.32) or (k == "C" and 0.02 < d[0] < 0.73) or (k == "y3" and -9.5 < d[0] < -1.2)]
        max_rel = max(abs(d[3]) for d in in_diffs)
        print(f"  {k}: {len(in_diffs)} interior bins, max |rel diff| = {max_rel:.3%}")
        for d in in_diffs[::max(1, len(in_diffs)//5)]:
            print(f"    x={d[0]:.3f}: ours={d[1]:.5g} vs Weinzierl={d[2]:.5g} (rel={d[3]:+.3%})")

    # 2. Exact log-Dalitz MC convergence table for zeta_v(v)
    def safe_div(a, b):
        o = np.zeros_like(a, dtype=float)
        m = b > 0
        o[m] = a[m] / b[m]
        return o

    configs = [
        ("coarse",   25_000, 11.0, 48, 10, False, 101),
        ("medium",   80_000, 12.0, 64, 12, True,  202),
        ("fine",    200_000, 13.0, 80, 16, False, 303),
    ]
    conv = []
    final = None
    med_rec = None
    for name, nev, emax, ne, np_, do_rec, seed in configs:
        t0 = time.time()
        res = run_log_dalitz_mc(nev, 1e-5, emax, ne, np_, 0.01, do_rec, seed,
                                t_edges, c_edges, lny_edges)
        dt = time.time() - t0
        At, A2t, ktt, Zt, Zsqt, Z2t, ct = res[0:7]
        Ac, A2c, ktc, Zc, Zsqc, Z2c, cc = res[7:14]
        Ay, A2y, kty, Zy, Zsqy, Z2y, cy = res[14:21]
        ztv = safe_div(Zt, At); zcv = safe_div(Zc, Ac); zyv = safe_div(Zy, Ay)
        print(f"[{name} N={nev}] {dt:.2f}s | zT(0.105,0.205,0.295)=({ztv[10]:.4f},{ztv[20]:.4f},{ztv[29]:.4f}) | "
              f"zC(0.255,0.455,0.595)=({zcv[25]:.4f},{zcv[45]:.4f},{zcv[59]:.4f}) | "
              f"zY(-3.125,-2.125,-1.375)=({zyv[27]:.4f},{zyv[31]:.4f},{zyv[34]:.4f})")
        conv.append({
            "name": name, "n_events": nev, "eta_max": emax, "n_eta": ne, "n_phi": np_,
            "zT_0.105": float(ztv[10]), "zT_0.205": float(ztv[20]), "zT_0.295": float(ztv[29]),
            "zC_0.255": float(zcv[25]), "zC_0.455": float(zcv[45]), "zC_0.595": float(zcv[59]),
            "zY_-3.125": float(zyv[27]), "zY_-2.125": float(zyv[31]), "zY_-1.375": float(zyv[34]),
        })
        if do_rec:
            med_rec = (safe_div(Z2t, At), safe_div(Z2c, Ac), safe_div(Z2y, Ay), ztv, zcv, zyv)
        final = res

    # 3. Independent 1D-sliced quadrature check for thrust
    t0 = time.time()
    da_s, zt_s = run_thrust_exact_slice(t_centers, 120, 13.0, 80, 16)
    print(f"\n=== Independent 1D-sliced thrust check ({time.time()-t0:.2f}s) ===")
    At, A2t, _, Zt, Zsqt, _, ct = final[0:7]
    Ac, A2c, _, Zc, Zsqc, _, cc = final[7:14]
    Ay, A2y, _, Zy, Zsqy, _, cy = final[14:21]
    zt_mc = safe_div(Zt, At); zc_mc = safe_div(Zc, Ac); zy_mc = safe_div(Zy, Ay)
    for ix in [1, 5, 7, 10, 15, 20, 25, 29, 31]:
        print(f"  tau={t_centers[ix]:.3f}: MC={zt_mc[ix]:.4f} (n={int(ct[ix])}) vs 1D-slice={zt_s[ix]:.4f} (diff={zt_mc[ix]-zt_s[ix]:+.4f})")

    # Compute MC standard error of weighted mean Z/A
    def mc_err_ratio(A, Z, Zsq, cnt):
        mean = safe_div(Z, A)
        var_w = safe_div(Zsq, A) - mean * mean
        var_w = np.maximum(0.0, var_w)
        err = np.zeros_like(mean)
        m = cnt > 1
        err[m] = np.sqrt(var_w[m] / cnt[m])
        return err

    zt_err = mc_err_ratio(At, Zt, Zsqt, ct)
    zc_err = mc_err_ratio(Ac, Zc, Zsqc, cc)
    zy_err = mc_err_ratio(Ay, Zy, Zsqy, cy)

    # Fit dynamical scale <k_t>/Q = a * v^b from 8M pure Born MC
    def fit_pl(xs, kts, mask):
        b, la = np.polyfit(np.log(xs[mask]), np.log(kts[mask]), 1)
        return float(np.exp(la)), float(b)

    kt_tv = safe_div(ktt_f, At_f); kt_cv = safe_div(ktc_f, Ac_f); kt_yv = safe_div(kty_f, Ay_f)
    aT, bT = fit_pl(t_centers, kt_tv, (t_centers >= 0.05) & (t_centers <= 0.30))
    aC, bC = fit_pl(c_centers, kt_cv, (c_centers >= 0.15) & (c_centers <= 0.65))
    aY, bY = fit_pl(y_lin, kt_yv, (y_lin >= 0.005) & (y_lin <= 0.25))
    print(f"\n=== Dynamical scale <k_t>/Q = a * v^b (8M Born MC) ===")
    print(f"  T:  a={aT:.4f}, b={bT:.4f} (at 0.15: fit={aT*0.15**bT:.4f}, exact={kt_tv[15]:.4f})")
    print(f"  C:  a={aC:.4f}, b={bC:.4f} (at 0.40: fit={aC*0.40**bC:.4f}, exact={kt_cv[40]:.4f})")
    print(f"  y3: a={aY:.4f}, b={bY:.4f} (at 0.05: fit={aY*0.05**bY:.4f})")

    # Smooth recoil correction c2(v) = (tilde_zeta_2(v, 0.01) / zeta(v) - 1) / 0.01 from medium run
    def calc_c2(zr, z):
        out = np.zeros_like(z)
        m = (np.abs(z) > 0.05) & (zr != 0.0)
        out[m] = (zr[m] / z[m] - 1.0) / 0.01
        return out
    c2_t = calc_c2(med_rec[0], med_rec[3])
    c2_c = calc_c2(med_rec[1], med_rec[4])
    c2_y = calc_c2(med_rec[2], med_rec[5])

    print("\n=== Summary of zeta_v(v) ===")
    print("  T :", [(round(float(t_centers[i]),3), round(float(zt_s[i]),4)) for i in [0,1,4,7,10,15,20,25,29,32]])
    print("  C :", [(round(float(c_centers[i]),3), round(float(zc_mc[i]),4)) for i in [0,5,15,25,35,45,55,65,72]])
    print("  y3:", [(round(float(y_centers[i]),3), round(float(zy_mc[i]),4)) for i in [0,8,16,20,24,27,30,32,34,35]])

    out = {
        "convergence": conv,
        "T": {
            "x": t_centers.tolist(),
            "dA_dx": (At_f / 0.01).tolist(),
            "kt_over_Q": kt_tv.tolist(),
            "kt_fit": {"a": aT, "b": bT},
            "zeta": zt_s.tolist(),       # use exact 1D-sliced quadrature for thrust!
            "zeta_mc": zt_mc.tolist(),
            "zeta_mc_err": zt_err.tolist(),
            "zeta_2j": 2.0,
            "c2_lam001": c2_t.tolist(),
        },
        "C": {
            "x": c_centers.tolist(),
            "dA_dx": (Ac_f / 0.01).tolist(),
            "kt_over_Q": kt_cv.tolist(),
            "kt_fit": {"a": aC, "b": bC},
            "zeta": zc_mc.tolist(),
            "zeta_mc_err": zc_err.tolist(),
            "zeta_2j": 3.0 * math.pi,
            "c2_lam001": c2_c.tolist(),
        },
        "y3": {
            "ln_y": y_centers.tolist(),
            "x": y_lin.tolist(),
            "dA_dlny": (Ay_f / 0.25).tolist(),
            "kt_over_Q": kt_yv.tolist(),
            "kt_fit": {"a": aY, "b": bY},
            "zeta": zy_mc.tolist(),
            "zeta_mc_err": zy_err.tolist(),
            "zeta_2j": 0.0,
            "c2_lam001": c2_y.tolist(),
        },
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
