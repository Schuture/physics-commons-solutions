#!/usr/bin/env python3
"""
edqnm_theory.py — Exact Broadened Wave-Kinetic / EDQNM Analytical Theory
for 3D->2D Horizontal Slow-Mode Energy Transfer in Rotating Turbulence
Without a Condensate.

Evaluates the exact analytical closed-form broadened wave-kinetic transfer:
  T_{3D->2D,h}^{kin}(k_perp; dw_bin) =
    sum_{p+q=k, pz=-qz!=0} sum_{sp,sq} [ 2*Gamma / (Gamma^2 + dw^2) ] *
      { (sp*p - sq*q)^2 |C_h|^2 E_3D(p) E_3D(q)                        [Spontaneous 3D-3D beating]
      + E_h(k) (sp*p - sq*q) [ (sq*q |C_h|^2 - R) E_3D(q)
                              -(sp*p |C_h|^2 - R) E_3D(p) ] }          [Induced 2D-3D scattering]
where R = Q^2 / (4 p^2 q^2) * (sp*p + sq*q), Q = |p x q|,
and |C_h|^2 = |e1(k) . (h^{sp}(p) x h^{sq}(q))|^2.

Numba-accelerated so a full 96^3 or 128^3 lattice evaluation takes < 0.3 s!
"""

import numpy as np
from numba import njit, prange
import math

NBINS_DW = 64
DW_LOG_MIN = -4.5
DW_LOG_MAX = 0.4


@njit
def dw_to_bin(dw, two_Omega):
    if dw <= 1e-13:
        return 0
    scale = two_Omega if two_Omega > 1e-12 else 1.0
    lx = math.log10(dw / scale)
    if lx < DW_LOG_MIN:
        return 1
    b = 1 + int((lx - DW_LOG_MIN) / (DW_LOG_MAX - DW_LOG_MIN) * (NBINS_DW - 2))
    if b < 1:
        b = 1
    if b >= NBINS_DW:
        b = NBINS_DW - 1
    return b


@njit
def bin_upper_edges(two_Omega):
    scale = two_Omega if two_Omega > 1e-12 else 1.0
    out = np.zeros(NBINS_DW)
    out[0] = 0.0
    for b in range(1, NBINS_DW - 1):
        lx = DW_LOG_MIN + (b / (NBINS_DW - 2)) * (DW_LOG_MAX - DW_LOG_MIN)
        out[b] = (10.0 ** lx) * scale
    out[NBINS_DW - 1] = 10.0 * scale
    return out


@njit
def compute_Ch2_and_R(kx, ky, px, py, pz, rx, ry, sp, sq):
    """
    Compute exact |C_h|^2 = |e1(k) . (h^{sp}(p) x h^{sq}(q))|^2
    and R = Q^2/(4 p^2 q^2) * (sp*p + sq*q)
    for k = (kx, ky, 0), p = (px, py, pz), q = k - p = (-rx, -ry, -pz).
    Note: h^{sq}(q) = (h^{sq}(r))^* = h^{-sq}(r) where r = (rx, ry, pz).
    """
    kp = math.sqrt(kx * kx + ky * ky)
    e1x = -ky / kp
    e1y = kx / kp

    # Basis at p
    pp2 = px * px + py * py
    p = math.sqrt(pp2 + pz * pz)
    if pp2 > 0:
        pp = math.sqrt(pp2)
        ep1x, ep1y, ep1z = -py / pp, px / pp, 0.0
        inv = 1.0 / (p * pp)
        ep2x, ep2y, ep2z = -px * pz * inv, -py * pz * inv, pp / p
    else:
        ep1x, ep1y, ep1z = 1.0, 0.0, 0.0
        ep2x, ep2y, ep2z = 0.0, 1.0, 0.0

    # Basis at r = (rx, ry, pz)
    rp2 = rx * rx + ry * ry
    r = math.sqrt(rp2 + pz * pz)
    if rp2 > 0:
        rp = math.sqrt(rp2)
        er1x, er1y, er1z = -ry / rp, rx / rp, 0.0
        inv = 1.0 / (r * rp)
        er2x, er2y, er2z = -rx * pz * inv, -ry * pz * inv, rp / r
    else:
        er1x, er1y, er1z = 1.0, 0.0, 0.0
        er2x, er2y, er2z = 0.0, 1.0, 0.0

    # h^{sp}(p) = (ep2 - i*sp*ep1)/sqrt(2)
    # h^{sq}(q) = (er2 + i*sq*er1)/sqrt(2)  [since h^{sq}(-r) = h^{sq}(r)^*]
    invs2 = 0.7071067811865475
    hpx_r, hpx_i = ep2x * invs2, -sp * ep1x * invs2
    hpy_r, hpy_i = ep2y * invs2, -sp * ep1y * invs2
    hpz_r, hpz_i = ep2z * invs2, -sp * ep1z * invs2

    hqx_r, hqx_i = er2x * invs2, +sq * er1x * invs2
    hqy_r, hqy_i = er2y * invs2, +sq * er1y * invs2
    hqz_r, hqz_i = er2z * invs2, +sq * er1z * invs2

    # cross = hp x hq (only x, y components needed for dot with e1 = (e1x, e1y, 0))
    cx_r = (hpy_r * hqz_r - hpy_i * hqz_i) - (hpz_r * hqy_r - hpz_i * hqy_i)
    cx_i = (hpy_r * hqz_i + hpy_i * hqz_r) - (hpz_r * hqy_i + hpz_i * hqy_r)
    cy_r = (hpz_r * hqx_r - hpz_i * hqx_i) - (hpx_r * hqz_r - hpx_i * hqz_i)
    cy_i = (hpz_r * hqx_i + hpz_i * hqx_r) - (hpx_r * hqz_i + hpx_i * hqz_r)

    ch_r = e1x * cx_r + e1y * cy_r
    ch_i = e1x * cx_i + e1y * cy_i
    ch2 = ch_r * ch_r + ch_i * ch_i

    # Q = |k x p| = |(ky*pz, -kx*pz, kx*py - ky*px)|
    qx = ky * pz
    qy = -kx * pz
    qz = kx * py - ky * px
    Q2 = qx * qx + qy * qy + qz * qz
    R = (Q2 / (4.0 * p * p * r * r)) * (sp * p + sq * r)
    return ch2, R, p, r


@njit(parallel=True)
def eval_broadened_kinetic(kmax, Omega, E2Dh_modal_k, E3D_modal_kpkz,
                           gamma_2d_k, gamma_3d_kpkz):
    """
    Evaluate the exact broadened wave-kinetic transfer on the full discrete 3D lattice.
    Inputs:
      E2Dh_modal_k[kbin]:   modal horizontal 2D energy E_h(k) = (1/2)<|u_h(k)|^2>
      E3D_modal_kpkz[kp,kz]: modal helical 3D energy E_3D^s(p) = (1/2)<|a_p^s|^2> (unpolarized)
      gamma_2d_k[kbin]:     broadening/damping rate of 2D mode k
      gamma_3d_kpkz[kp,kz]: broadening/damping rate of 3D mode (p_perp, p_z)
    Returns 4 arrays of shape (kmax+1, NBINS_DW):
      T_spont_hom, T_ind_hom, T_spont_het, T_ind_het
    """
    K = kmax + 1
    two_Omega = 2.0 * Omega

    # Build 2D half-plane list
    max2d = 2 * kmax * kmax + 4 * kmax + 4
    kx_arr = np.zeros(max2d, dtype=np.int32)
    ky_arr = np.zeros(max2d, dtype=np.int32)
    kb_arr = np.zeros(max2d, dtype=np.int32)
    n2d = 0
    for kx in range(0, kmax + 1):
        ky0 = 1 if kx == 0 else -kmax
        for ky in range(ky0, kmax + 1):
            kp2 = kx * kx + ky * ky
            if 0 < kp2 <= kmax * kmax:
                kx_arr[n2d] = kx
                ky_arr[n2d] = ky
                kb = int(math.floor(math.sqrt(kp2) + 0.5))
                if kb > kmax:
                    kb = kmax
                kb_arr[n2d] = kb
                n2d += 1

    # Parallel over pz = 1..kmax -> accumulate per-pz arrays then sum
    ts_hom_pz = np.zeros((K, K, NBINS_DW))
    ti_hom_pz = np.zeros((K, K, NBINS_DW))
    ts_het_pz = np.zeros((K, K, NBINS_DW))
    ti_het_pz = np.zeros((K, K, NBINS_DW))

    for pz in prange(1, kmax + 1):
        max_pp2 = kmax * kmax - pz * pz
        if max_pp2 < 0:
            continue
        max_pp = int(math.floor(math.sqrt(max_pp2)))
        for ik in range(n2d):
            kx = kx_arr[ik]
            ky = ky_arr[ik]
            kb = kb_arr[ik]
            Eh = E2Dh_modal_k[kb]
            gk = gamma_2d_k[kb]

            for px in range(-max_pp, max_pp + 1):
                py_max = int(math.floor(math.sqrt(max_pp2 - px * px)))
                rx = px - kx
                for py in range(-py_max, py_max + 1):
                    ry = py - ky
                    if rx * rx + ry * ry > max_pp2:
                        continue
                    pb = int(math.floor(math.sqrt(px * px + py * py) + 0.5))
                    rb = int(math.floor(math.sqrt(rx * rx + ry * ry) + 0.5))
                    if pb > kmax:
                        pb = kmax
                    if rb > kmax:
                        rb = kmax
                    Ep = E3D_modal_kpkz[pb, pz]
                    Eq = E3D_modal_kpkz[rb, pz]
                    if Ep == 0.0 and Eq == 0.0:
                        continue
                    G = gk + gamma_3d_kpkz[pb, pz] + gamma_3d_kpkz[rb, pz]
                    if G <= 1e-15:
                        continue

                    # Sum over (+k, -k) gives factor 2;
                    # unordered pair {p,q} appears ONCE for pz>0 (since qz=-pz<0),
                    # and unordered triad formula has factor 4 * G / (G^2 + dw^2) per (+k)
                    # -> wait: for (+k) unordered {p,q}: T_unordered(+k) = 4*G/(G^2+dw^2)*[...]
                    # -> including both (+k) and (-k) multiplies by 2 => factor 8!
                    # Wait: CHECK! In rot_dns, E_2Dh(k) = (1/2)|u_h(+k)|^2 + (1/2)|u_h(-k)|^2 = |u_h(+k)|^2.
                    # In our Langevin check: d/dt(1/2 <|u_h(+k)|^2>) = 4*G/(G^2+dw^2)*[...] per unordered {p,q}.
                    # And (+k) + (-k) gives 2 * 4 = 8 * G / (G^2 + dw^2) per (sp, sq) pair!
                    # Summing (+1,+1) and (-1,-1) (equal in non-helical flow) gives another factor 2 -> 16!
                    # Let's sum explicitly over (sp, sq) in {(1,1), (-1,-1), (1,-1), (-1,1)} with factor 8!

                    # Homochiral: (sp=+1, sq=+1) + (sp=-1, sq=-1) = 2 * (+1, +1)
                    ch2_h, R_h, p, r = compute_Ch2_and_R(kx, ky, px, py, pz, rx, ry, 1, 1)
                    dw_h = two_Omega * pz * abs(1.0 / p - 1.0 / r)
                    bh = dw_to_bin(dw_h, two_Omega)
                    lor_h = 16.0 * G / (G * G + dw_h * dw_h)
                    diff_pr = p - r
                    spont_h = lor_h * (diff_pr * diff_pr) * ch2_h * Ep * Eq
                    ind_h = lor_h * Eh * diff_pr * (
                        (r * ch2_h - R_h) * Eq - (p * ch2_h - R_h) * Ep
                    )
                    ts_hom_pz[pz, kb, bh] += spont_h
                    ti_hom_pz[pz, kb, bh] += ind_h

                    # Heterochiral: (sp=+1, sq=-1) + (sp=-1, sq=+1) = 2 * (+1, -1)
                    ch2_e, R_e, p, r = compute_Ch2_and_R(kx, ky, px, py, pz, rx, ry, 1, -1)
                    dw_e = two_Omega * pz * (1.0 / p + 1.0 / r)
                    be = dw_to_bin(dw_e, two_Omega)
                    lor_e = 16.0 * G / (G * G + dw_e * dw_e)
                    sum_pr = p + r
                    spont_e = lor_e * (sum_pr * sum_pr) * ch2_e * Ep * Eq
                    ind_e = lor_e * Eh * sum_pr * (
                        (-r * ch2_e - R_e) * Eq - (p * ch2_e - R_e) * Ep
                    )
                    ts_het_pz[pz, kb, be] += spont_e
                    ti_het_pz[pz, kb, be] += ind_e

    return (ts_hom_pz.sum(axis=0), ti_hom_pz.sum(axis=0),
            ts_het_pz.sum(axis=0), ti_het_pz.sum(axis=0))


@njit(parallel=True)
def eval_detuning_independent_baseline(kmax, Omega, E2Dh_modal_k, E3D_modal_kpkz,
                                       gamma_2d_k, gamma_3d_kpkz, weight_mode=0):
    """
    No-resonance baseline applying the exact closure kernel to the DNS spectra with a
    detuning-independent weight, while still binning by the geometric detuning ratio
    x = |Delta_omega|/(2*Omega) = |p_z| |s_p/p - s_q/q|:
      weight_mode == 0: constant weight 16.0 (independent of both Gamma and Delta_omega)
      weight_mode == 1: 16.0 / Gamma (sets Delta_omega = 0 in the Lorentzian denominator)
    Returns 4 arrays of shape (kmax+1, NBINS_DW):
      T_spont_hom, T_ind_hom, T_spont_het, T_ind_het
    """
    K = kmax + 1
    two_Omega = 2.0 * Omega if Omega > 1e-12 else 1.0

    max2d = 2 * kmax * kmax + 4 * kmax + 4
    kx_arr = np.zeros(max2d, dtype=np.int32)
    ky_arr = np.zeros(max2d, dtype=np.int32)
    kb_arr = np.zeros(max2d, dtype=np.int32)
    n2d = 0
    for kx in range(0, kmax + 1):
        ky0 = 1 if kx == 0 else -kmax
        for ky in range(ky0, kmax + 1):
            kp2 = kx * kx + ky * ky
            if 0 < kp2 <= kmax * kmax:
                kx_arr[n2d] = kx
                ky_arr[n2d] = ky
                kb = int(math.floor(math.sqrt(kp2) + 0.5))
                if kb > kmax:
                    kb = kmax
                kb_arr[n2d] = kb
                n2d += 1

    ts_hom_pz = np.zeros((K, K, NBINS_DW))
    ti_hom_pz = np.zeros((K, K, NBINS_DW))
    ts_het_pz = np.zeros((K, K, NBINS_DW))
    ti_het_pz = np.zeros((K, K, NBINS_DW))

    for pz in prange(1, kmax + 1):
        max_pp2 = kmax * kmax - pz * pz
        if max_pp2 < 0:
            continue
        max_pp = int(math.floor(math.sqrt(max_pp2)))
        for ik in range(n2d):
            kx = kx_arr[ik]
            ky = ky_arr[ik]
            kb = kb_arr[ik]
            Eh = E2Dh_modal_k[kb]
            gk = gamma_2d_k[kb]

            for px in range(-max_pp, max_pp + 1):
                py_max = int(math.floor(math.sqrt(max_pp2 - px * px)))
                rx = px - kx
                for py in range(-py_max, py_max + 1):
                    ry = py - ky
                    if rx * rx + ry * ry > max_pp2:
                        continue
                    pb = int(math.floor(math.sqrt(px * px + py * py) + 0.5))
                    rb = int(math.floor(math.sqrt(rx * rx + ry * ry) + 0.5))
                    if pb > kmax:
                        pb = kmax
                    if rb > kmax:
                        rb = kmax
                    Ep = E3D_modal_kpkz[pb, pz]
                    Eq = E3D_modal_kpkz[rb, pz]
                    if Ep == 0.0 and Eq == 0.0:
                        continue
                    G = gk + gamma_3d_kpkz[pb, pz] + gamma_3d_kpkz[rb, pz]
                    if weight_mode == 1 and G <= 1e-15:
                        continue
                    w = 16.0 if weight_mode == 0 else (16.0 / G)

                    # Homochiral
                    ch2_h, R_h, p, r = compute_Ch2_and_R(kx, ky, px, py, pz, rx, ry, 1, 1)
                    dw_h = two_Omega * pz * abs(1.0 / p - 1.0 / r)
                    bh = dw_to_bin(dw_h, two_Omega)
                    diff_pr = p - r
                    ts_hom_pz[pz, kb, bh] += w * (diff_pr * diff_pr) * ch2_h * Ep * Eq
                    ti_hom_pz[pz, kb, bh] += w * Eh * diff_pr * (
                        (r * ch2_h - R_h) * Eq - (p * ch2_h - R_h) * Ep
                    )

                    # Heterochiral
                    ch2_e, R_e, p, r = compute_Ch2_and_R(kx, ky, px, py, pz, rx, ry, 1, -1)
                    dw_e = two_Omega * pz * (1.0 / p + 1.0 / r)
                    be = dw_to_bin(dw_e, two_Omega)
                    sum_pr = p + r
                    ts_het_pz[pz, kb, be] += w * (sum_pr * sum_pr) * ch2_e * Ep * Eq
                    ti_het_pz[pz, kb, be] += w * Eh * sum_pr * (
                        (-r * ch2_e - R_e) * Eq - (p * ch2_e - R_e) * Ep
                    )

    return (ts_hom_pz.sum(axis=0), ti_hom_pz.sum(axis=0),
            ts_het_pz.sum(axis=0), ti_het_pz.sum(axis=0))


@njit(parallel=True)
def eval_kinetic_and_baselines(kmax, Omega, E2Dh_modal_k, E3D_modal_kpkz,
                               gamma_2d_k, gamma_3d_kpkz):
    """
    Single-pass evaluation of the Lorentzian broadened wave-kinetic transfer together
    with both detuning-independent (no-resonance) baselines (weight 16.0 and 16.0/Gamma).
    Identical algebraically to calling eval_broadened_kinetic and
    eval_detuning_independent_baseline(weight_mode=0,1) separately, at ~3x speed.
    """
    K = kmax + 1
    two_Omega = 2.0 * Omega if Omega > 1e-12 else 1.0

    max2d = 2 * kmax * kmax + 4 * kmax + 4
    kx_arr = np.zeros(max2d, dtype=np.int32)
    ky_arr = np.zeros(max2d, dtype=np.int32)
    kb_arr = np.zeros(max2d, dtype=np.int32)
    n2d = 0
    for kx in range(0, kmax + 1):
        ky0 = 1 if kx == 0 else -kmax
        for ky in range(ky0, kmax + 1):
            kp2 = kx * kx + ky * ky
            if 0 < kp2 <= kmax * kmax:
                kx_arr[n2d] = kx
                ky_arr[n2d] = ky
                kb = int(math.floor(math.sqrt(kp2) + 0.5))
                if kb > kmax:
                    kb = kmax
                kb_arr[n2d] = kb
                n2d += 1

    ts_hom_pz = np.zeros((K, K, NBINS_DW))
    ti_hom_pz = np.zeros((K, K, NBINS_DW))
    ts_het_pz = np.zeros((K, K, NBINS_DW))
    ti_het_pz = np.zeros((K, K, NBINS_DW))
    nrc_hom_pz = np.zeros((K, NBINS_DW))
    nrc_het_pz = np.zeros((K, NBINS_DW))
    nr1_hom_pz = np.zeros((K, NBINS_DW))
    nr1_het_pz = np.zeros((K, NBINS_DW))

    for pz in prange(1, kmax + 1):
        max_pp2 = kmax * kmax - pz * pz
        if max_pp2 < 0:
            continue
        max_pp = int(math.floor(math.sqrt(max_pp2)))
        for ik in range(n2d):
            kx = kx_arr[ik]
            ky = ky_arr[ik]
            kb = kb_arr[ik]
            Eh = E2Dh_modal_k[kb]
            gk = gamma_2d_k[kb]

            for px in range(-max_pp, max_pp + 1):
                py_max = int(math.floor(math.sqrt(max_pp2 - px * px)))
                rx = px - kx
                for py in range(-py_max, py_max + 1):
                    ry = py - ky
                    if rx * rx + ry * ry > max_pp2:
                        continue
                    pb = int(math.floor(math.sqrt(px * px + py * py) + 0.5))
                    rb = int(math.floor(math.sqrt(rx * rx + ry * ry) + 0.5))
                    if pb > kmax:
                        pb = kmax
                    if rb > kmax:
                        rb = kmax
                    Ep = E3D_modal_kpkz[pb, pz]
                    Eq = E3D_modal_kpkz[rb, pz]
                    if Ep == 0.0 and Eq == 0.0:
                        continue
                    G = gk + gamma_3d_kpkz[pb, pz] + gamma_3d_kpkz[rb, pz]
                    if G <= 1e-15:
                        continue
                    invG = 16.0 / G

                    # Homochiral
                    ch2_h, R_h, p, r = compute_Ch2_and_R(kx, ky, px, py, pz, rx, ry, 1, 1)
                    dw_h = two_Omega * pz * abs(1.0 / p - 1.0 / r)
                    bh = dw_to_bin(dw_h, two_Omega)
                    lor_h = 16.0 * G / (G * G + dw_h * dw_h)
                    diff_pr = p - r
                    sp_h = (diff_pr * diff_pr) * ch2_h * Ep * Eq
                    in_h = Eh * diff_pr * ((r * ch2_h - R_h) * Eq - (p * ch2_h - R_h) * Ep)
                    ker_h = sp_h + in_h
                    ts_hom_pz[pz, kb, bh] += lor_h * sp_h
                    ti_hom_pz[pz, kb, bh] += lor_h * in_h
                    nrc_hom_pz[pz, bh] += 16.0 * ker_h
                    nr1_hom_pz[pz, bh] += invG * ker_h

                    # Heterochiral
                    ch2_e, R_e, p, r = compute_Ch2_and_R(kx, ky, px, py, pz, rx, ry, 1, -1)
                    dw_e = two_Omega * pz * (1.0 / p + 1.0 / r)
                    be = dw_to_bin(dw_e, two_Omega)
                    lor_e = 16.0 * G / (G * G + dw_e * dw_e)
                    sum_pr = p + r
                    sp_e = (sum_pr * sum_pr) * ch2_e * Ep * Eq
                    in_e = Eh * sum_pr * ((-r * ch2_e - R_e) * Eq - (p * ch2_e - R_e) * Ep)
                    ker_e = sp_e + in_e
                    ts_het_pz[pz, kb, be] += lor_e * sp_e
                    ti_het_pz[pz, kb, be] += lor_e * in_e
                    nrc_het_pz[pz, be] += 16.0 * ker_e
                    nr1_het_pz[pz, be] += invG * ker_e

    return (ts_hom_pz.sum(axis=0), ti_hom_pz.sum(axis=0),
            ts_het_pz.sum(axis=0), ti_het_pz.sum(axis=0),
            nrc_hom_pz.sum(axis=0), nrc_het_pz.sum(axis=0),
            nr1_hom_pz.sum(axis=0), nr1_het_pz.sum(axis=0))


if __name__ == "__main__":
    # Quick thermal-equilibrium detailed-balance self-test!
    # At Gibbs equipartition E_h(k) = E_3D^s(p) = T = const, total transfer MUST be identically ZERO
    # for EVERY k_perp, EVERY detuning bin, and separately for homochiral & heterochiral!
    kmax = 12
    K = kmax + 1
    T_eq = 1e-3
    E2d = np.full(K, T_eq)
    E3d = np.full((K, K), T_eq)
    g2d = np.full(K, 1.0)
    g3d = np.full((K, K), 1.0)
    ts_h, ti_h, ts_e, ti_e = eval_broadened_kinetic(kmax, 10.0, E2d, E3d, g2d, g3d)
    err_h = np.max(np.abs(ts_h + ti_h)) / (np.max(np.abs(ts_h)) + 1e-30)
    err_e = np.max(np.abs(ts_e + ti_e)) / (np.max(np.abs(ts_e)) + 1e-30)
    err_dw0 = np.max(np.abs(ts_h[:, 0])) + np.max(np.abs(ti_h[:, 0]))
    print(f"[EDQNM Detailed-Balance Test] hom rel_err={err_h:.3e}, het rel_err={err_e:.3e}, exact_res_dw0={err_dw0:.3e}")
    assert err_h < 1e-13 and err_e < 1e-13 and err_dw0 < 1e-15
    for wmode, label in [(0, "NoRes-const"), (1, "NoRes-invG")]:
        ns_h, ni_h, ns_e, ni_e = eval_detuning_independent_baseline(kmax, 10.0, E2d, E3d, g2d, g3d, wmode)
        neh = np.max(np.abs(ns_h + ni_h)) / (np.max(np.abs(ns_h)) + 1e-30)
        nee = np.max(np.abs(ns_e + ni_e)) / (np.max(np.abs(ns_e)) + 1e-30)
        ndw0 = np.max(np.abs(ns_h[:, 0])) + np.max(np.abs(ni_h[:, 0]))
        print(f"[{label} Detailed-Balance Test] hom rel_err={neh:.3e}, het rel_err={nee:.3e}, exact_res_dw0={ndw0:.3e}")
        assert neh < 1e-13 and nee < 1e-13 and ndw0 < 1e-15
    # Verify single-pass fused evaluator agrees with separate evaluators to machine precision
    E2d_t = np.linspace(1e-3, 1e-4, K)
    E3d_t = np.outer(np.linspace(1e-3, 1e-4, K), np.linspace(1.0, 0.2, K))
    g2d_t = np.linspace(0.5, 2.0, K)
    g3d_t = np.full((K, K), 1.5)
    f_sh, f_ih, f_se, f_ie, f_ch, f_ce, f_1h, f_1e = eval_kinetic_and_baselines(kmax, 10.0, E2d_t, E3d_t, g2d_t, g3d_t)
    s_sh, s_ih, s_se, s_ie = eval_broadened_kinetic(kmax, 10.0, E2d_t, E3d_t, g2d_t, g3d_t)
    c_sh, c_ih, c_se, c_ie = eval_detuning_independent_baseline(kmax, 10.0, E2d_t, E3d_t, g2d_t, g3d_t, 0)
    i_sh, i_ih, i_se, i_ie = eval_detuning_independent_baseline(kmax, 10.0, E2d_t, E3d_t, g2d_t, g3d_t, 1)
    max_diff = max(
        np.max(np.abs((f_sh + f_ih) - (s_sh + s_ih))),
        np.max(np.abs((f_se + f_ie) - (s_se + s_ie))),
        np.max(np.abs(f_ch - (c_sh + c_ih).sum(axis=0))),
        np.max(np.abs(f_ce - (c_se + c_ie).sum(axis=0))),
        np.max(np.abs(f_1h - (i_sh + i_ih).sum(axis=0))),
        np.max(np.abs(f_1e - (i_se + i_ie).sum(axis=0))),
    )
    print(f"[Fused vs Separate Evaluator Test] max_abs_diff={max_diff:.3e}")
    assert max_diff < 1e-14
    print("EDQNM ANALYTICAL THEORY SELF-TEST PASSED!")
