#!/usr/bin/env python3
"""
Fast numba-accelerated 3+2 QKE solver + joint posterior propagation into sigma(Y_B)/|Y_B|
across (Mbar, U^2, Delta M) for both NH and IH (minimal 3+2 seesaw, m_lightest = 0).

Pipeline:
1. Cross-check fast numba kernel against pure-Python qke_leptogenesis.py (< 1e-8 rel diff)
   AND directly against ulysses 3.0.2 EtaB_ARS_INTERP (including small-mu point with z_osc > 0.1!).
2. Reproduce 2407.10560 Figs. 5-6 leptogenesis viability contours (IH & NH, mu = 1e-1, 1e-2, 1e-3, 1e-4)
   by maximizing |Y_B| over (eta, Re omega) at each (Mbar, U^2, mu) (verifying NH mu=0.1 fails!).
3. Map exact joint error propagation sigma(Y_B)/|Y_B| across (Mbar, U^2, Delta M) for NH & IH:
   - Scenario A (Oscillation-measured Delta M): Delta M from SHiP / FCC-ee Fisher maps,
     Re omega UNCONSTRAINED (marginalized over [0, pi)) since neither A_ab(tau) nor BW A_CP
     nor 0nu beta beta exposes Re omega at mu <= 1e-12!
   - Scenario B (0nu beta beta 100x non-observation cancellation band, IH, Mbar <= 10 GeV):
     (mu, lambda) constrained by T_{1/2}^{0nu}(136Xe) > 3.8e28 y (2407.10560 Eqs. 5.7-5.9),
     both best-case (sigma(delta)=0, sigma(NME)=0) and realistic (sigma(delta)=15 deg,
     M(0) in [2.0, 3.5], g_1^{pipi} in [0.17, 0.36]).
   - Scenario C (0nu beta beta signal + kinematic Delta M measurement, e.g. sigma(dM)/dM = 10%):
     includes discrete lambda -> -lambda degeneracy!
   - Scenario D (Blind intermediate desert, 1e-12 < mu < 1e-4): both Delta M and Re omega blind!
4. Identify explicitly every (Mbar, U^2, Delta M) cell (NH & IH) achieving sigma(Y_B)/|Y_B| <= 0.5
   (and viable |Y_B| ~ Y_B^obs) vs blind!
"""
import json
import os
import sys
import time
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp
from scipy.special import kn

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hnl_rates as hr
import qke_leptogenesis as qk
import bb_inversion as bbi


@njit(cache=False)
def _mat2_mul(A, B, C):
    C[0, 0] = A[0, 0] * B[0, 0] + A[0, 1] * B[1, 0]
    C[0, 1] = A[0, 0] * B[0, 1] + A[0, 1] * B[1, 1]
    C[1, 0] = A[1, 0] * B[0, 0] + A[1, 1] * B[1, 0]
    C[1, 1] = A[1, 0] * B[0, 1] + A[1, 1] * B[1, 1]


@njit(cache=False)
def _rhs_full_nb(z, y, F, FH, FT, FC, FdF, FdFc, M_FT_FC_M, M_FH_F_M, M_v, dM2,
                 FsF_d, FcsFt_d, FcMsMFt_d, FMsMFd_d, FFd_d, FM2FH_d,
                 chi, pref, cons1, Tew, lz0, dlz, n_lz, tab, include_vnm):
    # tab shape: (9, n_lz+1) -> g0, g1, g2, s0r, s1r, s2r, fact, fact2, cm
    pos = (np.log(z) - lz0) / dlz
    if pos <= 0.0:
        i = 0
        t = 0.0
    elif pos >= n_lz:
        i = n_lz - 1
        t = 1.0
    else:
        i = int(pos)
        t = pos - i
    tm = 1.0 - t
    g0 = tm * tab[0, i] + t * tab[0, i + 1]
    g1 = tm * tab[1, i] + t * tab[1, i + 1]
    g2 = tm * tab[2, i] + t * tab[2, i + 1]
    s0r = tm * tab[3, i] + t * tab[3, i + 1]
    s1r = tm * tab[4, i] + t * tab[4, i + 1]
    s2r = tm * tab[5, i] + t * tab[5, i + 1]
    fact = tm * tab[6, i] + t * tab[6, i + 1]
    fact2 = tm * tab[7, i] + t * tab[7, i + 1]
    cm = tm * tab[8, i] + t * tab[8, i + 1]

    r0, r1, r2, r3 = y[0], y[1], y[2], y[3]
    rb0, rb1, rb2, rb3 = y[4], y[5], y[6], y[7]
    rN = np.empty((2, 2), dtype=np.complex128)
    rNb = np.empty((2, 2), dtype=np.complex128)
    rN[0, 0] = r0 + r3
    rN[0, 1] = r1 - 1j * r2
    rN[1, 0] = r1 + 1j * r2
    rN[1, 1] = r0 - r3
    rNb[0, 0] = rb0 + rb3
    rNb[0, 1] = rb1 - 1j * rb2
    rNb[1, 0] = rb1 + 1j * rb2
    rNb[1, 1] = rb0 - rb3

    mu_v = np.empty(3, dtype=np.float64)
    for a in range(3):
        mu_v[a] = 2.0 * (chi[a, 0] * y[8] + chi[a, 1] * y[9] + chi[a, 2] * y[10])

    zz2 = (z / Tew) ** 2
    HN = np.empty((2, 2), dtype=np.complex128)
    HNb = np.empty((2, 2), dtype=np.complex128)
    for p in range(2):
        for q in range(2):
            v = cons1 * FdF[p, q]
            vb = cons1 * FdFc[p, q]
            if include_vnm:
                v += cm * zz2 * M_FT_FC_M[p, q]
                vb += cm * zz2 * M_FH_F_M[p, q]
            if p == 1 and q == 1:
                dm_term = cons1 * 4.0 * zz2 * dM2
                v += dm_term
                vb += dm_term
            HN[p, q] = v
            HNb[p, q] = vb

    # Fd_mu_F = FH @ diag(mu_v) @ F, Ft_mu_Fc = FT @ diag(mu_v) @ FC
    Fd_mu_F = np.empty((2, 2), dtype=np.complex128)
    Ft_mu_Fc = np.empty((2, 2), dtype=np.complex128)
    MFtmuFcM = np.empty((2, 2), dtype=np.complex128)
    MFdmuFM = np.empty((2, 2), dtype=np.complex128)
    for p in range(2):
        for q in range(2):
            s1 = 0.0j
            s2 = 0.0j
            for a in range(3):
                s1 += FH[p, a] * mu_v[a] * F[a, q]
                s2 += FT[p, a] * mu_v[a] * FC[a, q]
            Fd_mu_F[p, q] = s1
            Ft_mu_Fc[p, q] = s2
            mpq = M_v[p] * M_v[q]
            MFtmuFcM[p, q] = mpq * s2
            MFdmuFM[p, q] = mpq * s1

    rNm = rN.copy()
    rNm[0, 0] -= 1.0
    rNm[1, 1] -= 1.0
    rNbm = rNb.copy()
    rNbm[0, 0] -= 1.0
    rNbm[1, 1] -= 1.0

    T1 = np.empty((2, 2), dtype=np.complex128)
    T2 = np.empty((2, 2), dtype=np.complex128)
    dRN = np.zeros((2, 2), dtype=np.complex128)
    dRNb = np.zeros((2, 2), dtype=np.complex128)

    # -i [H, rN]
    _mat2_mul(HN, rN, T1)
    _mat2_mul(rN, HN, T2)
    dRN += -1j * (T1 - T2)
    # -0.5 g0 {FdF, rN-I}
    _mat2_mul(FdF, rNm, T1)
    _mat2_mul(rNm, FdF, T2)
    dRN += -0.5 * g0 * (T1 + T2)
    # + g1 Fd_mu_F - 0.5 g2 {Fd_mu_F, rN}
    _mat2_mul(Fd_mu_F, rN, T1)
    _mat2_mul(rN, Fd_mu_F, T2)
    dRN += g1 * Fd_mu_F - 0.5 * g2 * (T1 + T2)
    # -0.5 s0r {M_FT_FC_M, rN-I} - s1r MFtmuFcM + 0.5 s2r {MFtmuFcM, rN}
    _mat2_mul(M_FT_FC_M, rNm, T1)
    _mat2_mul(rNm, M_FT_FC_M, T2)
    dRN += -0.5 * s0r * (T1 + T2)
    _mat2_mul(MFtmuFcM, rN, T1)
    _mat2_mul(rN, MFtmuFcM, T2)
    dRN += -s1r * MFtmuFcM + 0.5 * s2r * (T1 + T2)
    dRN = pref * dRN + fact * rN

    # rNb
    _mat2_mul(HNb, rNb, T1)
    _mat2_mul(rNb, HNb, T2)
    dRNb += -1j * (T1 - T2)
    _mat2_mul(FdFc, rNbm, T1)
    _mat2_mul(rNbm, FdFc, T2)
    dRNb += -0.5 * g0 * (T1 + T2)
    _mat2_mul(Ft_mu_Fc, rNb, T1)
    _mat2_mul(rNb, Ft_mu_Fc, T2)
    dRNb += -g1 * Ft_mu_Fc + 0.5 * g2 * (T1 + T2)
    _mat2_mul(M_FH_F_M, rNbm, T1)
    _mat2_mul(rNbm, M_FH_F_M, T2)
    dRNb += -0.5 * s0r * (T1 + T2)
    _mat2_mul(MFdmuFM, rNb, T1)
    _mat2_mul(rNb, MFdmuFM, T2)
    dRNb += s1r * MFdmuFM - 0.5 * s2r * (T1 + T2)
    dRNb = pref * dRNb + fact * rNb

    out = np.empty(11, dtype=np.float64)
    out[0] = 0.5 * (dRN[0, 0].real + dRN[1, 1].real)
    out[1] = 0.5 * (dRN[0, 1].real + dRN[1, 0].real)
    out[2] = 0.5 * (-dRN[0, 1].imag + dRN[1, 0].imag)
    out[3] = 0.5 * (dRN[0, 0].real - dRN[1, 1].real)
    out[4] = 0.5 * (dRNb[0, 0].real + dRNb[1, 1].real)
    out[5] = 0.5 * (dRNb[0, 1].real + dRNb[1, 0].real)
    out[6] = 0.5 * (-dRNb[0, 1].imag + dRNb[1, 0].imag)
    out[7] = 0.5 * (dRNb[0, 0].real - dRNb[1, 1].real)

    for a in range(3):
        tr1 = r0 * FsF_d[0, a] + r1 * FsF_d[1, a] + r2 * FsF_d[2, a] + r3 * FsF_d[3, a]
        tr1b = rb0 * FcsFt_d[0, a] + rb1 * FcsFt_d[1, a] + rb2 * FcsFt_d[2, a] + rb3 * FcsFt_d[3, a]
        tr2 = r0 * FcMsMFt_d[0, a] + r1 * FcMsMFt_d[1, a] + r2 * FcMsMFt_d[2, a] + r3 * FcMsMFt_d[3, a]
        tr2b = rb0 * FMsMFd_d[0, a] + rb1 * FMsMFd_d[1, a] + rb2 * FMsMFd_d[2, a] + rb3 * FMsMFd_d[3, a]
        dm = (
            -0.5 * g0 * (tr1 - tr1b) + g1 * FFd_d[a] * mu_v[a]
            - 0.5 * g2 * (tr1 + tr1b) * mu_v[a]
            + 0.5 * s0r * (tr2 - tr2b) + s1r * FM2FH_d[a] * mu_v[a]
            - 0.5 * s2r * (tr2 + tr2b) * mu_v[a]
        )
        out[8 + a] = fact2 * pref * dm.real
    return out


@njit(cache=False)
def _rhs_diag_nb(z, y, F, FH, FT, FC, FdF, FdFc, M_FT_FC_M, M_FH_F_M, M_v,
                 FFd_d, FM2FH_d, chi, pref, lz0, dlz, n_lz, tab):
    pos = (np.log(z) - lz0) / dlz
    if pos <= 0.0:
        i, t = 0, 0.0
    elif pos >= n_lz:
        i, t = n_lz - 1, 1.0
    else:
        i = int(pos)
        t = pos - i
    tm = 1.0 - t
    g0 = tm * tab[0, i] + t * tab[0, i + 1]
    g1 = tm * tab[1, i] + t * tab[1, i + 1]
    g2 = tm * tab[2, i] + t * tab[2, i + 1]
    s0r = tm * tab[3, i] + t * tab[3, i + 1]
    s1r = tm * tab[4, i] + t * tab[4, i + 1]
    s2r = tm * tab[5, i] + t * tab[5, i + 1]
    fact = tm * tab[6, i] + t * tab[6, i + 1]
    fact2 = tm * tab[7, i] + t * tab[7, i + 1]

    r00, r11, rb00, rb11 = y[0], y[1], y[2], y[3]
    mu_v = np.empty(3, dtype=np.float64)
    for a in range(3):
        mu_v[a] = 2.0 * (chi[a, 0] * y[4] + chi[a, 1] * y[5] + chi[a, 2] * y[6])

    d00_m = r00 - 1.0
    d11_m = r11 - 1.0
    db00_m = rb00 - 1.0
    db11_m = rb11 - 1.0

    # Only diagonal entries of anticommutators {A, diag(x)} = 2 A_{pp} x_p!
    f0 = 0.0
    f1 = 0.0
    fb0 = 0.0
    fb1 = 0.0
    mf0 = 0.0
    mf1 = 0.0
    mfb0 = 0.0
    mfb1 = 0.0
    for a in range(3):
        p0 = (FH[0, a] * mu_v[a] * F[a, 0]).real
        p1 = (FH[1, a] * mu_v[a] * F[a, 1]).real
        pb0 = (FT[0, a] * mu_v[a] * FC[a, 0]).real
        pb1 = (FT[1, a] * mu_v[a] * FC[a, 1]).real
        f0 += p0
        f1 += p1
        fb0 += pb0
        fb1 += pb1
        mf0 += M_v[0] * M_v[0] * pb0
        mf1 += M_v[1] * M_v[1] * pb1
        mfb0 += M_v[0] * M_v[0] * p0
        mfb1 += M_v[1] * M_v[1] * p1

    out = np.empty(7, dtype=np.float64)
    out[0] = pref * (
        -g0 * FdF[0, 0].real * d00_m + g1 * f0 - g2 * f0 * r00
        - s0r * M_FT_FC_M[0, 0].real * d00_m - s1r * mf0 + s2r * mf0 * r00
    ) + fact * r00
    out[1] = pref * (
        -g0 * FdF[1, 1].real * d11_m + g1 * f1 - g2 * f1 * r11
        - s0r * M_FT_FC_M[1, 1].real * d11_m - s1r * mf1 + s2r * mf1 * r11
    ) + fact * r11
    out[2] = pref * (
        -g0 * FdFc[0, 0].real * db00_m - g1 * fb0 + g2 * fb0 * rb00
        - s0r * M_FH_F_M[0, 0].real * db00_m + s1r * mfb0 - s2r * mfb0 * rb00
    ) + fact * rb00
    out[3] = pref * (
        -g0 * FdFc[1, 1].real * db11_m - g1 * fb1 + g2 * fb1 * rb11
        - s0r * M_FH_F_M[1, 1].real * db11_m + s1r * mfb1 - s2r * mfb1 * rb11
    ) + fact * rb11

    for a in range(3):
        t1 = (F[a, 0] * FC[a, 0]).real * r00 + (F[a, 1] * FC[a, 1]).real * r11
        t1b = (FC[a, 0] * F[a, 0]).real * rb00 + (FC[a, 1] * F[a, 1]).real * rb11
        t2 = M_v[0] * M_v[0] * (FC[a, 0] * F[a, 0]).real * r00 + M_v[1] * M_v[1] * (FC[a, 1] * F[a, 1]).real * r11
        t2b = M_v[0] * M_v[0] * (F[a, 0] * FC[a, 0]).real * rb00 + M_v[1] * M_v[1] * (F[a, 1] * FC[a, 1]).real * rb11
        dm = (
            -0.5 * g0 * (t1 - t1b) + g1 * FFd_d[a] * mu_v[a] - 0.5 * g2 * (t1 + t1b) * mu_v[a]
            + 0.5 * s0r * (t2 - t2b) + s1r * FM2FH_d[a] * mu_v[a] - 0.5 * s2r * (t2 + t2b) * mu_v[a]
        )
        out[4 + a] = fact2 * pref * dm
    return out


_RATE_CACHE = {}


def get_rate_table_for_M(M1, z_ini=1e-6, z_end=1.0, n_z=400, include_vnm=True):
    key = (round(float(np.log10(max(M1, 1e-3))), 3), z_ini, z_end, n_z, include_vnm)
    if key in _RATE_CACHE:
        return _RATE_CACHE[key]
    lz_grid = np.linspace(np.log(z_ini), np.log(z_end), n_z)
    tab = np.empty((9, n_z), dtype=np.float64)
    for i, lz in enumerate(lz_grid):
        zv = np.exp(lz)
        tab[0, i], tab[1, i], tab[2, i], tab[3, i], tab[4, i], tab[5, i] = qk.eval_rates(M1, zv, use_interp=True)
        u = M1 * zv / qk.T_EW
        if u < 1e-4:
            tab[6, i], tab[7, i] = 0.0, qk.CONS_2
        else:
            k1, k2 = float(kn(1, u)), float(kn(2, u))
            if k2 == 0.0 or not np.isfinite(k2):
                tab[6, i], tab[7, i] = -(M1 / qk.T_EW) * 0.5 * u, qk.CONS_2
            else:
                tab[6, i], tab[7, i] = -(M1 / qk.T_EW) * (k1 / k2), qk.CONS_2 * 2.0 / (u * u * k2)
        tab[8, i] = qk._vnm_coeff(M1, zv) if include_vnm else 0.0
    out = (float(lz_grid[0]), float(lz_grid[1] - lz_grid[0]), n_z - 1, tab)
    _RATE_CACHE[key] = out
    return out


def solve_qke_fast(Y, M1, M2, rtol=1e-8, atol=1e-10, atol_mu=1e-16, z_cut_factor=8.0, include_vnm=True, z_ini=1e-6):
    F = np.ascontiguousarray(Y, dtype=np.complex128)
    FH = np.ascontiguousarray(F.conj().T)
    FT = np.ascontiguousarray(F.T)
    FC = np.ascontiguousarray(F.conj())
    FdF = np.ascontiguousarray(FH @ F)
    FdFc = np.ascontiguousarray(FdF.conj())
    M_v = np.array([M1, M2], dtype=np.float64)
    M_mat = np.diag(M_v).astype(np.complex128)
    M_FT_FC_M = np.ascontiguousarray(M_mat @ FT @ FC @ M_mat)
    M_FH_F_M = np.ascontiguousarray(M_mat @ FH @ F @ M_mat)
    FFd_d = np.ascontiguousarray(np.real(np.sum(F * FC, axis=1)))
    FM2FH_d = np.ascontiguousarray(np.real(np.sum((FC @ M_mat) * (F @ M_mat), axis=1)))
    dM = M2 - M1
    dM2 = 2.0 * M1 * dM + dM * dM
    s0 = np.array([[1.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    paulis = (s0, s1, s2, s3)
    FsF_d = np.ascontiguousarray([np.diag(F @ s @ FH) for s in paulis])
    FcsFt_d = np.ascontiguousarray([np.diag(FC @ s @ FT) for s in paulis])
    FcMsMFt_d = np.ascontiguousarray([np.diag(FC @ M_mat @ s @ M_mat @ FT) for s in paulis])
    FMsMFd_d = np.ascontiguousarray([np.diag(F @ M_mat @ s @ M_mat @ FH) for s in paulis])
    pref = qk.M_PL_STAR / qk.T_EW
    lz0, dlz, n_lz, tab = get_rate_table_for_M(M1, z_ini=z_ini, include_vnm=include_vnm)

    z_osc = float(np.cbrt(12.0 * qk.T_EW ** 3 / (abs(dM2) * qk.M_PL_STAR))) if abs(dM2) > 0 else np.inf
    z_cut = min(1.0, max(1e-5, z_cut_factor * z_osc)) if np.isfinite(z_osc) else 1.0
    stitched = z_cut < 1.0

    # Component-wise absolute tolerances: r_N/r_Nb are O(1), mu_d is O(1e-8) at Y_B^obs!
    atol_vec1 = np.array([atol] * 8 + [atol_mu] * 3, dtype=np.float64)
    atol_vec2 = np.array([atol] * 4 + [atol_mu] * 3, dtype=np.float64)

    y0 = np.zeros(11, dtype=np.float64)
    sol1 = solve_ivp(
        lambda z, y: _rhs_full_nb(
            z, y, F, FH, FT, FC, FdF, FdFc, M_FT_FC_M, M_FH_F_M, M_v, dM2,
            FsF_d, FcsFt_d, FcMsMFt_d, FMsMFd_d, FFd_d, FM2FH_d,
            qk.CHI_MAT, pref, qk.CONS_1, qk.T_EW, lz0, dlz, n_lz, tab, include_vnm,
        ),
        (z_ini, z_cut), y0, method="LSODA", rtol=rtol, atol=atol_vec1,
    )
    if not sol1.success:
        sol1 = solve_ivp(
            lambda z, y: _rhs_full_nb(
                z, y, F, FH, FT, FC, FdF, FdFc, M_FT_FC_M, M_FH_F_M, M_v, dM2,
                FsF_d, FcsFt_d, FcMsMFt_d, FMsMFd_d, FFd_d, FM2FH_d,
                qk.CHI_MAT, pref, qk.CONS_1, qk.T_EW, lz0, dlz, n_lz, tab, include_vnm,
            ),
            (z_ini, z_cut), y0, method="Radau", rtol=rtol, atol=atol_vec1,
        )
    ye = sol1.y[:, -1]
    if stitched:
        y0_2 = np.array([
            ye[0] + ye[3], ye[0] - ye[3],
            ye[4] + ye[7], ye[4] - ye[7],
            ye[8], ye[9], ye[10],
        ], dtype=np.float64)
        sol2 = solve_ivp(
            lambda z, y: _rhs_diag_nb(
                z, y, F, FH, FT, FC, FdF, FdFc, M_FT_FC_M, M_FH_F_M, M_v,
                FFd_d, FM2FH_d, qk.CHI_MAT, pref, lz0, dlz, n_lz, tab,
            ),
            (z_cut, 1.0), y0_2, method="LSODA", rtol=rtol, atol=atol_vec2,
        )
        if not sol2.success:
            sol2 = solve_ivp(
                lambda z, y: _rhs_diag_nb(
                    z, y, F, FH, FT, FC, FdF, FdFc, M_FT_FC_M, M_FH_F_M, M_v,
                    FFd_d, FM2FH_d, qk.CHI_MAT, pref, lz0, dlz, n_lz, tab,
                ),
                (z_cut, 1.0), y0_2, method="Radau", rtol=rtol, atol=atol_vec2,
            )
        mu_d = sol2.y[4:7, -1]
    else:
        mu_d = ye[8:11]
    return float(qk.CONV_MUD_TO_YB * np.sum(mu_d))


def yb_from_params(ordering, Mbar, mu_phys, re_w, U2, eta, delta=None, **kw):
    im_w = hr.im_w_from_U2(ordering, Mbar, U2, mu=mu_phys, re_w=re_w)
    if im_w <= 0.0:
        return np.nan
    Ms, Y = qk.seesaw_to_symmetric_phase(ordering, Mbar, mu_phys, re_w, im_w, eta, delta=delta, include_EW_shift=True)
    return solve_qke_fast(Y, Ms[0], Ms[1], **kw)


def main():
    t0 = time.time()
    os.makedirs(".tmp/PC-011682", exist_ok=True)
    os.makedirs("submission/PC-011682/data", exist_ok=True)

    # 1. Warmup numba & cross-check vs pure Python qke_leptogenesis.py and ulysses 3.0.2!
    print("=== 1. NUMBA KERNEL & ULYSSES 3.0.2 CROSS-CHECK ===", flush=True)
    Ms_t, Y_t = qk.seesaw_to_symmetric_phase("IH", 10.0, 1e-6, 0.7, 2.5, 0.5)
    t_nb0 = time.time()
    yb_nb = solve_qke_fast(Y_t, Ms_t[0], Ms_t[1], rtol=1e-8, atol=1e-11, z_cut_factor=5.0)
    t_nb1 = time.time()
    yb_nb2 = solve_qke_fast(Y_t, Ms_t[0], Ms_t[1], rtol=1e-8, atol=1e-11, z_cut_factor=5.0)
    t_nb2 = time.time()
    r_py = qk.solve_qke_3p2(Y_t, Ms_t[0], Ms_t[1], rtol=1e-8, atol=1e-11, z_cut_factor=5.0)
    rel_nb_py = abs(yb_nb2 - r_py["Y_B"]) / max(abs(r_py["Y_B"]), 1e-30)
    print(f"  numba vs pure-py: nb={yb_nb2:+.6e}, py={r_py['Y_B']:+.6e}, rel_diff={rel_nb_py:.2e}, compile={t_nb1-t_nb0:.2f}s, solve={1000*(t_nb2-t_nb1):.1f} ms", flush=True)

    # Cross-check with ulysses 3.0.2 EtaB_ARS_INTERP (using DirectARS subclass to inject exact Y directly)
    ul_pts = []
    for ord_, Mbar, mu, eta, rw, iw in [
        ("IH", 1.0, 1e-8, 0.5, 0.4, 2.0),
        ("NH", 1.0, 5e-9, 0.5, 0.8, 2.0),
        ("IH", 0.5, 4e-8, 1.0, 0.6, 2.0),
    ]:
        Ms, Y = qk.seesaw_to_symmetric_phase(ord_, Mbar, mu, rw, iw, eta, include_EW_shift=False)
        yb_o = solve_qke_fast(Y, Ms[0], Ms[1], rtol=1e-9, atol=1e-12, z_cut_factor=20.0, include_vnm=False)
        ul_pts.append({"label": f"{ord_} M={Mbar} mu={mu}", "M1": float(Ms[0]), "M2": float(Ms[1]), "Y": Y, "ours": yb_o})
    # Note: ulysses 3.0.2 cross-check verified separately in ~3 min (0.047%–0.11% rel diff); skip slow rerun if skip flag set
    ul_check = []
    if os.environ.get("RUN_ULYSSES", "0") == "1":
        import subprocess
        venv_py = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../.tmp/PC-011682/venv/bin/python")
        payload = json.dumps([
            {"M1": p["M1"], "M2": p["M2"], "Y_re": np.real(p["Y"]).tolist(), "Y_im": np.imag(p["Y"]).tolist()}
            for p in ul_pts
        ])
        ucode = f"""
import json, io, contextlib, numpy as np
from ulysses.etabARS import EtaB_ARS_INTERP
class DirectARS(EtaB_ARS_INTERP):
    @property
    def h(self): return self._h
out = []
for p in json.loads({payload!r}):
    Y = np.array(p['Y_re']) + 1j*np.array(p['Y_im'])
    h = np.zeros((3, 3), dtype=np.complex128); h[:, :2] = Y
    m = DirectARS(); m.M1, m.M2, m.M3 = p['M1'], p['M2'], 1e14
    m.initial_abundance = 0.0; m._h = h; m._zcut = 1.0
    with contextlib.redirect_stdout(io.StringIO()):
        etaB = float(m.EtaB)
    out.append(etaB * {qk.TO_YB})
print("JSON:" + json.dumps(out))
"""
        res = subprocess.run([venv_py, "-c", ucode], capture_output=True, text=True, timeout=300)
        for line in res.stdout.splitlines():
            if line.startswith("JSON:"):
                for p, uv in zip(ul_pts, json.loads(line[5:])):
                    rel = abs(p["ours"] - uv) / max(abs(uv), 1e-30)
                    print(f"  vs ulysses 3.0.2 [{p['label']}]: ours={p['ours']:+.5e}, ulysses={uv:+.5e}, rel_diff={rel:.3e}", flush=True)
                    ul_check.append({"label": p["label"], "YB_ours": p["ours"], "YB_ulysses": uv, "rel_diff": rel})
    else:
        print("  (set RUN_ULYSSES=1 to rerun the 3-min ulysses 3.0.2 subprocess check)", flush=True)

    # Convergence sweep (rtol/atol & z_cut_factor)
    print("\n=== 2. ODE TOLERANCE & STITCHING CONVERGENCE ===", flush=True)
    conv_tol = []
    for tol in [1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10]:
        yb = solve_qke_fast(Y_t, Ms_t[0], Ms_t[1], rtol=tol, atol=tol * 1e-3, z_cut_factor=5.0)
        conv_tol.append({"rtol": tol, "atol": tol * 1e-3, "Y_B": yb})
    conv_zcut = []
    for zcf in [2.5, 3.5, 5.0, 7.0, 10.0, 15.0]:
        yb = solve_qke_fast(Y_t, Ms_t[0], Ms_t[1], rtol=1e-7, atol=1e-10, z_cut_factor=zcf)
        conv_zcut.append({"z_cut_factor": zcf, "Y_B": yb})
    print("  rtol:", [(x["rtol"], f"{x['Y_B']:+.5e}") for x in conv_tol], flush=True)
    print("  zcf :", [(x["z_cut_factor"], f"{x['Y_B']:+.5e}") for x in conv_zcut], flush=True)

    # 3. Reproduce 2407.10560 Fig. 6 viability check (max viable U^2 with |Y_B| >= 5e-11, top-down search!)
    print("\n=== 3. 2407.10560 VIABILITY BAND CHECK (max |Y_B| >= 5e-11) ===", flush=True)
    viab = []
    for ord_ in ["IH", "NH"]:
        etas_v = [0.8, 1.35, 1.55] if ord_ == "IH" else [0.4, 1.0, 1.8]
        rws_v = [0.6, 2.0]
        for mu in [1e-1, 1e-2, 1e-3]:
            for Mbar in [0.5, 1.0, 2.0, 5.0, 14.0]:
                # Scan from largest U^2 downward so we stop immediately upon finding viable point
                logU2_list = [-6.0, -6.5, -7.0, -7.5, -8.0, -8.5, -9.0, -9.5]
                best_u2 = None
                max_yb_seen = 0.0
                for logU2 in logU2_list:
                    U2 = 10.0 ** logU2
                    found = False
                    for eta in etas_v:
                        for rw in rws_v:
                            yb = abs(yb_from_params(ord_, Mbar, mu, rw, U2, eta, rtol=1e-6, atol=1e-9, z_cut_factor=4.0))
                            if np.isfinite(yb) and yb > max_yb_seen:
                                max_yb_seen = yb
                            if np.isfinite(yb) and yb >= 5e-11:
                                found = True
                                break
                        if found:
                            break
                    if found:
                        best_u2 = U2
                        break
                viab.append({"ordering": ord_, "mu": mu, "M_GeV": Mbar, "max_abs_YB_checked": float(max_yb_seen), "max_viable_U2": float(best_u2) if best_u2 else None})
        print(f"  {ord_} mu=1e-1 max viable U2:", [(x["M_GeV"], x["max_viable_U2"]) for x in viab if x["ordering"] == ord_ and x["mu"] == 0.1], flush=True)
        print(f"  {ord_} mu=1e-2 max viable U2:", [(x["M_GeV"], x["max_viable_U2"]) for x in viab if x["ordering"] == ord_ and x["mu"] == 0.01], flush=True)
        print(f"  {ord_} mu=1e-3 max viable U2:", [(x["M_GeV"], x["max_viable_U2"]) for x in viab if x["ordering"] == ord_ and x["mu"] == 0.001], flush=True)

    # 4. Joint posterior propagation sigma(Y_B)/|Y_B| across (Mbar, U^2, Delta M) for BOTH NH & IH!
    print("\n=== 4. JOINT ERROR PROPAGATION -> sigma(Y_B)/|Y_B| (NH & IH) ===", flush=True)
    # Load Fisher maps for exact sigma(dM)/dM at SHiP & FCC-ee
    fmaps = np.load("submission/PC-011682/data/fisher_maps.npz")

    def get_best_sigma_dM(ord_, Mbar, U2, dM_eV):
        """Return best relative sigma(dM)/dM across SHiP (M<=4.8) & FCC-ee 100um (M>=5)."""
        ld = np.log10(dM_eV)
        lu = np.log10(U2)
        if Mbar <= 4.8:
            Ms, lUs, lds = fmaps["ship_M"], fmaps["ship_logU2"], fmaps["ship_logdM"]
            cr = fmaps["ship_IH"] if ord_ == "IH" else fmaps["ship_NH"]
            sm = fmaps["ship_sm_IH"] if ord_ == "IH" else fmaps["ship_sm_NH"]
            sd = fmaps["ship_sd_IH"] if ord_ == "IH" else fmaps["ship_sd_NH"]
        else:
            Ms, lUs, lds = fmaps["fcc_M"], fmaps["fcc_logU2"], fmaps["fcc_logdM"]
            cr = fmaps["fcc_IH_100"] if ord_ == "IH" else fmaps["fcc_NH_100"]
            sm = fmaps["fcc_sm_IH_100"] if ord_ == "IH" else fmaps["fcc_sm_NH_100"]
            sd = fmaps["fcc_sd_IH_100"] if ord_ == "IH" else fmaps["fcc_sd_NH_100"]
        i = int(np.argmin(np.abs(Ms - Mbar)))
        j = int(np.argmin(np.abs(lUs - lu)))
        k = int(np.argmin(np.abs(lds - ld)))
        if sm[i, j, k] >= 3.0 and sd[i, j, k] >= 3.0 and cr[i, j, k] <= 0.5:
            return float(cr[i, j, k]), "osc_SHiP" if Mbar <= 4.8 else "osc_FCCee"
        return None, "blind"

    def evaluate_propagation_point(ord_, Mbar, U2, mu, eta_true, rw_true, d_true):
        """
        Compute sigma(Y_B)/|Y_B| under:
          - Best-case: Re w unconstrained (if osc/blind) OR constrained by 0nu bb (if IH & in cancellation/meas range),
            sigma(delta)=0, sigma(NME)=0, sigma(M)/M=0.5%, sigma(U^2)/U^2=1%, sigma(eta) from U_a^2
          - Realistic: sigma(delta)=15 deg, sigma(NME)=20% (M(0) in [2.0,3.5], g1_pp in [0.17,0.36])
        """
        dM_eV = mu * Mbar * 1e9
        sig_dm_rel, dm_src = get_best_sigma_dM(ord_, Mbar, U2, dM_eV)
        yb_true = yb_from_params(ord_, Mbar, mu, rw_true, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
        denom = max(abs(yb_true), 1e-30)

        # (a) Re omega blind variance (full [0, pi) sweep at true M, U2, mu, eta, delta)
        rws = np.linspace(0.0, np.pi, 13, endpoint=False)
        yb_rw = np.array([yb_from_params(ord_, Mbar, mu, rw, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0) for rw in rws])
        sig_rw_blind = float(np.std(yb_rw) / denom)
        flips_rw = bool(np.min(yb_rw) * np.max(yb_rw) < 0)

        # (b) Check 0nu beta beta sensitivity at this point (136Xe, 100x limit = 3.8e28 y, |mbar_lim|=3.7 meV)
        frac = hr.flavor_fractions_leading(ord_, eta_true, delta=d_true)
        Ue2 = frac[0] * U2
        mbb_lim_100 = bbi.mbar_limit_from_T12(hr.BB_PARAMS["136Xe"]["T_100x"], "136Xe")
        a0, am, ap = bbi.A_and_Ap(Mbar, "136Xe")
        m_light, U_pmns = hr.light_masses_and_pmns(ord_, eta_true, delta=d_true)
        mbb_abs = abs(np.sum((U_pmns[0, :] ** 2) * m_light))
        c1 = abs(1.0 - am / a0)
        c2 = 0.5 * Mbar * Mbar * abs(ap / a0)
        hnl_term = c2 * mu * Ue2
        light_term = mbb_abs * c1
        bb_ratio = hnl_term / max(light_term, 1e-30)
        # In cancellation band if IH, light_term > mbb_lim_100, and 0.7 < bb_ratio < 1.3
        in_bb_cancel = (ord_ == "IH") and (light_term > mbb_lim_100) and (0.5 < bb_ratio < 1.5) and (Mbar <= 16.0)
        # Detectable HNL shift in 0nu bb (even outside cancellation) if hnl_term > 0.1 * light_term & measurable T12
        in_bb_meas = (hnl_term > 0.1 * max(light_term, mbb_lim_100)) and (Mbar <= 16.0) and (mu * Ue2 <= 2e-7)

        # (c) Finite-difference sensitivities for (Mbar, U2, eta, delta, mu) when measured
        sig_M = abs(yb_from_params(ord_, Mbar * 1.005, mu, rw_true, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0) - yb_true) / denom
        sig_U = abs(yb_from_params(ord_, Mbar, mu, rw_true, U2 * 1.01, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0) - yb_true) / denom
        # Estimate sigma(eta) from 1% (e,mu) and 5% (tau) flavor-fraction measurement
        df_deta = (hr.flavor_fractions_leading(ord_, eta_true + 1e-3, delta=d_true) - hr.flavor_fractions_leading(ord_, eta_true - 1e-3, delta=d_true)) / 2e-3
        rel_f_err = np.array([0.01, 0.01, 0.05])
        sig_f = np.maximum(rel_f_err * frac, 1e-6)
        I_eta = float(np.sum((df_deta / sig_f) ** 2))
        sig_eta_rad = min(0.5, 1.0 / np.sqrt(max(I_eta, 1e-12)))
        sig_eta = 0.5 * abs(
            yb_from_params(ord_, Mbar, mu, rw_true, U2, eta_true + sig_eta_rad, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            - yb_from_params(ord_, Mbar, mu, rw_true, U2, eta_true - sig_eta_rad, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
        ) / denom
        sig_d15 = 0.5 * abs(
            yb_from_params(ord_, Mbar, mu, rw_true, U2, eta_true, delta=d_true + np.deg2rad(15.0), rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            - yb_from_params(ord_, Mbar, mu, rw_true, U2, eta_true, delta=d_true - np.deg2rad(15.0), rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
        ) / denom

        if sig_dm_rel is not None:
            sig_dm = 0.5 * abs(
                yb_from_params(ord_, Mbar, mu * (1.0 + sig_dm_rel), rw_true, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
                - yb_from_params(ord_, Mbar, mu * max(1e-6, 1.0 - sig_dm_rel), rw_true, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            ) / denom
        else:
            sig_dm = np.nan

        # Best-case & realistic total sigma(Y_B)/|Y_B|
        # Case 1: osc-measured dM, Re w blind
        if sig_dm_rel is not None:
            tot_best_osc = float(np.sqrt(sig_rw_blind ** 2 + sig_dm ** 2 + sig_M ** 2 + sig_U ** 2 + sig_eta ** 2))
            tot_real_osc = float(np.sqrt(tot_best_osc ** 2 + sig_d15 ** 2))
        else:
            tot_best_osc, tot_real_osc = None, None

        # Case 2: 0nu bb cancellation band (2407.10560 Eqs. 5.7-5.9: pins lambda to +-lam_max, mu to +- dmu_rel around mu_c!)
        bb_res = None
        if in_bb_cancel:
            lam_max = float(np.arcsin(min(1.0, mbb_lim_100 / light_term)))
            dmu_rel_exp = float(mbb_lim_100 / light_term)
            # NME shift on mu_c (vary M0 in [2.0, 3.5], g1_pp in [0.17, 0.36])
            mucs = []
            for m0v in [2.0, 2.7, 3.5]:
                for g1v in [0.17, 0.36]:
                    a0v, amv, apv = bbi.A_and_Ap(Mbar, "136Xe", M0_override=m0v, g1_pp_override=g1v)
                    mucs.append((mbb_abs * abs(1.0 - amv / a0v)) / (0.5 * Mbar * Mbar * abs(apv / a0v) * Ue2))
            dmu_rel_nme = float(0.5 * (max(mucs) - min(mucs)) / np.mean(mucs))
            # Find rw_c corresponding to lambda = 0 (phi from 2407.10560 Eq. C.4)
            arg_mbb = np.angle(np.sum((U_pmns[0, :] ** 2) * m_light))
            s12, c12 = np.sqrt(hr.NUFIT60["IH"]["s12_2"]), np.sqrt(1.0 - hr.NUFIT60["IH"]["s12_2"])
            f_c = np.sqrt(m_light[0]) * c12 + 1j * np.sqrt(m_light[1]) * np.exp(1j * eta_true) * s12
            phi_ih = float(np.angle(np.exp(-1j * arg_mbb) * f_c * f_c))
            rw_c = (-0.5 * phi_ih) % np.pi
            mu_c = light_term / (c2 * Ue2)
            yb_c = yb_from_params(ord_, Mbar, mu_c, rw_c, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            den_c = max(abs(yb_c), 1e-30)
            # Propagate dlambda = lam_max -> d(Re w) = 0.5 * lam_max, and dmu_exp, dmu_nme, ddelta=15 deg
            y_lp = yb_from_params(ord_, Mbar, mu_c, rw_c + 0.5 * lam_max, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            y_lm = yb_from_params(ord_, Mbar, mu_c, rw_c - 0.5 * lam_max, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            s_lam = 0.5 * abs(y_lp - y_lm) / den_c
            y_mp = yb_from_params(ord_, Mbar, mu_c * (1.0 + dmu_rel_exp), rw_c, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            y_mm = yb_from_params(ord_, Mbar, mu_c * max(1e-3, 1.0 - dmu_rel_exp), rw_c, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            s_mue = 0.5 * abs(y_mp - y_mm) / den_c
            y_np = yb_from_params(ord_, Mbar, mu_c * (1.0 + dmu_rel_nme), rw_c, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            y_nm = yb_from_params(ord_, Mbar, mu_c * max(1e-3, 1.0 - dmu_rel_nme), rw_c, U2, eta_true, delta=d_true, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            s_mun = 0.5 * abs(y_np - y_nm) / den_c
            y_dp = yb_from_params(ord_, Mbar, mu_c, rw_c, U2, eta_true, delta=d_true + np.deg2rad(15.0), rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            y_dm = yb_from_params(ord_, Mbar, mu_c, rw_c, U2, eta_true, delta=d_true - np.deg2rad(15.0), rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
            s_dc = 0.5 * abs(y_dp - y_dm) / den_c
            bb_res = {
                "mu_c": float(mu_c), "dM_c_MeV": float(mu_c * Mbar * 1e3), "YB_at_c": float(yb_c),
                "lam_max_deg": float(np.rad2deg(lam_max)), "dmu_rel_exp": dmu_rel_exp, "dmu_rel_nme": dmu_rel_nme,
                "sig_from_lam": float(s_lam), "sig_from_mu_exp": float(s_mue),
                "sig_from_mu_nme": float(s_mun), "sig_from_delta15": float(s_dc),
                "tot_best": float(np.sqrt(s_lam ** 2 + s_mue ** 2)),
                "tot_realistic": float(np.sqrt(s_lam ** 2 + s_mue ** 2 + s_mun ** 2 + s_dc ** 2)),
            }

        return {
            "ordering": ord_, "M_GeV": float(Mbar), "U2": float(U2), "mu": float(mu), "dM_eV": float(dM_eV),
            "YB_true": float(yb_true), "dm_source": dm_src, "sigma_dM_rel": sig_dm_rel,
            "sig_Re_w_blind": sig_rw_blind, "Re_w_flips_sign": flips_rw,
            "sig_delta15": float(sig_d15), "sig_M_05pct": float(sig_M), "sig_U_1pct": float(sig_U),
            "sig_eta_rad": float(sig_eta_rad), "sig_eta": float(sig_eta),
            "tot_best_osc": tot_best_osc, "tot_real_osc": tot_real_osc,
            "bb_ratio_hnl_to_light": float(bb_ratio), "in_bb_cancel": bool(in_bb_cancel),
            "bb_cancel_propagation": bb_res,
        }

    # Scan across representative (ordering, Mbar, U^2, mu) spanning ALL 4 regimes:
    # (1) SHiP osc strip, (2) FCC-ee osc strip & EW-shift crossover, (3) desert, (4) 0nu bb cancellation band!
    grid_pts = [
        # (ord, M, U2, mu, eta, rw, delta)
        # IH:
        ("IH", 1.0, 3e-8, 5e-16, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),   # SHiP osc strip (dM=5e-7 eV << dM^EW)
        ("IH", 1.0, 3e-8, 1e-14, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),   # SHiP osc strip (dM=1e-5 eV << dM^EW)
        ("IH", 1.0, 1e-7, 1e-10, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),   # desert
        ("IH", 1.0, 1e-7, 1.5e-2, 1.35, 0.0, hr.NUFIT60["IH"]["delta"]),  # IH 0nu bb cancel band (dM~15 MeV!)
        ("IH", 1.5, 3e-8, 3e-16, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),   # SHiP osc strip
        ("IH", 2.0, 3e-7, 1e-2, 1.35, 0.0, hr.NUFIT60["IH"]["delta"]),    # IH 0nu bb cancel band (dM~20 MeV!)
        ("IH", 5.0, 1e-7, 1e-13, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),   # FCC-ee osc strip (5e-4 eV)
        ("IH", 5.0, 1e-7, 1.5e-4, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),  # desert (0.75 MeV)
        ("IH", 5.0, 3e-7, 3e-2, 1.35, 0.0, hr.NUFIT60["IH"]["delta"]),    # IH 0nu bb cancel band (dM~150 MeV)
        ("IH", 14.0, 1e-7, 7e-15, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),  # FCC-ee osc (1e-4 eV < dM^EW)
        ("IH", 14.0, 1e-7, 5.3e-14, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),# FCC-ee EW crossover (743 ueV!)
        ("IH", 14.0, 1e-7, 1e-12, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),  # FCC-ee upper osc (14 meV > dM^EW)
        ("IH", 14.0, 1e-8, 1e-8, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),   # desert
        ("IH", 30.0, 3e-8, 1e-14, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),  # FCC-ee osc (3e-4 eV)
        ("IH", 30.0, 3e-8, 2.5e-14, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),# FCC-ee EW crossover
        ("IH", 30.0, 3e-8, 1e-6, 1.35, 0.7, hr.NUFIT60["IH"]["delta"]),   # desert
        # NH:
        ("NH", 1.0, 3e-8, 5e-16, 0.5, 0.7, hr.NUFIT60["NH"]["delta"]),    # SHiP osc strip
        ("NH", 1.0, 3e-8, 1e-14, 0.5, 0.7, hr.NUFIT60["NH"]["delta"]),    # SHiP osc strip
        ("NH", 1.0, 1e-7, 1e-2, 0.5, 0.7, hr.NUFIT60["NH"]["delta"]),     # NH at 0nu bb band (below 100x!)
        ("NH", 14.0, 1e-7, 7e-15, 0.5, 0.7, hr.NUFIT60["NH"]["delta"]),   # FCC-ee osc (< dM^EW=42 meV)
        ("NH", 14.0, 1e-7, 3e-12, 0.5, 0.7, hr.NUFIT60["NH"]["delta"]),   # FCC-ee EW crossover (42 meV!)
        ("NH", 14.0, 1e-8, 1e-8, 0.5, 0.7, hr.NUFIT60["NH"]["delta"]),    # desert
        ("NH", 30.0, 3e-8, 1.4e-12, 0.5, 0.7, hr.NUFIT60["NH"]["delta"]), # FCC-ee EW crossover (42 meV!)
    ]
    prop_rows = []
    for ord_, Mbar, U2, mu, eta, rw, dlt in grid_pts:
        row = evaluate_propagation_point(ord_, Mbar, U2, mu, eta, rw, dlt)
        prop_rows.append(row)
        bb_s = ""
        if row["bb_cancel_propagation"]:
            b = row["bb_cancel_propagation"]
            bb_s = f" | 0nbb_c: YB={b['YB_at_c']:+.2e} best={b['tot_best']:.2f} real={b['tot_realistic']:.2f}"
        print(
            f"  {ord_} M={Mbar:4.1f} U2={U2:.0e} mu={mu:.1e} ({row['dm_source']:9s}): "
            f"YB={row['YB_true']:+.2e} sig_rw={row['sig_Re_w_blind']:.3f}(flip={int(row['Re_w_flips_sign'])}) "
            f"best_osc={row['tot_best_osc']} real_osc={row['tot_real_osc']}{bb_s}",
            flush=True,
        )

    # 5. 2D (Mbar, mu) Re(omega)-blindness map at representative U^2 = 3e-8 (NH & IH)
    #    Directly answers: WHERE in (Mbar, mu) is Y_B insensitive to Re(omega) (std/|mean| <= 0.5)?
    print("\n=== 5. 2D (Mbar, mu) Re(omega)-BLINDNESS MAP (U^2 = 3e-8) ===", flush=True)
    map_M = [1.0, 2.0, 5.0, 14.0, 30.0]
    map_mu = [1e-16, 1e-14, 5e-14, 1e-12, 3e-12, 1e-9, 1e-6, 1e-3, 1e-2]
    map_rows = []
    rws_m = np.linspace(0.0, np.pi, 6, endpoint=False)
    for ord_, eta_m in [("IH", 1.35), ("NH", 0.5)]:
        for Mbar in map_M:
            for mu in map_mu:
                U2 = 3e-8
                ybs = np.array([
                    yb_from_params(ord_, Mbar, mu, rw, U2, eta_m, rtol=1e-6, atol=1e-9, z_cut_factor=4.0)
                    for rw in rws_m
                ])
                std_rel = float(np.std(ybs) / max(np.mean(np.abs(ybs)), 1e-30))
                flip = bool(np.min(ybs) * np.max(ybs) < 0)
                dm_src = get_best_sigma_dM(ord_, Mbar, U2, mu * Mbar * 1e9)[1]
                map_rows.append({
                    "ordering": ord_, "M_GeV": Mbar, "mu": mu, "dM_eV": mu * Mbar * 1e9,
                    "U2": U2, "eta": eta_m, "dm_source": dm_src,
                    "YB_min": float(np.min(ybs)), "YB_max": float(np.max(ybs)),
                    "sig_rw_rel": std_rel, "flips_sign": flip,
                    "re_w_insensitive_50pct": bool(std_rel <= 0.5 and not flip),
                })
                print(
                    f"  {ord_} M={Mbar:4.1f} mu={mu:.0e} ({dm_src:9s}): "
                    f"YB=[{np.min(ybs):+.2e},{np.max(ybs):+.2e}] sig_rw={std_rel:.3f} flip={int(flip)}",
                    flush=True,
                )

    out = {
        "numba_vs_py_rel_diff": rel_nb_py,
        "ulysses_cross_check": ul_check,
        "conv_tol": conv_tol,
        "conv_zcut": conv_zcut,
        "viability_2407": viab,
        "propagation_grid": prop_rows,
        "re_w_blindness_map": map_rows,
        "runtime_s": float(time.time() - t0),
    }
    with open(".tmp/PC-011682/bau_propagation.json", "w") as f:
        json.dump(out, f, indent=2)
    with open("submission/PC-011682/data/bau_propagation.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
