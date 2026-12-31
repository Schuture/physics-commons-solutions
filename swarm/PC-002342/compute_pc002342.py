#!/usr/bin/env python3
"""
Self-contained numerical verification for PC-002342:
  - Supercritical Dirac resonance energies, widths, critical charges, and exact
    Popov prefactor Gamma_0 = (pi / (2 aZ_cr)) C_0^2 for Gaussian nuclei (Models A, B, C).
  - Universal threshold one-photon RSPC dipole factor F_C(eta, u) converging to
    F_C^inf(u) = exp(-pi u) |u K'_{iu}(u)|^2, Airy tail, soft-integral constant c_brem,
    short-distance core E1 (Delta^6) check, and relativistic Dirac-Gaussian check.
  - Exact Gaussian Uehling vacuum-polarization shift, threshold shift delta E_rad and
    delta Z_cr, and comparison against Zaytsev et al. (arXiv:2409.08121v2 / PRD 114, 056006)
    and Malyshev et al. (arXiv:2209.00463 / PRA 106, 012806).
  - Complex-scaled Gamow Hellmann-Feynman identity, exact complex-scaled Uehling shift
    (Re and Im), exact zero-potential and one-potential self-energies Delta E^(0) and
    Delta E^(1) (showing unscreened free-continuum cuts), exact reference-state pole
    Delta E_pole^(n=a) = alpha (I_C - I_M) and 2p1/2 <-> 1s1/2 exchange pole, complex-symmetric
    basis theorem verification, and reconciliation with Zaytsev et al. Fig. 3 & Table I.
  - YFS/Bloch-Nordsieck radiator, screening factor exp(+2 pi alpha / v), and breakdown scales.

Single-core execution (~5 min):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 compute_pc002342.py
"""

import json
import math
import os
import time
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import eig
from scipy.special import erf, lpmv

mp.mp.dps = 45
ALPHA = float(mp.mpf(1) / mp.mpf("137.035999084"))
LAMBDA_C_FM = 386.15926796
M_E_KEV = 510.99895

# Exact vector coordinates from arXiv:2409.08121v2 (PRD 114, 056006) Fig. 3 (qed_re_im.pdf) and Table I
# Right-panel zero-axis quantization offset from subcritical 1s/2p baselines: +1.143317e-6 (subtracted below)
ZAY_IM_ZERO_OFFSET = 1.143317e-6
ZAY_TABLE1_R1S = {175: 65.3, 180: 24.5, 185: 13.6, 190: 7.7, 195: 5.1, 200: 3.9}
ZAY_RE_QED_1S = {
    160: +5.680354e-4, 165: -5.198873e-4, 170: -2.131643e-3, 171: -2.454026e-3,
    172: -2.776087e-3, 173: -3.098551e-3, 174: -3.461192e-3, 175: -3.864010e-3,
    180: -6.241546e-3, 185: -9.182850e-3, 190: -1.260773e-2, 195: -1.647568e-2,
    200: -2.066610e-2, 205: -2.501771e-2, 210: -2.953052e-2, 215: -3.420451e-2,
    220: -3.891876e-2,
}
ZAY_IM_SE_1S = {
    172: -1.095008e-5 - ZAY_IM_ZERO_OFFSET, 173: -5.123994e-5 - ZAY_IM_ZERO_OFFSET,
    174: -1.157246e-4 - ZAY_IM_ZERO_OFFSET, 175: -2.003140e-4 - ZAY_IM_ZERO_OFFSET,
    180: -6.878583e-4 - ZAY_IM_ZERO_OFFSET, 185: -1.074686e-3 - ZAY_IM_ZERO_OFFSET,
    190: -1.159283e-3 - ZAY_IM_ZERO_OFFSET, 195: -1.235862e-3 - ZAY_IM_ZERO_OFFSET,
    200: -1.336578e-3 - ZAY_IM_ZERO_OFFSET, 205: -1.449388e-3 - ZAY_IM_ZERO_OFFSET,
    210: -1.558180e-3 - ZAY_IM_ZERO_OFFSET, 215: -1.658921e-3 - ZAY_IM_ZERO_OFFSET,
    220: -1.751594e-3 - ZAY_IM_ZERO_OFFSET,
}
ZAY_RE_QED_2P = {
    184: -1.486401e-2, 185: -1.567005e-2, 186: -1.651594e-2, 187: -1.732198e-2,
    188: -1.812770e-2, 189: -1.893374e-2, 190: -1.977963e-2, 195: -2.405081e-2,
    200: -2.856361e-2, 205: -3.331804e-2, 210: -3.819348e-2, 215: -4.314936e-2,
}
ZAY_IM_SE_2P_SPONT = {
    184: -1.900161e-5 - ZAY_IM_ZERO_OFFSET, 185: -1.358615e-4 - ZAY_IM_ZERO_OFFSET,
    186: -3.534461e-4 - ZAY_IM_ZERO_OFFSET, 187: -6.234058e-4 - ZAY_IM_ZERO_OFFSET,
    188: -9.054348e-4 - ZAY_IM_ZERO_OFFSET, 189: -1.171377e-3 - ZAY_IM_ZERO_OFFSET,
    190: -1.413124e-3 - ZAY_IM_ZERO_OFFSET, 195: -2.235113e-3 - ZAY_IM_ZERO_OFFSET,
    200: -2.658172e-3 - ZAY_IM_ZERO_OFFSET, 205: -2.936216e-3 - ZAY_IM_ZERO_OFFSET,
    210: -3.177955e-3 - ZAY_IM_ZERO_OFFSET, 215: -3.419702e-3 - ZAY_IM_ZERO_OFFSET,
    220: -3.661481e-3 - ZAY_IM_ZERO_OFFSET,
}
ZAY_IM_SE_2P_RAD = {
    160: -7.138486e-5 - ZAY_IM_ZERO_OFFSET, 165: -5.123994e-5 - ZAY_IM_ZERO_OFFSET,
    170: -3.512077e-5 - ZAY_IM_ZERO_OFFSET, 175: +9.186795e-6 - ZAY_IM_ZERO_OFFSET,
    180: +1.058776e-4 - ZAY_IM_ZERO_OFFSET, 184: +1.784058e-4 - ZAY_IM_ZERO_OFFSET,
    185: +2.066264e-4 - ZAY_IM_ZERO_OFFSET, 186: +2.549839e-4 - ZAY_IM_ZERO_OFFSET,
    187: +3.113929e-4 - ZAY_IM_ZERO_OFFSET, 188: +3.758454e-4 - ZAY_IM_ZERO_OFFSET,
    189: +4.403221e-4 - ZAY_IM_ZERO_OFFSET, 190: +5.088325e-4 - ZAY_IM_ZERO_OFFSET,
    195: +8.271256e-4 - ZAY_IM_ZERO_OFFSET, 200: +1.097085e-3 - ZAY_IM_ZERO_OFFSET,
}

# Published values from Malyshev et al., arXiv:2209.00463 (PRA 106, 012806, 2022), Tables I, II, VI, VII, VIII
MALYSHEV_1S_170 = {
    "F_0pot": -4.4324, "F_1pot": 6.3439, "F_2pot": 1.2913, "F_Mpot": 0.6803,
    "F_SE_tot": 3.8831, "F_WK": 0.5028,
}
MALYSHEV_2P1_170 = {
    "F_0pot": -39.6671, "F_1pot": 48.2165, "F_2pot": 6.5584, "F_Mpot": 6.4050,
    "F_SE_tot": 21.5128, "F_WK": 3.6306,
}
# Malyshev Tables VII & VIII F_WK for Z=150..170 (used for smooth WK extrapolation to Z=172..200)
MALYSHEV_FWK_1S = {150: 0.2119, 155: 0.2662, 160: 0.3313, 165: 0.4083, 170: 0.5028}
MALYSHEV_FWK_2P = {150: 0.9069, 155: 1.3973, 160: 2.0218, 165: 2.7592, 170: 3.6306}

MODELS = {
    "A_zaytsev": lambda Z: (math.sqrt(3.0 / 5.0) * 1.2 * (2.5 * Z) ** (1.0 / 3.0)) / LAMBDA_C_FM,
    "B_angeli": lambda Z: (0.836 * (2.5 * Z) ** (1.0 / 3.0) + 0.570) / LAMBDA_C_FM,
    "C_fixed7": lambda Z: 7.0 / LAMBDA_C_FM,
}


def V_gauss(r, Z, R_nuc):
    return -ALPHA * Z / r * erf(math.sqrt(1.5) * r / R_nuc)


def wronskian(E_c, Z, kappa, R_nuc, r_match=0.2, r0_fac=1e-6, rtol=1e-13, extra_eps=0.0, extra_r0=0.05):
    r0 = r0_fac * R_nuc
    aZ = ALPHA * Z
    V0 = -aZ * math.sqrt(6.0 / math.pi) / R_nuc + extra_eps
    lk = abs(kappa)
    if kappa < 0:
        y0 = [r0 ** lk, (1.0 - E_c + V0) / (2 * lk + 1) * r0 ** (lk + 1)]
    else:
        y0 = [(1.0 + E_c - V0) / (2 * lk + 1) * r0 ** (lk + 1), r0 ** lk]

    def rhs(r, y):
        G, F = y
        V = V_gauss(r, Z, R_nuc)
        if extra_eps != 0.0:
            V += extra_eps * math.exp(-((r / extra_r0) ** 2))
        return [-(kappa / r) * G + (1.0 + E_c - V) * F, +(kappa / r) * F + (1.0 - E_c + V) * G]

    sol = solve_ivp(rhs, (r0, r_match), y0, method="DOP853", rtol=rtol, atol=1e-15)
    Gi, Fi = sol.y[0, -1], sol.y[1, -1]
    Em = mp.mpc(E_c.real, E_c.imag)
    if E_c == -1.0:
        nu0 = mp.sqrt(aZ ** 2 - kappa ** 2)
        z = mp.sqrt(8 * aZ * mp.mpf(r_match))
        K = mp.besselk(2j * nu0, z)
        dK = mp.diff(lambda t: mp.besselk(2j * nu0, t), z)
        Go, Fo = K, (kappa * K + mp.mpf("0.5") * z * dK) / aZ
    else:
        km = mp.sqrt(Em ** 2 - 1)
        if km.real < 0:
            km = -km
        pm = -1j * km
        nu = aZ * Em / pm
        gam = mp.sqrt(kappa ** 2 - aZ ** 2)
        xx = 2 * pm * mp.mpf(r_match)
        wm = mp.whitw(nu - mp.mpf("0.5"), gam, xx)
        wp = mp.whitw(nu + mp.mpf("0.5"), gam, xx)
        Go = (kappa + nu / Em) * wm + wp
        Fo = (pm / (1 + Em)) * ((kappa + nu / Em) * wm - wp)
    W = mp.mpc(Gi.real, Gi.imag) * Fo - mp.mpc(Fi.real, Fi.imag) * Go
    return complex(W / (abs(Gi) * abs(Fo) + abs(Fi) * abs(Go)))


def find_Z_cr(kappa, R_fn, Zl, Zh):
    wl = wronskian(-1.0, Zl, kappa, R_fn(Zl)).real
    for _ in range(45):
        Zm = 0.5 * (Zl + Zh)
        w = wronskian(-1.0, Zm, kappa, R_fn(Zm)).real
        if w * wl > 0:
            Zl, wl = Zm, w
        else:
            Zh = Zm
    return 0.5 * (Zl + Zh)


def find_res(Z, kappa, R_nuc, Eg, r_match=0.2, r0_fac=1e-6, rtol=1e-13, extra_eps=0.0, extra_r0=0.05):
    def wf(ec):
        return wronskian(ec, Z, kappa, R_nuc, r_match, r0_fac, rtol, extra_eps, extra_r0)
    E0 = Eg
    f0 = wf(E0)
    E1 = Eg + 1e-6 + 1e-7j * max(1.0, 1e-5 / max(abs(Eg.imag), 1e-18))
    f1 = wf(E1)
    for _ in range(40):
        if abs(f1) < 1e-14 or abs(f1 - f0) < 1e-30:
            break
        E2 = E1 - f1 * (E1 - E0) / (f1 - f0)
        E0, f0, E1, f1 = E1, f1, E2, wf(E2)
    return E1


def get_crit_1s(zc, R_c, r_end=6.0, n_pts=4000):
    aZc = ALPHA * zc
    nu0 = math.sqrt(aZc ** 2 - 1.0)
    r_c = np.geomspace(1e-5, r_end, n_pts)
    V0 = -aZc * math.sqrt(6.0 / math.pi) / R_c

    def rhs_c(r, y):
        G, F = y
        V = V_gauss(r, zc, R_c)
        return [(1.0 / r) * G - V * F, -(1.0 / r) * F + (2.0 + V) * G]

    s1 = solve_ivp(rhs_c, (r_c[0], 0.2), [r_c[0], (2.0 + V0) / 3.0 * r_c[0] ** 2],
                   method="DOP853", t_eval=r_c[r_c <= 0.2], rtol=1e-13, atol=1e-15)
    z_end = math.sqrt(8.0 * aZc * r_c[-1])
    K_end = mp.besselk(2j * nu0, z_end)
    dK_end = mp.diff(lambda t: mp.besselk(2j * nu0, t), z_end)
    s2 = solve_ivp(rhs_c, (r_c[-1], 0.2),
                   [float(K_end.real), float((-K_end + 0.5 * z_end * dK_end).real / aZc)],
                   method="DOP853", t_eval=r_c[r_c >= 0.2][::-1], rtol=1e-13, atol=1e-15)
    rat = s1.y[0, -1] / s2.y[0, -1]
    G = np.concatenate([s1.y[0], s2.y[0, ::-1] * rat])
    F = np.concatenate([s1.y[1], s2.y[1, ::-1] * rat])
    nrm = math.sqrt(float(np.trapezoid(G ** 2 + F ** 2, r_c)))
    return abs(rat) / nrm, r_c, G / nrm, F / nrm


def V_uehling_direct(r_arr, Z, R_nuc):
    a = math.sqrt(1.5) / R_nuc
    rp, wp = np.polynomial.legendre.leggauss(96)
    rp = 0.5 * 7.0 * R_nuc * (rp + 1.0)
    wp = 0.5 * 7.0 * R_nuc * wp
    rho = (a / math.sqrt(math.pi)) ** 3 * np.exp(-(a * rp) ** 2)
    norm_chk = float(np.sum(wp * 4 * math.pi * rp ** 2 * rho))
    sg, sw = np.polynomial.legendre.leggauss(120)
    s = 0.5 * 14.0 * (sg + 1.0)
    ws = 0.5 * 14.0 * sw
    t = np.cosh(s)
    sh = np.sinh(s)
    wt_t = ws * (sh ** 2 / t ** 3) * (1.0 + 0.5 / t ** 2) * (-(2.0 * ALPHA * ALPHA * Z) / (3.0 * math.pi))
    w_rp = wp * math.pi * rp * rho
    V = np.zeros_like(r_arr, dtype=float)
    for i, r in enumerate(r_arr):
        K = np.exp(-2.0 * np.outer(t, np.abs(r - rp))) - np.exp(-2.0 * np.outer(t, r + rp))
        V[i] = np.sum(wt_t * (K @ w_rp)) / r
    return V, norm_chk


def get_core_or_bound(Z, kappa, E_R, R_nuc, r_g, bound=False):
    aZ = ALPHA * Z
    r0 = r_g[0]
    V0 = -aZ * math.sqrt(6.0 / math.pi) / R_nuc
    lk = abs(kappa)
    if kappa < 0:
        y0 = [r0 ** lk, (1.0 - E_R + V0) / (2 * lk + 1) * r0 ** (lk + 1)]
    else:
        y0 = [(1.0 + E_R - V0) / (2 * lk + 1) * r0 ** (lk + 1), r0 ** lk]

    def rhs(r, y):
        G, F = y
        V = V_gauss(r, Z, R_nuc)
        return [-(kappa / r) * G + (1.0 + E_R - V) * F, +(kappa / r) * F + (1.0 - E_R + V) * G]

    if not bound:
        sol = solve_ivp(rhs, (r0, r_g[-1]), y0, method="DOP853", t_eval=r_g, rtol=1e-12, atol=1e-14)
        G, F = sol.y[0], sol.y[1]
        nrm = math.sqrt(float(np.trapezoid(G ** 2 + F ** 2, r_g)))
        return E_R, G / nrm, F / nrm
    Rm = r_g[-1]
    r_m = 0.15

    def W(E):
        y0e = ([r0 ** lk, (1.0 - E + V0) / (2 * lk + 1) * r0 ** (lk + 1)] if kappa < 0
               else [(1.0 + E - V0) / (2 * lk + 1) * r0 ** (lk + 1), r0 ** lk])
        def rhse(r, y):
            G, F = y
            V = V_gauss(r, Z, R_nuc)
            return [-(kappa / r) * G + (1.0 + E - V) * F, +(kappa / r) * F + (1.0 - E + V) * G]
        s1 = solve_ivp(rhse, (r0, r_m), y0e, method="DOP853", rtol=1e-12, atol=1e-14)
        p = math.sqrt(1.0 - E ** 2)
        go = math.exp(-p * Rm)
        fo = -math.sqrt((1.0 - E) / (1.0 + E)) * go
        s2 = solve_ivp(rhse, (Rm, r_m), [go, fo], method="DOP853", rtol=1e-12, atol=1e-14)
        return s1.y[0, -1] * s2.y[1, -1] - s1.y[1, -1] * s2.y[0, -1]

    E0, f0 = E_R, W(E_R)
    E1 = E_R + 1e-4
    f1 = W(E1)
    for _ in range(30):
        if abs(f1) < 1e-13:
            break
        E2 = E1 - f1 * (E1 - E0) / (f1 - f0)
        E0, f0, E1, f1 = E1, f1, E2, W(E2)
    E = E1
    p = math.sqrt(1.0 - E ** 2)
    y0e = ([r0 ** lk, (1.0 - E + V0) / (2 * lk + 1) * r0 ** (lk + 1)] if kappa < 0
           else [(1.0 + E - V0) / (2 * lk + 1) * r0 ** (lk + 1), r0 ** lk])
    def rhse(r, y):
        G, F = y
        V = V_gauss(r, Z, R_nuc)
        return [-(kappa / r) * G + (1.0 + E - V) * F, +(kappa / r) * F + (1.0 - E + V) * G]
    rm_g = r_g[r_g <= r_m]
    rp_g = r_g[r_g >= r_m][::-1]
    s1 = solve_ivp(rhse, (r0, r_m), y0e, method="DOP853", t_eval=rm_g, rtol=1e-12, atol=1e-14)
    go = math.exp(-p * Rm)
    fo = -math.sqrt((1.0 - E) / (1.0 + E)) * go
    s2 = solve_ivp(rhse, (Rm, r_m), [go, fo], method="DOP853", t_eval=rp_g, rtol=1e-12, atol=1e-14)
    rat = s1.y[0, -1] / s2.y[0, -1]
    G = np.concatenate([s1.y[0], s2.y[0, ::-1] * rat])
    F = np.concatenate([s1.y[1], s2.y[1, ::-1] * rat])
    nrm = math.sqrt(float(np.trapezoid(G ** 2 + F ** 2, r_g)))
    return E, G / nrm, F / nrm


def FC_inf(u):
    um = mp.mpf(u)
    dK = -mp.mpf("0.5") * (mp.besselk(1j * um + 1, um) + mp.besselk(1j * um - 1, um))
    return float(mp.exp(-mp.pi * um) * abs(um * dK) ** 2)


def g_full_half_sq(u):
    S_max = min(math.asinh(45.0 / (u * math.sin(0.4))), 25.0)
    s = np.linspace(-S_max, S_max, 6000)
    xi = s + 0.4j
    val = 0.5 * np.trapezoid(0.5 / np.cosh(0.5 * xi) ** 2 * np.exp(1j * u * (np.sinh(xi) + xi)), s)
    return float(abs(val) ** 2)


def F_C_quantum_components(eta_i, u, rho_c=4.5, theta=0.55, rtol=1e-10):
    """Exact coupled adaptive DOP853 ODE quadrature for I = int_0^inf F_1 rho H_0^+ d rho."""
    ei = mp.mpf(eta_i)
    um = mp.mpf(u)
    x = 2 * um / ei
    if x >= 1:
        return 0.0, 0.0, 0.0
    sq = mp.sqrt(1 - x)
    ef = ei / sq
    ki = float(ei)
    kf = float(ei * sq)
    kim = ei
    kfm = ei * sq
    rc = mp.mpf(rho_c)
    sig0 = mp.arg(mp.gamma(1 + 1j * ei))
    sig1 = mp.arg(mp.gamma(2 + 1j * ef))
    c0 = mp.exp(mp.pi * ei / 2 + 1j * sig0)
    c1p = mp.exp(mp.pi * ef / 2 - 1j * mp.pi / 2 + 1j * sig1)
    c1m = mp.exp(mp.pi * ef / 2 + 1j * mp.pi / 2 - 1j * sig1)

    H0p = lambda r: c0 * mp.whitw(-1j * ei, mp.mpf("0.5"), -2j * kim * r)
    H1p = lambda r: c1p * mp.whitw(-1j * ef, mp.mpf("1.5"), -2j * kfm * r)
    H1m = lambda r: c1m * mp.whitw(+1j * ef, mp.mpf("1.5"), +2j * kfm * r)
    h = mp.mpf("1e-10")
    pd = lambda fn, r: (fn(r), (fn(r + h) - fn(r - h)) / (2 * h))

    y0_rc = pd(H0p, rc)
    f1p, _ = pd(H1p, rc)
    f1m, _ = pd(H1m, rc)
    f1_rc = (f1p - f1m) / 2j

    r_lo = 1e-3
    sf = solve_ivp(
        lambda r, y: [y[1], (2.0 * float(ef) * kf / r + 2.0 / r ** 2 - kf ** 2) * y[0]],
        (r_lo, rho_c), [r_lo ** 2, 2.0 * r_lo],
        method="DOP853", rtol=rtol, atol=1e-14, dense_output=True,
    )
    f1_scale = float(f1_rc.real / mp.mpf(sf.y[0, -1]))
    s0 = max(float(abs(y0_rc[0])), 1.0)

    def rhs_in(r, y):
        h0, dh0, _ = y
        f1 = sf.sol(r)[0] * f1_scale
        return [dh0, (2.0 * ki * ki / r - ki ** 2) * h0, -f1 * r * h0]

    si = solve_ivp(
        rhs_in, (rho_c, r_lo), [complex(y0_rc[0] / s0), complex(y0_rc[1] / s0), 0.0j],
        method="DOP853", rtol=rtol, atol=1e-14,
    )
    I1 = s0 * si.y[2, -1]

    eith_m = mp.exp(1j * mp.mpf(theta))
    eith = complex(eith_m)
    L_m = 28.0 / ((ki - kf) * math.sin(theta))
    L_p = 28.0 / ((ki + kf) * math.sin(theta))

    def env_init(fn, r_mp, km, sgn):
        v, dv = pd(fn, r_mp)
        ph = mp.exp(-sgn * 1j * km * r_mp)
        return [complex(v * ph), complex((dv - sgn * 1j * km * v) * ph * eith_m)]

    def rhs_env(s, y, k, eta, l, sgn):
        A, dA = y
        r = rho_c + s * eith
        return [dA, -2 * sgn * 1j * k * eith * dA + eith ** 2 * (2 * eta * k / r + l * (l + 1) / r ** 2) * A]

    sa0 = solve_ivp(
        lambda s, y: rhs_env(s, y, ki, float(ei), 0, +1), (L_m, 0.0),
        env_init(H0p, rc + mp.mpf(L_m) * eith_m, kim, +1),
        method="DOP853", rtol=rtol, atol=1e-14, dense_output=True,
    )
    y1m = env_init(H1m, rc, kfm, -1)

    def rhs_m(s, y):
        a1, da1, _ = y
        r = rho_c + s * eith
        a0 = sa0.sol(s)[0]
        return [da1, 2 * 1j * kf * eith * da1 + eith ** 2 * (2 * float(ef) * kf / r + 2.0 / r ** 2) * a1,
                a1 * a0 * r * np.exp(1j * (ki - kf) * r) * eith]

    sm = solve_ivp(rhs_m, (0.0, L_m), [y1m[0], y1m[1], 0.0j], method="DOP853", rtol=rtol, atol=1e-14)
    I2m = sm.y[2, -1] / (-2j)

    sa0p = solve_ivp(
        lambda s, y: rhs_env(s, y, ki, float(ei), 0, +1), (L_p, 0.0),
        env_init(H0p, rc + mp.mpf(L_p) * eith_m, kim, +1),
        method="DOP853", rtol=rtol, atol=1e-14, dense_output=True,
    )
    y1p = env_init(H1p, rc + mp.mpf(L_p) * eith_m, kfm, +1)

    def rhs_p(s, y):
        a1, da1, _ = y
        r = rho_c + s * eith
        a0 = sa0p.sol(s)[0]
        return [da1, -2 * 1j * kf * eith * da1 + eith ** 2 * (2 * float(ef) * kf / r + 2.0 / r ** 2) * a1,
                -a1 * a0 * r * np.exp(1j * (ki + kf) * r) * eith]

    sp = solve_ivp(rhs_p, (L_p, 0.0), [y1p[0], y1p[1], 0.0j], method="DOP853", rtol=rtol, atol=1e-14)
    I2p = sp.y[2, -1] / (2j)

    I = I1 + I2p + I2m
    pref = float(4 * um ** 4 / sq)
    return float(pref * I.imag ** 2), float(pref * I.real ** 2), float(pref * abs(I) ** 2)


def F_C_quantum(eta_i, u, rho_c=4.5, theta=0.55, rtol=1e-10):
    return F_C_quantum_components(eta_i, u, rho_c=rho_c, theta=theta, rtol=rtol)[2]


def exact_rate_into_1s_mf(r_g, Gf, Ff, kf, Gi, Fi, ki, w):
    def Ylm(l, m, th, ph):
        if abs(m) > l:
            return np.zeros_like(th, dtype=complex)
        am = abs(m)
        norm = math.sqrt((2 * l + 1) / (4 * math.pi) * math.factorial(l - am) / math.factorial(l + am))
        P = lpmv(am, l, np.cos(th))
        return norm * P * (np.exp(1j * m * ph) if m >= 0 else ((-1) ** am) * np.exp(1j * m * ph))

    def omega_km(kappa, m, th, ph):
        if kappa < 0:
            l = -kappa - 1
            cup = math.sqrt((l + m + 0.5) / (2 * l + 1))
            cdn = math.sqrt((l - m + 0.5) / (2 * l + 1))
        else:
            l = kappa
            cup = -math.sqrt((l - m + 0.5) / (2 * l + 1))
            cdn = math.sqrt((l + m + 0.5) / (2 * l + 1))
        return cup * Ylm(l, int(round(m - 0.5)), th, ph), cdn * Ylm(l, int(round(m + 0.5)), th, ph)

    xg, wg = np.polynomial.legendre.leggauss(32)
    th = np.arccos(xg)
    ph = np.zeros_like(th)
    phases = np.exp(-1j * w * np.outer(xg, r_g))
    dr = np.diff(r_g)
    wt = np.zeros_like(r_g)
    wt[0] = 0.5 * dr[0]
    wt[-1] = 0.5 * dr[-1]
    wt[1:-1] = 0.5 * (dr[:-1] + dr[1:])
    I_ul = phases @ (Gf * Fi * wt)
    I_lu = phases @ (Ff * Gi * wt)
    mf = 0.5
    ji = abs(ki) - 0.5
    total = 0.0
    for dm, sgn, mode in [(+1, -math.sqrt(2.0), "dn_up"), (-1, +math.sqrt(2.0), "up_dn")]:
        mi = mf + dm
        if abs(mi) > ji:
            continue
        uf, df = omega_km(kf, mf, th, ph)
        uf2, df2 = omega_km(-kf, mf, th, ph)
        ui, di = omega_km(ki, mi, th, ph)
        ui2, di2 = omega_km(-ki, mi, th, ph)
        if mode == "dn_up":
            A_ul = 2 * math.pi * sgn * np.conj(df) * ui2
            A_lu = 2 * math.pi * sgn * np.conj(df2) * ui
        else:
            A_ul = 2 * math.pi * sgn * np.conj(uf) * di2
            A_lu = 2 * math.pi * sgn * np.conj(uf2) * di
        M = np.sum(wg * 1j * (I_ul * A_ul - I_lu * A_lu))
        total += float(abs(M) ** 2)
    return 2.0 * ALPHA * w * total


def core_e1_dipole_resc(eps, kappa, zc, R_c, r_cut, Gf_cut, Ff_cut):
    E = -1.0 - eps
    aZ = ALPHA * zc
    r0 = r_cut[0]
    V0 = -aZ * math.sqrt(6.0 / math.pi) / R_c
    lk = abs(kappa)
    y0 = ([r0 ** lk, (1.0 - E + V0) / (2 * lk + 1) * r0 ** (lk + 1)] if kappa < 0
          else [(1.0 + E - V0) / (2 * lk + 1) * r0 ** (lk + 1), r0 ** lk])

    def rhs(r, y):
        G, F = y
        V = V_gauss(r, zc, R_c)
        return [-(kappa / r) * G + (1.0 + E - V) * F, +(kappa / r) * F + (1.0 - E + V) * G]

    k = math.sqrt(E ** 2 - 1.0)
    r_m = min(max(aZ * (-E) / (k ** 2) * 0.8, 0.5), 10.0)
    sol = solve_ivp(rhs, (r0, max(r_cut[-1], r_m)), y0, method="DOP853", t_eval=r_cut, rtol=1e-13, atol=1e-15)
    sol_m = solve_ivp(rhs, (r0, r_m), y0, method="DOP853", rtol=1e-13, atol=1e-15)
    Gi, Fi = sol_m.y[0, -1], sol_m.y[1, -1]
    Em = mp.mpf(E)
    km = mp.sqrt(Em ** 2 - 1)
    pm = -1j * km
    eta = aZ * (-Em) / km
    nu = aZ * Em / pm
    gam = mp.sqrt(kappa ** 2 - aZ ** 2)
    xx = 2 * pm * mp.mpf(r_m)
    wm = mp.whitw(nu - mp.mpf("0.5"), gam, xx)
    wp = mp.whitw(nu + mp.mpf("0.5"), gam, xx)
    s = 1 / mp.sqrt(xx)
    Go = s * ((kappa + nu / Em) * wm + wp)
    Fo = (pm / (1 + Em)) * s * ((kappa + nu / Em) * wm - wp)
    W_oo = Go * mp.conj(Fo) - Fo * mp.conj(Go)
    W_io = mp.mpf(Gi) * mp.conj(Fo) - mp.mpf(Fi) * mp.conj(Go)
    amp_noexp = 2 * abs(W_io / W_oo) * mp.exp(-mp.pi * eta / 2)
    log_sr = mp.log(mp.sqrt((-1 - Em) / (mp.pi * km))) - mp.log(amp_noexp) + mp.pi * eta
    sr = float(mp.exp(log_sr))
    G_i, F_i = sol.y[0] * sr, sol.y[1] * sr
    I_r = float(np.trapezoid((Gf_cut * G_i + Ff_cut * F_i) * r_cut, r_cut))
    return I_r ** 2


def exact_coulomb_out_cs(z, E_c, Z, kappa, bound=False):
    Em = mp.mpc(E_c.real, E_c.imag)
    aZ = mp.mpf(ALPHA * Z)
    if bound:
        pm = mp.sqrt(1 - Em ** 2)
    else:
        km = mp.sqrt(Em ** 2 - 1)
        if km.real < 0:
            km = -km
        pm = -1j * km
    nu = aZ * Em / pm
    gam = mp.sqrt(kappa ** 2 - aZ ** 2)
    xx = 2 * pm * mp.mpc(z.real, z.imag)
    wm = mp.whitw(nu - mp.mpf("0.5"), gam, xx)
    wp = mp.whitw(nu + mp.mpf("0.5"), gam, xx)
    s = 1 / mp.sqrt(xx)
    Go = s * ((kappa + nu / Em) * wm + wp)
    Fo = (pm / (1 + Em)) * s * ((kappa + nu / Em) * wm - wp)
    return complex(Go), complex(Fo)


def solve_cs_state(Z, kappa, E_c, R_nuc, theta=0.40, r_max=22.0, n_gl=20, bound=False):
    """Exact complex-scaled radial Dirac state (c-product normalized) on piecewise Gauss-Legendre grid."""
    eith = np.exp(1j * theta)
    r_m = 0.25
    r0 = 1e-6 * R_nuc
    aZ = ALPHA * Z
    V0 = -aZ * math.sqrt(6.0 / math.pi) / R_nuc
    lk = abs(kappa)
    z0 = r0 * eith
    y0 = ([1.0 + 0j, (1.0 - E_c + V0) / (2 * lk + 1) * z0] if kappa < 0
          else [(1.0 + E_c - V0) / (2 * lk + 1) * z0, 1.0 + 0j])
    a_g = math.sqrt(1.5) / R_nuc

    def rhs(r, y):
        G, F = y
        z = r * eith
        az = a_g * z
        V = -aZ / z if (abs(az) > 12.0 and abs(np.angle(az)) < 0.7) else -aZ / z * erf(az)
        return [-(kappa / r) * G + eith * (1.0 + E_c - V) * F,
                +(kappa / r) * F + eith * (1.0 - E_c + V) * G]

    s1 = solve_ivp(rhs, (r0, r_m), y0, method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
    Gm, Fm = exact_coulomb_out_cs(r_max * eith, E_c, Z, kappa, bound=bound)
    sc = max(abs(Gm), abs(Fm))
    s2 = solve_ivp(rhs, (r_max, r_m), [Gm / sc, Fm / sc], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
    rat = s1.y[0, -1] / s2.y[0, -1]
    edges = np.concatenate([
        np.geomspace(r0, r_m, 22),
        np.geomspace(r_m, 2.0, 20)[1:],
        np.linspace(2.0, r_max, 25)[1:],
    ])
    gx, gw = np.polynomial.legendre.leggauss(n_gl)
    r_q = np.concatenate([0.5 * (b - a) * gx + 0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])])
    w_q = np.concatenate([0.5 * (b - a) * gw for a, b in zip(edges[:-1], edges[1:])])
    m1 = r_q <= r_m
    G_q = np.empty_like(r_q, dtype=complex)
    F_q = np.empty_like(r_q, dtype=complex)
    y1 = s1.sol(r_q[m1])
    y2 = s2.sol(r_q[~m1]) * rat
    G_q[m1], F_q[m1] = y1[0], y1[1]
    G_q[~m1], F_q[~m1] = y2[0], y2[1]
    c_nrm = np.sqrt(eith * np.sum(w_q * (G_q ** 2 + F_q ** 2)))

    def eval_GF(r_arr):
        m = r_arr <= r_m
        G = np.empty_like(r_arr, dtype=complex)
        F = np.empty_like(r_arr, dtype=complex)
        if np.any(m):
            yy = s1.sol(r_arr[m])
            G[m], F[m] = yy[0] / c_nrm, yy[1] / c_nrm
        if np.any(~m):
            yy = s2.sol(r_arr[~m]) * (rat / c_nrm)
            G[~m], F[~m] = yy[0], yy[1]
        return G, F

    return r_q, w_q, G_q / c_nrm, F_q / c_nrm, eval_GF


def V_uehling_cs(r_arr, Z, R_nuc, theta=0.40):
    """Exact complex-scaled Gaussian Uehling potential (arXiv:2409.08121v2 Eq. (10))."""
    eith = np.exp(1j * theta)
    a = math.sqrt(1.5) / R_nuc
    rp, wp = np.polynomial.legendre.leggauss(64)
    rp = 0.5 * 6.0 * R_nuc * (rp + 1.0)
    wp = 0.5 * 6.0 * R_nuc * wp
    zp = rp * eith
    rho = (a / math.sqrt(math.pi)) ** 3 * np.exp(-(a * zp) ** 2)
    sg, sw = np.polynomial.legendre.leggauss(80)
    s = 0.5 * 14.0 * (sg + 1.0)
    ws = 0.5 * 14.0 * sw
    t = np.cosh(s)
    sh = np.sinh(s)
    wt_t = ws * (sh ** 2 / t ** 3) * (1.0 + 0.5 / t ** 2) * (-(2.0 * ALPHA * ALPHA * Z) / (3.0 * math.pi))
    w_rp = wp * math.pi * rp * rho * (eith ** 2)
    V = np.zeros_like(r_arr, dtype=complex)
    for i, r in enumerate(r_arr):
        if r > 6.0:
            continue
        K = np.exp(-2.0 * eith * np.outer(t, np.abs(r - rp))) - np.exp(-2.0 * eith * np.outer(t, r + rp))
        V[i] = np.sum(wt_t * (K @ w_rp)) / (r * eith)
    return V


def eval_pole_self(r_q, w_q, G, F, theta=0.40, n_gl=20):
    """Exact spectral-panel complex-scaled static reference-state pole Delta E_pole^(n=a) = alpha (I_C - I_M) for j=1/2."""
    eith = np.exp(1j * theta)
    gx, _ = np.polynomial.legendre.leggauss(n_gl)
    V = np.polynomial.legendre.legvander(gx, n_gl - 1)
    V_ext = np.polynomial.legendre.legvander(gx, n_gl)
    Int_P = np.zeros((n_gl, n_gl))
    Int_P[:, 0] = gx + 1.0
    for k in range(1, n_gl):
        Int_P[:, k] = (V_ext[:, k + 1] - V_ext[:, k - 1]) / (2 * k + 1)
    S_lo = Int_P @ np.linalg.inv(V)

    n_pan = len(r_q) // n_gl
    r_mat = r_q.reshape(n_pan, n_gl)
    w_mat = w_q.reshape(n_pan, n_gl)
    h_p = 0.5 * np.sum(w_mat, axis=1)

    def _int_lo_hi(f_lo_vec, f_hi_vec):
        fl = f_lo_vec.reshape(n_pan, n_gl)
        t_lo = np.sum(w_mat * fl, axis=1)
        c_lo = np.concatenate([[0.0j], np.cumsum(t_lo)[:-1]])
        in_lo = c_lo[:, None] + (fl @ S_lo.T) * h_p[:, None]

        fh = f_hi_vec.reshape(n_pan, n_gl)
        t_hi = np.sum(w_mat * fh, axis=1)
        c_hi = np.concatenate([np.cumsum(t_hi[::-1])[::-1][1:], [0.0j]])
        in_hi = c_hi[:, None] + t_hi[:, None] - (fh @ S_lo.T) * h_p[:, None]
        return in_lo, in_hi

    rho = G ** 2 + F ** 2
    lo_c, hi_c = _int_lo_hi(rho, rho / r_q)
    phi_C = (lo_c / r_mat + hi_c).ravel()
    I_C = eith * np.sum(w_q * rho * phi_C)

    gf = 2.0 * G * F
    lo_m, hi_m = _int_lo_hi(r_q * gf, gf / (r_q ** 2))
    phi_M = (lo_m / (r_mat ** 2) + r_mat * hi_m).ravel()
    I_M = (2.0 / 3.0) * eith * np.sum(w_q * gf * phi_M)
    return ALPHA * (I_C - I_M), ALPHA * I_C, ALPHA * I_M


def eval_pole_real_grid(r_c, G_c, F_c):
    """Evaluate exact static I_C, I_M, and U_1s = alpha*(I_C + I_M) on a real radial grid."""
    rho = G_c ** 2 + F_c ** 2
    dr = np.diff(r_c)
    q_inc = 0.5 * (rho[:-1] + rho[1:]) * dr
    Q_r = np.concatenate([[0.0], np.cumsum(q_inc)])
    rho = rho / Q_r[-1]
    Q_r = Q_r / Q_r[-1]
    g_c = rho / r_c
    p_inc = 0.5 * (g_c[:-1] + g_c[1:]) * dr
    P_hi = np.concatenate([np.cumsum(p_inc[::-1])[::-1], [0.0]])
    phi_C = Q_r / r_c + P_hi
    I_C = float(np.trapezoid(rho * phi_C, r_c))

    gf = 2.0 * (G_c * F_c) / float(np.trapezoid(G_c ** 2 + F_c ** 2, r_c))
    f1 = r_c * gf
    lo_m = np.concatenate([[0.0], np.cumsum(0.5 * (f1[:-1] + f1[1:]) * dr)])
    f2 = gf / (r_c ** 2)
    hi_m = np.concatenate([np.cumsum((0.5 * (f2[:-1] + f2[1:]) * dr)[::-1])[::-1], [0.0]])
    phi_M = lo_m / (r_c ** 2) + r_c * hi_m
    I_M = (2.0 / 3.0) * float(np.trapezoid(gf * phi_M, r_c))
    return ALPHA * I_C, ALPHA * I_M, ALPHA * (I_C + I_M), phi_C * ALPHA


def _j_sph(L, z):
    if L == 0:
        return np.sin(z) / z
    if L == 1:
        return np.sin(z) / (z ** 2) - np.cos(z) / z
    return (3.0 / (z ** 3) - 1.0 / z) * np.sin(z) - 3.0 / (z ** 2) * np.cos(z)


def _h1_sph(L, z):
    eiz = np.exp(1j * z)
    if L == 0:
        return -1j * eiz / z
    if L == 1:
        return (-1.0 - 1j / z) * eiz / z
    return (1j - 3.0 / z - 3j / (z ** 2)) * eiz / z


def eval_pole_2p1s(r_q, w_q, G1, F1, G2, F2, w_tr, theta=0.40):
    """Exact complex-scaled 2p1/2 <-> 1s1/2 exchange pole Delta E_{2p,n=1s}^{(pole)} = Delta E_{1s,n=2p}^{(pole)}."""
    eith = np.exp(1j * theta)
    wz = w_tr * r_q * eith

    def eval_L(L, f_rad):
        jl = _j_sph(L, wz)
        hl = _h1_sph(L, wz)
        u_h = f_rad * hl * w_q
        u_j = f_rad * jl * w_q
        cum_j = np.cumsum(u_j) - 0.5 * u_j
        return (eith ** 2) * (2 * L + 1) * 1j * w_tr * 2.0 * np.sum(u_h * cum_j)

    val = ((1.0 / 3.0) * eval_L(1, G2 * G1 + F2 * F1)
           - (1.0 / 3.0) * eval_L(0, G2 * F1 + 3.0 * F2 * G1)
           - (8.0 / 15.0) * eval_L(2, G2 * F1))
    return ALPHA * val


def verify_angular_coeffs_4comp():
    """Direct 4-component spherical-quadrature verification of j=1/2 self-pole and 2p1/2<->1s1/2 angular factors."""
    def Ylm(l, m, th, ph):
        if abs(m) > l:
            return np.zeros_like(th, dtype=complex)
        am = abs(m)
        norm = math.sqrt((2 * l + 1) / (4 * math.pi) * math.factorial(l - am) / math.factorial(l + am))
        return norm * lpmv(am, l, np.cos(th)) * (np.exp(1j * m * ph) if m >= 0 else ((-1) ** am) * np.exp(1j * m * ph))

    def omega_km(kappa, m, th, ph):
        if kappa < 0:
            l = -kappa - 1
            cup = math.sqrt((l + m + 0.5) / (2 * l + 1))
            cdn = math.sqrt((l - m + 0.5) / (2 * l + 1))
        else:
            l = kappa
            cup = -math.sqrt((l - m + 0.5) / (2 * l + 1))
            cdn = math.sqrt((l + m + 0.5) / (2 * l + 1))
        return np.stack([cup * Ylm(l, int(round(m - 0.5)), th, ph),
                         cdn * Ylm(l, int(round(m + 0.5)), th, ph)], axis=-1)

    xt, wt = np.polynomial.legendre.leggauss(14)
    th = np.arccos(xt)
    ph = np.linspace(0, 2 * math.pi, 14, endpoint=False)
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    W = np.outer(wt, np.full(14, 2 * math.pi / 14)).ravel()
    TH, PH = TH.ravel(), PH.ravel()
    rhat = np.stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)], axis=-1)
    cos12 = rhat @ rhat.T
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    alphas = [np.eye(4, dtype=complex)] + [np.block([[np.zeros((2, 2)), s], [s, np.zeros((2, 2))]]) for s in [sx, sy, sz]]

    def psi4(kap, m, G, F):
        return np.concatenate([G * omega_km(kap, m, TH, PH), 1j * F * omega_km(-kap, m, TH, PH)], axis=-1)

    res = {}
    G1, F1, G2, F2 = 0.7, -0.5, 0.6, -0.4
    for kap, nm in [(-1, "self_1s"), (+1, "self_2p")]:
        p1 = psi4(kap, +0.5, G1, F1)
        p2 = psi4(kap, +0.5, G2, F2)
        c0 = 0.0j
        m1 = 0.0j
        for mv in [+0.5, -0.5]:
            q1 = psi4(kap, mv, G1, F1)
            q2 = psi4(kap, mv, G2, F2)
            c0 += np.sum(np.conj(p1) * q1 * W[:, None]) * np.sum(np.conj(q2) * p2 * W[:, None])
            for i in range(1, 4):
                j1 = np.sum(np.conj(p1) * (q1 @ alphas[i].T), axis=-1) * W
                j2 = np.sum(np.conj(q2) * (p2 @ alphas[i].T), axis=-1) * W
                m1 -= j1 @ (cos12 @ j2)
        res[nm] = {
            "C_L0": float((c0 / ((G1 ** 2 + F1 ** 2) * (G2 ** 2 + F2 ** 2))).real),
            "M_L1": float((m1 / ((2 * G1 * F1) * (2 * G2 * F2))).real),
        }
    # 2p <-> 1s cross check
    Ga1, Fa1, Gb1, Fb1 = 0.7, -0.5, 0.8, -0.3
    Ga2, Fa2, Gb2, Fb2 = 0.6, -0.4, 0.9, -0.2
    pa1, pa2 = psi4(+1, +0.5, Ga1, Fa1), psi4(+1, +0.5, Ga2, Fa2)
    c1 = 0.0j
    m0 = 0.0j
    m2 = 0.0j
    P2 = 0.5 * (3 * cos12 ** 2 - 1)
    for mv in [+0.5, -0.5]:
        pb1, pb2 = psi4(-1, mv, Gb1, Fb1), psi4(-1, mv, Gb2, Fb2)
        c1 += (np.sum(np.conj(pa1) * pb1, axis=-1) * W) @ (cos12 @ (np.sum(np.conj(pb2) * pa2, axis=-1) * W))
        for i in range(1, 4):
            j1 = np.sum(np.conj(pa1) * (pb1 @ alphas[i].T), axis=-1) * W
            j2 = np.sum(np.conj(pb2) * (pa2 @ alphas[i].T), axis=-1) * W
            m0 -= np.sum(j1) * np.sum(j2)
            m2 -= j1 @ (P2 @ j2)
    res["cross_2p1s"] = {
        "C_L1_over_GGpFF": float((c1 / ((Ga1 * Gb1 + Fa1 * Fb1) * (Ga2 * Gb2 + Fa2 * Fb2))).real),
        "M_L0_over_GFp3FG": float((m0 / ((Ga1 * Fb1 + 3 * Fa1 * Gb1) * (Ga2 * Fb2 + 3 * Fa2 * Gb2))).real),
        "M_L2_over_GF2": float((m2 / ((Ga1 * Fb1) * (Ga2 * Fb2))).real),
    }
    return res


def eval_cs_se0(Z, kappa, E_c, R_nuc, theta=0.40, r_max=25.0):
    """Exact complex-scaled zero-potential self-energy Delta E^(0) (arXiv:2409.08121v2 Eq. (C5))."""
    eith = np.exp(1j * theta)
    _, _, _, _, eval_GF = solve_cs_state(Z, kappa, E_c, R_nuc, theta=theta, r_max=r_max, n_gl=16)
    r_n = np.concatenate([
        np.geomspace(1e-6 * R_nuc, 0.25, 160),
        np.geomspace(0.25, 3.0, 140)[1:],
        np.linspace(3.0, r_max, 180)[1:],
    ])
    Gn, Fn = eval_GF(r_n)
    z_n = r_n * eith
    a_g = math.sqrt(1.5) / R_nuc
    az = a_g * z_n
    Vn = -ALPHA * Z / z_n
    m_in = np.abs(az) <= 12.0
    Vn[m_in] = -ALPHA * Z / z_n[m_in] * erf(az[m_in])
    dVn = -Vn / r_n
    dVn[m_in] = -Vn[m_in] / r_n[m_in] - ALPHA * Z / z_n[m_in] * (2.0 / math.sqrt(math.pi)) * a_g * eith * np.exp(-az[m_in] ** 2)
    dGn = -(kappa / r_n) * Gn + eith * (1.0 + E_c - Vn) * Fn
    dFn = +(kappa / r_n) * Fn + eith * (1.0 - E_c + Vn) * Gn

    def hermite_filon(f, df, p_arr):
        h = np.diff(r_n)
        f0, f1 = f[:-1], f[1:]
        d0, d1 = df[:-1], df[1:]
        c2 = (3.0 * (f1 - f0) / h - 2.0 * d0 - d1) / h
        c3 = (2.0 * (f0 - f1) / h + d0 + d1) / (h ** 2)
        H2_0, H2_1, H3 = 2.0 * c2, 2.0 * c2 + 6.0 * c3 * h, 6.0 * c3
        gx4, gw4 = np.polynomial.legendre.leggauss(4)
        u4, w4 = 0.5 * (gx4 + 1.0), 0.5 * gw4
        out = np.zeros(len(p_arr), dtype=complex)
        for idx, p in enumerate(p_arr):
            small = abs(p) * h < 0.3
            val = 0.0j
            if np.any(~small):
                e0 = np.exp(1j * p * r_n[:-1][~small])
                e1 = np.exp(1j * p * r_n[1:][~small])
                ip = 1j * p
                i1 = 1.0 / ip
                i2, i3, i4 = i1 / ip, i1 / (ip ** 2), i1 / (ip ** 3)
                b1 = f1[~small] * i1 - d1[~small] * i2 + H2_1[~small] * i3 - H3[~small] * i4
                b0 = f0[~small] * i1 - d0[~small] * i2 + H2_0[~small] * i3 - H3[~small] * i4
                val += np.sum(e1 * b1 - e0 * b0)
            if np.any(small):
                hs = h[small][:, None]
                t = hs * u4[None, :]
                rs = r_n[:-1][small][:, None] + t
                Ht = f0[small][:, None] + d0[small][:, None] * t + c2[small][:, None] * t ** 2 + c3[small][:, None] * t ** 3
                val += np.sum((Ht * np.exp(1j * p * rs) * hs) @ w4)
            out[idx] = val
        return out

    p_edges = np.concatenate([
        [0.0], np.geomspace(1e-3, 0.5, 8), np.geomspace(0.5, 5.0, 12)[1:],
        np.geomspace(5.0, 100.0, 14)[1:], np.geomspace(100.0, 2000.0, 12)[1:],
    ])
    px, pw = np.polynomial.legendre.leggauss(16)
    p_g = np.concatenate([0.5 * (b - a) * px + 0.5 * (a + b) for a, b in zip(p_edges[:-1], p_edges[1:])])
    wp_g = np.concatenate([0.5 * (b - a) * pw for a, b in zip(p_edges[:-1], p_edges[1:])])
    int_sin = lambda f, df: (hermite_filon(f, df, p_g) - hermite_filon(f, df, -p_g)) / 2j
    if kappa == -1:
        tg = (eith ** 2) * math.sqrt(2.0 / math.pi) * (int_sin(Gn, dGn) / p_g)
        h1 = eith * (1.0 - E_c + Vn) * Gn
        dh1 = eith * ((1.0 - E_c + Vn) * dGn + dVn * Gn)
        tf = (eith ** 2) * math.sqrt(2.0 / math.pi) * (int_sin(h1, dh1) / (p_g ** 2))
    else:
        tf = -(eith ** 2) * math.sqrt(2.0 / math.pi) * (int_sin(Fn, dFn) / p_g)
        h1 = eith * (1.0 + E_c - Vn) * Fn
        dh1 = eith * ((1.0 + E_c - Vn) * dFn - dVn * Fn)
        tg = (eith ** 2) * math.sqrt(2.0 / math.pi) * (int_sin(h1, dh1) / (p_g ** 2))
    norm_p = (eith ** (-3)) * np.sum(wp_g * p_g ** 2 * (tg ** 2 + tf ** 2))
    rho = 1.0 - E_c ** 2 + (p_g / eith) ** 2
    lr = np.log(rho)
    a_r = 2.0 + 4.0 * rho / (1.0 - rho) * lr
    b_r = -(2.0 - rho) / (1.0 - rho) * (1.0 + rho / (1.0 - rho) * lr)
    m_1 = np.abs(rho - 1.0) < 1e-4
    if np.any(m_1):
        xm = rho[m_1] - 1.0
        a_r[m_1] = 2.0 + 4.0 * rho[m_1] * (-1.0 + xm / 2.0 - xm ** 2 / 3.0 + xm ** 3 / 4.0)
        b_r[m_1] = -(2.0 - rho[m_1]) * (0.5 - xm / 6.0 + xm ** 2 / 12.0 - xm ** 3 / 20.0)
    dE0 = (eith ** (-3)) * (ALPHA / (4.0 * math.pi)) * np.sum(
        wp_g * p_g ** 2 * (a_r * (tg ** 2 - tf ** 2) + b_r * (E_c * (tg ** 2 + tf ** 2) + 2.0 * p_g / eith * tg * tf))
    )
    return dE0, norm_p


def eval_cs_se1(Z, kappa, E_c, R_nuc, theta=0.40, r_max=25.0, n_p_seg=12, n_s=28, n_u=16, n_y=14, p_max=1500.0):
    """Exact complex-scaled one-potential self-energy Delta E^(1) (arXiv:2409.08121v2 Eq. (7);
    renormalized vertex Gamma_R^0 of Yerokhin & Shabaev, PRA 60, 800 (1999) / arXiv:physics/0312151)."""
    eith = np.exp(1j * theta)
    emith = np.exp(-1j * theta)
    _, _, _, _, eval_GF = solve_cs_state(Z, kappa, E_c, R_nuc, theta=theta, r_max=r_max, n_gl=16)
    r_n = np.concatenate([
        np.geomspace(1e-6 * R_nuc, 0.25, 160),
        np.geomspace(0.25, 3.0, 140)[1:],
        np.linspace(3.0, r_max, 180)[1:],
    ])
    Gn, Fn = eval_GF(r_n)
    z_n = r_n * eith
    a_g = math.sqrt(1.5) / R_nuc
    az = a_g * z_n
    Vn = -ALPHA * Z / z_n
    m_in = np.abs(az) <= 12.0
    Vn[m_in] = -ALPHA * Z / z_n[m_in] * erf(az[m_in])
    dVn = -Vn / r_n
    dVn[m_in] = -Vn[m_in] / r_n[m_in] - ALPHA * Z / z_n[m_in] * (2.0 / math.sqrt(math.pi)) * a_g * eith * np.exp(-az[m_in] ** 2)
    dGn = -(kappa / r_n) * Gn + eith * (1.0 + E_c - Vn) * Fn
    dFn = +(kappa / r_n) * Fn + eith * (1.0 - E_c + Vn) * Gn

    h = np.diff(r_n)
    gx4, gw4 = np.polynomial.legendre.leggauss(4)
    u4, w4 = 0.5 * (gx4 + 1.0), 0.5 * gw4

    def prep_filon(f, df):
        f0, f1 = f[:-1], f[1:]
        d0, d1 = df[:-1], df[1:]
        c2 = (3.0 * (f1 - f0) / h - 2.0 * d0 - d1) / h
        c3 = (2.0 * (f0 - f1) / h + d0 + d1) / (h ** 2)
        return f0, f1, d0, d1, c2, c3, 2.0 * c2, 2.0 * c2 + 6.0 * c3 * h, 6.0 * c3

    if kappa == -1:
        pfG = prep_filon(Gn, dGn)
        h1 = eith * (1.0 - E_c + Vn) * Gn
        dh1 = eith * ((1.0 - E_c + Vn) * dGn + dVn * Gn)
        pfH = prep_filon(h1, dh1)
    else:
        pfG = prep_filon(Fn, dFn)
        h1 = eith * (1.0 + E_c - Vn) * Fn
        dh1 = eith * ((1.0 + E_c - Vn) * dFn - dVn * Fn)
        pfH = prep_filon(h1, dh1)

    def eval_sin(pf, p_arr):
        f0, f1, d0, d1, c2, c3, H2_0, H2_1, H3 = pf
        out = np.zeros(len(p_arr), dtype=complex)
        for idx, p in enumerate(p_arr):
            small = abs(p) * h < 0.3
            vp, vm = 0.0j, 0.0j
            if np.any(~small):
                e0 = np.exp(1j * p * r_n[:-1][~small])
                e1 = np.exp(1j * p * r_n[1:][~small])
                for sgn in (+1, -1):
                    ip = 1j * sgn * p
                    i1 = 1.0 / ip
                    i2, i3, i4 = i1 / ip, i1 / (ip ** 2), i1 / (ip ** 3)
                    b1 = f1[~small] * i1 - d1[~small] * i2 + H2_1[~small] * i3 - H3[~small] * i4
                    b0 = f0[~small] * i1 - d0[~small] * i2 + H2_0[~small] * i3 - H3[~small] * i4
                    if sgn == 1:
                        vp += np.sum(e1 * b1 - e0 * b0)
                    else:
                        vm += np.sum(np.conj(e1) * b1 - np.conj(e0) * b0)
            if np.any(small):
                hs = h[small][:, None]
                t = hs * u4[None, :]
                rs = r_n[:-1][small][:, None] + t
                Ht = f0[small][:, None] + d0[small][:, None] * t + c2[small][:, None] * t ** 2 + c3[small][:, None] * t ** 3
                s_term = np.sin(p * rs)
                vp += 1j * np.sum((Ht * s_term * hs) @ w4)
                vm -= 1j * np.sum((Ht * s_term * hs) @ w4)
            out[idx] = (vp - vm) / 2j
        return out

    def eval_gf(p_arr):
        p_arr = np.asarray(p_arr, dtype=float)
        if kappa == -1:
            tg = (eith ** 2) * math.sqrt(2.0 / math.pi) * (eval_sin(pfG, p_arr) / p_arr)
            tf = (eith ** 2) * math.sqrt(2.0 / math.pi) * (eval_sin(pfH, p_arr) / (p_arr ** 2))
        else:
            tf = -(eith ** 2) * math.sqrt(2.0 / math.pi) * (eval_sin(pfG, p_arr) / p_arr)
            tg = (eith ** 2) * math.sqrt(2.0 / math.pi) * (eval_sin(pfH, p_arr) / (p_arr ** 2))
        return tg, tf

    def x_integrals(c0, c1):
        c0, c1 = np.broadcast_arrays(c0, c1)
        ratio = c1 / c0
        small = np.abs(ratio) < 1e-3
        J0 = np.empty_like(c0, dtype=complex)
        J1 = np.empty_like(c0, dtype=complex)
        J2 = np.empty_like(c0, dtype=complex)
        XL = np.empty_like(c0, dtype=complex)
        if np.any(~small):
            a, b = c0[~small], c1[~small]
            lg = np.log(a + b) - np.log(a)
            j0 = lg / b
            j1 = (1.0 - a * j0) / b
            j2 = (0.5 - a * j1) / b
            xl = 0.5 * np.log(a + b) - 0.25 + 0.5 * a / b - 0.5 * (a / b) ** 2 * lg
            J0[~small], J1[~small], J2[~small], XL[~small] = j0, j1, j2, xl
        if np.any(small):
            a, r = c0[small], ratio[small]
            J0[small] = (1.0 - r / 2 + r ** 2 / 3 - r ** 3 / 4 + r ** 4 / 5 - r ** 5 / 6) / a
            J1[small] = (1 / 2 - r / 3 + r ** 2 / 4 - r ** 3 / 5 + r ** 4 / 6 - r ** 5 / 7) / a
            J2[small] = (1 / 3 - r / 4 + r ** 2 / 5 - r ** 3 / 6 + r ** 4 / 7 - r ** 5 / 8) / a
            XL[small] = 0.5 * np.log(a) + r / 3 - r ** 2 / 8 + r ** 3 / 15 - r ** 4 / 24 + r ** 5 / 35
        return J0, J1, J2, XL

    p_edges = np.concatenate([[0.0], np.geomspace(0.02, 1.0, 6), np.geomspace(1.0, 15.0, 8)[1:],
                              np.geomspace(15.0, 200.0, 8)[1:], [p_max]])
    px, pw = np.polynomial.legendre.leggauss(n_p_seg)
    p_g = np.concatenate([0.5 * (b - a) * px + 0.5 * (a + b) for a, b in zip(p_edges[:-1], p_edges[1:])])
    wp_g = np.concatenate([0.5 * (b - a) * pw for a, b in zip(p_edges[:-1], p_edges[1:])])
    tg_p, tf_p = eval_gf(p_g)

    sx, sw = np.polynomial.legendre.leggauss(n_s)
    s_g = 0.5 * (sx + 1.0)
    ws_g = 0.5 * sw
    t_g = 1.0 - s_g ** 3
    wt_g = 3.0 * (s_g ** 2) * ws_g
    ux, uw = np.polynomial.legendre.leggauss(n_u)
    u01, wu01 = 0.5 * (ux + 1.0), 0.5 * uw
    yx, yw = np.polynomial.legendre.leggauss(n_y)
    y_g, wy_g = 0.5 * (yx + 1.0), 0.5 * yw

    p_spl = np.concatenate([[1e-7], np.geomspace(1e-6, 1.0, 160), np.geomspace(1.0, 50.0, 160)[1:],
                            np.geomspace(50.0, p_max * 1.2, 120)[1:]])
    tg_spl, tf_spl = eval_gf(p_spl)
    cs_g_re = CubicSpline(np.log(p_spl), tg_spl.real)
    cs_g_im = CubicSpline(np.log(p_spl), tg_spl.imag)
    cs_f_re = CubicSpline(np.log(p_spl), tf_spl.real)
    cs_f_im = CubicSpline(np.log(p_spl), tf_spl.imag)

    dE1 = 0.0j
    aZ = ALPHA * Z
    R2_6 = (R_nuc ** 2) / 6.0
    for i in range(len(p_g)):
        p, wp, ga, fa = p_g[i], wp_g[i], tg_p[i], tf_p[i]
        pc = p * emith
        p2_4 = E_c ** 2 - pc ** 2
        rho = 1.0 - p2_4
        pp = p * t_g
        lpp = np.log(pp)
        gp = cs_g_re(lpp) + 1j * cs_g_im(lpp)
        fp = cs_f_re(lpp) + 1j * cs_f_im(lpp)
        ppc = pp * emith
        pp2_4 = E_c ** 2 - ppc ** 2
        rhop = 1.0 - pp2_4

        u_min = 2.0 * np.log(p - pp)[:, None]
        u_max = 2.0 * np.log(p + pp)[:, None]
        du = u_max - u_min
        q2 = np.exp(u_min + du * u01[None, :])
        q2c = q2 * (emith ** 2)
        xi = (p ** 2 + pp[:, None] ** 2 - q2) / (2.0 * p * pp[:, None])
        form = np.exp(-q2c * R2_6)
        w_base = (p ** 2) * pp[:, None] * wp * wt_g[:, None] * du * wu01[None, :] * form

        pdotpp = E_c ** 2 - pc * ppc[:, None] * xi
        y = y_g[None, None, :]
        om_y = 1.0 - y
        c0 = y * rho + om_y * rhop[:, None, None]
        c1 = y * p2_4 + om_y * pp2_4[:, None, None] + y * om_y * q2c[:, :, None]
        J0, J1, J2, XL = x_integrals(c0, c1)
        a0 = -2.0 * pdotpp[:, :, None]
        a1 = y * p2_4 + om_y * pp2_4[:, None, None] + 2.0 * pdotpp[:, :, None]
        a2 = -c1
        IA = (a0 + 1.0) * J0 + a1 * J1 + a2 * J2 - 0.75 - XL
        IB = 2.0 * J0 - 2.0 * (1.0 + y) * J1 + 2.0 * y * J2
        IC = 2.0 * J0 - 2.0 * (2.0 - y) * J1 + 2.0 * om_y * J2
        ID = -J0 + J1
        IH = -4.0 * J0 + 4.0 * J1
        wy = wy_g[None, None, :]
        IA_y = np.sum(wy * IA, axis=2)
        IB_y = np.sum(wy * IB, axis=2)
        IC_y = np.sum(wy * IC, axis=2)
        ID_y = np.sum(wy * ID, axis=2)
        IH_y = np.sum(wy * IH, axis=2)

        eg_pf = E_c * ga + pc * fa
        egp_pfp = E_c * gp[:, None] + ppc[:, None] * fp[:, None]
        ef_pg = E_c * fa + pc * ga
        efp_pgp = E_c * fp[:, None] + ppc[:, None] * gp[:, None]
        F1 = ((IA_y + E_c * IH_y) * ga * gp[:, None] + E_c * IB_y * eg_pf * gp[:, None]
              + E_c * IC_y * ga * egp_pfp + ID_y * eg_pf * egp_pfp)
        F2 = ((IA_y - E_c * IH_y) * fa * fp[:, None] + E_c * IB_y * ef_pg * fp[:, None]
              + E_c * IC_y * fa * efp_pgp + ID_y * ef_pg * efp_pgp)
        P_p = 1.0 if kappa == -1 else xi
        P_m = xi if kappa == -1 else 1.0
        dE1 += np.sum(w_base * (F1 * P_p + F2 * P_m))
    dE1 *= -(ALPHA / (2.0 * math.pi)) * (aZ / math.pi) * (emith ** 4)
    return dE1


def verify_pole_theorem_matrix(Z, kappa, E_target, R_nuc, M=36, theta=0.35):
    """Complex-symmetric basis proof of Delta E_SE = Delta E_SE^(vac) + Delta E_pole^(n=a) (Im/Re = 1*s vs 2*s)."""
    eith = np.exp(1j * theta)
    scales = np.geomspace(R_nuc * 0.25, 10.0, M)
    edges = np.concatenate([[0.0], np.geomspace(1e-5, 0.25, 16), np.geomspace(0.25, 5.0, 16)[1:],
                            np.geomspace(5.0, 400.0, 22)[1:]])
    gx, gw = np.polynomial.legendre.leggauss(16)
    r = np.concatenate([0.5 * (b - a) * gx + 0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])])
    w = np.concatenate([0.5 * (b - a) * gw for a, b in zip(edges[:-1], edges[1:])])
    a_k = 1.0 / scales
    ar = np.outer(a_k, r)
    ex = np.exp(-ar)
    b1 = r[None, :] * (1.0 + ar) * ex
    db1_m = -(a_k[:, None] ** 2) * (r[None, :] ** 2) * ex
    b2 = (r[None, :] ** 2) * ex
    db2_p = (3.0 * r[None, :] - a_k[:, None] * r[None, :] ** 2) * ex
    n1 = np.sqrt(np.sum(w[None, :] * b1 ** 2, axis=1))
    n2 = np.sqrt(np.sum(w[None, :] * b2 ** 2, axis=1))
    b1 /= n1[:, None]
    db1_m /= n1[:, None]
    b2 /= n2[:, None]
    db2_p /= n2[:, None]
    if kappa == -1:
        BG, BF, DBG, DBF = b1, b2, db1_m, -db2_p
    else:
        BG, BF, DBG, DBF = b2, b1, db2_p, -db1_m
    z = r * eith
    ag = math.sqrt(1.5) / R_nuc
    az = ag * z
    V = -ALPHA * Z / z
    m_in = np.abs(az) <= 12.0
    V[m_in] = -ALPHA * Z / z[m_in] * erf(az[m_in])
    S0 = np.zeros((2 * M, 2 * M))
    H = np.zeros((2 * M, 2 * M), dtype=complex)
    S0[:M, :M] = (BG * w[None, :]) @ BG.T
    S0[M:, M:] = (BF * w[None, :]) @ BF.T
    H[:M, :M] = (BG * (w * (1.0 + V))[None, :]) @ BG.T
    H[M:, M:] = (BF * (w * (-1.0 + V))[None, :]) @ BF.T
    H_off = 0.5 * ((1.0 / eith) * ((BG * w[None, :]) @ DBF.T) + ((1.0 / eith) * ((BF * w[None, :]) @ DBG.T)).T)
    H[:M, M:] = H_off
    H[M:, :M] = H_off.T
    evals_s, U_s = np.linalg.eigh(S0)
    keep = evals_s > 1e-11 * evals_s.max()
    X = U_s[:, keep] / np.sqrt(evals_s[keep])[None, :]
    H_orth = X.T @ H @ X
    evals, V_e = eig(H_orth)
    for k in range(len(evals)):
        v = V_e[:, k]
        V_e[:, k] = v / np.sqrt(np.dot(v, v))
    ia = np.argmin(np.abs(evals - E_target))
    Ea = evals[ia]
    W_diag = np.exp(-((z / 0.10) ** 2))
    W_full = np.zeros((2 * M, 2 * M), dtype=complex)
    W_full[:M, :M] = (BG * (w * W_diag)[None, :]) @ BG.T
    W_full[M:, M:] = (BF * (w * W_diag)[None, :]) @ BF.T
    W_orth = X.T @ W_full @ X
    va = V_e[:, ia]
    W_aa = va @ (W_orth @ va)
    s_mat = float(W_aa.imag / W_aa.real)
    c_n = (va @ (W_orth @ V_e)) ** 2
    sgn_vac = np.where(evals.real > -1.0, +1.0, -1.0)
    sgn_zay = sgn_vac.copy()
    sgn_zay[ia] = +1.0
    mu = 1.5
    dE_vac = np.sum(c_n * (-1.0 / (2.0 * mu * (Ea - evals - sgn_vac * mu))))
    dE_zay = np.sum(c_n * (-1.0 / (2.0 * mu * (Ea - evals - sgn_zay * mu))))
    dE_diff = dE_zay - dE_vac
    pred = s_mat * dE_vac.real + dE_diff.imag
    return {
        "Z": Z, "kappa": kappa, "theta": theta, "n_basis": int(len(evals)),
        "H_sym_err": float(np.max(np.abs(H_orth - H_orth.T))),
        "biorth_err": float(np.max(np.abs(V_e.T @ V_e - np.eye(len(evals))))),
        "Ea_Re": float(Ea.real), "Ea_Im": float(Ea.imag), "s_mat": s_mat,
        "dE_vac_Re": float(dE_vac.real), "dE_vac_Im": float(dE_vac.imag),
        "dE_vac_ImRe_over_s": float((dE_vac.imag / dE_vac.real) / s_mat),
        "dE_diff_Re": float(dE_diff.real), "dE_diff_Im": float(dE_diff.imag),
        "dE_diff_ImRe_over_s": float((dE_diff.imag / dE_diff.real) / s_mat),
        "dE_zay_Re": float(dE_zay.real), "dE_zay_Im": float(dE_zay.imag),
        "dE_zay_ImRe_over_s": float((dE_zay.imag / dE_zay.real) / s_mat),
        "pred_over_Im_zay": float(pred / dE_zay.imag),
    }


def verify_wk_pole_matrix(Z, E_target, R_nuc, M=36):
    """UV-finite complex-scaled Dirac matrix verification of the Wichmann-Kroll 1s pole identity:
    Delta E_WK^(neut) = Delta E_WK^(ch) - 2*alpha*I_C (Wick-rotated Tr[W (G - G^(0) - G^(1))])."""
    scales = np.geomspace(R_nuc * 0.25, 10.0, M)
    edges = np.concatenate([[0.0], np.geomspace(1e-5, 0.25, 16), np.geomspace(0.25, 5.0, 16)[1:],
                            np.geomspace(5.0, 400.0, 22)[1:]])
    gx, gw = np.polynomial.legendre.leggauss(16)
    r = np.concatenate([0.5 * (b - a) * gx + 0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])])
    w = np.concatenate([0.5 * (b - a) * gw for a, b in zip(edges[:-1], edges[1:])])
    a_k = 1.0 / scales
    ar = np.outer(a_k, r)
    ex = np.exp(-ar)
    b1 = r[None, :] * (1.0 + ar) * ex
    db1_m = -(a_k[:, None] ** 2) * (r[None, :] ** 2) * ex
    b2 = (r[None, :] ** 2) * ex
    db2_p = (3.0 * r[None, :] - a_k[:, None] * r[None, :] ** 2) * ex
    n1 = np.sqrt(np.sum(w[None, :] * b1 ** 2, axis=1))
    n2 = np.sqrt(np.sum(w[None, :] * b2 ** 2, axis=1))
    b1 /= n1[:, None]
    db1_m /= n1[:, None]
    b2 /= n2[:, None]
    db2_p /= n2[:, None]
    BG, BF, DBG, DBF = b1, b2, db1_m, -db2_p
    ag = math.sqrt(1.5) / R_nuc
    S0 = np.zeros((2 * M, 2 * M))
    S0[:M, :M] = (BG * w[None, :]) @ BG.T
    S0[M:, M:] = (BF * w[None, :]) @ BF.T
    evals_s, U_s = np.linalg.eigh(S0)
    keep = evals_s > 1e-11 * evals_s.max()
    X = U_s[:, keep] / np.sqrt(evals_s[keep])[None, :]
    tx, tw = np.polynomial.legendre.leggauss(120)
    t_a = 0.5 * math.pi * tx
    y_a = np.tan(t_a)
    dy_a = 0.5 * math.pi * tw / (np.cos(t_a) ** 2)

    rows = []
    for th_test in [0.0, 0.25, 0.35]:
        et = np.exp(1j * th_test)
        zt = r * et
        azt = ag * zt
        Vt = -ALPHA * Z / zt
        mi = np.abs(azt) <= 12.0
        Vt[mi] = -ALPHA * Z / zt[mi] * erf(azt[mi])
        Ht = np.zeros((2 * M, 2 * M), dtype=complex)
        Ht[:M, :M] = (BG * (w * (1.0 + Vt))[None, :]) @ BG.T
        Ht[M:, M:] = (BF * (w * (-1.0 + Vt))[None, :]) @ BF.T
        Ho_off = 0.5 * ((1.0 / et) * ((BG * w[None, :]) @ DBF.T) + ((1.0 / et) * ((BF * w[None, :]) @ DBG.T)).T)
        Ht[:M, M:] = Ho_off
        Ht[M:, :M] = Ho_off.T
        Ht_o = X.T @ Ht @ X
        H0t = np.zeros((2 * M, 2 * M), dtype=complex)
        H0t[:M, :M] = (BG * w[None, :]) @ BG.T
        H0t[M:, M:] = (BF * (-w)[None, :]) @ BF.T
        H0t[:M, M:] = Ho_off
        H0t[M:, :M] = Ho_off.T
        H0t_o = X.T @ H0t @ X
        Vt_o = Ht_o - H0t_o
        Wt = np.zeros((2 * M, 2 * M), dtype=complex)
        Wdt = np.exp(-((zt / 0.10) ** 2))
        Wt[:M, :M] = (BG * (w * Wdt)[None, :]) @ BG.T
        Wt[M:, M:] = (BF * (w * Wdt)[None, :]) @ BF.T
        Wt_o = X.T @ Wt @ X
        I_m = np.eye(Ht_o.shape[0], dtype=complex)
        tr_wk = 0.0j
        for yv, dyv in zip(y_a, dy_a):
            om = -0.99 + 1j * yv
            G = np.linalg.inv(om * I_m - Ht_o)
            G0 = np.linalg.inv(om * I_m - H0t_o)
            tr_wk += dyv * np.trace(Wt_o @ (G - G0 - G0 @ Vt_o @ G0))
        rho_wk_ch = tr_wk / (2.0 * math.pi)
        entry = {"theta": th_test, "rho_WK_ch_Re": float(rho_wk_ch.real), "rho_WK_ch_Im": float(rho_wk_ch.imag)}
        if th_test > 0.0:
            ev, Ve = eig(Ht_o)
            for k in range(len(ev)):
                Ve[:, k] /= np.sqrt(np.dot(Ve[:, k], Ve[:, k]))
            ia = np.argmin(np.abs(ev - E_target))
            va = Ve[:, ia]
            W_aa = va @ (Wt_o @ va)
            s_mat = float(W_aa.imag / W_aa.real)
            rho_wk_neut = rho_wk_ch - W_aa
            vp_ch = 2.0 * W_aa * rho_wk_ch
            vp_neut = 2.0 * W_aa * rho_wk_neut
            entry.update({
                "s_mat": s_mat, "W_aa_Re": float(W_aa.real),
                "rho_WK_neut_Re": float(rho_wk_neut.real), "rho_WK_neut_Im": float(rho_wk_neut.imag),
                "VP_ch_ImRe_over_s": float((vp_ch.imag / vp_ch.real) / s_mat),
                "VP_neut_ImRe_over_s": float((vp_neut.imag / vp_neut.real) / s_mat),
                "VP_neut_pred_over_s": float(1.0 - W_aa.real / rho_wk_neut.real),
            })
        rows.append(entry)
    return rows


def verify_manybody_2spin(d_rad=-0.004, U_ee=+0.047):
    """Exact 2-spin Fock-space complex-scaled diagonalization proving:
      - Im E_pole^(ch) = Im[E(1s^2) - E(1s^1)] = +Gamma(1s^1)/2 (pure physical H-like width),
      - Im E_pole^(neut) = Im[E(1s^1) - E(0_neut)] = Gamma_bare^(1-spin) - Gamma(1s^1)/2,
      - Matched detuning gives Gamma_bare^(1-spin)/Gamma_D(Delta_bare) = 1 and Gamma(1s^1)/Gamma_D(Delta_Hlike) = 1
        with zero leftover s*U or s*Re(Delta E_pole) term."""
    theta = 0.25
    eps0 = -1.35
    x1, w1 = np.polynomial.legendre.leggauss(22)
    x2, w2 = np.polynomial.legendre.leggauss(14)
    er = np.concatenate([0.5 * (x1 + 1.0) * 1.5, 1.5 + 0.5 * (x2 + 1.0) * 10.5])
    der = np.concatenate([0.5 * w1 * 1.5, 0.5 * w2 * 10.5])
    ec = er * np.exp(-2j * theta)
    dec = der * np.exp(-2j * theta)
    Ec = -1.0 - ec
    Vk = np.sqrt(dec * (0.04 * (ec ** 3) * np.exp(-1.5 * ec)) / (2.0 * math.pi))
    M = len(er) + 1
    h0 = np.zeros((M, M), dtype=complex)
    h0[0, 0] = eps0
    h0[np.arange(1, M), np.arange(1, M)] = Ec
    h0[0, 1:] = Vk
    h0[1:, 0] = Vk
    ev, Uv = eig(h0)
    for j in range(M):
        Uv[:, j] /= np.sqrt(np.dot(Uv[:, j], Uv[:, j]))
    ia = np.argmin(np.abs(ev - eps0))
    Ea = ev[ia]
    va = Uv[:, ia]
    s = float((va[0] ** 2).imag / (va[0] ** 2).real)
    I_M = np.eye(M, dtype=complex)
    P0 = np.zeros((M, M), dtype=complex)
    P0[0, 0] = 1.0

    def solve_lam(lam):
        dr, uu = lam * d_rad, lam * U_ee
        H_1h = -h0 - (dr + uu) * P0
        ev1 = eig(H_1h)[0]
        E_1h = ev1[np.argmin(np.abs(ev1 - (-Ea)))]
        H_2h = (np.kron(-h0, I_M) + np.kron(I_M, -h0)
                - (dr + uu) * (np.kron(P0, I_M) + np.kron(I_M, P0))
                + uu * np.kron(P0, P0))
        ev2 = eig(H_2h)[0]
        E_2h = ev2[np.argmin(np.abs(ev2 - (-2.0 * Ea)))]
        return E_1h, E_2h

    lam_d = 1e-4
    E1_d, E2_d = solve_lam(lam_d)
    dg_bare = ((-E2_d.imag / 2.0) - Ea.imag) / lam_d
    dg_1s1 = (-E1_d.imag - Ea.imag) / lam_d
    dp_ch = (-E1_d - Ea) / lam_d
    dp_neut = ((E1_d - E2_d) - Ea) / lam_d

    E1_f, E2_f = solve_lam(1.0)
    G_bare_1spin_half = -E2_f.imag / 2.0
    G_1s1_half = -E1_f.imag
    E_pole_ch = -E1_f
    E_pole_neut = E1_f - E2_f
    h0_mb = h0.copy()
    h0_mb[0, 0] = eps0 + d_rad
    ev_mb = eig(h0_mb)[0]
    Ea_mb = ev_mb[np.argmin(np.abs(ev_mb - (Ea + d_rad)))]
    h0_mh = h0.copy()
    h0_mh[0, 0] = eps0 + d_rad + U_ee
    ev_mh = eig(h0_mh)[0]
    Ea_mh = ev_mh[np.argmin(np.abs(ev_mh - (Ea + d_rad + U_ee)))]
    return {
        "d_rad": d_rad, "U_ee": U_ee, "Ea_Re": float(Ea.real), "Ea_Im": float(Ea.imag), "s": s,
        "O1_dG_bare_1spin_half": float(dg_bare), "O1_s_drad": float(s * d_rad),
        "O1_dG_1s1_half": float(dg_1s1), "O1_s_drad_plus_U": float(s * (d_rad + U_ee)),
        "O1_dPole_neut_Re": float(dp_neut.real), "O1_dPole_neut_Im": float(dp_neut.imag),
        "O1_s_drad_minus_U": float(s * (d_rad - U_ee)),
        "O1_identity_diff": float(abs(dp_neut.imag - (2.0 * dg_bare - dg_1s1))),
        "finite_bare_rel_shift": float(G_bare_1spin_half / Ea.imag - 1.0),
        "finite_1s1_rel_shift": float(G_1s1_half / Ea.imag - 1.0),
        "finite_pole_neut_rel_shift": float(E_pole_neut.imag / Ea.imag - 1.0),
        "matched_bare_ratio": float(G_bare_1spin_half / Ea_mb.imag),
        "matched_1s1_ratio": float(G_1s1_half / Ea_mh.imag),
        "matched_pole_neut_ratio": float(E_pole_neut.imag / Ea_mb.imag),
    }


def verify_v1s_screening(zcA, RfA, r_c, V1s_arr):
    """Exact inward-outward Whittaker matching for real 1s Hartree screening potential V_1s(r) -> +alpha/r."""
    cs_V1s = CubicSpline(np.log(r_c), V1s_arr)
    V1s_0 = float(V1s_arr[0])
    r_lo_c = float(r_c[0])

    def V1s_eval(r):
        if r <= r_lo_c:
            return V1s_0
        if r >= 9.0:
            return ALPHA / r
        return float(cs_V1s(math.log(r)))

    def wronskian_scr(E_c, Z, R_nuc, eps_scr=0.0, r_match=0.25, r_far=7.5):
        r0 = 1e-6 * R_nuc
        aZ = ALPHA * Z
        aZ_eff = ALPHA * (Z - eps_scr)
        V0 = -aZ * math.sqrt(6.0 / math.pi) / R_nuc + eps_scr * V1s_0
        y0 = [r0, (1.0 - E_c + V0) / 3.0 * r0 ** 2]

        def rhs(r, y):
            G, F = y
            V = V_gauss(r, Z, R_nuc) + eps_scr * V1s_eval(r)
            return [(1.0 / r) * G + (1.0 + E_c - V) * F, -(1.0 / r) * F + (1.0 - E_c + V) * G]

        s_in = solve_ivp(rhs, (r0, r_match), y0, method="DOP853", rtol=1e-13, atol=1e-15)
        Gi, Fi = s_in.y[0, -1], s_in.y[1, -1]
        Em = mp.mpc(E_c.real, E_c.imag)
        km = mp.sqrt(Em ** 2 - 1)
        if km.real < 0:
            km = -km
        pm = -1j * km
        nu = mp.mpf(aZ_eff) * Em / pm
        gam = mp.sqrt(1 - mp.mpf(aZ_eff) ** 2)
        xx = 2 * pm * mp.mpf(r_far)
        wm = mp.whitw(nu - mp.mpf("0.5"), gam, xx)
        wp = mp.whitw(nu + mp.mpf("0.5"), gam, xx)
        Gf = complex((-1 + nu / Em) * wm + wp)
        Ff = complex((pm / (1 + Em)) * ((-1 + nu / Em) * wm - wp))
        sc = max(abs(Gf), abs(Ff))
        s_out = solve_ivp(rhs, (r_far, r_match), [Gf / sc, Ff / sc], method="DOP853", rtol=1e-13, atol=1e-15)
        Go, Fo = s_out.y[0, -1], s_out.y[1, -1]
        W = Gi * Fo - Fi * Go
        return W / (abs(Gi) * abs(Fo) + abs(Fi) * abs(Go))

    def find_res_scr(Z, R_nuc, Eg, eps_scr=0.0):
        wf = lambda ec: wronskian_scr(ec, Z, R_nuc, eps_scr=eps_scr)
        E0 = Eg
        f0 = wf(E0)
        E1 = Eg + 1e-6 + 1e-7j * max(1.0, 1e-5 / max(abs(Eg.imag), 1e-18))
        f1 = wf(E1)
        for _ in range(40):
            if abs(f1) < 1e-13 or abs(f1 - f0) < 1e-30:
                break
            E2 = E1 - f1 * (E1 - E0) / (f1 - f0)
            E0, f0, E1, f1 = E1, f1, E2, wf(E2)
        return E1

    rows = []
    for Z in [171.0, 171.5, 172.0, 173.0, 175.0, 180.0]:
        R = RfA(Z)
        dZ = Z - zcA
        Dg = 0.062 * dZ
        pg = math.sqrt(2 * Dg + Dg ** 2)
        eg = ALPHA * Z * (1 + Dg) / pg
        E0 = find_res(Z, -1, R, -1.0 - Dg + 0.5j * 50.5 * math.exp(-2 * math.pi * eg))
        Ep = find_res(Z, -1, R, E0, extra_eps=+1e-4, extra_r0=R)
        Em = find_res(Z, -1, R, E0, extra_eps=-1e-4, extra_r0=R)
        s_R = float(((Ep - Em) / 2e-4).imag / ((Ep - Em) / 2e-4).real)
        es = 1e-3
        Esp = find_res_scr(Z, R, E0, eps_scr=+es)
        Esm = find_res_scr(Z, R, E0, eps_scr=-es)
        dE_V1s = (Esp - Esm) / (2 * es)
        D = -1.0 - E0.real
        p = math.sqrt(D * (D + 2.0))
        v = p / (1.0 + D)
        sigma = 2.0 * math.pi * ALPHA / v
        rem = float((dE_V1s.imag - s_R * dE_V1s.real) / E0.imag)
        rows.append({
            "Z": Z, "Delta": D, "Im_E_D": E0.imag, "s_R": s_R, "sigma": sigma,
            "V1s_Re": float(dE_V1s.real), "V1s_Im": float(dE_V1s.imag),
            "rem_over_ImED": rem, "c_scr": rem - sigma,
        })
    return rows


def main():
    t0 = time.time()
    out = {"alpha": ALPHA, "lambda_C_fm": LAMBDA_C_FM, "m_e_keV": M_E_KEV}

    # 1. Models A, B, C critical charges, beta_1, C_0, Popov Gamma_0, and extrapolated Gamma_0
    print("=== 1. Gaussian nucleus critical charges and Popov prefactor ===")
    models_out = {}
    for nm, Rf in MODELS.items():
        zc1 = find_Z_cr(-1, Rf, 165.0, 175.0)
        zc2 = find_Z_cr(+1, Rf, 178.0, 190.0)
        C0, r_c, G1c, F1c = get_crit_1s(zc1, Rf(zc1), r_end=6.0, n_pts=4000)
        G0_popov = (math.pi / (2.0 * ALPHA * zc1)) * C0 ** 2
        pts = []
        for dZ in [0.6, 0.8, 1.0, 1.5]:
            Z = zc1 + dZ
            Dg = 0.062 * dZ
            pg = math.sqrt(2 * Dg + Dg ** 2)
            eg = ALPHA * Z * (1 + Dg) / pg
            E = find_res(Z, -1, Rf(Z), -1.0 - Dg + 1j * G0_popov * math.exp(-2 * math.pi * eg))
            D = -1.0 - E.real
            Gam = 2.0 * E.imag
            p = math.sqrt(2 * D + D ** 2)
            tpe = 2 * math.pi * ALPHA * Z * (1 + D) / p
            pts.append({"dZ": dZ, "Delta": D, "Gamma_D": Gam, "two_pi_eta": tpe, "prefactor": Gam * math.exp(tpe)})
        beta1 = float(np.polyfit([x["dZ"] for x in pts], [x["Delta"] / x["dZ"] for x in pts], 1)[1])
        G0_fit = float(np.polyfit([x["Delta"] for x in pts], [x["prefactor"] for x in pts], 2)[2])
        models_out[nm] = {
            "R_rms_at_Zcr_fm": Rf(zc1) * LAMBDA_C_FM,
            "Z_cr_1s": zc1, "aZ_cr_1s": ALPHA * zc1, "Z_cr_2p1": zc2,
            "beta_1_mc2": beta1, "C_0": C0, "Gamma_0_popov": G0_popov,
            "Gamma_0_fit": G0_fit, "popov_over_fit": G0_popov / G0_fit,
            "threshold_points": pts,
        }
        print(f"  {nm}: R(Zcr)={Rf(zc1)*LAMBDA_C_FM:.4f} fm, Zcr(1s)={zc1:.6f}, Zcr(2p1/2)={zc2:.6f}, "
              f"beta1={beta1:.6f}, C0={C0:.5f}, G0_popov={G0_popov:.4f}, G0_fit={G0_fit:.4f}, ratio={G0_popov/G0_fit:.5f}")
    out["models"] = models_out

    # Extra Popov checks at R = 1.5, 3.0 fm
    popov_extra = []
    for R_fm, zlo, zhi in [(1.5, 152.0, 160.0), (3.0, 158.0, 165.0)]:
        Rf = lambda Z, rf=R_fm: rf / LAMBDA_C_FM
        zc = find_Z_cr(-1, Rf, zlo, zhi)
        C0, _, _, _ = get_crit_1s(zc, Rf(zc), r_end=6.0, n_pts=4000)
        G0_p = (math.pi / (2.0 * ALPHA * zc)) * C0 ** 2
        pts = []
        for dZ in [0.5, 0.8, 1.2]:
            Z = zc + dZ
            Dg = 0.08 * dZ
            pg = math.sqrt(2 * Dg + Dg ** 2)
            eg = ALPHA * Z * (1 + Dg) / pg
            E = find_res(Z, -1, Rf(Z), -1.0 - Dg + 1j * G0_p * math.exp(-2 * math.pi * eg))
            D = -1.0 - E.real
            Gam = 2.0 * E.imag
            p = math.sqrt(2 * D + D ** 2)
            pts.append((D, Gam * math.exp(2 * math.pi * ALPHA * Z * (1 + D) / p)))
        G0_f = float(np.polyfit([x[0] for x in pts], [x[1] for x in pts], 2)[2])
        popov_extra.append({"R_rms_fm": R_fm, "Z_cr": zc, "nu_0": math.sqrt((ALPHA * zc) ** 2 - 1),
                            "C_0": C0, "Gamma_0_popov": G0_p, "Gamma_0_fit": G0_f, "ratio": G0_p / G0_f})
        print(f"  extra R={R_fm:.1f} fm: Zcr={zc:.4f}, nu0={math.sqrt((ALPHA*zc)**2-1):.4f}, ratio={G0_p/G0_f:.5f}")
    out["popov_extra_radii"] = popov_extra

    # 2. Convergence tables (Dirac resonance at Z=172, Model A; and C_0 vs r_end)
    print("\n=== 2. Convergence tables ===")
    RfA = MODELS["A_zaytsev"]
    conv_z172 = []
    for rm, r0f, rt in [(0.15, 1e-5, 1e-11), (0.20, 1e-6, 1e-13), (0.35, 1e-6, 1e-13), (0.50, 1e-7, 5e-14)]:
        E = find_res(172.0, -1, RfA(172.0), -1.16722 + 8e-6j, r_match=rm, r0_fac=r0f, rtol=rt)
        conv_z172.append({"r_match": rm, "r0_fac": r0f, "rtol": rt, "E_R": E.real, "Im_E_D": E.imag})
        print(f"  Z=172: r_match={rm:.2f}, r0_fac={r0f:.0e}, rtol={rt:.0e}: E_R={E.real:.10f}, ImE={E.imag:.10e}")
    zcA = models_out["A_zaytsev"]["Z_cr_1s"]
    conv_C0 = []
    for r_end, n_pts in [(3.0, 2000), (4.5, 3000), (6.0, 4000), (8.0, 6000)]:
        C0_v, r_v, G_v, _ = get_crit_1s(zcA, RfA(zcA), r_end=r_end, n_pts=n_pts)
        conv_C0.append({"r_end": r_end, "n_pts": n_pts, "C_0": C0_v,
                        "Gamma_0_popov": (math.pi / (2.0 * ALPHA * zcA)) * C0_v ** 2,
                        "G_tail": float(abs(G_v[-1]))})
        print(f"  C_0: r_end={r_end:.1f}, n_pts={n_pts}: C_0={C0_v:.8f}, G0={(math.pi/(2*ALPHA*zcA))*C0_v**2:.6f}, |G(r_end)|={abs(G_v[-1]):.2e}")
    # Also exact Hellmann-Feynman check of beta_1 for fixed R_rms = 7.0 fm (Model C)
    zcC = models_out["C_fixed7"]["Z_cr_1s"]
    _, r_cC, G_cC, F_cC = get_crit_1s(zcC, MODELS["C_fixed7"](zcC), r_end=6.0, n_pts=4000)
    beta1_hf_C = float(-np.trapezoid((V_gauss(r_cC, zcC, MODELS["C_fixed7"](zcC)) / zcC) * (G_cC ** 2 + F_cC ** 2), r_cC))
    print(f"  Model C beta_1: polyfit={models_out['C_fixed7']['beta_1_mc2']:.6f}, HF=<V/Z>={beta1_hf_C:.6f}")
    out["convergence"] = {"dirac_Z172": conv_z172, "C0_ModelA": conv_C0, "ModelC_beta1_HF": beta1_hf_C}

    # 3. Calibration: Z=160 2p1/2 -> 1s1/2 vs Zaytsev Fig. 3 (raw -7.14e-5; offset-corrected -7.25e-5)
    print("\n=== 3. Calibration: Z=160 2p1/2 -> 1s1/2 ===")
    r_160 = np.geomspace(1e-5, 20.0, 4000)
    E1s_160, G1s_160, F1s_160 = get_core_or_bound(160.0, -1, -0.493, RfA(160.0), r_160, bound=True)
    E2p_160, G2p_160, F2p_160 = get_core_or_bound(160.0, +1, +0.323, RfA(160.0), r_160, bound=True)
    A_160 = exact_rate_into_1s_mf(r_160, G1s_160, F1s_160, -1, G2p_160, F2p_160, +1, E2p_160 - E1s_160)
    out["calibration_Z160"] = {"E_1s": E1s_160, "E_2p1": E2p_160, "omega": E2p_160 - E1s_160,
                               "half_rate_mc2": A_160 / 2.0,
                               "zaytsev_fig3_im_se_raw": -7.138486e-5,
                               "zaytsev_fig3_im_se": ZAY_IM_SE_2P_RAD[160]}
    print(f"  E1s={E1s_160:.5f}, E2p={E2p_160:.5f}, A/2={A_160/2:.5e} (Zaytsev Fig. 3: raw -7.14e-5, corr {ZAY_IM_SE_2P_RAD[160]:.2e})")

    # 4. Exact closed-form F_C^inf(u) = exp(-pi u) |u K'_{iu}(u)|^2, Airy tail, c_brem, and quantum convergence
    print("\n=== 4. Universal quantum Coulomb-escape dipole factor F_C(eta, u) ===")
    sommerfeld_check = []
    for u in [0.02, 0.05, 0.10, 0.25, 0.50, 1.00, 2.00]:
        f_inf = FC_inf(u)
        g_sq = g_full_half_sq(u)
        sommerfeld_check.append({"u": u, "FC_inf": f_inf, "g_full_half_sq": g_sq, "rel_err": abs(g_sq - f_inf) / f_inf})
        print(f"  Sommerfeld id u={u:4.2f}: FC_inf={f_inf:.8e}, |g/2|^2={g_sq:.8e}, rel_err={abs(g_sq-f_inf)/f_inf:.2e}")

    C_Ai = float(mp.pi ** 2 * mp.mpf(2) ** (mp.mpf(4) / 3) * mp.airyai(0, derivative=1) ** 2)
    airy_check = [{"u": u, "FC_inf": FC_inf(u), "coeff_eff": FC_inf(u) / (u ** (2.0 / 3.0) * math.exp(-2 * math.pi * u))}
                  for u in [1.0, 2.0, 4.0, 8.0, 15.0]]
    val_diff = float(mp.quad(lambda u: (FC_inf(u) - float(mp.exp(-u))) / u if u > 0 else (1.0 - math.pi),
                             [0.0, 1e-4, 0.01, 0.2, 1.0, 3.0, 10.0, 16.0]))
    c_brem = val_diff - 0.5772156649015329
    q_chk_1e3 = float(mp.quad(lambda u: FC_inf(u) / u, [1e-3, 0.01, 0.1, 0.5, 2.0, 6.0, 12.0]))
    print(f"  C_Ai={C_Ai:.8f}, c_brem={c_brem:.6f}, check(u_min=1e-3): {q_chk_1e3:.6f} vs {math.log(1000)+c_brem:.6f}")

    # Convergence table of F_C(eta_i, u) as eta_i -> inf and in (rho_c, theta, rtol) at (eta=32, u=0.5)
    fc_eta_table = []
    for u in [0.05, 0.10, 0.25, 0.50, 1.00]:
        f_inf = FC_inf(u)
        row = {"u": u, "FC_inf": f_inf, "values": {}}
        for ei in [4.0, 8.0, 16.0, 24.0, 32.0]:
            if 2 * u / ei >= 0.85:
                continue
            f_sc, f_tu, val = F_C_quantum_components(ei, u, rho_c=4.5, theta=0.55, rtol=1e-10)
            row["values"][str(int(ei))] = {
                "FC": val, "FC_scat": f_sc, "FC_tun": f_tu,
                "ratio_to_inf": val / f_inf, "scat_ratio": f_sc / f_inf, "tun_ratio": f_tu / f_inf,
            }
        fc_eta_table.append(row)
        s_str = " ".join(f"eta={k}:{v['FC']:.5e}({v['ratio_to_inf']:.3f})" for k, v in row["values"].items())
        print(f"  u={u:4.2f} inf={f_inf:.5e}: {s_str}")

    fc_conv = []
    f_inf_05 = FC_inf(0.5)
    for rc, th, rt in [(3.0, 0.35, 1e-10), (4.5, 0.55, 1e-10), (6.0, 0.40, 1e-11), (6.0, 0.30, 1e-12)]:
        f_sc, f_tu, val = F_C_quantum_components(32.0, 0.5, rho_c=rc, theta=th, rtol=rt)
        fc_conv.append({"rho_c": rc, "theta": th, "rtol": rt, "FC": val, "FC_scat": f_sc, "FC_tun": f_tu,
                        "ratio_to_inf": val / f_inf_05, "scat_ratio": f_sc / f_inf_05, "tun_ratio": f_tu / f_inf_05})
        print(f"  FC_conv(eta=32,u=0.5) rc={rc}, th={th}, rtol={rt:.0e}: {val:.8e} (tot={val/f_inf_05:.6f}, sc={f_sc/f_inf_05:.6f}, tu={f_tu/f_inf_05:.6f})")

    out["FC_universal"] = {
        "sommerfeld_check": sommerfeld_check, "C_Ai": C_Ai, "airy_check": airy_check,
        "c_brem": c_brem, "direct_check_u1e3": q_chk_1e3, "eta_scaling": fc_eta_table,
        "conv_eta32_u05": fc_conv,
    }

    # 5. Short-distance core (r <= r_cut) E1 strength scaling check (proves Delta^6!)
    print("\n=== 5. Short-distance core E1 (r <= r_cut) ===")
    _, r_c6, G_c6, F_c6 = get_crit_1s(zcA, RfA(zcA), r_end=6.0, n_pts=4000)
    core_table = []
    for r_cut_val in [1.0, 1.5, 2.0]:
        mask = r_c6 <= r_cut_val
        rc_sub, G_sub, F_sub = r_c6[mask], G_c6[mask], F_c6[mask]
        d_eps = []
        for eps in [0.05, 0.10, 0.20, 0.30]:
            d1 = core_e1_dipole_resc(eps, +1, zcA, RfA(zcA), rc_sub, G_sub, F_sub)
            d2 = core_e1_dipole_resc(eps, -2, zcA, RfA(zcA), rc_sub, G_sub, F_sub)
            d_eps.append({"eps": eps, "D_p1": d1, "D_p3": d2, "D_E1": (1.0 / 3.0) * d1 + (2.0 / 3.0) * d2})
        core_table.append({"r_cut": r_cut_val, "entries": d_eps})
        print(f"  r_cut={r_cut_val:.1f}: " + ", ".join(f"eps={e['eps']:.2f}:D_E1={e['D_E1']:.1f}" for e in d_eps))
    G0_A = models_out["A_zaytsev"]["Gamma_0_popov"]
    D_E1_r1 = core_table[0]["entries"][0]["D_E1"]
    c_core_r1 = (4.0 / 3.0) * D_E1_r1 * 6.0 * (2.0 ** 1.5 / (2.0 * math.pi * ALPHA * zcA)) ** 4 / G0_A
    print(f"  Core E1 (r<=1.0): Gamma_core/Gamma_D ~ {c_core_r1:.4f} * alpha * Delta^6")
    out["core_E1"] = {"table": core_table, "c_core_r1": c_core_r1}

    # 6. Exact complex-scaled Uehling VP, reference-state pole decomposition, and Zaytsev reconciliation
    print("\n=== 6. Uehling VP, threshold shift, and exact complex-scaled SE decomposition ===")
    r_chk = np.geomspace(1e-5, 2.0, 1500)
    _, rho_norm = V_uehling_direct(r_chk, 170.0, RfA(170.0))
    sg, sw = np.polynomial.legendre.leggauss(120)
    s = 0.5 * 14.0 * (sg + 1.0)
    ws = 0.5 * 14.0 * sw
    t = np.cosh(s)
    sh = np.sinh(s)
    wt_t = ws * (sh ** 2 / t ** 2) * (1.0 + 0.5 / t ** 2) * (-(2.0 * ALPHA * ALPHA * 175.0) / (3.0 * math.pi))
    vg_1, _ = V_uehling_direct(np.array([1.0]), 175.0, RfA(175.0))
    vp_1 = float(np.sum(np.exp(-2.0 * t) * wt_t))
    print(f"  rho norm={rho_norm:.12f}, V_gauss(1.0)/V_pt(1.0)={vg_1[0]/vp_1:.6f}")

    # Cross-check Z=160 and Z=170 against Malyshev 2022 (and Soff et al. PRL 48, 1465, 1982: F_SE=3.909 at Z=170)
    m_check = {}
    for Z, E_g, is_b in [(160, -0.493, True), (170, -1.0384, False)]:
        rg = np.geomspace(1e-5, 10.0 if is_b else 2.5, 2000)
        E_u, G_u, F_u = get_core_or_bound(float(Z), -1, E_g, RfA(float(Z)), rg, bound=is_b)
        Vu, _ = V_uehling_direct(rg, float(Z), RfA(float(Z)))
        dE_ue = float(np.trapezoid((G_u ** 2 + F_u ** 2) * Vu, rg))
        aZ = ALPHA * Z
        fac = (ALPHA / math.pi) * aZ ** 4
        if Z == 160:
            F_SE, F_WK = 3.4565, 0.3313
        else:
            F_SE, F_WK = MALYSHEV_1S_170["F_SE_tot"], MALYSHEV_1S_170["F_WK"]
        dE_se, dE_wk = fac * F_SE, fac * F_WK
        m_check[str(Z)] = {"Re_Ue": dE_ue, "Malyshev_SE": dE_se, "Malyshev_WK": dE_wk,
                           "sum_SE_Ue_WK": dE_se + dE_ue + dE_wk, "Zaytsev_Re_QED": ZAY_RE_QED_1S[Z],
                           "implied_SE_WK": ZAY_RE_QED_1S[Z] - dE_ue, "Malyshev_SE_WK": dE_se + dE_wk}
        print(f"  Z={Z}: Ue={dE_ue:+.5f}, M_SE={dE_se:+.5f}, M_WK={dE_wk:+.5f}, sum={dE_se+dE_ue+dE_wk:+.5f} (Zay={ZAY_RE_QED_1S[Z]:+.5f})")

    # Smooth log-quadratic extrapolation of Malyshev F_WK (Tables VII & VIII, Z=150..170) to separate Re(SE) from Re(SE+WK)
    Zs_m = np.array([150.0, 155.0, 160.0, 165.0, 170.0])
    c_wk1 = np.polyfit(Zs_m - 170.0, np.log([MALYSHEV_FWK_1S[int(z)] for z in Zs_m]), 2)
    c_wk2 = np.polyfit(Zs_m - 170.0, np.log([MALYSHEV_FWK_2P[int(z)] for z in Zs_m]), 2)
    c_wk1_lin = np.polyfit(Zs_m - 170.0, np.log([MALYSHEV_FWK_1S[int(z)] for z in Zs_m]), 1)

    def est_WK_1s(Z):
        return (ALPHA / math.pi) * (ALPHA * Z) ** 4 * math.exp(float(np.polyval(c_wk1, Z - 170.0)))

    def est_WK_2p(Z):
        return (ALPHA / math.pi) * (ALPHA * Z) ** 4 / 8.0 * math.exp(float(np.polyval(c_wk2, Z - 170.0)))

    # Threshold shift delta E_rad at Z_cr = 169.398 (Model A) and critical U_1s = alpha*(I_C + I_M)
    dE_rad_Zcr = ZAY_RE_QED_1S[165] + (zcA - 165.0) / 5.0 * (ZAY_RE_QED_1S[170] - ZAY_RE_QED_1S[165])
    beta1_A = models_out["A_zaytsev"]["beta_1_mc2"]
    dZ_cr = dE_rad_Zcr / beta1_A
    Vu_cr, _ = V_uehling_direct(r_c6, zcA, RfA(zcA))
    dE_ue_Zcr = float(np.trapezoid((G_c6 ** 2 + F_c6 ** 2) * Vu_cr, r_c6))
    _, r_c10, G_c10, F_c10 = get_crit_1s(zcA, RfA(zcA), r_end=10.0, n_pts=6000)
    aIC_cr, aIM_cr, U1s_cr, V1s_cr_arr = eval_pole_real_grid(r_c10, G_c10, F_c10)
    dE_Hlike_Zcr = dE_rad_Zcr + U1s_cr
    dZ_cr_Hlike = dE_Hlike_Zcr / beta1_A
    Delta_star_fixedZ = (math.pi * ALPHA * zcA * abs(dE_rad_Zcr) / math.sqrt(2.0)) ** (2.0 / 3.0)
    Delta_star_fixedZ_Hlike = (math.pi * ALPHA * zcA * abs(dE_Hlike_Zcr) / math.sqrt(2.0)) ** (2.0 / 3.0)
    Delta_star_scr = 2.0 * math.pi ** 2 * ALPHA ** 2
    Delta_star_res = 2.0 * math.pi ** 2 * (ALPHA * abs(dZ_cr)) ** 2
    print(f"  At Z_cr={zcA:.4f}: dE_rad={dE_rad_Zcr:+.6f} mc^2 ({dE_rad_Zcr*M_E_KEV:+.3f} keV), "
          f"dZ_cr={dZ_cr:+.5f}, dE_Ue={dE_ue_Zcr:+.6f}, U_1s={U1s_cr:+.6f} ({U1s_cr*M_E_KEV:+.3f} keV), "
          f"dZ_cr(H-like)={dZ_cr_Hlike:+.5f}")
    print(f"  Breakdown scales: fixed-Z(bare) Delta*={Delta_star_fixedZ:.5f} ({Delta_star_fixedZ*M_E_KEV:.2f} keV), "
          f"fixed-Z(H-like vs bare) Delta*={Delta_star_fixedZ_Hlike:.5f} ({Delta_star_fixedZ_Hlike*M_E_KEV:.2f} keV), "
          f"screening Delta*={Delta_star_scr:.5e} ({Delta_star_scr*M_E_KEV:.3f} keV), "
          f"residual-Zcr Delta*={Delta_star_res:.5e} ({Delta_star_res*M_E_KEV*1e3:.3f} eV)")

    def get_E_and_slope(Z, kappa, Eg):
        R = RfA(Z)
        E0 = find_res(Z, kappa, R, Eg)
        eps = 1e-4
        Ep = find_res(Z, kappa, R, E0, extra_eps=+eps, extra_r0=0.05)
        Em = find_res(Z, kappa, R, E0, extra_eps=-eps, extra_r0=0.05)
        dE = (Ep - Em) / (2.0 * eps)
        return E0, dE.imag / dE.real

    # Range independence of Im(dE)/Re(dE) at Z=175 (1s)
    E175, s175 = get_E_and_slope(175.0, -1, -1.3743 + 4.14e-4j)
    hf_range_check = []
    for r0_str, r0_val in [("R_nuc", RfA(175.0)), ("0.05", 0.05), ("0.10", 0.10), ("0.30", 0.30)]:
        Ep = find_res(175.0, -1, RfA(175.0), E175, extra_eps=+1e-4, extra_r0=r0_val)
        Em = find_res(175.0, -1, RfA(175.0), E175, extra_eps=-1e-4, extra_r0=r0_val)
        dE = (Ep - Em) / 2e-4
        hf_range_check.append({"range": r0_str, "Im_over_Re": dE.imag / dE.real})
    p175 = math.sqrt(E175.real ** 2 - 1.0)
    dlnG_175 = 2.0 * math.pi * ALPHA * 175.0 / p175 ** 3

    # 4-component angular check, theta-independence check, Delta E^(0) check, and complex-symmetric matrix proof
    ang_chk = verify_angular_coeffs_4comp()
    print(f"  4-comp angular check: 1s C0={ang_chk['self_1s']['C_L0']:.6f} M1={ang_chk['self_1s']['M_L1']:.6f}; "
          f"2p<->1s C1={ang_chk['cross_2p1s']['C_L1_over_GGpFF']:.6f} M0={ang_chk['cross_2p1s']['M_L0_over_GFp3FG']:.6f} "
          f"M2={ang_chk['cross_2p1s']['M_L2_over_GF2']:.6f}")

    theta_chk_175 = []
    for th in [0.35, 0.45, 0.55]:
        eith = np.exp(1j * th)
        r_q, w_q, G1, F1, _ = solve_cs_state(175.0, -1, E175, RfA(175.0), theta=th, r_max=22.0, n_gl=20)
        Vue = V_uehling_cs(r_q, 175.0, RfA(175.0), theta=th)
        dE_ue_cs = eith * np.sum(w_q * Vue * (G1 ** 2 + F1 ** 2))
        dE_p, _, _ = eval_pole_self(r_q, w_q, G1, F1, theta=th)
        dE0, nrm_p = eval_cs_se0(175.0, -1, E175, RfA(175.0), theta=th, r_max=25.0)
        dE1 = eval_cs_se1(175.0, -1, E175, RfA(175.0), theta=th, r_max=25.0)
        theta_chk_175.append({
            "theta": th,
            "Ue_Re": float(dE_ue_cs.real), "Ue_Im": float(dE_ue_cs.imag),
            "Ue_ImRe_over_s": float((dE_ue_cs.imag / dE_ue_cs.real) / s175),
            "pole_Re": float(dE_p.real), "pole_Im": float(dE_p.imag),
            "pole_ImRe_over_s": float((dE_p.imag / dE_p.real) / s175),
            "SE0_Re": float(dE0.real), "SE0_Im": float(dE0.imag),
            "SE0_ImRe_over_s": float((dE0.imag / dE0.real) / s175),
            "SE0_norm_p_Re": float(nrm_p.real),
            "SE1_Re": float(dE1.real), "SE1_Im": float(dE1.imag),
            "SE1_ImRe_over_s": float((dE1.imag / dE1.real) / s175),
        })
        print(f"  theta={th:.2f} (Z=175): Ue={dE_ue_cs.real:+.6f}{dE_ue_cs.imag:+.4e}j, "
              f"pole={dE_p.real:+.6f}{dE_p.imag:+.4e}j, SE0={dE0.real:+.6f}{dE0.imag:+.4e}j, "
              f"SE1={dE1.real:+.6f}{dE1.imag:+.4e}j (SE1/s={(dE1.imag/dE1.real)/s175:.4f})")

    # Subcritical benchmarks of Delta E^(0) and Delta E^(1) against Yerokhin 2005 (Z=92) & Malyshev 2022 (Z=170)
    def bisect_bound(Zb, kap, Rn, El, Eh):
        wa = wronskian(complex(El, 0.0), Zb, kap, Rn).real
        for _ in range(45):
            Em = 0.5 * (El + Eh)
            wm = wronskian(complex(Em, 0.0), Zb, kap, Rn).real
            if wm * wa > 0:
                El, wa = Em, wm
            else:
                Eh = Em
        return complex(0.5 * (El + Eh), 0.0)

    se1_benchmarks = []
    for lbl, Zb, kap, Rfm, El, Eh, n_q in [
        ("Z92_1s_nearpt", 92.0, -1, 0.50, 0.735, 0.745, 1),
        ("Z170_1s_R7.60", 170.0, -1, 7.60, -0.995, -0.90, 1),
        ("Z170_2p_R7.60", 170.0, +1, 7.60, -0.35, -0.05, 2),
    ]:
        Rn = Rfm / LAMBDA_C_FM
        Eb = bisect_bound(Zb, kap, Rn, El, Eh)
        d0b, _ = eval_cs_se0(Zb, kap, Eb, Rn, theta=0.20)
        d1b = eval_cs_se1(Zb, kap, Eb, Rn, theta=0.20)
        fac = (ALPHA / math.pi) * (ALPHA * Zb) ** 4 / (n_q ** 3)
        se1_benchmarks.append({
            "label": lbl, "Z": Zb, "kappa": kap, "R_rms_fm": Rfm, "E_bound": float(Eb.real),
            "F0": float(d0b.real / fac), "F1": float(d1b.real / fac), "F0_plus_F1": float((d0b.real + d1b.real) / fac),
            "Im_SE1": float(d1b.imag),
        })
        print(f"  SE0+SE1 bench {lbl}: E={Eb.real:+.5f}, F0={d0b.real/fac:+.4f}, F1={d1b.real/fac:+.4f}, F0+F1={(d0b.real+d1b.real)/fac:+.4f}")

    # Threshold scan of unscreened free-continuum cuts in Delta E^(0) and Delta E^(1) (Model A)
    se01_threshold_scan = []
    for Zs in [169.0, 170.0, 170.5, 171.0, 172.0, 173.0, 175.0]:
        Rs = RfA(Zs)
        if Zs < 169.39:
            Es = bisect_bound(Zs, -1, Rs, -0.995, -0.90)
            ss = 0.0
        else:
            Eg = -1.0 - 0.062 * (Zs - 169.398) + (4.1e-4j if Zs >= 174.5 else 1e-12j if Zs < 171.5 else 1e-5j)
            Es, ss = get_E_and_slope(Zs, -1, Eg)
        d0s, _ = eval_cs_se0(Zs, -1, Es, Rs, theta=0.40)
        d1s = eval_cs_se1(Zs, -1, Es, Rs, theta=0.40)
        se01_threshold_scan.append({
            "Z": Zs, "Delta": float(-1.0 - Es.real), "Im_E_D": float(Es.imag), "HF_slope": float(ss),
            "SE0_Re": float(d0s.real), "SE0_Im": float(d0s.imag),
            "SE1_Re": float(d1s.real), "SE1_Im": float(d1s.imag),
            "SE0_free_cut": float(d0s.imag - ss * d0s.real),
            "SE1_free_cut": float(d1s.imag - ss * d1s.real),
        })
        print(f"  SE01 scan Z={Zs:5.1f} D={-1-Es.real:+.4f} ImED={Es.imag:.2e}: "
              f"Im0={d0s.imag:+.3e} (cut={d0s.imag-ss*d0s.real:+.3e}), "
              f"Im1={d1s.imag:+.3e} (cut={d1s.imag-ss*d1s.real:+.3e})")

    E185_2p = find_res(185.0, +1, RfA(185.0), -1.2436 + 9.1e-5j)
    mat_proof_1s = verify_pole_theorem_matrix(175.0, -1, E175, RfA(175.0), M=36, theta=0.35)
    mat_proof_2p = verify_pole_theorem_matrix(185.0, +1, E185_2p, RfA(185.0), M=36, theta=0.35)
    wk_pole_matrix_175 = verify_wk_pole_matrix(175.0, E175, RfA(175.0), M=36)
    mb_2spin_proof = verify_manybody_2spin(d_rad=-0.004, U_ee=+0.047)
    v1s_scr_check = verify_v1s_screening(zcA, RfA, r_c10, V1s_cr_arr)
    print(f"  Matrix proof 1s(175): vac/s={mat_proof_1s['dE_vac_ImRe_over_s']:.4f}, diff/s={mat_proof_1s['dE_diff_ImRe_over_s']:.5f}, "
          f"zay/s={mat_proof_1s['dE_zay_ImRe_over_s']:.4f}, pred/Im={mat_proof_1s['pred_over_Im_zay']:.5f}")
    print(f"  Matrix proof 2p(185): vac/s={mat_proof_2p['dE_vac_ImRe_over_s']:.4f}, diff/s={mat_proof_2p['dE_diff_ImRe_over_s']:.5f}, "
          f"zay/s={mat_proof_2p['dE_zay_ImRe_over_s']:.4f}, pred/Im={mat_proof_2p['pred_over_Im_zay']:.5f}")
    print(f"  WK pole matrix(175): th=0 rho_ch={wk_pole_matrix_175[0]['rho_WK_ch_Re']:+.6f}{wk_pole_matrix_175[0]['rho_WK_ch_Im']:+.2e}j, "
          f"th=0.25 VP_ch/s={wk_pole_matrix_175[1]['VP_ch_ImRe_over_s']:+.4f}, "
          f"VP_neut/s={wk_pole_matrix_175[1]['VP_neut_ImRe_over_s']:+.4f} (pred={wk_pole_matrix_175[1]['VP_neut_pred_over_s']:+.4f})")
    print(f"  Many-body 2-spin proof: id_diff={mb_2spin_proof['O1_identity_diff']:.2e}, "
          f"matched bare={mb_2spin_proof['matched_bare_ratio']:.6f}, 1s^1={mb_2spin_proof['matched_1s1_ratio']:.6f}, "
          f"pole_neut={mb_2spin_proof['matched_pole_neut_ratio']:.6f}")
    for vr in v1s_scr_check:
        print(f"  V_1s real scr Z={vr['Z']:5.1f}: rem={vr['rem_over_ImED']:+.5f}, sig={vr['sigma']:.5f}, c_scr={vr['c_scr']:+.5f}")

    # Pre-solve 2p1/2 resonances at Z=184..200 so we have them for both Table 2B and the 1s kink at Z>=185!
    res_2p_map = {}
    E2_prev = -1.158 + 7e-6j
    Z2_prev = 184
    for Z in [184, 185, 186, 187, 188, 189, 190, 195, 200]:
        Eg = E2_prev if Z == 184 else (E2_prev - 0.088 * (Z - Z2_prev) + 0.0005j if Z <= 190 else E2_prev - 0.52 + 0.01j)
        E2, s2 = get_E_and_slope(float(Z), +1, Eg)
        E2_prev, Z2_prev = E2, Z
        res_2p_map[Z] = (E2, s2)

    # Full 1s1/2 reconciliation table (Z=172..200)
    diag_1s = []
    res_1s_map = {}
    E_prev = -1.1672 + 8e-6j
    Z_prev = 172
    th_cs = 0.40
    eith_cs = np.exp(1j * th_cs)
    print("\n  1s1/2 exact complex-scaled reconciliation (Model A vs Zaytsev Fig. 3 & Table I):")
    for Z in [172, 173, 174, 175, 180, 185, 190, 195, 200]:
        Eg = E_prev if Z == 172 else (E_prev - 0.075 * (Z - Z_prev) + 0.002j * (Z - 171) if Z <= 175 else E_prev - 0.45 + 0.01j)
        E0, sl = get_E_and_slope(float(Z), -1, Eg)
        E_prev, Z_prev = E0, Z
        res_1s_map[Z] = (E0, sl)
        r_q, w_q, G1, F1, _ = solve_cs_state(float(Z), -1, E0, RfA(float(Z)), theta=th_cs, r_max=22.0, n_gl=20)
        Vue = V_uehling_cs(r_q, float(Z), RfA(float(Z)), theta=th_cs)
        dE_ue_cs = eith_cs * np.sum(w_q * Vue * (G1 ** 2 + F1 ** 2))
        re_wk = est_WK_1s(float(Z))
        se_wk = ZAY_RE_QED_1S[Z] - float(dE_ue_cs.real)
        re_se = se_wk - re_wk
        dE_pole, aIC, aIM = eval_pole_self(r_q, w_q, G1, F1, theta=th_cs)
        naive_se = sl * re_se
        exact_1s = sl * (re_se - float(dE_pole.real)) + float(dE_pole.imag)
        # Above 2p1/2 diving (Z >= 185), include submerged 2p1/2 pole shift Delta E_{1s, n=2p}^{(pole)}
        pole_2p_re = None
        pole_2p_im = None
        exact_1s_2p = exact_1s
        if Z in res_2p_map:
            E2, _ = res_2p_map[Z]
            _, _, G2, F2, _ = solve_cs_state(float(Z), +1, E2, RfA(float(Z)), theta=th_cs, r_max=22.0, n_gl=20)
            dE_2p1s = eval_pole_2p1s(r_q, w_q, G1, F1, G2, F2, E2 - E0, theta=th_cs)
            pole_2p_re = float(dE_2p1s.real)
            pole_2p_im = float(dE_2p1s.imag)
            exact_1s_2p = exact_1s + (pole_2p_im - sl * pole_2p_re)
        D = -1.0 - E0.real
        p = math.sqrt(D * (D + 2.0))
        v = p / (-E0.real)
        B_rad = (ALPHA / math.pi) * (math.log((1 + v) / (1 - v)) / v - 2.0)
        tau_c = ALPHA * Z * (-E0.real) / p ** 3
        u_min = E0.imag * tau_c
        half_rspc = E0.imag * B_rad * max(0.0, math.log(1.0 / u_min) + c_brem)
        im_t1 = -ZAY_TABLE1_R1S[Z] * ALPHA * E0.imag if Z in ZAY_TABLE1_R1S else None
        # Exact WK pole identities: Delta E_WK^(neut) = Delta E_WK^(ch) - 2*alpha*I_C,
        # with Im<2 V_1s^(BW)> = Im(alpha*I_C) + O(alpha*s*Gamma_D):
        #   Im Delta E_WK^(ch)   = s * Re Delta E_WK^(neut) + Im(alpha*I_C)
        #   Im Delta E_WK^(neut) = s * Re Delta E_WK^(neut) - Im(alpha*I_C)
        U1s_re = float(aIC.real + aIM.real)
        im_wk_ch = sl * re_wk + float(aIC.imag)
        im_wk_neut = sl * re_wk - float(aIC.imag)
        im_se_ch = sl * (re_se - float(dE_pole.real))
        im_qed_neut = exact_1s_2p + float(dE_ue_cs.imag) + im_wk_neut
        im_qed_ch = im_se_ch + float(dE_ue_cs.imag) + im_wk_ch
        im_bare_1spin = sl * ZAY_RE_QED_1S[Z] + 0.5 * (float(aIC.imag) - 2.0 * sl * float(aIC.real))
        row = {
            "Z": Z, "E_R": E0.real, "Delta": D, "Im_E_D": E0.imag,
            "Re_Ue_CS": float(dE_ue_cs.real), "Im_Ue_CS": float(dE_ue_cs.imag),
            "R_Ue_CS": float(dE_ue_cs.imag / (ALPHA * E0.imag)),
            "Re_WK_est": re_wk, "Re_SE_est": re_se, "implied_SE_WK": se_wk,
            "HF_slope": sl,
            "pole_1s_Re": float(dE_pole.real), "pole_1s_Im": float(dE_pole.imag),
            "pole_1s_IC_Re": float(aIC.real), "pole_1s_IC_Im": float(aIC.imag),
            "pole_1s_IM_Re": float(aIM.real), "pole_1s_IM_Im": float(aIM.imag),
            "U_1s_Re": U1s_re,
            "Im_SE_ch_est": im_se_ch,
            "Im_WK_ch_est": im_wk_ch,
            "Im_WK_neut_est": im_wk_neut,
            "R_WK_neut_est": float(im_wk_neut / (ALPHA * E0.imag)),
            "Im_QED_neut_est": im_qed_neut,
            "Im_QED_ch_est": im_qed_ch,
            "Im_bare_1spin_shift_est": im_bare_1spin,
            "pole_1s_ImRe_over_s": float((dE_pole.imag / dE_pole.real) / sl),
            "naive_s_ReSE": naive_se,
            "pred_exact_1s": exact_1s,
            "pole_2p_Re": pole_2p_re, "pole_2p_Im": pole_2p_im,
            "pred_exact_1s_2p": exact_1s_2p,
            "Zay_Im_SE_Fig3": ZAY_IM_SE_1S[Z],
            "Zay_Im_SE_Tab1": im_t1,
            "Fig3_over_exact_1s": ZAY_IM_SE_1S[Z] / exact_1s,
            "Fig3_over_exact_1s_2p": ZAY_IM_SE_1S[Z] / exact_1s_2p,
            "Tab1_over_exact_1s": (im_t1 / exact_1s) if im_t1 is not None else None,
            "Tab1_over_exact_1s_2p": (im_t1 / exact_1s_2p) if im_t1 is not None else None,
            "R_pred_1s": abs(exact_1s) / (ALPHA * E0.imag),
            "R_pred_1s_2p": abs(exact_1s_2p) / (ALPHA * E0.imag),
            "R_fig3_vs_our_ED": abs(ZAY_IM_SE_1S[Z]) / (ALPHA * E0.imag),
            "R_table1": ZAY_TABLE1_R1S.get(Z),
            "est_half_RSPC": half_rspc,
        }
        diag_1s.append(row)
        print(f"    Z={Z:3d} ImED={E0.imag:.2e} ImUe={dE_ue_cs.imag:+.2e} ReSE={re_se:+.4f} P1s={dE_pole.real:+.4f} "
              f"naive={naive_se:+.2e} ex1s={exact_1s:+.2e} ex1s2p={exact_1s_2p:+.2e} ZayF3={ZAY_IM_SE_1S[Z]:+.2e} "
              f"R_pred={row['R_pred_1s_2p']:5.1f} R_T1={row['R_table1']}")

    # WK extrapolation sensitivity check at Z=175 (log-linear vs log-quadratic and +-20% WK band)
    r175_row = next(x for x in diag_1s if x["Z"] == 175)
    wk175_lin = (ALPHA / math.pi) * (ALPHA * 175.0) ** 4 * math.exp(float(np.polyval(c_wk1_lin, 5.0)))
    wk175_sens = {
        "Re_WK_quad": r175_row["Re_WK_est"], "Re_WK_lin": wk175_lin,
        "dIm_per_20pct_WK": abs(r175_row["HF_slope"] * 0.20 * r175_row["Re_WK_est"]),
        "dR_per_20pct_WK": abs(r175_row["HF_slope"] * 0.20 * r175_row["Re_WK_est"]) / (ALPHA * r175_row["Im_E_D"]),
    }
    print(f"  Z=175 WK sensitivity: quad={wk175_sens['Re_WK_quad']:.5f}, lin={wk175_sens['Re_WK_lin']:.5f}, "
          f"+-20% WK -> dIm=+-{wk175_sens['dIm_per_20pct_WK']:.2e} (dR=+-{wk175_sens['dR_per_20pct_WK']:.2f})")

    # Radiative 2p1/2 <-> 1s1/2 pole calibration across sign flip: Z=160 (subcritical), Z=175, 180 (1s submerged, 2p bound)
    rad_2p1s_sub = []
    # Z=160 real bound-bound check
    dr160 = np.diff(r_160)
    w160_q = np.zeros_like(r_160)
    w160_q[0], w160_q[-1] = 0.5 * dr160[0], 0.5 * dr160[-1]
    w160_q[1:-1] = 0.5 * (dr160[:-1] + dr160[1:])
    dE_2p1s_160 = eval_pole_2p1s(r_160, w160_q, G1s_160, F1s_160, G2p_160, F2p_160, E2p_160 - E1s_160, theta=0.0)
    rad_2p1s_sub.append({
        "Z": 160, "regime": "both_bound",
        "pole_Re": float(dE_2p1s_160.real), "pole_Im": float(dE_2p1s_160.imag),
        "Zay_Im_rad": ZAY_IM_SE_2P_RAD[160], "ratio_vs_exact_half_A": float(dE_2p1s_160.imag / (-A_160 / 2.0)),
    })
    print(f"\n  2p1/2 <-> 1s1/2 radiative pole across sign flip:")
    print(f"    Z=160 (bound): pole={dE_2p1s_160.real:+.5f}{dE_2p1s_160.imag:+.4e}j vs Zay={ZAY_IM_SE_2P_RAD[160]:+.4e} (vs -A/2={-A_160/2.0:+.4e})")
    for Z, Eg2 in [(175, -0.47), (180, -0.83)]:
        E1, _ = res_1s_map[Z]
        rb = np.geomspace(1e-5, 15.0, 2000)
        E2_r, _, _ = get_core_or_bound(float(Z), +1, Eg2, RfA(float(Z)), rb, bound=True)
        E2_c = complex(E2_r, 0.0)
        r_q, w_q, G1, F1, _ = solve_cs_state(float(Z), -1, E1, RfA(float(Z)), theta=th_cs, r_max=22.0, n_gl=20)
        _, _, G2, F2, _ = solve_cs_state(float(Z), +1, E2_c, RfA(float(Z)), theta=th_cs, r_max=22.0, n_gl=20, bound=True)
        dE_2p1s = eval_pole_2p1s(r_q, w_q, G1, F1, G2, F2, E2_c - E1, theta=th_cs)
        rad_2p1s_sub.append({
            "Z": Z, "regime": "1s_submerged_2p_bound", "E_2p": E2_r,
            "pole_Re": float(dE_2p1s.real), "pole_Im": float(dE_2p1s.imag),
            "Zay_Im_rad": ZAY_IM_SE_2P_RAD[Z],
        })
        print(f"    Z={Z:3d} (1s sub, 2p bnd): pole={dE_2p1s.real:+.5f}{dE_2p1s.imag:+.4e}j vs Zay={ZAY_IM_SE_2P_RAD[Z]:+.4e}")

    # Full 2p1/2 reconciliation table (Z=184..200)
    diag_2p = []
    print("\n  2p1/2 exact complex-scaled reconciliation (Model A vs Zaytsev Fig. 3):")
    for Z in [184, 185, 186, 187, 188, 189, 190, 195, 200]:
        E2, s2 = res_2p_map[Z]
        if Z in res_1s_map:
            E1, _ = res_1s_map[Z]
        else:
            E1 = find_res(float(Z), -1, RfA(float(Z)), -2.18 - 0.092 * (Z - 185) + (0.011 + 0.002 * (Z - 185)) * 1j)
        r_q, w_q, G2, F2, _ = solve_cs_state(float(Z), +1, E2, RfA(float(Z)), theta=th_cs, r_max=22.0, n_gl=20)
        _, _, G1, F1, _ = solve_cs_state(float(Z), -1, E1, RfA(float(Z)), theta=th_cs, r_max=22.0, n_gl=20)
        Vue = V_uehling_cs(r_q, float(Z), RfA(float(Z)), theta=th_cs)
        dE_ue_cs = eith_cs * np.sum(w_q * Vue * (G2 ** 2 + F2 ** 2))
        re_wk = est_WK_2p(float(Z))
        dE_1s_pole = eval_pole_2p1s(r_q, w_q, G1, F1, G2, F2, E2 - E1, theta=th_cs)
        dE_2p_pole, _, _ = eval_pole_self(r_q, w_q, G2, F2, theta=th_cs)
        re_se_tot = (ZAY_RE_QED_2P[Z] - float(dE_ue_cs.real)) - re_wk
        re_se_sp = re_se_tot - float(dE_1s_pole.real)
        naive_sp = s2 * re_se_tot
        exact_sp = s2 * (re_se_sp - float(dE_2p_pole.real)) + float(dE_2p_pole.imag)
        row = {
            "Z": Z, "E_R": E2.real, "Delta": -1.0 - E2.real, "Im_E_D": E2.imag,
            "Re_Ue_CS": float(dE_ue_cs.real), "Im_Ue_CS": float(dE_ue_cs.imag),
            "Re_WK_est": re_wk, "HF_slope": s2,
            "pole_1s_Re": float(dE_1s_pole.real), "pole_1s_Im": float(dE_1s_pole.imag),
            "Zay_Im_SE_rad": ZAY_IM_SE_2P_RAD[Z],
            "rad_over_pole_1s": ZAY_IM_SE_2P_RAD[Z] / float(dE_1s_pole.imag),
            "Re_SE_spont": re_se_sp,
            "pole_2p_Re": float(dE_2p_pole.real), "pole_2p_Im": float(dE_2p_pole.imag),
            "pole_2p_ImRe_over_s": float((dE_2p_pole.imag / dE_2p_pole.real) / s2),
            "naive_s_ReSE": naive_sp,
            "pred_exact_spont": exact_sp,
            "Zay_Im_SE_spont": ZAY_IM_SE_2P_SPONT[Z],
            "spont_over_exact": ZAY_IM_SE_2P_SPONT[Z] / exact_sp,
        }
        diag_2p.append(row)
        print(f"    Z={Z:3d} ImED={E2.imag:.2e} 1sP_Im={dE_1s_pole.imag:+.2e}(Zay={ZAY_IM_SE_2P_RAD[Z]:+.2e}) "
              f"exSp={exact_sp:+.2e}(Zay={ZAY_IM_SE_2P_SPONT[Z]:+.2e}, rat={row['spont_over_exact']:.3f})")

    # Complete Z=175 one-loop and physical width budget (reconciling Section 3 and Section 4)
    imD175 = r175_row["Im_E_D"]
    D175 = r175_row["Delta"]
    p175_d = math.sqrt(D175 * (D175 + 2.0))
    v175_d = p175_d / (1.0 + D175)
    dE_rad_175 = ZAY_RE_QED_1S[175]
    dE_Hlike_175 = dE_rad_175 + r175_row["U_1s_Re"]
    D175_bare = D175 - dE_rad_175
    D175_Hlike = D175 - dE_Hlike_175
    exp_bare_shift_175 = math.exp(
        2 * math.pi * ALPHA * 175.0 * (1 + D175) / p175_d
        - 2 * math.pi * ALPHA * 175.0 * (1 + D175_bare) / math.sqrt(D175_bare * (D175_bare + 2.0))
    )
    exp_bare_scr_175 = math.exp(2 * math.pi * ALPHA * (1 + D175_bare) / math.sqrt(D175_bare * (D175_bare + 2.0)))
    exp_Hlike_shift_175 = math.exp(
        2 * math.pi * ALPHA * 175.0 * (1 + D175) / p175_d
        - 2 * math.pi * ALPHA * 175.0 * (1 + D175_Hlike) / math.sqrt(D175_Hlike * (D175_Hlike + 2.0))
    )
    exp_Hlike_scr2_175 = math.exp(4 * math.pi * ALPHA * (1 + D175_Hlike) / math.sqrt(D175_Hlike * (D175_Hlike + 2.0)))
    z175_budget = {
        "Im_E_D": imD175, "Delta_D": D175, "s_005": r175_row["HF_slope"],
        "dE_rad_neut": dE_rad_175, "U_1s": r175_row["U_1s_Re"], "dE_Hlike": dE_Hlike_175,
        "naive_sum_without_WK_pole_Im": r175_row["Zay_Im_SE_Tab1"] + r175_row["Im_Ue_CS"] + r175_row["HF_slope"] * r175_row["Re_WK_est"],
        "naive_sum_without_WK_pole_rel": (r175_row["Zay_Im_SE_Tab1"] + r175_row["Im_Ue_CS"] + r175_row["HF_slope"] * r175_row["Re_WK_est"]) / imD175,
        "SE_neut_Tab1_Im": r175_row["Zay_Im_SE_Tab1"], "SE_neut_Tab1_rel": r175_row["Zay_Im_SE_Tab1"] / imD175,
        "Ue_Im": r175_row["Im_Ue_CS"], "Ue_rel": r175_row["Im_Ue_CS"] / imD175,
        "WK_neut_Im": r175_row["Im_WK_neut_est"], "WK_neut_rel": r175_row["Im_WK_neut_est"] / imD175,
        "QED_neut_tot_Im": r175_row["Im_QED_neut_est"], "QED_neut_tot_rel": r175_row["Im_QED_neut_est"] / imD175,
        "SE_ch_Im": r175_row["Im_SE_ch_est"], "SE_ch_rel": r175_row["Im_SE_ch_est"] / imD175,
        "WK_ch_Im": r175_row["Im_WK_ch_est"], "WK_ch_rel": r175_row["Im_WK_ch_est"] / imD175,
        "QED_ch_tot_Im": r175_row["Im_QED_ch_est"], "QED_ch_tot_rel": r175_row["Im_QED_ch_est"] / imD175,
        "bare_1spin_lin_Im": r175_row["Im_bare_1spin_shift_est"], "bare_1spin_lin_rel": r175_row["Im_bare_1spin_shift_est"] / imD175,
        "identity_2bare_minus_1s1_Im": 2.0 * r175_row["Im_bare_1spin_shift_est"] - r175_row["Im_QED_ch_est"],
        "exp_bare_shift": exp_bare_shift_175, "exp_bare_scr": exp_bare_scr_175,
        "exp_bare_tot_no_cscr": exp_bare_shift_175 * exp_bare_scr_175,
        "exp_Hlike_shift": exp_Hlike_shift_175, "exp_Hlike_scr2": exp_Hlike_scr2_175,
        "exp_Hlike_tot_no_cscr": exp_Hlike_shift_175 * exp_Hlike_scr2_175,
    }
    print(f"\n  Z=175 full budget (Im E_D = {imD175:.4e}):")
    print(f"    Naive (missing WK pole): {z175_budget['naive_sum_without_WK_pole_Im']:+.3e} ({z175_budget['naive_sum_without_WK_pole_rel']*100:+.1f}%)")
    print(f"    Neutral-vac 1-loop: SE={z175_budget['SE_neut_Tab1_rel']*100:+.1f}%, Ue={z175_budget['Ue_rel']*100:+.1f}%, "
          f"WK_neut={z175_budget['WK_neut_rel']*100:+.1f}% -> TOT_neut={z175_budget['QED_neut_tot_rel']*100:+.1f}%")
    print(f"    Charged-vac 1-loop (= H-like 1s^1): SE_ch={z175_budget['SE_ch_rel']*100:+.1f}%, Ue={z175_budget['Ue_rel']*100:+.1f}%, "
          f"WK_ch={z175_budget['WK_ch_rel']*100:+.1f}% -> TOT_ch={z175_budget['QED_ch_tot_rel']*100:+.1f}%")
    print(f"    Physical bare (1-spin): lin={z175_budget['bare_1spin_lin_rel']*100:+.1f}%, "
          f"exp_shift={exp_bare_shift_175:.4f}, exp_scr={exp_bare_scr_175:.4f}, prod={exp_bare_shift_175*exp_bare_scr_175:.4f}")
    print(f"    Physical H-like vs bare: exp_shift={exp_Hlike_shift_175:.4f}, exp_scr2={exp_Hlike_scr2_175:.4f}, prod={exp_Hlike_shift_175*exp_Hlike_scr2_175:.4f}")

    out["uehling_and_diagnostic"] = {
        "rho_norm_check": rho_norm,
        "V_gauss_over_V_pt_r1_Z175": float(vg_1[0] / vp_1),
        "malyshev_crosscheck": m_check,
        "threshold_shift_ModelA": {
            "dE_rad_mc2": dE_rad_Zcr, "dE_rad_keV": dE_rad_Zcr * M_E_KEV,
            "dZ_cr": dZ_cr, "dE_Ue_mc2": dE_ue_Zcr,
            "aIC_Zcr_mc2": aIC_cr, "aIM_Zcr_mc2": aIM_cr,
            "U_1s_Zcr_mc2": U1s_cr, "U_1s_Zcr_keV": U1s_cr * M_E_KEV,
            "dE_Hlike_Zcr_mc2": dE_Hlike_Zcr, "dE_Hlike_Zcr_keV": dE_Hlike_Zcr * M_E_KEV,
            "dZ_cr_Hlike": dZ_cr_Hlike,
            "Delta_star_fixedZ_mc2": Delta_star_fixedZ, "Delta_star_fixedZ_keV": Delta_star_fixedZ * M_E_KEV,
            "Delta_star_fixedZ_Hlike_mc2": Delta_star_fixedZ_Hlike, "Delta_star_fixedZ_Hlike_keV": Delta_star_fixedZ_Hlike * M_E_KEV,
            "Delta_star_screening_mc2": Delta_star_scr, "Delta_star_screening_keV": Delta_star_scr * M_E_KEV,
            "Delta_star_residual_Zcr_mc2": Delta_star_res, "Delta_star_residual_Zcr_eV": Delta_star_res * M_E_KEV * 1e3,
        },
        "HF_range_check_Z175": hf_range_check,
        "dlnG_dD_exact_Z175": dlnG_175,
        "angular_check_4comp": ang_chk,
        "theta_check_Z175": theta_chk_175,
        "se1_benchmarks": se1_benchmarks,
        "se01_threshold_scan": se01_threshold_scan,
        "matrix_proof_1s_175": mat_proof_1s,
        "matrix_proof_2p_185": mat_proof_2p,
        "wk_pole_matrix_175": wk_pole_matrix_175,
        "manybody_2spin_proof": mb_2spin_proof,
        "v1s_screening_check": v1s_scr_check,
        "z175_budget": z175_budget,
        "wk175_sensitivity": wk175_sens,
        "rad_2p1s_signflip": rad_2p1s_sub,
        "diag_1s": diag_1s,
        "diag_2p": diag_2p,
    }

    # 7. Threshold comparison table across detuning Delta in [1e-6, 0.3]
    print("\n=== 7. Inclusive vs Dirac width scaling across detuning Delta (Model A) ===")
    comp = []
    for D in [1e-6, 1e-5, 1e-4, 5e-4, 1e-3, 5e-3, 1e-2, 3e-2, 1e-1, 3e-1]:
        p = math.sqrt(D * (D + 2.0))
        v = p / (1.0 + D)
        eta = ALPHA * zcA * (1.0 + D) / p
        Gam_D = G0_A * math.exp(-2 * math.pi * eta)
        B_rad = (ALPHA / math.pi) * (math.log((1 + v) / (1 - v)) / v - 2.0)
        # Regulated 1-photon rate (w > Gamma_D/2)
        rspc_ratio = B_rad * max(0.0, 2 * math.pi * eta + math.log(p ** 3 / (ALPHA * zcA * (1 + D) * G0_A / 2.0)) + c_brem)
        # Exact asymptote: (4*sqrt(2)/3)*alpha*(aZ_cr)*sqrt(Delta)
        rspc_asymp = (4.0 * math.sqrt(2.0) / 3.0) * ALPHA * (ALPHA * zcA) * math.sqrt(D)
        scr_fac = math.exp(2 * math.pi * ALPHA * (1.0 + D) / p)
        res_fac = math.exp(-2 * math.pi * ALPHA * dZ_cr * (1.0 + D) / p)
        # Fixed-Z shift factor (for Delta_D = D): bare nucleus (1s^0 -> 1s^1 + e^+) and H-like (1s^1 -> 1s^2 + e^+)
        shift_exp = (2 * math.pi * ALPHA * zcA * (1.0 + D) / p) - (
            2 * math.pi * ALPHA * zcA * (1.0 + D - dE_rad_Zcr) / math.sqrt((D - dE_rad_Zcr) * (D - dE_rad_Zcr + 2.0))
        )
        shift_fac = math.exp(shift_exp) if shift_exp < 500.0 else None
        log10_shift_fac = shift_exp / math.log(10.0)
        if D > dE_Hlike_Zcr:
            Dh = D - dE_Hlike_Zcr
            h_shift_exp = (2 * math.pi * ALPHA * zcA * (1.0 + D) / p) - (
                2 * math.pi * ALPHA * zcA * (1.0 + Dh) / math.sqrt(Dh * (Dh + 2.0))
            )
            h_shift_fac = math.exp(h_shift_exp) if h_shift_exp > -500.0 else 0.0
        else:
            h_shift_exp = None
            h_shift_fac = 0.0
        comp.append({
            "Delta": D, "Delta_keV": D * M_E_KEV, "v": v, "eta": eta, "Gamma_D": Gam_D,
            "B_rad": B_rad, "rspc_over_GamD_w_gt_GamD2": rspc_ratio, "rspc_asymp": rspc_asymp,
            "core_E1_over_GamD": c_core_r1 * ALPHA * D ** 6,
            "screening_factor": scr_fac, "residual_Zcr_factor": res_fac,
            "fixedZ_shift_exponent": shift_exp, "fixedZ_shift_log10": log10_shift_fac,
            "fixedZ_shift_factor": shift_fac,
            "fixedZ_Hlike_shift_exponent": h_shift_exp,
            "fixedZ_Hlike_shift_factor": h_shift_fac,
        })
        s_fz = f"{shift_fac:.3e}" if shift_fac is not None else f"10^{log10_shift_fac:.1f}"
        print(f"  D={D:7.1e} ({D*M_E_KEV:7.3f} keV): B={B_rad:.2e}, RSPC/GD={rspc_ratio:.3e}, "
              f"scr={scr_fac:.4f}, resZ={res_fac:.4f}, fixZ_bare={s_fz}, fixZ_Hlike={h_shift_fac:.3e}")
    out["threshold_comparison"] = comp

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
