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
  - Complex-scaled Gamow Hellmann-Feynman identity verification across perturbation ranges
    and diagnostic comparison with digitized Zaytsev et al. Fig. 2 curves (1s1/2 and 2p1/2).
  - YFS/Bloch-Nordsieck radiator, screening factor exp(+2 pi alpha / v), and breakdown scales.

Single-core execution (<90 s):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-002342 python3 submission/PC-002342/compute_pc002342.py
"""

import json
import math
import os
import time
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import erf, lpmv

mp.mp.dps = 45
ALPHA = float(mp.mpf(1) / mp.mpf("137.035999084"))
LAMBDA_C_FM = 386.15926796
M_E_KEV = 510.99895

# Digitized vector coordinates from arXiv:2409.08121v2 (PRD 114, 056006) Fig. 2 and Table I
ZAY_TABLE1_R1S = {175: 65.3, 180: 24.5, 185: 13.6, 190: 7.7, 195: 5.1, 200: 3.9}
ZAY_RE_QED_1S = {
    160: +0.000571, 165: -0.000517, 170: -0.002129, 171: -0.002451, 172: -0.002773,
    173: -0.003096, 174: -0.003459, 175: -0.003861, 180: -0.006239, 185: -0.009181,
    190: -0.012606, 195: -0.016474, 200: -0.020665, 205: -0.025017, 210: -0.029530,
    215: -0.034204, 220: -0.038919,
}
ZAY_IM_SE_1S = {
    172: -1.074e-5, 173: -5.104e-5, 174: -1.155e-4, 175: -2.001e-4,
    180: -6.877e-4, 185: -1.075e-3, 190: -1.159e-3, 195: -1.236e-3,
    200: -1.336e-3, 205: -1.449e-3, 210: -1.558e-3, 215: -1.659e-3,
    220: -1.752e-3,
}
ZAY_RE_QED_2P = {
    185: -0.01559, 190: -0.01980, 195: -0.02400, 200: -0.02861,
    205: -0.03329, 210: -0.03819, 215: -0.04313,
}
ZAY_IM_SE_2P_SPONT = {
    185: -1.357e-4, 190: -1.413e-3, 195: -2.235e-3, 200: -2.658e-3,
    205: -2.936e-3, 210: -3.178e-3, 215: -3.420e-3, 220: -3.662e-3,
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

    # 3. Calibration: Z=160 2p1/2 -> 1s1/2 vs Zaytsev Fig. 2 (-7.12e-5)
    print("\n=== 3. Calibration: Z=160 2p1/2 -> 1s1/2 ===")
    r_160 = np.geomspace(1e-5, 20.0, 4000)
    E1s_160, G1s_160, F1s_160 = get_core_or_bound(160.0, -1, -0.493, RfA(160.0), r_160, bound=True)
    E2p_160, G2p_160, F2p_160 = get_core_or_bound(160.0, +1, +0.323, RfA(160.0), r_160, bound=True)
    A_160 = exact_rate_into_1s_mf(r_160, G1s_160, F1s_160, -1, G2p_160, F2p_160, +1, E2p_160 - E1s_160)
    out["calibration_Z160"] = {"E_1s": E1s_160, "E_2p1": E2p_160, "omega": E2p_160 - E1s_160,
                               "half_rate_mc2": A_160 / 2.0, "zaytsev_fig2_im_se": -7.12e-5}
    print(f"  E1s={E1s_160:.5f}, E2p={E2p_160:.5f}, A/2={A_160/2:.5e} (Zaytsev Fig. 2: -7.12e-5)")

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

    # 6. Exact Gaussian Uehling VP shift, threshold shift, and Malyshev 2022 cross-check
    print("\n=== 6. Uehling VP, threshold shift, and Zaytsev diagnostic ===")
    r_chk = np.geomspace(1e-5, 2.0, 1500)
    _, rho_norm = V_uehling_direct(r_chk, 170.0, RfA(170.0))
    # Point-vs-Gaussian sanity at r=1.0 for Z=175
    sg, sw = np.polynomial.legendre.leggauss(120)
    s = 0.5 * 14.0 * (sg + 1.0)
    ws = 0.5 * 14.0 * sw
    t = np.cosh(s)
    sh = np.sinh(s)
    wt_t = ws * (sh ** 2 / t ** 2) * (1.0 + 0.5 / t ** 2) * (-(2.0 * ALPHA * ALPHA * 175.0) / (3.0 * math.pi))
    vg_1, _ = V_uehling_direct(np.array([1.0]), 175.0, RfA(175.0))
    vp_1 = float(np.sum(np.exp(-2.0 * t) * wt_t))
    print(f"  rho norm={rho_norm:.12f}, V_gauss(1.0)/V_pt(1.0)={vg_1[0]/vp_1:.6f}")

    # Cross-check Z=160 and Z=170 against Malyshev 2022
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

    # Threshold shift delta E_rad at Z_cr = 169.398 (Model A)
    # Linear interpolation from Z=165 (-0.000517) and Z=170 (-0.002129)
    dE_rad_Zcr = ZAY_RE_QED_1S[165] + (zcA - 165.0) / 5.0 * (ZAY_RE_QED_1S[170] - ZAY_RE_QED_1S[165])
    beta1_A = models_out["A_zaytsev"]["beta_1_mc2"]
    dZ_cr = dE_rad_Zcr / beta1_A
    # Exact Uehling shift at Z_cr using G1c, F1c
    Vu_cr, _ = V_uehling_direct(r_c6, zcA, RfA(zcA))
    dE_ue_Zcr = float(np.trapezoid((G_c6 ** 2 + F_c6 ** 2) * Vu_cr, r_c6))
    Delta_star_fixedZ = (math.pi * ALPHA * zcA * abs(dE_rad_Zcr) / math.sqrt(2.0)) ** (2.0 / 3.0)
    Delta_star_scr = 2.0 * math.pi ** 2 * ALPHA ** 2
    Delta_star_res = 2.0 * math.pi ** 2 * (ALPHA * abs(dZ_cr)) ** 2
    print(f"  At Z_cr={zcA:.4f}: dE_rad={dE_rad_Zcr:+.6f} mc^2 ({dE_rad_Zcr*M_E_KEV:+.3f} keV), "
          f"dZ_cr={dZ_cr:+.5f}, dE_Ue={dE_ue_Zcr:+.6f}")
    print(f"  Breakdown scales: fixed-Z Delta*={Delta_star_fixedZ:.5f} ({Delta_star_fixedZ*M_E_KEV:.2f} keV), "
          f"screening Delta*={Delta_star_scr:.5e} ({Delta_star_scr*M_E_KEV:.3f} keV), "
          f"residual-Zcr Delta*={Delta_star_res:.5e} ({Delta_star_res*M_E_KEV*1e3:.3f} eV)")

    # Diagnostic table for 1s1/2 (Z=172..215) and 2p1/2 (Z=185..215)
    def get_E_and_slope(Z, kappa, Eg):
        R = RfA(Z)
        E0 = find_res(Z, kappa, R, Eg)
        eps = 1e-4
        Ep = find_res(Z, kappa, R, E0, extra_eps=+eps, extra_r0=0.05)
        Em = find_res(Z, kappa, R, E0, extra_eps=-eps, extra_r0=0.05)
        dE = (Ep - Em) / (2.0 * eps)
        return E0, dE.imag / dE.real

    # Also verify range independence of Im(dE)/Re(dE) at Z=175 (1s)
    E175 = find_res(175.0, -1, RfA(175.0), -1.3743 + 4.14e-4j)
    hf_range_check = []
    for r0_str, r0_val in [("R_nuc", RfA(175.0)), ("0.05", 0.05), ("0.10", 0.10), ("0.30", 0.30)]:
        Ep = find_res(175.0, -1, RfA(175.0), E175, extra_eps=+1e-4, extra_r0=r0_val)
        Em = find_res(175.0, -1, RfA(175.0), E175, extra_eps=-1e-4, extra_r0=r0_val)
        dE = (Ep - Em) / 2e-4
        hf_range_check.append({"range": r0_str, "Im_over_Re": dE.imag / dE.real})
    p175 = math.sqrt(E175.real ** 2 - 1.0)
    dlnG_175 = 2.0 * math.pi * ALPHA * 175.0 / p175 ** 3

    diag_1s = []
    E_prev = -1.1672 + 8e-6j
    Z_prev = 172
    r_core = np.geomspace(1e-5, 2.0, 1000)
    print("\n  1s1/2 diagnostic (Model A vs Zaytsev Fig. 2 & Table I):")
    for Z in [172, 173, 174, 175, 180, 185, 190, 195, 200, 205, 210, 215]:
        Eg = E_prev if Z == 172 else (E_prev - 0.075 * (Z - Z_prev) + 0.002j * (Z - 171) if Z <= 175 else E_prev - 0.45 + 0.01j)
        E0, sl = get_E_and_slope(float(Z), -1, Eg)
        E_prev, Z_prev = E0, Z
        _, Gc, Fc = get_core_or_bound(float(Z), -1, E0.real, RfA(float(Z)), r_core, bound=False)
        Vu, _ = V_uehling_direct(r_core, float(Z), RfA(float(Z)))
        dE_ue = float(np.trapezoid((Gc ** 2 + Fc ** 2) * Vu, r_core))
        sewk = ZAY_RE_QED_1S[Z] - dE_ue
        pred_shift = sewk * sl
        D = -1.0 - E0.real
        p = math.sqrt(D * (D + 2.0))
        v = p / (-E0.real)
        B_rad = (ALPHA / math.pi) * (math.log((1 + v) / (1 - v)) / v - 2.0)
        tau_c = ALPHA * Z * (-E0.real) / p ** 3
        u_min = E0.imag * tau_c
        half_rspc = E0.imag * B_rad * max(0.0, math.log(1.0 / u_min) + c_brem)
        R_our_dirac = abs(ZAY_IM_SE_1S[Z]) / (ALPHA * E0.imag)
        row = {
            "Z": Z, "E_R": E0.real, "Delta": D, "Im_E_D": E0.imag,
            "Re_Ue": dE_ue, "implied_SE_WK": sewk, "HF_slope": sl,
            "pred_shift": pred_shift, "Zay_Im_SE": ZAY_IM_SE_1S[Z],
            "Zay_over_pred_shift": ZAY_IM_SE_1S[Z] / pred_shift,
            "est_half_RSPC": half_rspc, "R_fig2_vs_our_ED": R_our_dirac,
            "R_table1": ZAY_TABLE1_R1S.get(Z),
            "B_rad_over_alpha": B_rad / ALPHA,
            "screen_factor_minus1": math.exp(2 * math.pi * ALPHA / v) - 1.0,
        }
        diag_1s.append(row)
        print(f"    Z={Z:3d} E_R={E0.real:7.4f} ImE={E0.imag:.3e} SEWK={sewk:+.4f} "
              f"pred={pred_shift:+.3e} Zay={ZAY_IM_SE_1S[Z]:+.3e} ratio={row['Zay_over_pred_shift']:.3f} "
              f"RSPC/2={half_rspc:.2e} R_fig2={R_our_dirac:6.2f}")

    diag_2p = []
    E_prev = -1.2436 + 9e-5j
    print("\n  2p1/2 diagnostic (Model A vs Zaytsev Fig. 2):")
    for Z in [185, 190, 195, 200, 205, 210, 215]:
        Eg = E_prev if Z == 185 else E_prev - 0.5 + 0.005j
        E0, sl = get_E_and_slope(float(Z), +1, Eg)
        E_prev = E0
        _, Gc, Fc = get_core_or_bound(float(Z), +1, E0.real, RfA(float(Z)), r_core, bound=False)
        Vu, _ = V_uehling_direct(r_core, float(Z), RfA(float(Z)))
        dE_ue = float(np.trapezoid((Gc ** 2 + Fc ** 2) * Vu, r_core))
        sewk = ZAY_RE_QED_2P[Z] - dE_ue
        pred_shift = sewk * sl
        row = {
            "Z": Z, "E_R": E0.real, "Delta": -1.0 - E0.real, "Im_E_D": E0.imag,
            "Re_Ue": dE_ue, "implied_SE_WK": sewk, "HF_slope": sl,
            "pred_shift": pred_shift, "Zay_Im_SE_spont": ZAY_IM_SE_2P_SPONT[Z],
            "Zay_over_pred_shift": ZAY_IM_SE_2P_SPONT[Z] / pred_shift,
        }
        diag_2p.append(row)
        print(f"    Z={Z:3d} E_R={E0.real:7.4f} ImE={E0.imag:.3e} SEWK={sewk:+.4f} "
              f"pred={pred_shift:+.3e} Zay={ZAY_IM_SE_2P_SPONT[Z]:+.3e} ratio={row['Zay_over_pred_shift']:.3f}")

    # Ratio comparisons at Z=170 from Malyshev 2022
    mal_ratios = {
        "1s_1pot_over_SE": MALYSHEV_1S_170["F_1pot"] / MALYSHEV_1S_170["F_SE_tot"],
        "1s_1plus2p_over_SEWK": (MALYSHEV_1S_170["F_1pot"] + MALYSHEV_1S_170["F_2pot"] + MALYSHEV_1S_170["F_Mpot"])
        / (MALYSHEV_1S_170["F_SE_tot"] + MALYSHEV_1S_170["F_WK"]),
        "2p1_1pot_over_SE": MALYSHEV_2P1_170["F_1pot"] / MALYSHEV_2P1_170["F_SE_tot"],
        "2p1_1plus2p_over_SEWK": (MALYSHEV_2P1_170["F_1pot"] + MALYSHEV_2P1_170["F_2pot"] + MALYSHEV_2P1_170["F_Mpot"])
        / (MALYSHEV_2P1_170["F_SE_tot"] + MALYSHEV_2P1_170["F_WK"]),
    }
    out["uehling_and_diagnostic"] = {
        "rho_norm_check": rho_norm,
        "V_gauss_over_V_pt_r1_Z175": float(vg_1[0] / vp_1),
        "malyshev_crosscheck": m_check,
        "malyshev_ratios_Z170": mal_ratios,
        "threshold_shift_ModelA": {
            "dE_rad_mc2": dE_rad_Zcr, "dE_rad_keV": dE_rad_Zcr * M_E_KEV,
            "dZ_cr": dZ_cr, "dE_Ue_mc2": dE_ue_Zcr,
            "Delta_star_fixedZ_mc2": Delta_star_fixedZ, "Delta_star_fixedZ_keV": Delta_star_fixedZ * M_E_KEV,
            "Delta_star_screening_mc2": Delta_star_scr, "Delta_star_screening_keV": Delta_star_scr * M_E_KEV,
            "Delta_star_residual_Zcr_mc2": Delta_star_res, "Delta_star_residual_Zcr_eV": Delta_star_res * M_E_KEV * 1e3,
        },
        "HF_range_check_Z175": hf_range_check,
        "dlnG_dD_exact_Z175": dlnG_175,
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
        # Fixed-Z shift factor (for Delta_D = D)
        shift_exp = (2 * math.pi * ALPHA * zcA * (1.0 + D) / p) - (
            2 * math.pi * ALPHA * zcA * (1.0 + D - dE_rad_Zcr) / math.sqrt((D - dE_rad_Zcr) * (D - dE_rad_Zcr + 2.0))
        )
        shift_fac = math.exp(shift_exp) if shift_exp < 500.0 else None
        log10_shift_fac = shift_exp / math.log(10.0)
        comp.append({
            "Delta": D, "Delta_keV": D * M_E_KEV, "v": v, "eta": eta, "Gamma_D": Gam_D,
            "B_rad": B_rad, "rspc_over_GamD_w_gt_GamD2": rspc_ratio, "rspc_asymp": rspc_asymp,
            "core_E1_over_GamD": c_core_r1 * ALPHA * D ** 6,
            "screening_factor": scr_fac, "residual_Zcr_factor": res_fac,
            "fixedZ_shift_exponent": shift_exp, "fixedZ_shift_log10": log10_shift_fac,
            "fixedZ_shift_factor": shift_fac,
        })
        s_fz = f"{shift_fac:.3e}" if shift_fac is not None else f"10^{log10_shift_fac:.1f}"
        print(f"  D={D:7.1e} ({D*M_E_KEV:7.3f} keV): B={B_rad:.2e}, RSPC/GD={rspc_ratio:.3e}, "
              f"scr={scr_fac:.4f}, resZ={res_fac:.4f}, fixZ={s_fz}")
    out["threshold_comparison"] = comp

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
