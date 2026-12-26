#!/usr/bin/env python3
"""Numerical checks for the partial result on PC-001237.

Run with Python 3, mpmath and NumPy. The default output is verification_data.json
next to this file. Use --check to recompute and compare without changing it,
or --check-domain for the mpmath-only subset addressing the review.

The KM definitions are from arXiv:2112.07283v2, Eq. (8). We use the restriction
k < gamma/vTr after Eq. (9) of arXiv:2506.14955, with the negative damping
discussed after Eq. (35) of arXiv:2411.12538. In-domain tests of the two
nonlocal laws are distinct from diagnostics of the unrestricted extrapolation.
The latter include the instability for eps_c = 1 and the full specular
impedance integrals. The Lorentz core is a single illustrative oscillator.

Units are SI unless scaled explicitly. Most calculations use mpmath at
40 decimal digits, with results exported as standard JSON numbers.
The graphene Gauss-Legendre integration uses double precision.
"""

import argparse
import os
from pathlib import Path
import json
import math
import time
import mpmath as mp

# Limit the NumPy/BLAS part of this standalone script to a single CPU.
if __name__ == "__main__":
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[name] = "1"

DATA_PATH = Path(__file__).resolve().with_name("verification_data.json")
mp.mp.dps = 40

# SI constants, with the displayed rounding for hbar, m_e and epsilon_0
C_LIGHT = mp.mpf("299792458")
HBAR = mp.mpf("1.054571817e-34")
E_CHG = mp.mpf("1.602176634e-19")
M_E = mp.mpf("9.1093837015e-31")
K_B = mp.mpf("1.380649e-23")
EPS_0 = mp.mpf("8.8541878128e-12")
MU_0 = 1 / (EPS_0 * C_LIGHT**2)
ALPHA_QED = E_CHG**2 / (4 * mp.pi * EPS_0 * HBAR * C_LIGHT)

# Au parameters from KM (arXiv:2112.07283, Sec. IV, Eq. (33))
HW_P_AU_EV = mp.mpf("8.9")
H_GAM_AU_EV = mp.mpf("0.0357")
WP_AU = HW_P_AU_EV * E_CHG / HBAR
GAM_AU = H_GAM_AU_EV * E_CHG / HBAR
VF_AU_KM = mp.sqrt(2 * HW_P_AU_EV * E_CHG / M_E)  # KM Eq. (33): 1.77e6 m/s
V_TR_AU = mp.mpf("1.5") * VF_AU_KM
V_L_AU = mp.mpf("1.5") * VF_AU_KM
# Standard free-electron Au (E_F = 5.53 eV, v_F = 1.39e6 m/s) for comparison
EF_AU_STD_EV = mp.mpf("5.53")
VF_AU_STD = mp.sqrt(2 * EF_AU_STD_EV * E_CHG / M_E)
KF_AU_STD = M_E * VF_AU_STD / HBAR
WP_AU_STD = mp.sqrt(KF_AU_STD**3 * E_CHG**2 / (3 * mp.pi**2 * EPS_0 * M_E))

# Cu parameters from Dhital et al. (arXiv:2611.25856, Sec. VI)
WP_CU = mp.mpf("1.12e16")
GAM_CU = mp.mpf("1.93e13")
SIGMA_CU = mp.mpf("5.77e7")
VF_CU_KM = mp.sqrt(2 * HBAR * WP_CU / M_E)
V_TR_CU = mp.mpf("1.5") * VF_CU_KM
D_CU_PLATE = mp.mpf("0.025")  # 2.5 cm


# ==============================================================================
# Helper functions: Lindhard, Boltzmann-BGK, Mermin, Momentum-Conserving
# ==============================================================================
def angular_series(u, *, longitudinal):
    """Integrate the geometric series in t/u in Eq. (3) term by term.

    Used for |u| > 8, where direct logarithms lose digits to cancellation.
    Each successive magnitude is less than 1/64 of its predecessor.
    """
    ratio = 1 / u**2
    j = 1 if longitudinal else 0
    power = ratio if longitudinal else mp.mpf(1)
    total = mp.mpf(0)
    while True:
        term = -power / (2 * j + 1) if longitudinal else 3 * power / ((2 * j + 1) * (2 * j + 3))
        total += term
        if abs(term) <= mp.eps * abs(total):
            return total
        j += 1
        power *= ratio


def f_L_sc(u):
    """Semiclassical (z -> 0) longitudinal Lindhard function f_L(0, u), Im u > 0."""
    if abs(u) > 8:
        return angular_series(u, longitudinal=True)
    return 1 - (u / 2) * mp.log((u + 1) / (u - 1))


def f_T_sc(u):
    """Semiclassical (z -> 0) transverse Lindhard function f_T(0, u), Im u > 0."""
    if abs(u) > 8:
        return angular_series(u, longitudinal=False)
    return mp.mpf("1.5") * u**2 - mp.mpf("0.75") * u * (1 - u**2) * mp.log((u - 1) / (u + 1))


def f_L_q(z, u):
    """Quantum 3D Lindhard f_L(z, u), Im u > 0."""
    return (
        mp.mpf("0.5")
        + (1 - (z - u) ** 2) / (8 * z) * mp.log((z - u + 1) / (z - u - 1))
        + (1 - (z + u) ** 2) / (8 * z) * mp.log((z + u + 1) / (z + u - 1))
    )


def f_T_q(z, u):
    """Quantum 3D Lindhard f_T(z, u), Im u > 0."""
    return (
        mp.mpf("0.375") * (1 + 3 * u**2 + z**2)
        - mp.mpf("3") * (1 - (z - u) ** 2) ** 2 / (32 * z) * mp.log((z - u + 1) / (z - u - 1))
        - mp.mpf("3") * (1 - (z + u) ** 2) ** 2 / (32 * z) * mp.log((z + u + 1) / (z + u - 1))
    )


def f_T_static(z):
    """Real f_T(z,0), evaluated without a regulator or large-z cancellation.

    The log expression applies for 0 < z < 1. For z > 1 the exact identity
    f_T(z,0) = z^2 f_T(1/z,0) reduces the argument. The small-argument series
    starts with z^2 - z^4/5 - z^6/35.
    """
    z = abs(mp.mpf(z))
    if z == 1:
        return mp.mpf(3) / 4
    if not z:
        return mp.mpf(0)
    t = z if z < 1 else 1 / z
    t2 = t * t
    if t < mp.mpf("0.01"):
        # f_T(t,0)/t^2 tends to one. The series variable is at most 1e-4.
        scaled, power, j = mp.mpf(1), t2, 2
        while True:
            term = 3 * power / ((2 * j - 3) * (2 * j - 1) * (2 * j + 1))
            scaled -= term
            if term < mp.eps:
                break
            j += 1
            power *= t2
        return scaled * t2 if z < 1 else scaled
    value = (mp.mpf(3) / 8) * (1 + t2 - (1 - t2) ** 2 * mp.atanh(t) / t)
    return value if z < 1 else value / t2


def eps_L_mermin_sc(w, k, wp, gamma, vF):
    """Particle-number-conserving semiclassical Mermin longitudinal permittivity."""
    up = (w + 1j * gamma) / (vF * k)
    fL = f_L_sc(up)
    num = (1 + 1j * gamma / w) * fL
    den = 1 + (1j * gamma / w) * fL
    return 1 + (3 * wp**2 / (vF**2 * k**2)) * (num / den)


def eps_T_bgk_sc(w, k, wp, gamma, vF):
    """BGK (= particle-conserving Mermin) semiclassical transverse permittivity."""
    up = (w + 1j * gamma) / (vF * k)
    return 1 - (wp**2 / (w * (w + 1j * gamma))) * f_T_sc(up)


def eps_T_mc_sc(w, k, wp, gamma, vF):
    """Momentum-conserving Boltzmann-BGK semiclassical transverse permittivity."""
    up = (w + 1j * gamma) / (vF * k)
    fT = f_T_sc(up)
    return 1 - (wp**2 / w) * fT / (w + 1j * gamma * (1 - fT))


def eps_L_mc_sc(w, k, wp, gamma, vF):
    """Particle- and momentum-conserving Boltzmann-BGK semiclassical longitudinal permittivity.
    Derived from I_coll = -gamma [g - g0 - 3 mu g1], g0 = <g>, g1 = <mu g>.
    Using continuity w g0 = vF k g1 (exact from I_coll = 0 moments):
    Solve linear system for (g0, g1) explicitly.
    """
    up = (w + 1j * gamma) / (vF * k)
    # Angular averages A_n = (1/2) int_{-1}^1 mu^n / (up - mu) dmu
    # A_0 = (1/2) log((up+1)/(up-1))
    # A_1 = up * A_0 - 1 = -f_L_sc(up)
    # A_2 = up * A_1 = -up * f_L_sc(up)
    A0 = mp.mpf("0.5") * mp.log((up + 1) / (up - 1))
    A1 = up * A0 - 1
    A2 = up * A1
    # (-i(w - vF k mu) + gamma) g = e vF E mu + gamma (g0 + 3 mu g1)
    # g = (i/(vF k (up - mu))) * [e vF E mu + gamma g0 + 3 gamma mu g1]
    # Take <> and <mu .> with alpha = i gamma / (vF k), S = i e E / k:
    # (1 - alpha A0) g0 - 3 alpha A1 g1 = S A1
    # -alpha A1 g0 + (1 - 3 alpha A2) g1 = S A2
    alpha = 1j * gamma / (vF * k)
    M00 = 1 - alpha * A0
    M01 = -3 * alpha * A1
    M10 = -alpha * A1
    M11 = 1 - 3 * alpha * A2
    det = M00 * M11 - M01 * M10
    g1_over_S = (M00 * A2 - M10 * A1) / det
    g0_over_S = (M11 * A1 - M01 * A2) / det
    # j = q_e N_F vF g1, eps_0 wp^2 = e^2 N_F vF^2 / 3. Check continuity.
    cont_err = abs(w * g0_over_S - vF * k * g1_over_S) / (abs(w * g0_over_S) + abs(vF * k * g1_over_S))
    sigma_over_eps0 = (3 * wp**2 * 1j / (vF * k)) * g1_over_S
    eps_L = 1 + 1j * sigma_over_eps0 / w
    return eps_L, cont_err


def eps_L_bgk_noncons(w, k, wp, gamma, vF):
    """Non-conserving BGK longitudinal permittivity (violates continuity for gamma > 0)."""
    up = (w + 1j * gamma) / (vF * k)
    # g0 = S A1, g1 = S A2, sigma_L = (3 i wp^2 / (vF k)) A2 = -3 i wp^2 (w+i gam)/(vF^2 k^2) f_L(up)
    # eps_L = 1 + (3 wp^2 / (vF^2 k^2)) * (1 + i gamma / w) * f_L(up)
    return 1 + (3 * wp**2 / (vF**2 * k**2)) * (1 + 1j * gamma / w) * f_L_sc(up)


def eps_Tr_KM(w, k, wp, gamma, vTr, eps_c=1):
    return eps_c - (wp**2 / (w * (w + 1j * gamma))) * (1 + 1j * vTr * k / w)


def eps_L_KM(w, k, wp, gamma, vL, eps_c=1):
    return eps_c - (wp**2 / (w * (w + 1j * gamma))) / (1 + 1j * vL * k / w)


# ==============================================================================
# 1. Boltzmann-BGK, Mermin, and Momentum-Conserving checks
# ==============================================================================
def verify_boltzmann():
    out = {}
    wp, gamma, vF = mp.mpf("1.0"), mp.mpf("0.2"), mp.mpf("0.5")

    # Direct spherical-angle quadrature check at generic (w, k)
    w = mp.mpf("0.07")
    k = mp.mpf("0.8")
    up = (w + 1j * gamma) / (vF * k)

    # Transverse quadrature: (3/4) int_{-1}^1 (1-mu^2) mu_denom
    q_T = mp.mpf("0.75") * mp.quad(lambda mu: (1 - mu**2) / (up - mu), [-1, 1])
    eps_T_quad = 1 - (wp**2 / (w * vF * k)) * q_T
    eps_T_cl = eps_T_bgk_sc(w, k, wp, gamma, vF)
    out["boltzmann_Tr_quad_err"] = float(abs(eps_T_quad - eps_T_cl))

    # Longitudinal Mermin quadrature check
    A0_q = mp.mpf("0.5") * mp.quad(lambda mu: 1 / (up - mu), [-1, 1])
    A1_q = mp.mpf("0.5") * mp.quad(lambda mu: mu / (up - mu), [-1, 1])
    A2_q = mp.mpf("0.5") * mp.quad(lambda mu: mu**2 / (up - mu), [-1, 1])
    alpha = 1j * gamma / (vF * k)
    g1_M = A2_q + alpha * A1_q**2 / (1 - alpha * A0_q)
    g0_M = A1_q / (1 - alpha * A0_q)
    eps_L_M_quad = 1 + 1j * (3 * wp**2 * 1j / (vF * k)) * g1_M / w
    eps_L_M_cl = eps_L_mermin_sc(w, k, wp, gamma, vF)
    out["mermin_L_quad_err"] = float(abs(eps_L_M_quad - eps_L_M_cl))
    out["mermin_continuity_rel_err"] = float(abs(w * g0_M - vF * k * g1_M) / abs(vF * k * g1_M))

    # Non-conserving relaxation is a control with nonzero continuity error.
    out["bgk_noncons_continuity_rel_err"] = float(abs(w * A1_q - vF * k * A2_q) / abs(vF * k * A2_q))
    out["bgk_noncons_static_div_test"] = float(
        abs(eps_L_bgk_noncons(mp.mpf("1e-8"), k, wp, gamma, vF)) * mp.mpf("1e-8")
    )

    # Momentum-conserving projections, compared with direct angular quadrature.
    eps_L_mc, mc_cont_err = eps_L_mc_sc(w, k, wp, gamma, vF)
    out["mc_L_continuity_rel_err"] = float(mc_cont_err)
    matrix = mp.matrix([[1 - alpha * A0_q, -3 * alpha * A1_q], [-alpha * A1_q, 1 - 3 * alpha * A2_q]])
    g0_mc, g1_mc = mp.lu_solve(matrix, mp.matrix([A1_q, A2_q]))
    mc_L_quad = 1 - 3 * wp**2 * g1_mc / (w * vF * k)
    mc_T_quad = 1 - wp**2 * q_T / (w * (vF * k - 1j * gamma * q_T))
    out["mc_L_quad_err"] = float(abs(mc_L_quad - eps_L_mc))
    out["mc_Tr_quad_err"] = float(abs(mc_T_quad - eps_T_mc_sc(w, k, wp, gamma, vF)))
    out["mc_L_quad_continuity_rel_err"] = float(abs(w * g0_mc / (vF * k * g1_mc) - 1))
    if (
        max(
            out[name]
            for name in ("mc_L_quad_err", "mc_Tr_quad_err", "boltzmann_Tr_quad_err", "mermin_L_quad_err")
        )
        > 1e-34
    ):
        raise ArithmeticError("kinetic angular quadrature")

    # Check diffusive limit of Mermin L: w << vF k << gamma
    kd = mp.mpf("1e-4")
    wd = mp.mpf("1e-7")
    D = vF**2 / (3 * gamma)
    kTF2 = 3 * wp**2 / vF**2
    eps_M_diff = eps_L_mermin_sc(wd, kd, wp, gamma, vF)
    eps_M_diff_as = 1 + (kTF2 / kd**2) * (D * kd**2) / (D * kd**2 - 1j * wd)
    out["mermin_L_diffusive_rel_err"] = float(
        abs((eps_M_diff - 1) - (eps_M_diff_as - 1)) / abs(eps_M_diff_as - 1)
    )

    # Check ballistic quasistatic limit: w << gamma << vF k
    kb = mp.mpf("10.0")
    wb = mp.mpf("1e-6")
    gamb = mp.mpf("1e-3")
    eps_L_bal = eps_L_mermin_sc(wb, kb, wp, gamb, vF)
    eps_L_bal_as = 1 + (3 * wp**2 / (vF**2 * kb**2)) * (1 + 1j * mp.pi * wb / (2 * vF * kb))
    out["mermin_L_ballistic_re_rel_err"] = float(
        abs(mp.re(eps_L_bal - eps_L_bal_as)) / mp.re(eps_L_bal_as)
    )
    out["mermin_L_ballistic_im_rel_err"] = float(
        abs(mp.im(eps_L_bal - eps_L_bal_as)) / mp.im(eps_L_bal_as)
    )

    # Check transverse BGK diffusive limit (vF k << gamma, w -> 0):
    eps_T_diff = eps_T_bgk_sc(wd, kd, wp, gamma, vF)
    ell = vF / gamma
    eps_T_diff_as = 1 + (1j * wp**2 / (wd * gamma)) * (1 - kd**2 * ell**2 / 5)
    out["bgk_Tr_diffusive_im_rel_err"] = float(
        abs(mp.im(eps_T_diff - eps_T_diff_as)) / mp.im(eps_T_diff_as)
    )

    # Check transverse BGK ballistic (anomalous skin effect) limit (w << gamma << vF k):
    eps_T_bal = eps_T_bgk_sc(wb, kb, wp, gamb, vF)
    eps_T_bal_as = 1 + (1j * 3 * mp.pi * wp**2 / (4 * wb * vF * kb)) * (1 - 4 * gamb / (mp.pi * vF * kb))
    out["bgk_Tr_ballistic_im_rel_err"] = float(abs(mp.im(eps_T_bal - eps_T_bal_as)) / mp.im(eps_T_bal_as))

    # Check momentum-conserving Tr viscous pole (vF k << gamma, w -> 0):
    nu = vF**2 / (5 * gamma)
    eps_T_mc_d = eps_T_mc_sc(mp.mpf("1e-12"), kd, wp, gamma, vF)
    eps_T_mc_as = 1 + 1j * wp**2 / (mp.mpf("1e-12") * nu * kd**2)
    out["mc_Tr_viscous_im_rel_err"] = float(abs(mp.im(eps_T_mc_d - eps_T_mc_as)) / mp.im(eps_T_mc_as))

    # Uniform momentum conservation gives the lossless plasma limit.
    eps_T_mc_k0 = eps_T_mc_sc(mp.mpf("0.3"), mp.mpf("1e-6"), wp, gamma, vF)
    eps_pl = 1 - wp**2 / mp.mpf("0.3") ** 2
    out["mc_Tr_k0_plasma_rel_err"] = float(abs(eps_T_mc_k0 - eps_pl) / abs(eps_pl))

    # Momentum-conserving transverse response in the ballistic regime.
    eps_T_mc_b = eps_T_mc_sc(wb, kb, wp, gamb, vF)
    eps_T_pip = 1 + 1j * 3 * mp.pi * wp**2 / (4 * wb * vF * kb)
    out["mc_Tr_ballistic_im_rel_err"] = float(abs(mp.im(eps_T_mc_b - eps_T_pip)) / mp.im(eps_T_pip))

    # Check high-frequency / on-shell expansion (vF k << |w + i gamma|)
    wh = mp.mpf("5.0")
    kh = mp.mpf("0.01")
    eps_T_hi = eps_T_bgk_sc(wh, kh, wp, gamma, vF)
    eps_T_hi_as = 1 - wp**2 / (wh * (wh + 1j * gamma)) * (
        1 + vF**2 * kh**2 / (5 * (wh + 1j * gamma) ** 2)
    )
    out["bgk_Tr_highw_err_vs_k4"] = float(abs(eps_T_hi - eps_T_hi_as))

    eps_L_hi = eps_L_mermin_sc(wh, kh, wp, gamma, vF)
    # Mermin L has the O(k^2) coefficient (3/5 + i gamma/(3w)) / up^2.
    eps_L_hi_as = 1 - wp**2 / (wh * (wh + 1j * gamma)) * (
        1 + 3 * vF**2 * kh**2 / (5 * wh * (wh + 1j * gamma) ** 2) * (wh + mp.mpf(5) / 9 * 1j * gamma)
    )
    out["mermin_L_highw_err_vs_k4"] = float(abs(eps_L_hi - eps_L_hi_as))

    # In the overlap D k^2 << w << gamma the relative correction tends to
    # -i D k^2 / w. Compare the full O(k^2) expression at a small w/gamma.
    eps_L_mid = eps_L_mermin_sc(mp.mpf("0.01"), mp.mpf("1e-4"), wp, mp.mpf("1.0"), vF)
    eps_L_mid_as = 1 - wp**2 / (mp.mpf("0.01") * (mp.mpf("0.01") + 1j)) * (
        1
        + 3
        * vF**2
        * mp.mpf("1e-8")
        / (5 * mp.mpf("0.01") * (mp.mpf("0.01") + 1j) ** 2)
        * (mp.mpf("0.01") + mp.mpf(5) / 9 * 1j)
    )
    out["mermin_L_hydro_crossover_err"] = float(abs(eps_L_mid - eps_L_mid_as) / abs(eps_L_mid - 1))
    return out


# ==============================================================================
# 2. Quantum 3D Lindhard/RPA (T=0 & finite T), sum rules, Landau diamagnetism
# ==============================================================================
def verify_lindhard():
    out = {}
    # Eq. (9) follows from translating two occupied Fermi balls. Compare
    # the weighted slices with the complex logarithms away from the cuts.
    slice_rows = []
    for zs, ur, ui in [("0.2", "0.25", "0.1"), ("1.3", "1.7", "0.2")]:
        z, u = mp.mpf(zs), mp.mpc(ur, ui)

        def weighted_slice(t, n):
            return (1 - t**2) ** n * (1 / (u - z - t) - 1 / (u + z - t))

        L = -mp.quad(lambda t: weighted_slice(t, 1), [-1, 0, 1]) / (8 * z)
        T = 1 + 3 * mp.quad(lambda t: weighted_slice(t, 2), [-1, 0, 1]) / (32 * z)
        err = max(abs(L - f_L_q(z, u)), abs(T - f_T_q(z, u)))
        if err > mp.mpf("1e-34"):
            raise ArithmeticError("Lindhard slice quadrature")
        slice_rows.append({"z": float(z), "u": [float(ur), float(ui)], "max_abs_error": float(err)})
    out["slices_vs_logs"] = slice_rows

    # Both active cuts, one active cut, and points outside the continuum.
    eta = mp.mpf("1e-25")
    cut_error = mp.mpf(0)
    for zs, us in [("0.4", "0.2"), ("0.4", "0.9"), ("0.4", "1.7"), ("1.2", "0.4"), ("1.2", "0.1")]:
        z, u = mp.mpf(zs), mp.mpf(us)
        hm = max(0, 1 - (z - u) ** 2)
        hp = max(0, 1 - (z + u) ** 2)
        imL = mp.pi * (hm - hp) / (8 * z)
        imT = -3 * mp.pi * (hm**2 - hp**2) / (32 * z)
        cut_error = max(
            cut_error, abs(mp.im(f_L_q(z, u + 1j * eta)) - imL), abs(mp.im(f_T_q(z, u + 1j * eta)) - imT)
        )
    if cut_error > 10 * eta:
        raise ArithmeticError("Lindhard retarded cuts")
    out["cut_regulator_in_u"] = float(eta)
    out["cuts_vs_logs_max_abs_error"] = float(cut_error)

    sum_rules = []
    for z_str in ["0.1", "0.2", "0.5", "0.8", "1.0", "1.5", "5.0"]:
        z = mp.mpf(z_str)

        def gT(u):
            if u + z < 1:
                return 3 * mp.pi * (1 - u**2 - z**2) / 4
            elif abs(u - z) < 1:
                return 3 * mp.pi * (1 - (z - u) ** 2) ** 2 / (32 * z * u)
            return mp.mpf(0)

        def gL(u):
            if u + z < 1:
                return 3 * u * (mp.pi * u / 2)
            elif abs(u - z) < 1:
                return 3 * u * (mp.pi * (1 - (z - u) ** 2) / (8 * z))
            return mp.mpf(0)

        pts = [0, 1 - z, 1 + z] if z < 1 else [z - 1, z + 1]
        IT = mp.quad(gT, pts)
        IL = mp.quad(gL, pts)
        fT0 = f_T_static(z)
        sum_rules.append(
            {
                "z": float(z),
                "f_T_0": float(fT0),
                "tr_spectral_weight": float(2 * IT / mp.pi),
                "tr_sum_err": float(abs(2 * IT / mp.pi + fT0 - 1)),
                "long_sum_err": float(abs(2 * IL / mp.pi - 1)),
            }
        )
    out["sum_rules"] = sum_rules

    # Small-z expansion of f_T(z, 0) = z^2 - z^4/5 + ... (Landau diamagnetism)
    zs = mp.mpf("1e-4")
    fT0_s = f_T_static(zs)
    out["fT_small_z_rel_err"] = float(abs(fT0_s - (zs**2 - zs**4 / 5)) / zs**2)
    # Large-z expansion of f_T(z, 0) = 1 - 1/(5 z^2) + ...
    zl = mp.mpf("100")
    fT0_l = f_T_static(zl)
    out["fT_large_z_rel_err"] = float(abs(fT0_l - (1 - 1 / (5 * zl**2))) / (1 / (5 * zl**2)))

    # Landau diamagnetism for standard Au parameters
    chi_L_Au = -(ALPHA_QED / (3 * mp.pi)) * (VF_AU_STD / C_LIGHT)
    # Use the gas density implied by k_F, not the separate KM fit of 8.9 eV.
    wp_std = WP_AU_STD
    chi_L_std_from_wp = -(wp_std**2) / (4 * C_LIGHT**2 * KF_AU_STD**2)
    out["chi_L_Au_std"] = float(chi_L_Au)
    out["chi_L_identity_rel_err"] = float(abs(chi_L_Au - chi_L_std_from_wp) / abs(chi_L_Au))
    out["wp_std_eV"] = float(HBAR * wp_std / E_CHG)

    # Both the orbital coefficient and k_TF^2 are proportional to sqrt(mu').
    # The upper integration limit is infinity, including the thermal tail.
    t_rat = mp.mpf("0.05")
    somm_exact = mp.quad(
        lambda x: mp.sqrt(x) / (4 * t_rat * mp.cosh((x - 1) / (2 * t_rat)) ** 2),
        [0, 0.5, 1.0, 1.5, 2.5, mp.inf],
    )
    # Sommerfeld: 1 - (pi^2 / 24) t^2  [since d^2/dx^2 sqrt(x) = -1/4 x^{-3/2}, (pi^2/6)*(-1/4) = -pi^2/24]
    somm_as = 1 - (mp.pi**2 / 24) * t_rat**2
    out["finite_T_sommerfeld_t005_exact"] = float(somm_exact)
    out["finite_T_sommerfeld_t005_approx"] = float(somm_as)
    out["finite_T_sommerfeld_t005_err"] = float(abs(somm_exact - somm_as))
    # At T=300 K for Au (E_F = 5.53 eV):
    t_Au = K_B * 300 / (EF_AU_STD_EV * E_CHG)
    out["Au_300K_kBT_over_EF"] = float(t_Au)
    out["Au_300K_sommerfeld_corr"] = float(-(mp.pi**2 / 24) * t_Au**2)
    return out


# ==============================================================================
# 3. Exact (3+1)D finite-(T, mu) one-loop QED polarization tensor
# ==============================================================================
def verify_qed_3p1():
    out = {}

    # Single-momentum Ward identity check (natural units hbar = c = eps_0 = k_B = 1)
    def T_avg(p, m, q0, k):
        E = mp.sqrt(p**2 + m**2)
        q2 = q0**2 - k**2

        def one(x, sg, comp):
            qq0, qqk = sg * q0, sg * k
            pq = E * qq0 - p * qqk * x
            den = q2 + 2 * pq
            if comp == "00":
                num = 2 * E**2 + 2 * E * qq0 - pq
            elif comp == "03":
                num = 2 * E * p * x + E * qqk + qq0 * p * x
            elif comp == "33":
                num = 2 * (p * x) ** 2 + 2 * p * x * qqk + pq
            else:  # "11"
                num = p**2 * (1 - x**2) + pq
            return num / den

        return {
            c: mp.quad(lambda x: one(x, +1, c) + one(x, -1, c), [-1, 1]) for c in ["00", "03", "33", "11"]
        }

    q0, k = mp.mpc("0.3", "0.1"), mp.mpf("0.5")
    t = T_avg(mp.mpf("1.7"), mp.mpf("1.0"), q0, k)
    out["ward_q0T00_m_kT03"] = float(abs(q0 * t["00"] - k * t["03"]))
    out["ward_q0T03_m_kT33"] = float(abs(q0 * t["03"] - k * t["33"]))

    # Closed-form static kernel K11(0, k; p) (exact for all m, p, k > 0):
    def K11_static(p, k):
        a = k / (2 * p)
        return 1 - (1 + a**2) / (2 * a) * mp.log(abs((1 + a) / (1 - a)))

    # Check exact closed-form chi_QED^mat(T=0, p_F, m) = +(2 alpha / (3 pi)) arsinh(p_F / m)
    # The static test at finite k/p_F includes the extrapolation error.
    m = mp.mpf("1.0")
    rows = []
    for pF_str in ["0.005", "0.1", "1.0", "10.0"]:
        pF = mp.mpf(pF_str)
        kv = mp.mpf("1e-5") * pF
        # Pi_mat^{11}(0, k) = (e^2/(2 pi^2)) int_0^{pF} (p^2 dp / E) K11_static(p, k)
        # Divide -Pi_mat^11/k^2 by 2 alpha/(3 pi) before comparing with asinh.
        I_num = mp.quad(
            lambda p: (p**2 / mp.sqrt(p**2 + m**2)) * (-K11_static(p, kv) / kv**2), [0, kv / 2, pF]
        )
        val_norm = 3 * I_num  # equals chi / (2 alpha / (3 pi))
        ex = mp.asinh(pF / m)
        rows.append(
            {
                "pF_over_m": float(pF),
                "chi_over_2alpha_3pi_num": float(val_norm),
                "arsinh_exact": float(ex),
                "rel_err": float(abs(val_norm - ex) / ex),
            }
        )
    out["chi_QED_vs_arsinh"] = rows

    # Check NR Au value: chi_Pauli, chi_Landau, chi_QED = chi_P + chi_L
    vf_c = VF_AU_STD / C_LIGHT
    out["Au_chi_Pauli"] = float((ALPHA_QED / mp.pi) * vf_c)
    out["Au_chi_Landau"] = float(-(ALPHA_QED / (3 * mp.pi)) * vf_c)
    out["Au_chi_QED_total"] = float((2 * ALPHA_QED / (3 * mp.pi)) * mp.asinh(vf_c / mp.sqrt(1 - vf_c**2)))

    # Check UR Debye mass m_D^2 = e^2 (mu^2 / pi^2 + T^2 / 3)
    T, mu = mp.mpf("1.0"), mp.mpf("2.0")
    I_mD = mp.quad(
        lambda p: 4 * p * (1 / (mp.exp((p - mu) / T) + 1) + 1 / (mp.exp((p + mu) / T) + 1)),
        [0, mu, mu + 40 * T, mp.inf],
    )
    mD2_over_e2_num = I_mD / (2 * mp.pi**2)
    mD2_over_e2_ex = mu**2 / mp.pi**2 + T**2 / 3
    out["UR_mD2_rel_err"] = float(abs(mD2_over_e2_num - mD2_over_e2_ex) / mD2_over_e2_ex)

    # Check UR massless 3D Dirac static transverse log running: Pi_mat^{11}(0, k) / (k^2 * 2 alpha / (3 pi)) = -ln(2 mu / k) - 5/6
    mu_w, k_w = mp.mpf("1.0"), mp.mpf("1e-5")
    I_wsm = mp.quad(lambda p: p * K11_static(p, k_w), [0, k_w / 2, mu_w])
    wsm_norm = 3 * I_wsm / k_w**2
    wsm_as = -(mp.log(2 * mu_w / k_w) + mp.mpf(5) / 6)
    out["WSM_3D_log_rel_err"] = float(abs(wsm_norm - wsm_as) / abs(wsm_as))
    out["WSM_3D_const_extracted"] = float(-wsm_norm - mp.log(2 * mu_w / k_w))

    # Check exact HTL limit vs full 1-loop QED at (q0, k) << mu (with T=0, m=0)
    # In HTL, for T=0, mu=1, m=0: m_D^2 = e^2 mu^2 / pi^2, wp^2 = m_D^2 / 3, v_F = 1.
    # Equation (16) follows by polynomial division in the angle.
    # Check its branch and normalization against the original integrand.
    def K11_closed(p, m, q0, k):
        E = mp.sqrt(p**2 + m**2)
        q2 = q0**2 - k**2
        tot = mp.mpc(0)
        for sg in (+1, -1):
            qq0, qqk = sg * q0, sg * k
            A = q2 + 2 * E * qq0
            B = -2 * p * qqk
            a = -A / B
            L = mp.log((a - 1) / (a + 1))
            tot += 1 + (-q2 / (2 * B)) * L + (p**2 / B) * (-2 * a + (1 - a**2) * L)
        return tot

    q0_h, k_h = mp.mpf("0.01"), mp.mpf("0.02")
    q0_hc = q0_h + 1j * mp.mpf("1e-4")
    # The same generic point is used in the Ward checks.
    k11_cl_pt = K11_closed(mp.mpf("1.7"), mp.mpf("1.0"), q0, k)
    out["K11_closed_vs_quad_err"] = float(abs(k11_cl_pt - t["11"]))

    # Split near the two zero-width branch points at (k +/- Re q0)/2.
    I_11_full = mp.quad(
        lambda p: p * K11_closed(p, mp.mpf(0), q0_hc, k_h),
        [mp.mpf("1e-12"), mp.mpf("0.005"), mp.mpf("0.015"), mp.mpf("1.0")],
    )
    # wp^2 = e^2/(3 pi^2) = (e^2/(2 pi^2)) * (2/3).
    fT_htl = f_T_sc(q0_hc / k_h)
    htl_val = (mp.mpf(2) / 3) * fT_htl
    out["HTL_vs_full_QED_rel_diff"] = float(abs(I_11_full - htl_val) / abs(htl_val))
    # Also check HTL static limit F_HTL(0, k) == 0 vs full QED O(k^2 log k)
    out["HTL_static_F_at_0"] = float(abs(f_T_sc(mp.mpc("0", "1e-30"))))

    return out


# ==============================================================================
# 4. Exact (2+1)D Dirac graphene check (T=0, mu=0; T=0, mu>0; T>0, mu=0)
# ==============================================================================
def verify_graphene_2p1():
    out = {}
    # The numerical bubble uses one two-component cone with e = hbar = vF = 1.
    # Subtract the vacuum integrand, then restore the gauge-invariant K/16.
    # The SI estimates use four species, vF = c/300 and K = 1/(500 nm).
    k_cas = 1 / mp.mpf("500e-9")
    T = mp.mpf("300")
    s_cas = HBAR * C_LIGHT * k_cas / (K_B * T)
    vF_over_c = mp.mpf(1) / 300
    import numpy as np

    def gr_delta_PiT_finiteT(q, mu, T, Np=160, Nth=96, pmax=None):
        q = float(q)
        mu = float(mu)
        T = float(T)
        if pmax is None:
            pmax = mu + 28.0 * T + 2.0 * q
        edges = sorted(
            set(
                [
                    0.0,
                    0.5 * q,
                    q,
                    2.0 * q,
                    max(0.0, mu - 12.0 * T),
                    max(0.0, mu - 2.0 * T),
                    mu,
                    mu + 2.0 * T,
                    mu + 12.0 * T,
                    3.0 * T,
                    10.0 * T,
                    pmax,
                ]
            )
        )
        edges = [e for e in edges if 0.0 <= e <= pmax]
        gl_x, gl_w = np.polynomial.legendre.leggauss(Np)
        th_x, th_w = np.polynomial.legendre.leggauss(Nth)
        th = 0.5 * math.pi * th_x
        dth = 0.5 * math.pi * th_w
        ct = np.cos(th)[None, :]
        st = np.sin(th)[None, :]

        def nF(x):
            u = np.clip(x / T, -500.0, 500.0)
            return 1.0 / (np.exp(u) + 1.0)

        def fdiff(E1, E2):
            diff = E1 - E2
            small = np.abs(diff) < 1e-8 * (T + np.abs(E1) + 1.0)
            Em = 0.5 * (E1 + E2)
            u = np.clip((Em - mu) / (2.0 * T), -250.0, 250.0)
            deriv = -1.0 / (4.0 * T * np.cosh(u) ** 2)
            safe = np.where(small, 1.0, diff)
            quot = (nF(E1 - mu) - nF(E2 - mu)) / safe
            return np.where(small, deriv, quot)

        total = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            if b <= a:
                continue
            p = 0.5 * (b - a) * gl_x + 0.5 * (b + a)
            dp = 0.5 * (b - a) * gl_w
            pv = p[:, None]
            px = pv * ct
            py = pv * st
            pp = np.sqrt(px**2 + (py + q) ** 2)
            denom = np.where(pp > 1e-15, pv * pp, 1.0)
            c = np.where(pp > 1e-15, (px * px - py * (py + q)) / denom, 0.0)
            t_pp = 0.5 * (1.0 + c) * fdiff(pv, pp)
            t_mm = 0.5 * (1.0 + c) * fdiff(-pv, -pp)
            t_pm = 0.5 * (1.0 - c) * (fdiff(pv, -pp) + 1.0 / np.maximum(pv + pp, 1e-15))
            t_mp = 0.5 * (1.0 - c) * (fdiff(-pv, pp) + 1.0 / np.maximum(pv + pp, 1e-15))
            ang_int = 2.0 * np.dot(t_pp + t_mm + t_pm + t_mp, dth)
            total += float(np.dot(pv[:, 0] * ang_int, dp)) / (2.0 * math.pi) ** 2
        return total

    dp_q0 = gr_delta_PiT_finiteT(0.0, 1.0, 0.1)
    out["graphene_gauge_inv_q0_err"] = abs(dp_q0)

    q_sub = 0.5
    dp_sub = gr_delta_PiT_finiteT(q_sub, 1.0, 0.05)
    q_sup = 2.5
    # Near the doped edge, resolve the Fermi function of |p + q| in angle.
    dp_sup_coarse = gr_delta_PiT_finiteT(q_sup, 1.0, 0.01, Np=256, Nth=160)
    dp_sup = gr_delta_PiT_finiteT(q_sup, 1.0, 0.01, Np=400, Nth=480)
    x_sup = 2.0 / q_sup
    exact_sup_ratio = 1.0 - (2.0 / math.pi) * (math.asin(x_sup) - x_sup * math.sqrt(1.0 - x_sup**2))
    out["graphene_q05_mu1_deltaPi"] = dp_sub
    out["graphene_q_over_16"] = q_sub / 16.0
    out["graphene_q05_mu1_total_Pi_over_q16"] = (dp_sub + q_sub / 16.0) / (q_sub / 16.0)
    out["graphene_q25_mu1_T001_total_Pi_over_q16"] = (dp_sup + q_sup / 16.0) / (q_sup / 16.0)
    out["graphene_q25_mu1_T0_exact_ratio"] = exact_sup_ratio
    out["graphene_mesh_conv"] = [
        {"Np": Np, "Nth": Nth, "deltaPi": gr_delta_PiT_finiteT(q_sub, 1.0, 0.05, Np=Np, Nth=Nth)}
        for Np, Nth in [(48, 32), (96, 64), (160, 96), (240, 144)]
    ]

    q_ht = 0.02
    dp_ht = gr_delta_PiT_finiteT(q_ht, 0.0, 1.0, Np=256, Nth=160)
    Pi_ht_tot = dp_ht + q_ht / 16.0
    out["graphene_mu0_T1_q002_Pi_over_q2"] = Pi_ht_tot / q_ht**2
    out["graphene_expected_1_over_24pi"] = 1.0 / (24.0 * math.pi)
    out["graphene_mu0_T1_q002_rel_err"] = (
        abs(Pi_ht_tot / q_ht**2 - 1.0 / (24.0 * math.pi)) * 24.0 * math.pi
    )
    out["graphene_rTE_casimir_300K_500nm_leading"] = float(-(ALPHA_QED * vF_over_c**2 * s_cas) / 3)
    # From arXiv:2305.16762 Eq. (16), eps_2D^Tr - 1 = i sigma_T k / (2 eps_0 w) = -(pi alpha k c / (2 w^2)) sqrt(vF^2 k^2 - w^2)
    # => sigma_T(i xi, k) = pi alpha eps_0 c sqrt(vF^2 k^2 + xi^2) / xi (gives sigma(w,0) = pi alpha eps_0 c = e^2/(4 hbar))
    # => r_TE(0, k_perp) = -mu_0 xi sigma_T / (2 k_perp + mu_0 xi sigma_T) = -pi alpha vF / (2 c + pi alpha vF)
    out["graphene_pristine_T0_rTE_exact"] = float(
        -(mp.pi * ALPHA_QED * vF_over_c) / (2 + mp.pi * ALPHA_QED * vF_over_c)
    )
    out["graphene_pristine_T0_rTE_leading"] = float(-(mp.pi * ALPHA_QED * vF_over_c) / 2)

    # Independent temperature average of the zero-T result of Koshino,
    # Arimura and Ando (arXiv:0903.1690, Eq. (7)). Use mu' = +/- q y/2.
    def sheet_ratio(q, mu, temp):
        q, mu, temp = map(mp.mpf, (q, mu, temp))

        def kernel(y):
            f = 1 - (2 / mp.pi) * (mp.asin(y) - y * mp.sqrt(1 - y**2))
            return f * sum(mp.sech((sg * q * y / 2 - mu) / (2 * temp)) ** 2 for sg in (-1, 1))

        edge = 2 * mu / q
        nodes = [0, edge, 1] if 0 < edge < 1 else [0, 1]
        return (q / (8 * temp)) * mp.quad(kernel, nodes)

    # Four cones, using the full static sheet reflection denominator.
    thermal_factor = sheet_ratio(vF_over_c * s_cas, 0, 1)
    strength = mp.pi * ALPHA_QED * vF_over_c * thermal_factor
    out["graphene_rTE_casimir_300K_500nm_thermal"] = float(-strength / (2 + strength))
    rows = []
    for q, mu, temp, delta in [
        (q_sub, 1.0, 0.05, dp_sub),
        (q_sup, 1.0, 0.01, dp_sup),
        (q_ht, 0.0, 1.0, dp_ht),
    ]:
        ratio = sheet_ratio(q, mu, temp)
        analytic = ratio * q / 16
        bubble = delta + q / 16
        rows.append(
            {
                "q": q,
                "mu": mu,
                "T": temp,
                "bubble": float(bubble),
                "temperature_average": float(analytic),
                "abs_difference": float(abs(bubble - analytic)),
            }
        )
    out["thermal_average_vs_bubble"] = rows
    out["graphene_q25_sup_coarse_256x160_abs_error"] = abs(
        dp_sup_coarse + q_sup / 16 - rows[1]["temperature_average"]
    )
    out["graphene_q25_sup_fine_400x480_abs_error"] = rows[1]["abs_difference"]
    if max(row["abs_difference"] for row in rows) > 2e-9:
        raise ArithmeticError("finite-T sheet bubble disagrees with thermal averaging")
    return out


# ==============================================================================
# 5. Bulk tests below the cutoff, spectral weight and Maxwell modes on both
#    sides, and the separate parts of the unrestricted impedance.
# ==============================================================================
def verify_inside_domain():
    """Fixed nonzero-frequency and static tests using only bulk k < kcrit.

    dT = |Delta eps_T / Delta eps_D - 1|, S = k^2 Delta eps_L / k_TF^2.
    Use the same v_F in k_TF for both, normalizing each model by its own
    plasma frequency. The ORBITAL residue is the clean comparison, not a
    finite-gamma Lindhard prescription. xi > 0 tests the order of limits.
    """
    vf, gam = VF_AU_STD, GAM_AU
    kc = gam / V_TR_AU
    wp_gas = WP_AU_STD
    w = mp.mpf("1e-3") * gam
    xi = mp.mpf("1e-16") * gam
    rows = []
    for k in map(mp.mpf, ["2e6", "1e6", "5e5"]):
        x = k / kc
        z = k / (2 * KF_AU_STD)
        if not (0 < w < vf * k < C_LIGHT * k and x < 1):
            raise ArithmeticError("expected low-frequency off-shell points in the KM domain")
        d_gas = -(wp_gas**2) / (w * (w + 1j * gam))
        d_km = -(WP_AU**2) / (w * (w + 1j * gam))
        a_gas = (eps_T_bgk_sc(w, k, wp_gas, gam, vf) - 1) / d_gas
        a_km = (eps_Tr_KM(w, k, WP_AU, gam, V_TR_AU) - 1) / d_km
        # Integrate the Boltzmann equation directly at this k and w.
        a_quad = (mp.mpf(3) / 4) * mp.quad(
            lambda t: (1 - t**2) * (w + 1j * gam) / (w + 1j * gam - vf * k * t), [-1, 1]
        )
        s_mermin = (k * vf) ** 2 * (eps_L_mermin_sc(1j * xi, k, wp_gas, gam, vf) - 1) / (3 * wp_gas**2)
        s_km = (k * vf) ** 2 * (eps_L_KM(1j * xi, k, WP_AU, gam, V_L_AU) - 1) / (3 * WP_AU**2)
        s_km_limit = k * vf**2 / (3 * gam * V_L_AU)
        r_km = xi**2 * (eps_Tr_KM(1j * xi, k, WP_AU, gam, V_TR_AU) - 1) / WP_AU**2
        r_bgk = xi**2 * (eps_T_bgk_sc(1j * xi, k, wp_gas, gam, vf) - 1) / wp_gas**2
        r_orb = f_T_static(z)
        if (
            abs(a_gas - a_quad) > mp.mpf("1e-35")
            or abs(a_km - 1 - 1j * x * gam / w) > mp.mpf("1e-32")
            or abs(s_mermin - 1) > mp.mpf("2e-12")
            or abs(s_km / s_km_limit - 1) > mp.mpf("5e-15")
            or max(abs(r_km - x), abs(r_bgk)) > mp.mpf("2e-16")
        ):
            raise ArithmeticError("in-domain dynamic or static test")
        rows.append(
            {
                "k_inv_m": float(k),
                "k_over_kcrit": float(x),
                "w_over_vFk": float(w / (vf * k)),
                "ck_over_w": float(C_LIGHT * k / w),
                "dT_kinetic": float(abs(a_gas - 1)),
                "dT_KM": float(abs(a_km - 1)),
                "angular_quad_abs_error": float(abs(a_gas - a_quad)),
                "R_orbital_over_wp2": float(r_orb),
                "R_KM_over_wp2": float(x),
                "S_KM": float(s_km_limit),
                "S_Mermin_finite_xi_error": float(abs(s_mermin - 1)),
                "S_KM_finite_xi_rel_error": float(abs(s_km / s_km_limit - 1)),
                "R_KM_finite_xi_error_over_wp2": float(abs(r_km - x)),
                "R_kinetic_finite_xi_error_over_wp2": float(abs(r_bgk)),
            }
        )
    return {
        "w_over_gamma": float(w / gam),
        "xi_over_gamma": float(xi / gam),
        "Au": rows,
        "off_shell_path_Au": verify_off_shell_path(),
    }


def discrete_kinetic_ratios(w_over_gamma, k_ell, nodes, weights):
    """Discretize Eq. (2) directly with P g = <g>. No Lindhard functions.

    Nodes are cosines of the polar angle. Legendre weights here sum to
    two. For a longitudinal field solve for every angular value of g,
    with the drive scaled to t. For a transverse field the density
    projection vanishes, and the azimuthal average of p_hat_x^2 is
    (1-t^2)/2. Divide each induced current by its own Drude current.
    """
    d = 1 - 1j * w_over_gamma
    diag = [d + 1j * k_ell * t for t in nodes]
    avg = weights.T / 2
    collision = mp.diag(diag) - mp.ones(len(nodes), 1) * avg
    amplitudes = mp.lu_solve(collision, nodes)
    long_ratio = 3 * d * mp.fsum(avg[i] * t * amplitudes[i] for i, t in enumerate(nodes))
    trans_ratio = 3 * d * mp.fsum(avg[i] * (1 - t**2) / (2 * diag[i]) for i, t in enumerate(nodes))
    return trans_ratio, long_ratio


def verify_off_shell_path():
    """Take w = lambda v_F k as k decreases, without leaving ck > w.

    For j = T,L compare |Delta eps_j / Delta eps_D - 1|, using each
    model's own plasma frequency. Check the complex factors against
    quadrature of the number-conserving kinetic equation before taking
    absolute values.
    """
    vf, gam, wp_gas = VF_AU_STD, GAM_AU, WP_AU_STD
    lam = mp.mpf("0.05")
    grids = {n: mp.gauss_quadrature(n, "legendre") for n in (4, 6, 10)}
    rows = []
    for x in map(mp.mpf, ["1e-2", "1e-3", "1e-4"]):
        k = x * gam / V_TR_AU
        w = lam * vf * k
        if not (0 < w < vf * k < C_LIGHT * k and x < 1):
            raise ArithmeticError("outside low-frequency off-shell range")
        omega = w + 1j * gam
        h, g = vf * k / omega, 1j * gam / omega
        gas_drude = -(wp_gas**2) / (w * omega)
        km_drude = -(WP_AU**2) / (w * omega)
        T = (eps_T_bgk_sc(w, k, wp_gas, gam, vf) - 1) / gas_drude
        L = (eps_L_mermin_sc(w, k, wp_gas, gam, vf) - 1) / gas_drude
        T_km = (eps_Tr_KM(w, k, WP_AU, gam, V_TR_AU) - 1) / km_drude
        L_km = (eps_L_KM(w, k, WP_AU, gam, V_L_AU) - 1) / km_drude
        # Pair the angles t and -t. A0 = h E0, A1 = h^2 E2, A2 = h E2.
        E0 = mp.quad(lambda t: 1 / (1 - (h * t) ** 2), [0, 1])
        E2 = mp.quad(lambda t: t**2 / (1 - (h * t) ** 2), [0, 1])
        T_quad = 3 * (E0 - E2) / 2
        L_quad = 3 * (E2 + g * h**2 * E2**2 / (1 - g * E0))
        err = max(abs(T - T_quad), abs(L - L_quad))
        grid_errors = []
        for n, grid in grids.items():
            Tg, Lg = discrete_kinetic_ratios(w / gam, vf * k / gam, *grid)
            grid_errors.append({"nodes": n, "max_abs_diff": float(max(abs(T - Tg), abs(L - Lg)))})
        if (
            err > mp.mpf("1e-35")
            or grid_errors[-1]["max_abs_diff"] > 1e-35
            or abs(T_km - (1 + 1j * V_TR_AU / (lam * vf))) > mp.mpf("1e-35")
            or abs(L_km - 1 / (1 + 1j * V_L_AU / (lam * vf))) > mp.mpf("1e-35")
        ):
            raise ArithmeticError("off-shell path test")
        rows.append(
            {
                "k_over_kcrit": float(x),
                "w_over_gamma": float(w / gam),
                "dT_kinetic": float(abs(T - 1)),
                "dL_Mermin": float(abs(L - 1)),
                "dT_KM": float(abs(T_km - 1)),
                "dL_KM": float(abs(L_km - 1)),
                "max_angular_quad_abs_error": float(err),
                "direct_collision_solve": grid_errors,
            }
        )
    return {"w_over_vFk": float(lam), "ck_over_w": float(C_LIGHT / (lam * vf)), "rows": rows}


def static_te_split(K, wp, gamma, vtr):
    """Unrestricted Eq. (7) of arXiv:2112.07283v2 in the TE static limit.

    zeta = lim_{xi->0} c K Z_TE(i xi, K) / xi. With k_z = K tan(theta)
    its integrand is regular. For all test cases B > K. Check both pieces
    against a closed primitive, with no cutoff at large k_z.
    """
    kc = gamma / vtr
    B = wp**2 / (kc * C_LIGHT**2)
    cut = mp.acos(K / kc) if K < kc else mp.mpf(0)

    def integrand(theta):
        return (2 / mp.pi) * K / (K + B * mp.cos(theta))

    def primitive(theta):
        t = mp.tan(theta / 2)
        if B > K:
            return (4 * K / mp.pi) * mp.atanh(mp.sqrt((B - K) / (B + K)) * t) / mp.sqrt(B**2 - K**2)
        if B == K:
            return 2 * t / mp.pi
        return (4 * K / mp.pi) * mp.atan(mp.sqrt((K - B) / (K + B)) * t) / mp.sqrt(K**2 - B**2)

    inside = mp.quad(integrand, [0, cut]) if cut else mp.mpf(0)
    outside = mp.quad(integrand, [cut, mp.pi / 2])
    total = inside + outside
    exact_in = primitive(cut)
    exact_out = primitive(mp.pi / 2) - exact_in
    err = max(abs(inside - exact_in), abs(outside - exact_out))
    if err > mp.mpf("1e-30") or not (0 <= inside < total < 1):
        raise ArithmeticError("static TE integral or domain split")

    # Independently use t = |k_z|/K in the original imaginary-frequency
    # impedance at finite xi. This check includes the error of replacing
    # the static limit by xi/gamma = 1e-16. Use eps_c = 1 here.
    xi = gamma * mp.mpf("1e-16")
    ratio = xi / (C_LIGHT * K)
    tcrit = mp.sqrt(max(0, (kc / K) ** 2 - 1))

    def finite_xi(t):
        k = K * mp.sqrt(1 + t**2)
        eps = eps_Tr_KM(1j * xi, k, wp, gamma, vtr)
        return (2 / mp.pi) * mp.sqrt(1 + ratio**2) / (1 + t**2 + ratio**2 * eps)

    breaks = sorted({mp.mpf(0), mp.mpf(1), tcrit, B / K, mp.inf})
    lo = mp.quad(finite_xi, [t for t in breaks if t <= tcrit]) if tcrit else mp.mpf(0)
    hi = mp.quad(finite_xi, [t for t in breaks if t >= tcrit])
    piece_err = max(abs(lo - inside), abs(hi - outside))
    fraction_err = abs(hi / (lo + hi) - outside / total)
    if piece_err > mp.mpf("2e-17") or fraction_err > mp.mpf("1e-12"):
        raise ArithmeticError("direct finite-xi specular impedance")
    return {
        "K_inv_m": float(K),
        "K_over_kcrit": float(K / kc),
        "kz_cut_inv_m": float(mp.sqrt(max(kc**2 - K**2, 0))),
        "zeta_inside": float(inside),
        "zeta_outside": float(outside),
        "outside_fraction": float(outside / total),
        "r_TE_unrestricted": float((total - 1) / (total + 1)),
        "max_piece_error_vs_primitive": float(err),
        "xi_over_gamma": float(xi / gamma),
        "max_piece_finite_xi_abs_diff": float(piece_err),
        "fraction_finite_xi_abs_diff": float(fraction_err),
    }


def verify_specular_domain():
    """The outside fraction is for the impedance integral, not the force."""
    kc = GAM_AU / V_TR_AU
    return {
        "Au": [
            static_te_split(K, WP_AU, GAM_AU, V_TR_AU) for K in [mp.mpf("2e6"), mp.mpf("2e7"), kc, 2 * kc]
        ],
        "Cu": [static_te_split(mp.mpf("20"), WP_CU, GAM_CU, V_TR_CU)],
    }


def verify_km_obstructions():
    out = {}

    # 5a. Kramers-Kronig checks for KM eps^Tr and eps^L (test units, w/gam and k/k_crit)
    # Set wp = 1, gam = 1, vTr = vL = 1, so k_crit = 1.
    wp, gam, v = mp.mpf("1.0"), mp.mpf("1.0"), mp.mpf("1.0")
    for k_val in [mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("2.0")]:
        w0 = mp.mpf("0.7")

        # KM Eq. (27) first line: Re eps^Tr(w0, k) - 1 = (2/pi) PV int_0^inf x Im eps^Tr(x, k)/(x^2 - w0^2) dx - wp^2 v k / (gam w0^2)
        # Subtract the pole using PV int_0^inf g(w0)/(x^2 - w0^2) dx = 0.
        def im_tr(x):
            return wp**2 * (gam - v * k_val) / (x * (x**2 + gam**2))

        # Regularized principal value used in the real-axis KK relation.
        def kk_integrand_tr(x):
            return (x * im_tr(x) - w0 * im_tr(w0)) / (x**2 - w0**2)

        # The last interval extends to infinity.
        kk_rhs = (2 / mp.pi) * mp.quad(
            kk_integrand_tr, [0, w0 / 2, w0, 2 * w0, 10, 100, mp.inf]
        ) - wp**2 * v * k_val / (gam * w0**2)
        kk_lhs = mp.re(eps_Tr_KM(w0, k_val, wp, gam, v) - 1)
        out[f"KK_Tr_k{k_val}_err"] = float(abs(kk_rhs - kk_lhs))

        # Check imaginary-axis representation (KM Eq. (30)):
        xi0 = mp.mpf("0.8")
        ia_rhs = (2 / mp.pi) * mp.quad(
            lambda x: x * im_tr(x) / (x**2 + xi0**2), [0, 1, 10, mp.inf]
        ) + wp**2 * v * k_val / (gam * xi0**2)
        ia_lhs = mp.re(eps_Tr_KM(1j * xi0, k_val, wp, gam, v) - 1)
        out[f"KK_imag_Tr_k{k_val}_err"] = float(abs(ia_rhs - ia_lhs))

        # Check KM eps^L KK (no poles at w=0):
        def im_L(x):
            return mp.im(eps_L_KM(x, k_val, wp, gam, v))

        kkL_rhs = (2 / mp.pi) * mp.quad(
            lambda x: (x * im_L(x) - w0 * im_L(w0)) / (x**2 - w0**2),
            [0, w0 / 2, w0, 2 * w0, 10, 100, mp.inf],
        )
        kkL_lhs = mp.re(eps_L_KM(w0, k_val, wp, gam, v) - 1)
        out[f"KK_L_k{k_val}_err"] = float(abs(kkL_rhs - kkL_lhs))

        # Check transverse f-sum rule with double pole:
        fsum_cont = (2 / mp.pi) * mp.quad(lambda x: x * im_tr(x), [0, 1, 10, mp.inf])
        R_km = wp**2 * v * k_val / gam
        out[f"KM_Tr_spectral_weight_k{k_val}"] = float(fsum_cont)
        out[f"KM_Tr_double_pole_R_k{k_val}"] = float(R_km)
        out[f"KM_Tr_fsum_total_err_k{k_val}"] = float(abs(fsum_cont + R_km - wp**2))
        if (
            mp.sign(fsum_cont) != mp.sign(gam - v * k_val)
            or max(abs(kk_rhs - kk_lhs), abs(ia_rhs - ia_lhs), abs(kkL_rhs - kkL_lhs)) >= mp.mpf("1e-38")
            or abs(fsum_cont + R_km - wp**2) >= mp.mpf("1e-38")
        ):
            raise ArithmeticError(f"dispersion relation or weight balance at k/kcrit = {k_val}")

    # 5b. Known critical wavevector k_crit = gamma / v^Tr for Au and Cu
    k_crit_Au = GAM_AU / V_TR_AU
    k_crit_Cu = GAM_CU / V_TR_CU
    out["Au_k_crit_inv_m"] = float(k_crit_Au)
    out["Au_inv_k_crit_nm"] = float(1e9 / k_crit_Au)
    out["Cu_k_crit_inv_m"] = float(k_crit_Cu)
    out["Cu_inv_k_crit_nm"] = float(1e9 / k_crit_Cu)
    out["Au_B_inv_m"] = float(WP_AU**2 * V_TR_AU / (GAM_AU * C_LIGHT**2))
    out["Cu_B_inv_m"] = float(WP_CU**2 * V_TR_CU / (GAM_CU * C_LIGHT**2))
    out["Au_bL_inv_m"] = float(WP_AU**2 / (GAM_AU * V_L_AU))
    # Static KM diamagnetic susceptibility at k = 1/(500 nm) for Au:
    k_500 = 1 / mp.mpf("500e-9")
    B_Au = WP_AU**2 * V_TR_AU / (GAM_AU * C_LIGHT**2)
    out["Au_KM_mu_inv_minus_1_at_500nm"] = float(B_Au / k_500)
    out["Au_KM_mu_r_at_500nm"] = float(1 / (1 + B_Au / k_500))
    # Unrestricted KM specular model, eps_c = 1. The bulk k_z range is unbounded.
    b_Au = WP_AU**2 / (GAM_AU * V_L_AU)

    def r_TM_KM0(kp, b):
        if kp < b:
            rt = mp.sqrt(b**2 - kp**2)
            lg = mp.log((b + rt) / kp)
            return (mp.pi * rt - 2 * kp * lg) / (mp.pi * rt + 2 * kp * lg)
        elif kp > b:
            rt = mp.sqrt(kp**2 - b**2)
            ac = mp.acos(b / kp)
            return (mp.pi * rt - 2 * kp * ac) / (mp.pi * rt + 2 * kp * ac)
        return (mp.pi - 2) / (mp.pi + 2)

    def r_TE_KM0(kp, B, mu_r=1):
        if kp < B:
            rt = mp.sqrt(B**2 - kp**2)
            lg = mp.log((B + rt) / kp)
            return (2 * mu_r * kp * lg - mp.pi * rt) / (2 * mu_r * kp * lg + mp.pi * rt)
        elif kp > B:
            rt = mp.sqrt(kp**2 - B**2)
            ac = mp.acos(B / kp)
            return (2 * mu_r * kp * ac - mp.pi * rt) / (2 * mu_r * kp * ac + mp.pi * rt)
        return (2 * mu_r - mp.pi) / (2 * mu_r + mp.pi)

    out["Au_rTM_KM_500nm"] = float(r_TM_KM0(k_500, b_Au))
    out["Au_rTE_KM_500nm"] = float(r_TE_KM0(k_500, B_Au, 1))
    out["Au_rTE_plasma_500nm"] = float(
        (k_500 - mp.sqrt(k_500**2 + WP_AU**2 / C_LIGHT**2))
        / (k_500 + mp.sqrt(k_500**2 + WP_AU**2 / C_LIGHT**2))
    )
    out["Au_rTE_KM_50nm"] = float(r_TE_KM0(1 / mp.mpf("50e-9"), B_Au, 1))
    out["Au_rTE_plasma_50nm"] = float(
        (1 / mp.mpf("50e-9") - mp.sqrt((1 / mp.mpf("50e-9")) ** 2 + WP_AU**2 / C_LIGHT**2))
        / (1 / mp.mpf("50e-9") + mp.sqrt((1 / mp.mpf("50e-9")) ** 2 + WP_AU**2 / C_LIGHT**2))
    )

    # 5c. Bare dispersion, in and out of domain. Check Eq. (22) in omega.
    # Dimensionless units: wp = 1 and gam = 0.0357/8.9 for the Au example.
    gam_d = H_GAM_AU_EV / HW_P_AU_EV
    c_over_v = C_LIGHT / V_TR_AU
    instab_rows = []
    for k_over_kcrit_str in ["0.5", "0.99", "1.0", "1.01", "2.0", "10.0", "100.0"]:
        kr = mp.mpf(k_over_kcrit_str)
        k_d = kr * gam_d  # here vTr = 1, so k_crit = gam_d
        ck = c_over_v * k_d
        coeffs = [1, 1j * gam_d, -(1 + ck**2), -1j * (gam_d * ck**2 + k_d)]
        # At k = kcrit the factor (w + i gam) cancels before solving.
        # Only the two real-frequency modes are then physical.
        if kr == 1:
            coeffs = [1, 0, -(1 + ck**2)]
        roots = mp.polyroots(coeffs, maxsteps=200, extraprec=40)
        max_im = max(mp.im(r) for r in roots)
        # Check the original rational dispersion, not just the cleared polynomial.
        res = max(abs(r**2 * eps_Tr_KM(r, k_d, 1, gam_d, 1) - ck**2) / (1 + ck**2) for r in roots)
        growing = sum(mp.im(r) > 0 for r in roots)
        if res > mp.mpf("1e-32") or mp.sign(max_im) != mp.sign(kr - 1) or growing != (2 if kr > 1 else 0):
            raise ArithmeticError(f"bare dispersion at k/kcrit = {kr}")
        # Asymptotic Im w for k near/above k_crit (perturbative around w = sqrt(wp^2 + c^2 k^2)):
        im_as = (k_d - gam_d) / (2 * (1 + ck**2))
        instab_rows.append(
            {
                "k_over_kcrit": float(kr),
                "inv_k_nm": float(1e9 / (kr * k_crit_Au)),
                "max_Im_w_over_wp": float(max_im),
                "max_Im_w_rad_s": float(max_im * WP_AU),
                "pert_Im_w_over_wp": float(im_as),
                "abs_re_w_at_max_Im_eV": float(
                    abs(mp.re(max(roots, key=lambda r: mp.im(r)))) * HW_P_AU_EV
                ),
                "dispersion_residual": float(res),
                "n_growing": growing,
            }
        )
    out["routh_hurwitz_instability_Au"] = instab_rows

    # The familiar maximum of (u-1)/(1 + a u^2) is perturbative.
    # Here u = x and x_star = y at the stationary point of Sec. 3.3.
    a_rh = (c_over_v * gam_d) ** 2
    u_approx = 1 + mp.sqrt(1 + 1 / a_rh)

    def stationary(u):
        return a_rh * u * (u - 2) - 1 - gam_d**2 * (1 + 1 / (2 * a_rh * u)) ** 2

    u_star = mp.findroot(stationary, u_approx)
    x_star = gam_d / (4 * a_rh * u_star)
    k_star = u_star * gam_d
    ck_star = c_over_v * k_star
    roots_star = mp.polyroots(
        [1, 1j * gam_d, -(1 + ck_star**2), -1j * (gam_d * ck_star**2 + k_star)],
        maxsteps=200,
        extraprec=40,
    )
    max_im_star = max(mp.im(r) for r in roots_star)
    if abs(max_im_star - x_star) > mp.mpf("1e-35"):
        raise ArithmeticError("peak does not satisfy the bare dispersion")
    out["routh_hurwitz_bare_peak"] = {
        "a_param": float(a_rh),
        "perturbative_k_star_over_kcrit": float(u_approx),
        "k_star_over_kcrit": float(u_star),
        "inv_k_star_nm": float(1e9 / (u_star * k_crit_Au)),
        "max_Im_w_over_wp": float(max_im_star),
        "max_Im_w_rad_s": float(max_im_star * WP_AU),
        "stationary_vs_polyroots_abs_error_over_wp": float(abs(max_im_star - x_star)),
    }

    # Also test WITH a representative Au interband Lorentz oscillator core eps_c(w) = 1 + g1 / (w1^2 - w^2 - i gam1 w)
    # Illustration only, with eps_c(0) = 5.0. No fit to optical data is implied.
    w1_c = mp.mpf("3.5") / HW_P_AU_EV
    gam1_c = mp.mpf("1.0") / HW_P_AU_EV
    g1_c = mp.mpf("4.0") * w1_c**2

    def eps_c_au(w_d):
        return 1 + g1_c / (w1_c**2 - w_d**2 - 1j * gam1_c * w_d)

    # Exact degree-5 dispersion polynomial w^2 eps_KM^Tr(w, k) - c^2 k^2 = 0 WITH Lorentz core eps_c(w)
    def pmul(p, q):
        r = [mp.mpc(0)] * (len(p) + len(q) - 1)
        for i, ai in enumerate(p):
            for j, bj in enumerate(q):
                r[i + j] += ai * bj
        return r

    def padd(p, q):
        n = max(len(p), len(q))
        p = [mp.mpc(0)] * (n - len(p)) + p
        q = [mp.mpc(0)] * (n - len(q)) + q
        return [ai + bi for ai, bi in zip(p, q)]

    core_poly_rows = []
    for kr_str in ["0.5", "1.0", "5.0", "10.0", "15.0", "20.0", "50.0"]:
        kr = mp.mpf(kr_str)
        k_d = kr * gam_d
        ck = c_over_v * k_d
        Lp = [mp.mpc(-1), -1j * gam1_c, w1_c**2]
        Wp = [mp.mpc(1), 1j * gam_d]
        poly5 = padd(
            padd(pmul(pmul([mp.mpc(1), 0, 0], Wp), Lp), pmul([mp.mpc(g1_c), 0, 0], Wp)),
            padd([-ai for ai in pmul([mp.mpc(1), 1j * k_d], Lp)], [-(ck**2) * ai for ai in pmul(Wp, Lp)]),
        )
        if kr == 1:
            # Cancel the same linear factor as in the bare problem.
            poly5 = padd(pmul([1, 0, -(1 + ck**2)], Lp), [g1_c, 0, 0])
        rts5 = mp.polyroots(poly5, maxsteps=300, extraprec=60)
        mi5 = max(mp.im(r) for r in rts5)
        res5 = max(abs(mp.polyval(poly5, r)) for r in rts5)
        disp_res = max(
            abs(r**2 * eps_Tr_KM(r, k_d, 1, gam_d, 1, eps_c_au(r)) - ck**2) / (1 + ck**2) for r in rts5
        )
        if disp_res > mp.mpf("1e-30"):
            raise ArithmeticError(f"core dispersion at k/kcrit = {kr}")
        core_poly_rows.append(
            {
                "k_over_kcrit": float(kr),
                "max_Im_w_over_wp": float(mi5),
                "max_Im_w_rad_s": float(mi5 * WP_AU),
                "degree_after_cancellation": len(poly5) - 1,
                "max_poly_residual": float(res5),
                "dispersion_residual": float(disp_res),
            }
        )
    out["core_electron_degree5_instability"] = core_poly_rows

    # Specular surface impedance Re Z_TE(hbar w = 0.01 eV, k_perp) WITH Lorentz core eps_c(w)
    wd_z = mp.mpf("0.01") / HW_P_AU_EV
    ec_z = eps_c_au(wd_z)
    zte_core_rows = []
    for kpr_str in ["0.2", "0.5", "0.7", "1.0"]:
        kpr = mp.mpf(kpr_str)
        kps = c_over_v * kpr * gam_d

        def ig_zte(t):
            ks = kps * mp.cosh(t)
            kd_loc = ks / c_over_v
            epsT = ec_z - (1 / (wd_z * (wd_z + 1j * gam_d))) * (1 + 1j * kd_loc / wd_z)
            return ks / (ks**2 - wd_z**2 * epsT)

        # k = K cosh(t), split at the known total-k threshold.
        # The tail maps to a finite interval under y = exp(-t).
        t_cut = mp.acosh(1 / kpr) if kpr < 1 else mp.mpf(0)
        z_in = (-2j * wd_z / mp.pi) * mp.quad(ig_zte, [0, t_cut]) if t_cut else 0
        z_out = (-2j * wd_z / mp.pi) * mp.quad(lambda y: ig_zte(-mp.log(y)) / y, [0, mp.exp(-t_cut)])
        Z_te = z_in + z_out
        unsplit = (-2j * wd_z / mp.pi) * mp.quad(ig_zte, [0, 2, 10, 40, mp.inf])
        if abs(unsplit - Z_te) > mp.mpf("1e-32"):
            raise ArithmeticError(f"impedance split at K/kcrit = {kpr}")
        zte_core_rows.append(
            {
                "kp_over_kcrit": float(kpr),
                "Re_Z_TE_inside": float(mp.re(z_in)),
                "Re_Z_TE_outside": float(mp.re(z_out)),
                "Re_Z_TE": float(mp.re(Z_te)),
                "split_vs_unsplit_abs_error": float(abs(unsplit - Z_te)),
                "Im_Z_TE": float(mp.im(Z_te)),
            }
        )
    out["core_electron_Z_TE_0p01eV"] = zte_core_rows

    # At k > kcrit check low-frequency loss and compare with loss on the light line.
    core_checks = []
    for kr_str in ["2.0", "10.0", "50.0"]:
        kr = mp.mpf(kr_str)
        k_d = kr * gam_d
        w_low = mp.mpf("0.01") / HW_P_AU_EV
        im_low = mp.im(eps_Tr_KM(w_low, k_d, 1, gam_d, 1, eps_c_au(w_low)))
        w_light = c_over_v * k_d
        im_light = mp.im(eps_Tr_KM(w_light, k_d, 1, gam_d, 1, eps_c_au(w_light)))
        core_checks.append(
            {
                "k_over_kcrit": float(kr),
                "hbar_ck_eV": float(w_light * HW_P_AU_EV),
                "Im_epsTr_at_0p01eV": float(im_low),
                "Im_epsTr_at_lightline": float(im_light),
                "Im_eps_c_at_lightline": float(mp.im(eps_c_au(w_light))),
                "Im_Delta_epsTr_at_lightline": float(mp.im(eps_Tr_KM(w_light, k_d, 1, gam_d, 1, 1))),
            }
        )
    out["core_electron_passivity_check"] = core_checks

    # Uehling vacuum polarization correction at k = 10^6 m^-1
    lam_C = HBAR / (M_E * C_LIGHT)
    out["QED_vac_Uehling_k1e6"] = float(-ALPHA_QED * (mp.mpf("1e6") * lam_C) ** 2 / (15 * mp.pi))

    # 5d. Verify 3D Fourier transform of k * exp(-a k) -> (3 a^2 - r^2)/(pi^2 (r^2 + a^2)^3) -> -1/(pi^2 r^4)
    # Using radial integral: (1/(2 pi^2 r)) int_0^inf k^2 e^{-a k} sin(k r) dk
    r_ft = mp.mpf("2.0")
    a_ft = mp.mpf("0.5")
    ft_num = (1 / (2 * mp.pi**2 * r_ft)) * mp.quad(
        lambda k: k**2 * mp.exp(-a_ft * k) * mp.sin(k * r_ft), [0, mp.inf]
    )
    ft_ex = (3 * a_ft**2 - r_ft**2) / (mp.pi**2 * (r_ft**2 + a_ft**2) ** 3)
    out["FT_abs_k_check_err"] = float(abs(ft_num - ft_ex))
    out["FT_abs_k_a0_limit"] = float(-1 / (mp.pi**2 * r_ft**4))

    return out


# ==============================================================================
# 6. Cu comparison using the extrapolated specular half-space
# ==============================================================================
def local_slab_rTE(wd, K, model):
    """Cu finite plate, arXiv:2611.25856v2, Eqs. (24)-(27)."""
    kd = wd / C_LIGHT
    q = mp.sqrt(K**2 - kd**2)
    if model == "drude":
        eps = 1 - WP_CU**2 / (wd * (wd + 1j * GAM_CU))
    elif model == "plasma":
        eps = 1 - WP_CU**2 / wd**2
    else:
        raise ValueError(model)
    p = mp.sqrt(K**2 - eps * kd**2)
    if mp.re(p) < 0:
        p = -p
    return (q**2 - p**2) / (q**2 + p**2 + 2 * p * q / mp.tanh(p * D_CU_PLATE))


def cu_specular_rTE(wd):
    """Unrestricted KM half-space coefficient for use in the field integral.

    k_z = K sinh(t) gives the rational integrand k/(k^2 + b k + d),
    k = K cosh(t). Partial fractions and y = tanh(t/2) evaluate it
    without nested adaptive quadrature. The two factors have Re(K+lambda)
    positive in these examples. This is a formal response of the extended
    model, not an assertion of stable real-frequency dynamics.
    """
    kd = wd / C_LIGHT
    b = (WP_CU / C_LIGHT) ** 2 * (1j * V_TR_CU) / (wd + 1j * GAM_CU)
    d = (WP_CU / C_LIGHT) ** 2 * wd / (wd + 1j * GAM_CU) - kd**2
    plus = (b + mp.sqrt(b**2 - 4 * d)) / 2
    minus = d / plus  # stable also at wd = 0

    def r_TE(K):
        def J(lam):
            # integral_0^inf dt / (K cosh(t) + lam)
            ratio = mp.sqrt((K - lam) / (K + lam))
            value = mp.atan(ratio) / ratio if ratio else mp.mpf(1)
            return 2 * value / (K + lam)

        q = mp.sqrt(K**2 - kd**2)
        zeta = (2 * q / mp.pi) * (plus * J(plus) - minus * J(minus)) / (plus - minus)
        return (zeta - 1) / (zeta + 1)

    return r_TE


def cu_specular_direct(wd, K, tmax=45):
    """Direct specular integral without partial fractions, k_z = K sinh(t)."""
    kd = wd / C_LIGHT
    q = mp.sqrt(K**2 - kd**2)

    def integrand(t):
        k = K * mp.cosh(t)
        eps = eps_Tr_KM(wd, k, WP_CU, GAM_CU, V_TR_CU)
        return k / (k**2 - eps * kd**2)

    I_kz = 2 * mp.quad(integrand, [0, min(5, tmax / 2), tmax])
    zeta = q * I_kz / mp.pi
    return (zeta - 1) / (zeta + 1)


def cu_field(wd, h, distance, reflection, cutoff=40):
    """Eq. (25) using reflection(K) and 2 h K_max = cutoff."""
    kd = wd / C_LIGHT
    kmax = cutoff / (2 * h)
    pref = -MU_0 * mp.mpf("2.98e-3") / (4 * mp.pi)

    def integrand(K):
        q = mp.sqrt(K**2 - kd**2)
        return K**2 * mp.besselj(1, K * distance) * reflection(K) * mp.exp(-2 * h * q)

    return pref * mp.quad(integrand, [kd, kmax / 10, kmax / 3, kmax])


def verify_dhital_2026():
    """Conditional Cu comparison. See Sec. 3.6 and arXiv:2611.25856v2.

    Drude and plasma use a local 2.5 cm slab. KM uses the specular
    half-space with an extrapolation to all kz. Compare the frequency-
    dependent field with the approximation using static r_TE.
    """
    out = {}
    wd_50 = 100 * mp.pi
    kp = mp.mpf(20)
    response = cu_specular_rTE(wd_50)
    static = cu_specular_rTE(mp.mpf(0))
    rs_km = response(kp)
    rs_static = static(kp)
    out["Cu_50Hz_kp20_rs_KM"] = [float(mp.re(rs_km)), float(mp.im(rs_km))]
    out["Cu_50Hz_kp20_rs_KM_static"] = float(mp.re(rs_static))
    out["Cu_50Hz_kp20_rs_KM_diff"] = float(abs(rs_km - rs_static))
    # Independent k_z integral near the lower end, in the main lobe and
    # at larger K of the oscillatory field integral.
    errors = []
    for K in map(mp.mpf, ["1e-5", "20", "200"]):
        direct = cu_specular_direct(wd_50, K, 85)
        err = abs(response(K) - direct)
        if err > mp.mpf("1e-29"):
            raise ArithmeticError("Cu half-space partial fractions")
        errors.append({"K_inv_m": float(K), "tmax": 85, "abs_error": float(err)})
    out["Cu_specular_quadrature_vs_partial_fractions"] = errors

    # Independent low-frequency Drude half-space benchmark.
    p = mp.sqrt(kp**2 - 1j * MU_0 * SIGMA_CU * wd_50)
    r = (kp - p) / (kp + p)
    out["Cu_50Hz_kp20_rs_Drude_halfspace"] = [float(mp.re(r)), float(mp.im(r))]

    cases = []
    for fd, h_mm, x_mm in [(50, 42, 42), (50, 62, 42), (12, 42, 42)]:
        wd = 2 * mp.pi * fd
        h = mp.mpf(h_mm) * mp.mpf("1e-3")
        x = mp.mpf(x_mm) * mp.mpf("1e-3")
        B_drude = cu_field(wd, h, x, lambda K: local_slab_rTE(wd, K, "drude"))
        B_plasma = cu_field(wd, h, x, lambda K: local_slab_rTE(wd, K, "plasma"))
        B_km = cu_field(wd, h, x, cu_specular_rTE(wd))
        B_km_static = cu_field(wd, h, x, static)
        cases.append(
            {
                "fd_Hz": fd,
                "h_mm": h_mm,
                "x_mm": x_mm,
                "B_drude_nT": [float(mp.re(B_drude) * 1e9), float(mp.im(B_drude) * 1e9)],
                "B_drude_abs_nT": float(abs(B_drude) * 1e9),
                "B_drude_phase_deg": float(mp.arg(B_drude) * 180 / mp.pi),
                "B_plasma_abs_nT": float(abs(B_plasma) * 1e9),
                "B_plasma_phase_deg": float(mp.arg(B_plasma) * 180 / mp.pi),
                "B_KM_abs_nT": float(abs(B_km) * 1e9),
                "B_KM_phase_deg": float(mp.arg(B_km) * 180 / mp.pi),
                "B_KM_static_abs_nT": float(abs(B_km_static) * 1e9),
                "B_KM_static_rel_complex_error": float(abs(B_km_static / B_km - 1)),
                "KM_vs_plasma_rel_diff": float(abs(B_km - B_plasma) / abs(B_plasma)),
                "plasma_over_drude_mag": float(abs(B_plasma) / abs(B_drude)),
            }
        )
    out["dhital_2026_cases"] = cases
    return out


# ==============================================================================
# 7. Precision, mesh, cutoff and surface-integral checks
# ==============================================================================
def verify_convergence():
    out = {}
    # 7a. Lindhard transverse f-sum rule vs working precision dps
    prec_rows = []
    for dps in [15, 25, 40, 60]:
        with mp.workdps(dps):
            zz = mp.mpf("0.8")
            IT = mp.quad(
                lambda u: (
                    (3 * mp.pi * (1 - u**2 - zz**2) / 4)
                    if u + zz < 1
                    else (3 * mp.pi * (1 - (zz - u) ** 2) ** 2 / (32 * zz * u))
                ),
                [0, 1 - zz, 1 + zz],
            )
            fT0 = f_T_static(zz)
            prec_rows.append({"dps": dps, "err": float(abs(2 * IT / mp.pi + fT0 - 1))})
    out["lindhard_fsum_dps_conv"] = prec_rows

    # 7b. Complex-field cutoff convergence for the first Cu example.
    wd = 100 * mp.pi
    h = mp.mpf("0.042")
    x = mp.mpf("0.042")
    cut_rows = []
    vals = []
    for mult in [15, 25, 40, 60]:
        val = cu_field(wd, h, x, lambda K: local_slab_rTE(wd, K, "drude"), mult)
        vals.append(val)
        cut_rows.append(
            {
                "kmax_times_2h": mult,
                "abs_B_nT": float(abs(val) * 1e9),
                "phase_deg": float(mp.arg(val) * 180 / mp.pi),
            }
        )
    for i, r in enumerate(cut_rows):
        r["rel_diff_from_60"] = float(abs(vals[i] - vals[-1]) / abs(vals[-1]))
    out["dhital_cutoff_conv"] = cut_rows
    km_40 = cu_field(wd, h, x, cu_specular_rTE(wd), 40)
    km_60 = cu_field(wd, h, x, cu_specular_rTE(wd), 60)
    out["KM_field_40_vs_60_rel_diff"] = float(abs(km_40 / km_60 - 1))
    out["KM_field_40_vs_60_phase_diff_deg"] = float(abs(mp.arg(km_40 / km_60)) * 180 / mp.pi)

    # 7c. Cutoff convergence for the direct k_z integral.
    kp = mp.mpf("20.0")
    t_rows = []
    tvals = []
    for tmax in [10, 20, 30, 45]:
        rs = cu_specular_direct(wd, kp, tmax)
        tvals.append(rs)
        t_rows.append({"tmax": tmax, "re_rs": float(mp.re(rs)), "im_rs": float(mp.im(rs))})
    for i, r in enumerate(t_rows):
        r["diff_from_45"] = float(abs(tvals[i] - tvals[-1]))
    out["km_impedance_tmax_conv"] = t_rows

    # 7d. Clean specular and gauge-truncation checks. Split at z=1 where
    # the logarithmic derivatives of the static Lindhard function change.
    chi_L_abs = (ALPHA_QED / (3 * mp.pi)) * (VF_AU_STD / C_LIGHT)
    zp = mp.mpf("1e-4")
    edge = mp.sqrt(1 - zp**2)

    def zn(u):
        return mp.sqrt(zp**2 + u**2)

    def spec_theta(theta):
        z = zp / mp.cos(theta)
        return 1 / (1 + chi_L_abs * f_T_static(z) / z**2)

    norm = (2 / mp.pi) * mp.quad(spec_theta, [0, mp.acos(zp), mp.pi / 2])
    r_spec = (norm - 1) / (norm + 1)
    # Independent direct integration in u = k_z/(2 k_F).
    norm2 = (2 * zp / mp.pi) * mp.quad(
        lambda u: 1 / (zp**2 + u**2 + chi_L_abs * f_T_static(zn(u))), [0, zp, edge, mp.inf]
    )
    if abs(norm2 - norm) > mp.mpf("1e-30"):
        raise ArithmeticError("specular Lindhard change of variables")
    I_rs_trunc = mp.quad(lambda u: f_T_static(zn(u)) / (zp**2 + u**2), [0, edge, mp.inf]) / mp.pi
    I_rs_zero = mp.quad(lambda u: f_T_static(u) / u**2, [0, 1, mp.inf]) / mp.pi
    if abs(I_rs_zero - 3 * mp.pi / 16) > mp.mpf("1e-30"):
        raise ArithmeticError("static kernel integral")
    out["lindhard_halfspace"] = {
        "zp": float(zp),
        "kp_inv_m": float(2 * KF_AU_STD * zp),
        "r_TE_spec_clean_lindhard": float(r_spec),
        "spec_norm_two_integrals_abs_error": float(abs(norm - norm2)),
        "chi_L_over_2": float(-chi_L_abs / 2),
        "I_rs_trunc_at_zp": float(I_rs_trunc),
        "I_rs_trunc_at_0": float(I_rs_zero),
        "exact_3pi_over_16": float(3 * mp.pi / 16),
        "I_rs_zero_vs_3pi16_err": float(abs(I_rs_zero - 3 * mp.pi / 16)),
        "rs_series_sum_err": float(
            abs(
                mp.nsum(lambda k: 1 / ((2 * k - 3) * (2 * k - 1) ** 2 * (2 * k + 1)), [2, mp.inf])
                - (mp.mpf(1) / 3 - mp.pi**2 / 32)
            )
        ),
        "spurious_alpha_minus_kp_inv_m": float(2 * KF_AU_STD * chi_L_abs * I_rs_trunc),
    }

    return out


def compare_data(new, saved, path=""):
    """Check all fields. Allow rounding differences on different platforms."""
    if isinstance(new, dict):
        if new.keys() != saved.keys():
            raise ValueError(f"{path}: different fields: {new.keys() ^ saved.keys()}")
        for key, child in new.items():
            compare_data(child, saved[key], path + "/" + key)
    elif isinstance(new, list):
        if len(new) != len(saved):
            raise ValueError(f"{path}: different lengths")
        for i, child in enumerate(new):
            compare_data(child, saved[i], f"{path}/{i}")
    elif isinstance(new, float):
        # NumPy integration uses finite differences and double precision.
        # Tiny roundoff residuals can vanish on another platform.
        rtol, atol = (1e-7, 5e-11) if path.startswith("/graphene_2p1/") else (2e-10, 1e-28)
        if not math.isclose(new, saved, rel_tol=rtol, abs_tol=atol):
            raise ValueError(f"{path}: {new} differs from {saved}")
    elif new != saved:
        raise ValueError(f"{path}: {new} differs from {saved}")


def print_domain_results(data):
    """Display the main numerical comparisons after the short check."""
    inside = data["inside_domain"]
    bulk = data["km_obstructions"]
    print(f"Au bulk inside the cutoff at w/gamma = {inside['w_over_gamma']:g}")
    print("  k [1/m]     k/kcrit   dT kinetic    dT KM     S_L KM")
    for row in inside["Au"]:
        print(
            f"  {row['k_inv_m']:.2e}  {row['k_over_kcrit']:.6f}   "
            f"{row['dT_kinetic']:.4e}  {row['dT_KM']:7.3f}   {row['S_KM']:.6f}"
        )
    print(f"Au off-shell path at w/(vF k) = {inside['off_shell_path_Au']['w_over_vFk']:g}")
    for row in inside["off_shell_path_Au"]["rows"]:
        print(
            f"  k/kcrit = {row['k_over_kcrit']:.0e}   "
            f"dL Mermin = {row['dL_Mermin']:.5g}   dL KM = {row['dL_KM']:.6f}"
        )
    print("Au bare Maxwell modes and conduction weights (x > 1 extrapolates the law)")
    for row in bulk["routh_hurwitz_instability_Au"]:
        x = row["k_over_kcrit"]
        if x in (0.5, 1.0, 2.0):
            R = bulk[f"KM_Tr_double_pole_R_k{x}"]
            W = bulk[f"KM_Tr_spectral_weight_k{x}"]
            print(
                f"  x = {x:.1f}   (R,W)/wp^2 = ({R:.1f},{W:+.1f})   "
                f"max Im w = {row['max_Im_w_rad_s']:+.3e} 1/s   growing = {row['n_growing']}"
            )
    print("Fraction of the unrestricted static TE impedance integral above the cutoff")
    for metal, rows in data["specular_domain"].items():
        for row in rows:
            print(f"  {metal}   K = {row['K_inv_m']:.5g} 1/m   fraction = {row['outside_fraction']:.2%}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--check",
        action="store_true",
        help="compare all checks with verification_data.json without rewriting it",
    )
    mode.add_argument(
        "--check-domain",
        action="store_true",
        help="compare just the cutoff, bulk and impedance checks (mpmath only)",
    )
    args = parser.parse_args()
    t0 = time.time()

    def run_sec(name, fn):
        ts = time.time()
        res = fn()
        print(f"[done] {name} ({time.time() - ts:.2f}s)", flush=True)
        return res

    data = {
        "parameters": {
            "dps": mp.mp.dps,
            "Au_hw_p_eV": float(HW_P_AU_EV),
            "Au_h_gam_eV": float(H_GAM_AU_EV),
            "Au_vF_KM_m_s": float(VF_AU_KM),
            "Au_vTr_KM_m_s": float(V_TR_AU),
            "Au_vL_KM_m_s": float(V_L_AU),
            "Au_EF_std_eV": float(EF_AU_STD_EV),
            "Au_vF_std_m_s": float(VF_AU_STD),
            "Cu_wp_rad_s": float(WP_CU),
            "Cu_gam_rad_s": float(GAM_CU),
            "Cu_vF_KM_m_s": float(VF_CU_KM),
            "Cu_vTr_KM_m_s": float(V_TR_CU),
        },
    }
    tests = [
        ("boltzmann", verify_boltzmann),
        ("lindhard", verify_lindhard),
        ("qed_3p1", verify_qed_3p1),
        ("graphene_2p1", verify_graphene_2p1),
        ("inside_domain", verify_inside_domain),
        ("specular_domain", verify_specular_domain),
        ("km_obstructions", verify_km_obstructions),
        ("dhital_2026", verify_dhital_2026),
        ("convergence", verify_convergence),
    ]
    domain_tests = {"inside_domain", "specular_domain", "km_obstructions"}
    for name, fn in tests:
        if not args.check_domain or name in domain_tests:
            data[name] = run_sec(name, fn)
    if args.check or args.check_domain:
        saved = json.loads(DATA_PATH.read_text(encoding="utf-8"))
        if args.check_domain:
            saved = {key: saved[key] for key in data}
        compare_data(data, saved)
        if args.check_domain:
            print_domain_results(data)
        label = "Domain checks" if args.check_domain else "All checks"
        print(f"{label} matched {DATA_PATH.name} within tolerances.")
    else:
        DATA_PATH.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"Wrote {DATA_PATH.name}.")
    print(f"Elapsed {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
