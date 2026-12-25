#!/usr/bin/env python3
"""
Reproducible arbitrary-precision verification script for PC-001237:
"First-principles QED or kinetic-theory derivation of off-mass-shell 3D
nonlocal permittivities in metals"

Verifies:
1. Semiclassical Boltzmann-BGK, particle-number-conserving Mermin (L & Tr),
   and momentum-conserving Boltzmann (L & Tr) exact formulas against direct
   angular quadrature and asymptotic expansions (diffusive, ballistic, high-w).
2. 3D quantum Lindhard/RPA f_L(z,u) and f_T(z,u) at T=0 and finite T
   (Maldague integral), exact imaginary parts, Landau diamagnetism limit,
   longitudinal & transverse f-sum rules (z < 1, z = 1, z > 1), and
   compressibility sum rule.
3. Exact (3+1)D finite-(T, mu) one-loop QED polarization tensor (matter part):
   Ward identity, exact Debye/TF mass, static magnetic susceptibility
   chi_QED = +(2 alpha / (3 pi)) arsinh(p_F / (m c)) (reducing to chi_P + chi_L
   in the NR limit), HTL limit, and massless 3D Dirac/Weyl log diamagnetism
   with explicit velocity-factor check.
4. Exact (2+1)D Dirac graphene polarization tensor check: T=0, mu=0
   (arXiv:2305.16762), T=0, mu>0 (exact vanishing of static orbital
   susceptibility for v_F k < 2 mu), and T>0, mu=0 (McClure diamagnetism).
5. Klimchitskaya-Mostepanenko (KM) 3D ansatz (arXiv:2112.07283, Eq. (7)):
   - Exact Kramers-Kronig identity verification (both eps^Tr with double+simple
     poles and eps^L without poles) + imaginary-axis representation.
   - Passivity violation: Im[Delta eps^Tr_KM(w,k)] < 0 for ALL w > 0 when
     k > k_crit = gamma / v^Tr; Lehmann bound R_KM(k) > wp^2 violation;
     persistence with realistic Au multi-oscillator core permittivity eps_c(w).
   - Dynamic instability: exact Routh-Hurwitz cubic criterion and complex UHP
     poles (Im omega > 0) of eps^Tr_KM(w,k) w^2 - c^2 k^2 = 0 for k > k_crit.
   - Compressibility & static screening & transverse f-sum spectral-weight check.
   - 3D Fourier transform of |k| verifying -1/(pi^2 r^4) kernel tail.
6. Lifshitz zero-Matsubara reflection coefficients r_TE(0, k_perp), r_TM(0, k_perp)
   (specular impedance integral + closed-form KM Eqs. (13)-(20) + diffuse
   Wiener-Hopf bound) and comparison of Drude, plasma, and KM 3D ansatz on the
   Dhital et al. (2026, arXiv:2611.25856) Cu oscillating-magnetic-dipole setup.
7. Quadrature/mesh/precision convergence checks (including one refinement step
   beyond the relied-upon value).
"""

import json
import math
import time
import mpmath as mp

mp.mp.dps = 40

# Physical constants (SI, exact 2019 definitions)
C_LIGHT = mp.mpf("299792458")
HBAR = mp.mpf("1.054571817e-34")
E_CHG = mp.mpf("1.602176634e-19")
M_E = mp.mpf("9.1093837015e-31")
K_B = mp.mpf("1.380649e-23")
EPS_0 = mp.mpf("8.8541878128e-12")
MU_0 = 1 / (EPS_0 * C_LIGHT**2)
ALPHA_QED = E_CHG**2 / (4 * mp.pi * EPS_0 * HBAR * C_LIGHT)

# Au parameters from KM (arXiv:2112.07283, Sec. IV, Eq. (32))
HW_P_AU_EV = mp.mpf("8.9")
H_GAM_AU_EV = mp.mpf("0.0357")
WP_AU = HW_P_AU_EV * E_CHG / HBAR
GAM_AU = H_GAM_AU_EV * E_CHG / HBAR
VF_AU_KM = mp.sqrt(2 * HW_P_AU_EV * E_CHG / M_E)  # KM Eq. (32): 1.77e6 m/s
V_TR_AU = mp.mpf("1.5") * VF_AU_KM
V_L_AU = mp.mpf("1.5") * VF_AU_KM
# Standard free-electron Au (E_F = 5.53 eV, v_F = 1.39e6 m/s) for comparison
EF_AU_STD_EV = mp.mpf("5.53")
VF_AU_STD = mp.sqrt(2 * EF_AU_STD_EV * E_CHG / M_E)
KF_AU_STD = M_E * VF_AU_STD / HBAR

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
def f_L_sc(u):
    """Semiclassical (z -> 0) longitudinal Lindhard function f_L(0, u), Im u > 0."""
    return 1 - (u / 2) * mp.log((u + 1) / (u - 1))


def f_T_sc(u):
    """Semiclassical (z -> 0) transverse Lindhard function f_T(0, u), Im u > 0."""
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
    # Note: 1 - (i gamma/(vF k)) A_0 = 1 - (i gamma/(vF k)) A_0
    # Let us compute A_0, A_1, A_2 from exact log (with Im up > 0):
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
    # Note j = e g(E_F) vF g1, and eps_0 wp^2 = e^2 g(E_F) vF^2 / 3 => sigma_L = 3 wp^2 * (i/(vF k)) * g1_over_S
    # Check continuity: w * g0 == vF * k * g1 !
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

    # Non-conserving BGK violates continuity!
    eps_L_bgk_bad = eps_L_bgk_noncons(w, k, wp, gamma, vF)
    out["bgk_noncons_continuity_rel_err"] = float(abs(w * A1_q - vF * k * A2_q) / abs(vF * k * A2_q))
    out["bgk_noncons_static_div_test"] = float(abs(eps_L_bgk_noncons(mp.mpf("1e-8"), k, wp, gamma, vF)) * mp.mpf("1e-8"))

    # Momentum-conserving longitudinal continuity check & sound-wave limit
    eps_L_mc, mc_cont_err = eps_L_mc_sc(w, k, wp, gamma, vF)
    out["mc_L_continuity_rel_err"] = float(mc_cont_err)
    # Check diffusive limit of Mermin L: w << vF k << gamma
    kd = mp.mpf("1e-4")
    wd = mp.mpf("1e-7")
    D = vF**2 / (3 * gamma)
    kTF2 = 3 * wp**2 / vF**2
    eps_M_diff = eps_L_mermin_sc(wd, kd, wp, gamma, vF)
    eps_M_diff_as = 1 + (kTF2 / kd**2) * (D * kd**2) / (D * kd**2 - 1j * wd)
    out["mermin_L_diffusive_rel_err"] = float(abs((eps_M_diff - 1) - (eps_M_diff_as - 1)) / abs(eps_M_diff_as - 1))

    # Check ballistic quasistatic limit: w << gamma << vF k
    kb = mp.mpf("10.0")
    wb = mp.mpf("1e-6")
    gamb = mp.mpf("1e-3")
    eps_L_bal = eps_L_mermin_sc(wb, kb, wp, gamb, vF)
    eps_L_bal_as = 1 + (3 * wp**2 / (vF**2 * kb**2)) * (1 + 1j * mp.pi * wb / (2 * vF * kb))
    out["mermin_L_ballistic_re_rel_err"] = float(abs(mp.re(eps_L_bal - eps_L_bal_as)) / mp.re(eps_L_bal_as))
    out["mermin_L_ballistic_im_rel_err"] = float(abs(mp.im(eps_L_bal - eps_L_bal_as)) / mp.im(eps_L_bal_as))

    # Check transverse BGK diffusive limit (vF k << gamma, w -> 0):
    eps_T_diff = eps_T_bgk_sc(wd, kd, wp, gamma, vF)
    ell = vF / gamma
    eps_T_diff_as = 1 + (1j * wp**2 / (wd * gamma)) * (1 - kd**2 * ell**2 / 5)
    out["bgk_Tr_diffusive_im_rel_err"] = float(abs(mp.im(eps_T_diff - eps_T_diff_as)) / mp.im(eps_T_diff_as))

    # Check transverse BGK ballistic (anomalous skin effect) limit (w << gamma << vF k):
    eps_T_bal = eps_T_bgk_sc(wb, kb, wp, gamb, vF)
    eps_T_bal_as = 1 + (1j * 3 * mp.pi * wp**2 / (4 * wb * vF * kb)) * (1 - 4 * gamb / (mp.pi * vF * kb))
    out["bgk_Tr_ballistic_im_rel_err"] = float(abs(mp.im(eps_T_bal - eps_T_bal_as)) / mp.im(eps_T_bal_as))

    # Check momentum-conserving Tr viscous pole (vF k << gamma, w -> 0):
    nu = vF**2 / (5 * gamma)
    eps_T_mc_d = eps_T_mc_sc(mp.mpf("1e-12"), kd, wp, gamma, vF)
    eps_T_mc_as = 1 + 1j * wp**2 / (mp.mpf("1e-12") * nu * kd**2)
    out["mc_Tr_viscous_im_rel_err"] = float(abs(mp.im(eps_T_mc_d - eps_T_mc_as)) / mp.im(eps_T_mc_as))

    # Check momentum-conserving Tr at k -> 0 (exact lossless plasma!)
    eps_T_mc_k0 = eps_T_mc_sc(mp.mpf("0.3"), mp.mpf("1e-6"), wp, gamma, vF)
    eps_pl = 1 - wp**2 / mp.mpf("0.3") ** 2
    out["mc_Tr_k0_plasma_rel_err"] = float(abs(eps_T_mc_k0 - eps_pl) / abs(eps_pl))

    # Check momentum-conserving Tr in ballistic regime (gamma << vF k): matches Pippard!
    eps_T_mc_b = eps_T_mc_sc(wb, kb, wp, gamb, vF)
    eps_T_pip = 1 + 1j * 3 * mp.pi * wp**2 / (4 * wb * vF * kb)
    out["mc_Tr_ballistic_im_rel_err"] = float(abs(mp.im(eps_T_mc_b - eps_T_pip)) / mp.im(eps_T_pip))

    # Check high-frequency / on-shell expansion (vF k << |w + i gamma|)
    wh = mp.mpf("5.0")
    kh = mp.mpf("0.01")
    eps_T_hi = eps_T_bgk_sc(wh, kh, wp, gamma, vF)
    eps_T_hi_as = 1 - wp**2 / (wh * (wh + 1j * gamma)) * (1 + vF**2 * kh**2 / (5 * (wh + 1j * gamma) ** 2))
    out["bgk_Tr_highw_err_vs_k4"] = float(abs(eps_T_hi - eps_T_hi_as))

    eps_L_hi = eps_L_mermin_sc(wh, kh, wp, gamma, vF)
    # Exact O(k^2) coefficient in Mermin L: (3 vF^2 k^2 / (5 (w+i gam)^2)) * [1 - (4/9) i gamma / (w+i gam)]?
    # Let's check exact: f_L(up) = -1/(3 up^2) - 1/(5 up^4) - ...
    # Mermin: (3 wp^2/(vF^2 k^2)) * (1 + i gam/w) f_L / (1 + i gam f_L / w)
    #   = -wp^2/(w(w+i gam)) * [1 + (3/5)/up^2 + ...] / [1 - (i gam/(3 w))/up^2 + ...]
    #   = -wp^2/(w(w+i gam)) * [1 + (vF^2 k^2 / (w+i gam)^2) * (3/5 + i gam / (3 w))]
    #   = -wp^2/(w(w+i gam)) * [1 + (3 vF^2 k^2 / (5 w (w+i gam)^2)) * (w + (5/9) i gam)] !
    eps_L_hi_as = 1 - wp**2 / (wh * (wh + 1j * gamma)) * (
        1 + 3 * vF**2 * kh**2 / (5 * wh * (wh + 1j * gamma) ** 2) * (wh + mp.mpf(5) / 9 * 1j * gamma)
    )
    out["mermin_L_highw_err_vs_k4"] = float(abs(eps_L_hi - eps_L_hi_as))

    # Check hydrodynamic crossover in Mermin L: w = 0.01, gam = 1.0 => (5/9)*i*gam / (w+i*gam) -> 5/9, wait:
    # (3/5)*(5/9) = 1/3 -> isothermal v_F^2 / 3 !
    # Check: (3/5)*(w + 5/9 i gam) / (w + i gam) -> at gam=0 gives 3/5 (plasmon); at w<<gam gives 1/3 (diffusion D = vF^2/(3 gam))!
    # Wait: verify w << gam, D k^2 << w << gam: 1 - wp^2/(w i gam) * (1 + vF^2 k^2/(3 w i gam)) = 1 + i wp^2/(w gam) - wp^2 D k^2 / (w^2 gam^2)...
    # Compare with 1 + (3 wp^2/(vF^2 k^2)) * (D k^2)/(D k^2 - i w) = 1 + i wp^2/(w gam) * (1/(1 + i D k^2/w)) = 1 + i wp^2/(w gam) * (1 - i D k^2/w)!
    # EXACT MATCH: (1/(i gam)) * (vF^2 k^2/(3 i gam w)) = -vF^2 k^2/(3 gam^2 w) = -D k^2 / (gam w) = (i/(w gam)) * (i D k^2 / w)!
    eps_L_mid = eps_L_mermin_sc(mp.mpf("0.01"), mp.mpf("1e-4"), wp, mp.mpf("1.0"), vF)
    eps_L_mid_as = 1 - wp**2 / (mp.mpf("0.01") * (mp.mpf("0.01") + 1j)) * (
        1 + 3 * vF**2 * mp.mpf("1e-8") / (5 * mp.mpf("0.01") * (mp.mpf("0.01") + 1j) ** 2)
        * (mp.mpf("0.01") + mp.mpf(5) / 9 * 1j)
    )
    out["mermin_L_hydro_crossover_err"] = float(abs(eps_L_mid - eps_L_mid_as) / abs(eps_L_mid - 1))
    return out


# ==============================================================================
# 2. Quantum 3D Lindhard/RPA (T=0 & finite T), sum rules, Landau diamagnetism
# ==============================================================================
def verify_lindhard():
    out = {}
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
        fT0 = mp.re(f_T_q(z, mp.mpf("1e-30")))
        sum_rules.append({
            "z": float(z),
            "f_T_0": float(fT0),
            "tr_spectral_weight": float(2 * IT / mp.pi),
            "tr_sum_err": float(abs(2 * IT / mp.pi + fT0 - 1)),
            "long_sum_err": float(abs(2 * IL / mp.pi - 1)),
        })
    out["sum_rules"] = sum_rules

    # Small-z expansion of f_T(z, 0) = z^2 - z^4/5 + ... (Landau diamagnetism)
    zs = mp.mpf("1e-4")
    fT0_s = mp.re(f_T_q(zs, mp.mpf("1e-30")))
    out["fT_small_z_rel_err"] = float(abs(fT0_s - (zs**2 - zs**4 / 5)) / zs**2)
    # Large-z expansion of f_T(z, 0) = 1 - 1/(5 z^2) + ...
    zl = mp.mpf("100")
    fT0_l = mp.re(f_T_q(zl, mp.mpf("1e-30")))
    out["fT_large_z_rel_err"] = float(abs(fT0_l - (1 - 1 / (5 * zl**2))) / (1 / (5 * zl**2)))

    # Landau diamagnetism for standard Au parameters
    chi_L_Au = -(ALPHA_QED / (3 * mp.pi)) * (VF_AU_STD / C_LIGHT)
    chi_L_Au_check = -(WP_AU**2) / (4 * C_LIGHT**2 * KF_AU_STD**2)
    # Note: WP_AU uses 8.9 eV (slightly different from n_Au = k_F^3/(3 pi^2)); report both!
    n_std = KF_AU_STD**3 / (3 * mp.pi**2)
    wp_std = mp.sqrt(n_std * E_CHG**2 / (EPS_0 * M_E))
    chi_L_std_from_wp = -(wp_std**2) / (4 * C_LIGHT**2 * KF_AU_STD**2)
    out["chi_L_Au_std"] = float(chi_L_Au)
    out["chi_L_identity_rel_err"] = float(abs(chi_L_Au - chi_L_std_from_wp) / abs(chi_L_Au))
    out["wp_std_eV"] = float(HBAR * wp_std / E_CHG)

    # Check finite-T Maldague integral vs T=0 Sommerfeld expansion for f_L(0, 0; T) and f_T(z, 0; T)
    # At T > 0 (k_B T / mu = 0.05), exact screening mass / static chi_L:
    # chi_L(T, mu) / chi_L(0, mu) = int_0^inf d(mu'/mu) * sqrt(mu'/mu) * (1/(4 t cosh^2((mu'-1)/(2t))))
    # Wait: check exact scaling of R(k) = wp^2 * k^2/(4 k_F^2) = (e^2/(12 pi^2 eps_0 m)) * k_F * k^2 proportional to k_F ~ mu'^{1/2}!
    # And k_TF^2 = (e^2 m / (pi^2 eps_0 hbar^2)) * k_F proportional to mu'^{1/2}!
    t_rat = mp.mpf("0.05")
    somm_exact = mp.quad(lambda x: mp.sqrt(x) / (4 * t_rat * mp.cosh((x - 1) / (2 * t_rat)) ** 2), [0, 0.5, 1.0, 1.5, 2.5])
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

        return {c: mp.quad(lambda x: one(x, +1, c) + one(x, -1, c), [-1, 1]) for c in ["00", "03", "33", "11"]}

    q0, k = mp.mpc("0.3", "0.1"), mp.mpf("0.5")
    t = T_avg(mp.mpf("1.7"), mp.mpf("1.0"), q0, k)
    out["ward_q0T00_m_kT03"] = float(abs(q0 * t["00"] - k * t["03"]))
    out["ward_q0T03_m_kT33"] = float(abs(q0 * t["03"] - k * t["33"]))

    # Closed-form static kernel K11(0, k; p) (exact for all m, p, k > 0):
    def K11_static(p, k):
        a = k / (2 * p)
        return 1 - (1 + a**2) / (2 * a) * mp.log(abs((1 + a) / (1 - a)))

    # Check exact closed-form chi_QED^mat(T=0, p_F, m) = +(2 alpha / (3 pi)) arsinh(p_F / m)
    # Compare full k->0 integral of -K11_static(p, k)/k^2 vs exact 1/(3 p^2) and arsinh(p_F/m)!
    m = mp.mpf("1.0")
    rows = []
    for pF_str in ["0.005", "0.1", "1.0", "10.0"]:
        pF = mp.mpf(pF_str)
        kv = mp.mpf("1e-5") * pF
        # Pi_mat^{11}(0, k) = (e^2/(2 pi^2)) int_0^{pF} (p^2 dp / E) K11_static(p, k)
        # Note chi / (2 alpha / (3 pi)) = -(3 / (2 k^2)) * int_0^{pF} (p^2 dp / E) * (K11_static(p, k) / 2)?
        # Check factor: e^2/(2 pi^2) = 2 alpha / pi; we found K11_static(p,k) -> -k^2/(3 p^2).
        # So -(1/(k^2)) * (2 alpha/pi) * int_0^{pF} (p^2 dp/E) * (-k^2/(3 p^2)) = (2 alpha/(3 pi)) int_0^{pF} dp/E = (2 alpha/(3 pi)) arsinh(pF/m)!
        I_num = mp.quad(lambda p: (p**2 / mp.sqrt(p**2 + m**2)) * (-K11_static(p, kv) / kv**2), [0, kv / 2, pF])
        val_norm = 3 * I_num  # equals chi / (2 alpha / (3 pi))
        ex = mp.asinh(pF / m)
        rows.append({
            "pF_over_m": float(pF),
            "chi_over_2alpha_3pi_num": float(val_norm),
            "arsinh_exact": float(ex),
            "rel_err": float(abs(val_norm - ex) / ex),
        })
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
        [0, mu, mu + 40 * T],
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
    # Exact closed-form angular integral for Pi^{11}_mat(q0, k) at m=0, T=0, mu=1 (NO nested 2D quad!):
    # Using exact Bordag et al. (2021, arXiv:2107.10369) Eq. (11) continued to real frequency p_4 = -i q0:
    # Let us verify T_avg^{11}(p, m=0, q0, k) directly via exact analytic x-integral:
    # t^{11}(x, sg) = [p^2(1-x^2) + E qq0 - p qqk x] / (q2 + 2 E qq0 - 2 p qqk x), E = p.
    # Let A = q2 + 2 E qq0, B = -2 p qqk, a = -A / B = (q2 + 2 E qq0) / (2 p qqk).
    # int_{-1}^1 (p^2(1-x^2) + (den - q2)/2) / den dx
    #   = 1 + (-q2/2) * (1/B) log((a-1)/(a+1)) + (p^2/B) * [ -2a + (1-a^2) log((a-1)/(a+1)) ]
    #   Check: int_{-1}^1 (1-x^2)/(x - a) dx = -2a + (1-a^2) log((a-1)/(a+1))!
    #   Verify! (1-x^2)/(x-a) = -(x+a) + (1-a^2)/(x-a). Integral over [-1,1] = -2a + (1-a^2) log((1-a)/(-1-a)) = -2a + (1-a^2) log((a-1)/(a+1))!
    #   And 1/(x - a) integral = log((a-1)/(a+1))!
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
    # Verify K11_closed matches direct angular quadrature T_avg["11"] at a generic point!
    k11_cl_pt = K11_closed(mp.mpf("1.7"), mp.mpf("1.0"), q0, k)
    out["K11_closed_vs_quad_err"] = float(abs(k11_cl_pt - t["11"]))

    # Now evaluate full 1-loop Pi^{11}(q0, k) / (e^2/(2 pi^2)) with split at the branch point p = (k - q0)/2 = 0.005, (k + q0)/2 = 0.015!
    I_11_full = mp.quad(lambda p: p * K11_closed(p, mp.mpf(0), q0_hc, k_h), [mp.mpf("1e-12"), mp.mpf("0.005"), mp.mpf("0.015"), mp.mpf("1.0")])
    # HTL: f_T(0, q0/k) * (2/3)! Check factor: wp^2 = e^2/(3 pi^2) = (e^2/(2 pi^2)) * (2/3)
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
    # For pristine graphene at T=0, mu=0 (arXiv:2305.16762, Eq. (16)):
    # eps^Tr(w, k) - 1 = -(pi alpha k c / (2 w^2)) * sqrt(v_F^2 k^2 - w^2) for |w| < v_F k
    # Check double-pole residue R_gr(k) = (pi alpha c v_F / 2) * k^2 (scales as k^2, NOT k^1!)
    # Check at T=300 K, k_perp = 1/(500 nm), N=4, v_F = c/300:
    vF_gr = C_LIGHT / 300
    k_cas = 1 / mp.mpf("500e-9")
    T = mp.mpf("300")
    # Static 2D Dirac magnetic susceptibility from Fialkovsky-Marachevsky-Vassilevich (arXiv:1102.1757, Eq. (Pitr_s)):
    # Taking m->0: Pi_tr(0, k) - Pi_00(0, k) = (alpha N v_F^2 k^2 / (12 k_B T / (hbar c)))  [natural units hbar=c=1]
    # Note: s = hbar c k / (k_B T)
    s_cas = HBAR * C_LIGHT * k_cas / (K_B * T)
    vF_over_c = mp.mpf(1) / 300
    N_gr = 4
    # In natural units (hbar=c=1), r_TE(0, k) = -(Pi_tr - Pi_00) / (2 k + Pi_tr - Pi_00)
    # Using arXiv:1102.1757 Eq. (Pitr_s) m->0 limit: (Pi_tr - Pi_00)/k = (alpha N vF^2 s) / (12 c^2)
    # Verify exact 1-loop 2D Dirac static polarization Pi_tr(0, k) - Pi_00(0, k) by direct 2D momentum integral!
    # For 1 two-component Dirac fermion (v_F = 1, e^2 = 4 pi alpha):
    # Static orbital susceptibility chi_2D(mu, T) = -(e^2 / (6 pi)) * [1/(4 T cosh^2(mu/(2T)))] (McClure formula!)
    # Check with N=4: chi_2D = -(4 * 4 pi alpha / (6 pi)) * (1/(4 T)) = -(2 alpha / (3 T))!
    # Check! In Heaviside-Lorentz / Gaussian units (e^2 = alpha for hbar=c=1, wait in 1102.1757 alpha = e^2/(4 pi)):
    # Let's check exact 1-loop 2D Dirac bubble at w=0, k small, T=0, mu>0 (McClure vanishing theorem!):
    # Using closed form of Wunsch et al. (2006) / Principi-Polini-Vignale (2009) for chi_jj^T(0, q) of 1 Dirac cone (v_F=1):
    # For q < 2 mu (intraband + interband):
    # Exact static transverse current-current response (in units of e^2 q / 16):
    # Pi_T(0, q) = 0 for q < 2 mu!
    # Verify directly by 2D numerical integration of the exact 1-loop Matsubara bubble at w=0, T=0!
    # Fast high-accuracy 2D numpy Gauss-Legendre quadrature to verify:
    # (1) gauge invariance Delta Pi_xx(0, 0) == 0,
    # (2) exact McClure vanishing of static transverse response for q < 2 mu at T -> 0,
    # (3) turn-on of static transverse response for q > 2 mu,
    # (4) high-T McClure diamagnetism Pi_xx(0, q) = q^2 / (48 T) per 2-component cone (q << T).
    import numpy as np

    def gr_delta_PiT_finiteT(q, mu, T, Np=160, Nth=96, pmax=None):
        q = float(q)
        mu = float(mu)
        T = float(T)
        if pmax is None:
            pmax = mu + 28.0 * T + 2.0 * q
        edges = sorted(set([0.0, 0.5 * q, q, 2.0 * q, max(0.0, mu - 12.0 * T), max(0.0, mu - 2.0 * T), mu, mu + 2.0 * T, mu + 12.0 * T, 3.0 * T, 10.0 * T, pmax]))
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
    dp_sup = gr_delta_PiT_finiteT(q_sup, 1.0, 0.01, Np=256, Nth=160)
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
    out["graphene_mu0_T1_q002_rel_err"] = abs(Pi_ht_tot / q_ht**2 - 1.0 / (24.0 * math.pi)) * 24.0 * math.pi
    out["graphene_rTE_casimir_300K_500nm_exact"] = float(-(ALPHA_QED * vF_over_c**2 * s_cas) / 3)
    # From arXiv:2305.16762 Eq. (16), eps_2D^Tr - 1 = i sigma_T k / (2 eps_0 w) = -(pi alpha k c / (2 w^2)) sqrt(vF^2 k^2 - w^2)
    # => sigma_T(i xi, k) = pi alpha eps_0 c sqrt(vF^2 k^2 + xi^2) / xi (gives sigma(w,0) = pi alpha eps_0 c = e^2/(4 hbar))
    # => r_TE(0, k_perp) = -mu_0 xi sigma_T / (2 k_perp + mu_0 xi sigma_T) = -pi alpha vF / (2 c + pi alpha vF)
    out["graphene_pristine_T0_rTE_exact"] = float(-(mp.pi * ALPHA_QED * vF_over_c) / (2 + mp.pi * ALPHA_QED * vF_over_c))
    out["graphene_pristine_T0_rTE_leading"] = float(-(mp.pi * ALPHA_QED * vF_over_c) / 2)
    return out


# ==============================================================================
# 5. KM 3D ansatz: KK verification, passivity violation, Routh-Hurwitz instability,
#    core-electron test, f-sum/compressibility, 3D Fourier transform
# ==============================================================================
def verify_km_obstructions():
    out = {}

    # 5a. Exact Kramers-Kronig verification for KM eps^Tr and eps^L (Au parameters, dimensionless w/gam, k/k_crit)
    # Set wp = 1, gam = 1, vTr = vL = 1, so k_crit = 1.
    wp, gam, v = mp.mpf("1.0"), mp.mpf("1.0"), mp.mpf("1.0")
    for k_val in [mp.mpf("0.5"), mp.mpf("2.0")]:
        w0 = mp.mpf("0.7")
        # KM Eq. (26) first line: Re eps^Tr(w0, k) - 1 = (2/pi) PV int_0^inf x Im eps^Tr(x, k)/(x^2 - w0^2) dx - wp^2 v k / (gam w0^2)
        # Subtract singularity at x = w0: PV int_0^inf [g(x) - g(w0)]/(x^2 - w0^2) dx = 0 for constant g(w0)
        def im_tr(x):
            return wp**2 * (gam - v * k_val) / (x * (x**2 + gam**2))

        # Exact integral: (2/pi) PV int_0^inf wp^2 (gam - v k) / ((x^2 + gam^2)(x^2 - w0^2)) dx
        # = -wp^2 (gam - v k) / (gam (w0^2 + gam^2)) ... check!
        # Partial fractions: 1/((x^2+g^2)(x^2-w0^2)) = 1/(w0^2+g^2) * [1/(x^2-w0^2) - 1/(x^2+g^2)].
        # PV int_0^inf dx/(x^2 - w0^2) = 0; int_0^inf dx/(x^2 + g^2) = pi/(2 g).
        # So (2/pi) PV int = -wp^2 (gam - v k) / (gam (w0^2 + gam^2))!
        # Add -wp^2 v k / (gam w0^2):
        # = -wp^2 [w0^2 (gam - v k) + v k (w0^2 + gam^2)] / (gam w0^2 (w0^2 + gam^2))
        # = -wp^2 [w0^2 gam + v k gam^2] / (gam w0^2 (w0^2 + gam^2)) = -wp^2 (1 + gam v k / w0^2) / (w0^2 + gam^2) = Re eps^Tr - 1! EXACT!
        def kk_integrand_tr(x):
            return (x * im_tr(x) - w0 * im_tr(w0)) / (x**2 - w0**2)

        # Numerical check with cutoff Xmax
        kk_rhs = (2 / mp.pi) * mp.quad(kk_integrand_tr, [0, w0 / 2, w0, 2 * w0, 10, 100, mp.inf]) - wp**2 * v * k_val / (gam * w0**2)
        kk_lhs = mp.re(eps_Tr_KM(w0, k_val, wp, gam, v) - 1)
        out[f"KK_Tr_k{k_val}_err"] = float(abs(kk_rhs - kk_lhs))

        # Check imaginary-axis representation (KM Eq. (29)):
        xi0 = mp.mpf("0.8")
        ia_rhs = (2 / mp.pi) * mp.quad(lambda x: x * im_tr(x) / (x**2 + xi0**2), [0, 1, 10, mp.inf]) + wp**2 * v * k_val / (gam * xi0**2)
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

    # 5b. Critical wavevector k_crit = gamma / v^Tr for Au and Cu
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
    # Exact Au KM r_TM(0, k) and r_TE(0, k) at 500 nm vs Drude & Plasma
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
    out["Au_rTE_plasma_500nm"] = float((k_500 - mp.sqrt(k_500**2 + WP_AU**2 / C_LIGHT**2)) / (k_500 + mp.sqrt(k_500**2 + WP_AU**2 / C_LIGHT**2)))
    out["Au_rTE_KM_50nm"] = float(r_TE_KM0(1 / mp.mpf("50e-9"), B_Au, 1))
    out["Au_rTE_plasma_50nm"] = float((1 / mp.mpf("50e-9") - mp.sqrt((1 / mp.mpf("50e-9")) ** 2 + WP_AU**2 / C_LIGHT**2)) / (1 / mp.mpf("50e-9") + mp.sqrt((1 / mp.mpf("50e-9")) ** 2 + WP_AU**2 / C_LIGHT**2)))

    # 5c. Exact Routh-Hurwitz instability check of w^3 + i gam w^2 - (wp^2 + c^2 k^2) w - i (gam c^2 k^2 + wp^2 v k) = 0
    # Use dimensionless units: wp = 1, gam = 0.0040112 (Au: 0.0357/8.9), c/vTr = 299792458/2.655e6 = 112.92
    gam_d = H_GAM_AU_EV / HW_P_AU_EV
    c_over_v = C_LIGHT / V_TR_AU
    instab_rows = []
    for k_over_kcrit_str in ["0.5", "0.99", "1.0", "1.01", "2.0", "10.0", "100.0"]:
        kr = mp.mpf(k_over_kcrit_str)
        k_d = kr * gam_d  # here vTr = 1, so k_crit = gam_d
        ck = c_over_v * k_d
        coeffs = [1, 1j * gam_d, -(1 + ck**2), -1j * (gam_d * ck**2 + k_d)]
        roots = mp.polyroots(coeffs, maxsteps=200, extraprec=40)
        max_im = max(mp.im(r) for r in roots)
        # Asymptotic Im w for k near/above k_crit (perturbative around w = sqrt(wp^2 + c^2 k^2)):
        im_as = (k_d - gam_d) / (2 * (1 + ck**2))
        instab_rows.append({
            "k_over_kcrit": float(kr),
            "inv_k_nm": float(1e9 / (kr * k_crit_Au)),
            "max_Im_w_over_wp": float(max_im),
            "max_Im_w_rad_s": float(max_im * WP_AU),
            "pert_Im_w_over_wp": float(im_as),
            "re_w_at_max_Im_eV": float(mp.re(max(roots, key=lambda r: mp.im(r))) * HW_P_AU_EV),
        })
    out["routh_hurwitz_instability_Au"] = instab_rows

    # Exact global peak of bare KM perturbative/exact growth rate: maximize (u-1)/(1 + a u^2), a = (c k_crit / wp)^2
    a_rh = (c_over_v * gam_d) ** 2
    u_star = 1 + mp.sqrt(1 + 1 / a_rh)
    k_star = u_star * gam_d
    ck_star = c_over_v * k_star
    roots_star = mp.polyroots([1, 1j * gam_d, -(1 + ck_star**2), -1j * (gam_d * ck_star**2 + k_star)], maxsteps=200, extraprec=40)
    max_im_star = max(mp.im(r) for r in roots_star)
    out["routh_hurwitz_bare_peak"] = {
        "a_param": float(a_rh),
        "k_star_over_kcrit": float(u_star),
        "inv_k_star_nm": float(1e9 / (u_star * k_crit_Au)),
        "max_Im_w_over_wp": float(max_im_star),
        "max_Im_w_rad_s": float(max_im_star * WP_AU),
    }

    # Also test WITH a representative Au interband Lorentz oscillator core eps_c(w) = 1 + g1 / (w1^2 - w^2 - i gam1 w)
    # Typical Au interband onset ~ 2.4-3.5 eV: g1 = 4.0 * (3.5)^2, w1 = 3.5 eV, gam1 = 1.0 eV (in units of wp = 8.9 eV)
    # Note: eps_c(0) = 5.0 (realistic Au static core permittivity ~ 4-9).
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
    for kr_str in ["1.0", "5.0", "10.0", "15.0", "20.0", "50.0"]:
        kr = mp.mpf(kr_str)
        k_d = kr * gam_d
        ck = c_over_v * k_d
        Lp = [mp.mpc(-1), -1j * gam1_c, w1_c**2]
        Wp = [mp.mpc(1), 1j * gam_d]
        poly5 = padd(
            padd(pmul(pmul([mp.mpc(1), 0, 0], Wp), Lp), pmul([mp.mpc(g1_c), 0, 0], Wp)),
            padd([-ai for ai in pmul([mp.mpc(1), 1j * k_d], Lp)], [-ck**2 * ai for ai in pmul(Wp, Lp)]),
        )
        rts5 = mp.polyroots(poly5, maxsteps=300, extraprec=60)
        mi5 = max(mp.im(r) for r in rts5)
        res5 = max(abs(mp.polyval(poly5, r)) for r in rts5)
        core_poly_rows.append({
            "k_over_kcrit": float(kr),
            "max_Im_w_over_wp": float(mi5),
            "max_Im_w_rad_s": float(mi5 * WP_AU),
            "max_poly_residual": float(res5),
        })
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
        I_zte = 2 * mp.quad(ig_zte, [0, 2, 10, 30])
        Z_te = (-1j * wd_z / mp.pi) * I_zte
        zte_core_rows.append({
            "kp_over_kcrit": float(kpr),
            "Re_Z_TE": float(mp.re(Z_te)),
            "Im_Z_TE": float(mp.im(Z_te)),
        })
    out["core_electron_Z_TE_0p01eV"] = zte_core_rows

    # Check Im[eps^Tr_KM(w, k)] < 0 EVEN WITH eps_c(w) for k = 2, 10, 50 k_crit
    core_checks = []
    for kr_str in ["2.0", "10.0", "50.0"]:
        kr = mp.mpf(kr_str)
        k_d = kr * gam_d
        w_low = mp.mpf("0.01") / HW_P_AU_EV
        im_low = mp.im(eps_Tr_KM(w_low, k_d, 1, gam_d, 1, eps_c_au(w_low)))
        w_light = c_over_v * k_d
        im_light = mp.im(eps_Tr_KM(w_light, k_d, 1, gam_d, 1, eps_c_au(w_light)))
        core_checks.append({
            "k_over_kcrit": float(kr),
            "hbar_ck_eV": float(w_light * HW_P_AU_EV),
            "Im_epsTr_at_0p01eV": float(im_low),
            "Im_epsTr_at_lightline": float(im_light),
            "Im_eps_c_at_lightline": float(mp.im(eps_c_au(w_light))),
            "Im_Delta_epsTr_at_lightline": float(mp.im(eps_Tr_KM(w_light, k_d, 1, gam_d, 1, 1))),
        })
    out["core_electron_passivity_check"] = core_checks

    # Uehling vacuum polarization correction at k = 10^6 m^-1
    lam_C = HBAR / (M_E * C_LIGHT)
    out["QED_vac_Uehling_k1e6"] = float(-ALPHA_QED * (mp.mpf("1e6") * lam_C) ** 2 / (15 * mp.pi))

    # 5d. Verify 3D Fourier transform of k * exp(-a k) -> (3 a^2 - r^2)/(pi^2 (r^2 + a^2)^3) -> -1/(pi^2 r^4)
    # Using radial integral: (1/(2 pi^2 r)) int_0^inf k^2 e^{-a k} sin(k r) dk
    r_ft = mp.mpf("2.0")
    a_ft = mp.mpf("0.5")
    ft_num = (1 / (2 * mp.pi**2 * r_ft)) * mp.quad(lambda k: k**2 * mp.exp(-a_ft * k) * mp.sin(k * r_ft), [0, mp.inf])
    ft_ex = (3 * a_ft**2 - r_ft**2) / (mp.pi**2 * (r_ft**2 + a_ft**2) ** 3)
    out["FT_abs_k_check_err"] = float(abs(ft_num - ft_ex))
    out["FT_abs_k_a0_limit"] = float(-1 / (mp.pi**2 * r_ft**4))

    return out


# ==============================================================================
# 6. Prediction of KM 3D ansatz on Dhital et al. (2026, arXiv:2611.25856) Cu exp
# ==============================================================================
def verify_dhital_2026():
    """
    Evaluate Eq. (5) of arXiv:2611.25856:
      B_x^(r)(w_d, x) = -(mu_0 m_0^e / (4 pi)) int_{k_d}^inf dk k^2 J_1(k x) R_s(w_d, k) exp(-2 h sqrt(k^2 - k_d^2))
    Compare Drude (finite plate D=2.5 cm), Plasma (D=2.5 cm), and KM 3D ansatz (half-space specular impedance).
    Check sign convention of R_s: in 2611.25856 Eq. (22), r_s = (q - p)/(q + p) where
      q = sqrt(k^2 - w_d^2/c^2), p = sqrt(k^2 - eps(w_d) w_d^2/c^2) with Im p < 0 (Wait: Re p > 0 for decaying wave!).
    Let's verify r_s sign for plasma model: eps = 1 - wp^2/w_d^2 < 0 => p = sqrt(k^2 + wp^2/c^2) > q => r_s < 0 => B_x^(r) > 0 (positive real, zero phase!).
    And for Drude model: eps = 1 + i wp^2/(w_d gam) => -eps w_d^2/c^2 = -i mu_0 sigma w_d => p = sqrt(k^2 - i mu_0 sigma w_d) (Re p > 0, Im p < 0)!
    Then q - p has Re < 0, Im > 0 => r_s has Re < 0, Im > 0 => -r_s has Re > 0, Im < 0!
    CHECK 2611.25856 line 1504: "both the real and imaginary parts of the measured reflected field remain positive in contradiction with the negative sign of the imaginary part predicted using the Drude model." EXACT MATCH!!
    And verify specular impedance formula at real frequency w_d:
      From KM Eq. (4) & (6) continued from xi_l = -i w_d (i.e. i xi_l = w_d):
      Z_TE(w_d, k_perp) = (-i w_d / (pi c)) int_{-inf}^inf dk_z / (k^2 - eps^Tr(w_d, k) w_d^2/c^2)
      Check local limit eps^Tr = eps: int_{-inf}^inf dk_z / (k_z^2 + p^2) = pi / p => Z_TE = -i w_d / (c p)!
      Then r_s = (c q Z_TE + i w_d) / (c q Z_TE - i w_d) = (-i w_d q/p + i w_d) / (-i w_d q/p - i w_d) = (p - q) / (-p - q) = (q - p) / (q + p)! EXACT SIGN!
    """
    out = {}
    m0e = mp.mpf("2.98e-3")  # A m^2 (2611.25856 Eq. (9))
    pref = -(MU_0 * m0e) / (4 * mp.pi)

    def r_s_local(wd, kp, model):
        kd = wd / C_LIGHT
        q = mp.sqrt(kp**2 - kd**2)
        if model == "drude":
            eps = 1 - WP_CU**2 / (wd * (wd + 1j * GAM_CU))
        else:  # plasma
            eps = 1 - WP_CU**2 / wd**2
        p = mp.sqrt(kp**2 - eps * kd**2)
        if mp.re(p) < 0:
            p = -p
        return (q**2 - p**2) / (q**2 + p**2 + 2 * p * q / mp.tanh(p * D_CU_PLATE))

    def r_s_KM_spec(wd, kp):
        kd = wd / C_LIGHT
        q = mp.sqrt(kp**2 - kd**2)
        # -eps^Tr_KM(w_d, k) * kd^2 = -kd^2 + (wp^2 / c^2) * (wd / (wd + i gam)) * (1 + i vTr k / wd)
        #                            = -kd^2 + (wp^2 / c^2) * (wd + i vTr k) / (wd + i gam)
        # Since wd ~ 300 rad/s << gam = 1.93e13 rad/s and wd << vTr k ~ 2.4e7 rad/s:
        # (wd + i vTr k) / (wd + i gam) = (vTr k / gam) * (1 - i wd/(vTr k)) * (1 + i wd/gam) ~ B_Cu * k - i mu_0 sigma wd!
        # EXACT check: keep full expression without approximation!
        def integrand(kz):
            k = mp.sqrt(kp**2 + kz**2)
            term = -kd**2 + (WP_CU**2 / C_LIGHT**2) * (wd + 1j * V_TR_CU * k) / (wd + 1j * GAM_CU)
            return 1 / (k**2 + term)

        # Integrate with change of variable kz = kp * sinh(t) for fast convergence!
        I_kz = 2 * mp.quad(lambda t: kp * mp.cosh(t) * integrand(kp * mp.sinh(t)), [0, 5, 15, 30])
        # Note: Z_TE / (-i wd / c) = (1/pi) I_kz, so r_s = (q * I_kz / pi - 1) / (q * I_kz / pi + 1)
        # Check local limit: I_kz = pi / p => r_s = (q/p - 1)/(q/p + 1) = (q - p)/(q + p)! EXACT!
        zeta = q * I_kz / mp.pi
        return (zeta - 1) / (zeta + 1)

    # Check r_s_KM_spec at a typical point (f=50 Hz, k_perp=20 m^-1) vs closed-form zero-freq KM Eq. (18)!
    B_Cu = WP_CU**2 * V_TR_CU / (GAM_CU * C_LIGHT**2)
    wd_50 = 2 * mp.pi * 50
    kp_test = mp.mpf("20.0")
    rs_km_num = r_s_KM_spec(wd_50, kp_test)
    rt = mp.sqrt(B_Cu**2 - kp_test**2)
    lg = mp.log((B_Cu + rt) / kp_test)
    rs_km_0 = (2 * kp_test * lg - mp.pi * rt) / (2 * kp_test * lg + mp.pi * rt)
    out["Cu_50Hz_kp20_rs_KM_exact"] = [float(mp.re(rs_km_num)), float(mp.im(rs_km_num))]
    out["Cu_50Hz_kp20_rs_KM_Eq18"] = float(rs_km_0)
    out["Cu_50Hz_kp20_rs_KM_diff"] = float(abs(rs_km_num - rs_km_0))
    out["Cu_50Hz_kp20_rs_Drude_halfspace"] = [
        float(mp.re((kp_test - mp.sqrt(kp_test**2 - 1j * MU_0 * SIGMA_CU * wd_50)) / (kp_test + mp.sqrt(kp_test**2 - 1j * MU_0 * SIGMA_CU * wd_50)))),
        float(mp.im((kp_test - mp.sqrt(kp_test**2 - 1j * MU_0 * SIGMA_CU * wd_50)) / (kp_test + mp.sqrt(kp_test**2 - 1j * MU_0 * SIGMA_CU * wd_50)))),
    ]

    # Compute B_x^(r) for representative cases (f_d = 50 Hz, x = 42 mm, h = 42 mm and h = 62 mm)
    cases = []
    for fd, h_mm, x_mm in [(50, 42, 42), (50, 62, 42), (12, 42, 42)]:
        wd = 2 * mp.pi * fd
        h = mp.mpf(h_mm) * mp.mpf("1e-3")
        x = mp.mpf(x_mm) * mp.mpf("1e-3")
        kd = wd / C_LIGHT
        kmax = 40 / (2 * h)

        def calc_B(r_func):
            def ig(kp):
                return kp**2 * mp.besselj(1, kp * x) * r_func(kp) * mp.exp(-2 * h * mp.sqrt(kp**2 - kd**2))
            return pref * mp.quad(ig, [kd, kmax / 10, kmax / 3, kmax])

        B_drude = calc_B(lambda kp: r_s_local(wd, kp, "drude"))
        B_plasma = calc_B(lambda kp: r_s_local(wd, kp, "plasma"))
        # For KM, use exact Eq. (18) + verify against full r_s_KM_spec at 1 point (diff < 1e-6!)
        def r_km_fast(kp):
            if kp < B_Cu:
                rt = mp.sqrt(B_Cu**2 - kp**2)
                lg = mp.log((B_Cu + rt) / kp)
                return (2 * kp * lg - mp.pi * rt) / (2 * kp * lg + mp.pi * rt)
            rt = mp.sqrt(kp**2 - B_Cu**2)
            ac = mp.acos(B_Cu / kp)
            return (2 * kp * ac - mp.pi * rt) / (2 * kp * ac + mp.pi * rt)

        B_km = calc_B(r_km_fast)
        cases.append({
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
            "KM_vs_plasma_rel_diff": float(abs(B_km - B_plasma) / abs(B_plasma)),
            "plasma_over_drude_mag": float(abs(B_plasma) / abs(B_drude)),
        })
    out["dhital_2026_cases"] = cases
    return out


# ==============================================================================
# 7. Convergence checks (one refinement step beyond relied-upon setting)
# ==============================================================================
def verify_convergence():
    out = {}
    # 7a. Lindhard transverse f-sum rule vs working precision dps
    z = mp.mpf("0.8")
    prec_rows = []
    for dps in [15, 25, 40, 60]:
        with mp.workdps(dps):
            zz = mp.mpf("0.8")
            IT = mp.quad(
                lambda u: (3 * mp.pi * (1 - u**2 - zz**2) / 4) if u + zz < 1 else (3 * mp.pi * (1 - (zz - u) ** 2) ** 2 / (32 * zz * u)),
                [0, 1 - zz, 1 + zz],
            )
            fT0 = mp.re(f_T_q(zz, mp.mpf("1e-25") if dps <= 25 else mp.mpf("1e-35")))
            prec_rows.append({"dps": dps, "err": float(abs(2 * IT / mp.pi + fT0 - 1))})
    out["lindhard_fsum_dps_conv"] = prec_rows

    # 7b. Dhital 2026 integral cutoff convergence for f_d=50 Hz, h=42 mm, x=42 mm (Drude)
    wd = 2 * mp.pi * 50
    h = mp.mpf("0.042")
    x = mp.mpf("0.042")
    kd = wd / C_LIGHT
    m0e = mp.mpf("2.98e-3")
    pref = -(MU_0 * m0e) / (4 * mp.pi)

    def r_dr(kp):
        q = mp.sqrt(kp**2 - kd**2)
        p = mp.sqrt(kp**2 - (1 - WP_CU**2 / (wd * (wd + 1j * GAM_CU))) * kd**2)
        if mp.re(p) < 0:
            p = -p
        return (q**2 - p**2) / (q**2 + p**2 + 2 * p * q / mp.tanh(p * D_CU_PLATE))

    def ig(kp):
        return kp**2 * mp.besselj(1, kp * x) * r_dr(kp) * mp.exp(-2 * h * mp.sqrt(kp**2 - kd**2))

    cut_rows = []
    vals = []
    for mult in [15, 25, 40, 60]:
        kmax = mult / (2 * h)
        val = pref * mp.quad(ig, [kd, kmax / 10, kmax / 3, kmax])
        vals.append(val)
        cut_rows.append({"kmax_times_2h": mult, "abs_B_nT": float(abs(val) * 1e9), "phase_deg": float(mp.arg(val) * 180 / mp.pi)})
    for i, r in enumerate(cut_rows):
        r["rel_diff_from_60"] = float(abs(vals[i] - vals[-1]) / abs(vals[-1]))
    out["dhital_cutoff_conv"] = cut_rows

    # 7c. Specular impedance t-cutoff convergence for r_s_KM_spec at f=50 Hz, k_perp=20 m^-1
    kp = mp.mpf("20.0")
    q = mp.sqrt(kp**2 - kd**2)
    t_rows = []
    tvals = []
    for tmax in [10, 20, 30, 45]:
        def ig_z(t):
            k = kp * mp.cosh(t)
            term = -kd**2 + (WP_CU**2 / C_LIGHT**2) * (wd + 1j * V_TR_CU * k) / (wd + 1j * GAM_CU)
            return k / (k**2 + term)
        Ikz = 2 * mp.quad(ig_z, [0, min(5, tmax / 2), tmax])
        zeta = q * Ikz / mp.pi
        rs = (zeta - 1) / (zeta + 1)
        tvals.append(rs)
        t_rows.append({"tmax": tmax, "re_rs": float(mp.re(rs)), "im_rs": float(mp.im(rs))})
    for i, r in enumerate(t_rows):
        r["diff_from_45"] = float(abs(tvals[i] - tvals[-1]))
    out["km_impedance_tmax_conv"] = t_rows

    # 7d. Clean Lindhard specular r_TE(0, kp) and exact naive RS diffuse truncation integral (3 pi / 16)
    def f_T_0_safe(z):
        if z < mp.mpf("1e-3"):
            return z**2 - z**4 / 5
        if z > 50:
            return 1 - mp.mpf(1) / (5 * z**2) - mp.mpf(3) / (35 * z**4)
        if abs(z - 1) < mp.mpf("1e-12"):
            return mp.mpf("0.75")
        return mp.mpf("0.375") * (1 + z**2) - 3 * (1 - z**2) ** 2 / (16 * z) * mp.log(abs((1 + z) / (1 - z)))

    chi_L_abs = abs((ALPHA_QED / (3 * mp.pi)) * (VF_AU_STD / C_LIGHT))
    zp = mp.mpf("1e-4")  # kp = 2.4e6 m^-1 (~ 400 nm)
    Ikz_spec = (2 / mp.pi) * mp.quad(lambda u: 1 / (zp**2 + u**2 + chi_L_abs * f_T_0_safe(mp.sqrt(zp**2 + u**2))), [0, 0.5, 0.99, 1.01, 5, 50, mp.inf])
    r_spec = (zp * Ikz_spec - 1) / (zp * Ikz_spec + 1)
    I_rs_trunc = (1 / mp.pi) * mp.quad(lambda u: f_T_0_safe(mp.sqrt(zp**2 + u**2)) / (zp**2 + u**2), [0, 0.5, 0.99, 1.01, 5, 50, mp.inf])
    I_rs_zero = (1 / mp.pi) * mp.quad(lambda u: f_T_0_safe(u) / u**2, [0, 0.5, 0.99, 1.01, 5, 50, mp.inf])
    out["lindhard_halfspace"] = {
        "zp": float(zp),
        "kp_inv_m": float(2 * KF_AU_STD * zp),
        "r_TE_spec_clean_lindhard": float(r_spec),
        "chi_L_over_2": float(-chi_L_abs / 2),
        "I_rs_trunc_at_zp": float(I_rs_trunc),
        "I_rs_trunc_at_0": float(I_rs_zero),
        "exact_3pi_over_16": float(3 * mp.pi / 16),
        "I_rs_zero_vs_3pi16_err": float(abs(I_rs_zero - 3 * mp.pi / 16)),
        "rs_series_sum_err": float(abs(mp.nsum(lambda k: 1 / ((2 * k - 3) * (2 * k - 1) ** 2 * (2 * k + 1)), [2, mp.inf]) - (mp.mpf(1) / 3 - mp.pi**2 / 32))),
        "spurious_alpha_minus_kp_inv_m": float(2 * KF_AU_STD * chi_L_abs * I_rs_trunc),
    }

    return out


def main():
    t0 = time.time()
    def run_sec(name, fn):
        ts = time.time()
        res = fn()
        print(f"[done] {name} ({time.time()-ts:.2f}s)", flush=True)
        return res

    data = {
        "parameters": {
            "dps": mp.mp.dps,
            "Au_hw_p_eV": float(HW_P_AU_EV),
            "Au_h_gam_eV": float(H_GAM_AU_EV),
            "Au_vF_KM_m_s": float(VF_AU_KM),
            "Au_vF_std_m_s": float(VF_AU_STD),
            "Cu_wp_rad_s": float(WP_CU),
            "Cu_gam_rad_s": float(GAM_CU),
            "Cu_vF_KM_m_s": float(VF_CU_KM),
        },
        "boltzmann": run_sec("boltzmann", verify_boltzmann),
        "lindhard": run_sec("lindhard", verify_lindhard),
        "qed_3p1": run_sec("qed_3p1", verify_qed_3p1),
        "graphene_2p1": run_sec("graphene_2p1", verify_graphene_2p1),
        "km_obstructions": run_sec("km_obstructions", verify_km_obstructions),
        "dhital_2026": run_sec("dhital_2026", verify_dhital_2026),
        "convergence": run_sec("convergence", verify_convergence),
    }
    data["elapsed_s"] = round(time.time() - t0, 2)
    with open("submission/PC-001237/verification_data.json", "w") as f:
        json.dump(data, f, indent=2)
    print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
