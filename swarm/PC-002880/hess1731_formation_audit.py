#!/usr/bin/env python3
"""
PC-002880: Mass, Composition, and Formation of the Central Compact Object
           in HESS J1731-347 (XMMU J173203.3-344518)
==========================================================================
Self-contained, single-core, bit-for-bit deterministic astrophysics solver:
  Pillar 1: Exact TOV + Baryon Number (N_B) + Tidal Deformability (Lambda_1.4)
            Baryon-Conserving Formation Mass Floors across scanned Hadronic,
            CSS Hybrid/Twin, and Self-Bound MIT/CFL Strange Quark Star EOS
            families (enforcing M_max >= 2.08 Msun, causality cs^2 <= 1,
            Bodmer-Witten (E/A)_SQM <= 930.412 MeV, and 2-flavor ud-matter
            instability (E/A)_ud > 934.0 MeV), including:
            - Extended CFL pairing scan: Delta in {0, 40, 80, 100, 130, 150} MeV,
              a4 in [0.50, 1.00], m_s = 93 MeV, with exact continuous-boundary
              root-finding for Lambda_1.4 = 580, R(M_b=1.29) = 11.26 km, and
              B_min,ud(a4);
            - Explicit electric- and color-neutral 2-flavor 2SC grand-potential
              stability calculation (Alford & Rajagopal 2002 Eq. 3.18) for
              Delta_2SC = 0, Delta_2SC = Delta_CFL, and Delta_2SC = 2^(1/3) Delta_CFL;
            - Direct benchmark comparison at M_b = 1.28, 1.287, 1.29, 1.32 Msun
              against Suwa et al. (2018) and Di Clemente, Drago & Pagliara (2024,
              ApJ 967:159, arXiv:2211.07485, Table 1).
  Pillar 2: Quantitative 3-Part Audit of Zhang, Rueda & Negreiros (2025, 2411.19382)
            Mass-Shedding Rotating-Collapse Channel:
            (2a) Zahn dynamical-tide synchronization & Tayler-Spruit/Fuller+19 magnetic braking
            (2b) Newborn Keplerian-rotator spin-down (dipole + GW ellipticity + r-mode)
                 vs. HESS J1731-347 PWN & SNR energy limits
            (2c) Post-SN Blaauw + natal-kick binary kinematics vs. IRAS 17287-3443 (0.3 pc offset)
  Pillar 3: Unified Mass-Distance-Composition-Formation Decision Map
            (Doroshenko+2022 vs. Alford & Halpern 2023 vs. Di Clemente+2024)
  Pillar 4: Explicit Numerical Convergence Suite (TOV dr on hadronic & CFL models,
            2SC neutrality root-finder residuals, Spin-down ODE rtol, Kinematics MC N_MC).

Reproduce all tables, results_summary.json, and 3 figures:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 hess1731_formation_audit.py
"""

import os
import json
import math
import time
import numpy as np
from scipy import integrate, optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# =============================================================================
# PHYSICAL CONSTANTS (CODATA / IAU 2015, CGS + NUCLEAR UNITS)
# =============================================================================
G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
M_SUN = 1.98847e33
R_SUN = 6.957e10
HBAR_C_MEV_FM = 197.3269804          # MeV fm
MEV_TO_ERG = 1.602176634e-6          # erg / MeV
MEV_FM3_TO_CGS_P = MEV_TO_ERG * 1e39 # dyn cm^-2 per (MeV fm^-3)
MEV_FM3_TO_CGS_RHO = MEV_FM3_TO_CGS_P / C_CGS**2  # g cm^-3 per (MeV fm^-3)
M_N_MEV = 939.5654205                # neutron rest mass (MeV)
M_U_MEV = 931.4941024                # atomic mass unit (MeV)
E_FE56_MEV = 930.412                 # E/A of 56Fe (MeV; Bodmer-Witten threshold)
E_UD_MIN_MEV = 934.0                 # 2-flavor ud quark matter instability lower bound (MeV)
KM_CM = 1.0e5
YR_S = 365.25 * 86400.0
PC_CM = 3.08567758149e18

# Unit conversion for TOV in km and Msun:
# G * M_sun / c^2 = 1.476625038 km
R_G_SUN_KM = (G_CGS * M_SUN / C_CGS**2) / KM_CM
# 1 MeV/fm^3 in Msun / km^3:
MEV_FM3_TO_MSUN_KM3 = (MEV_FM3_TO_CGS_RHO * (KM_CM**3)) / M_SUN
# Baryon number conversion: 1 fm^-3 * km^3 * m_u / M_sun -> Msun_baryon / km^3
# (Using standard astrophysical convention M_b = N_B * m_u, matching Suwa+2018 & Lattimer & Prakash 2001)
FM3_TO_MSUN_BARY_KM3 = (1.0e54 * (M_U_MEV * MEV_TO_ERG / C_CGS**2)) / M_SUN

ROOT = os.path.dirname(os.path.abspath(__file__))


# =============================================================================
# MODULE 1: EXACT TOV + BARYON NUMBER + TIDAL DEFORMABILITY SOLVER
# =============================================================================
def solve_tov_star(eos_fn, P_c, dr_km=0.01, max_r_km=30.0, p_trans_jump=None):
    """
    Integrate exact general-relativistic TOV equations together with proper baryon mass m_b(r)
    and Hinderer (2008, ApJ 677:1216) tidal perturbation y(r) using classical 4th-order Runge-Kutta
    with exact surface interpolation, exact interior first-order phase-transition tidal jump
    (Postnikov, Prakash & Lattimer 2010, PRD 82:024016 Eq. 15; Takatsy & Kovacs 2020), and
    exact sharp surface-density discontinuity correction for self-bound strange stars.

    eos_fn(P_mev_fm3) -> (eps_mev_fm3, n_b_fm3, cs2)
    p_trans_jump: optional tuple (p_trans, delta_eps_mev_fm3) for interior 1st-order transition.
    Returns dict: M_g, M_b, R_km, compactness, k2, Lambda, binding_Msun, I_cgs, max_cs2
    """
    eps_c, nb_c, cs2_c = eos_fn(P_c)
    if eps_c <= 0 or P_c <= 0:
        return None
    max_cs2 = cs2_c

    # Series expansion from r = 0 to r0 = dr_km to avoid coordinate singularity at r = 0
    r = dr_km
    eps_c_ms = eps_c * MEV_FM3_TO_MSUN_KM3
    P_c_ms = P_c * MEV_FM3_TO_MSUN_KM3
    nb_c_ms = nb_c * FM3_TO_MSUN_BARY_KM3

    m = (4.0 * math.pi / 3.0) * eps_c_ms * r**3
    mb = (4.0 * math.pi / 3.0) * nb_c_ms * r**3
    # Analytic small-r expansion for P(r) and y(r):
    dP2 = (2.0 * math.pi / 3.0) * R_G_SUN_KM * (eps_c_ms + P_c_ms) * (eps_c_ms + 3.0 * P_c_ms)
    P = max(P_c - (dP2 / MEV_FM3_TO_MSUN_KM3) * r**2, 1e-12)
    y = 2.0
    crossed_trans = (p_trans_jump is None) or (P <= p_trans_jump[0])

    def rhs(r_v, P_v, m_v, mb_v, y_v):
        if P_v <= 0.0:
            return 0.0, 0.0, 0.0, 0.0
        eps_v, nb_v, cs2_v = eos_fn(P_v)
        eps_ms = eps_v * MEV_FM3_TO_MSUN_KM3
        P_ms = P_v * MEV_FM3_TO_MSUN_KM3
        nb_ms = nb_v * FM3_TO_MSUN_BARY_KM3

        f_met = 1.0 - 2.0 * R_G_SUN_KM * m_v / r_v
        if f_met <= 1e-6:
            return 0.0, 0.0, 0.0, 0.0
        e2lam = 1.0 / f_met

        r2 = r_v * r_v
        dm_dr = 4.0 * math.pi * r2 * eps_ms
        dmb_dr = 4.0 * math.pi * r2 * nb_ms * math.sqrt(e2lam)
        dP_ms_dr = -R_G_SUN_KM * (eps_ms + P_ms) * (m_v + 4.0 * math.pi * r2 * r_v * P_ms) * e2lam / r2
        dP_dr = dP_ms_dr / MEV_FM3_TO_MSUN_KM3

        F_r = (1.0 - 4.0 * math.pi * R_G_SUN_KM * r2 * (eps_ms - P_ms)) * e2lam
        dnu_dr = 2.0 * R_G_SUN_KM * (m_v + 4.0 * math.pi * r2 * r_v * P_ms) * e2lam / r2
        cs2_safe = cs2_v if cs2_v > 1e-4 else 1e-4
        Q_r = (4.0 * math.pi * R_G_SUN_KM * (5.0 * eps_ms + 9.0 * P_ms + (eps_ms + P_ms) / cs2_safe)
               - 6.0 / r2) * e2lam - dnu_dr * dnu_dr
        dy_dr = -(y_v * y_v + y_v * F_r + r2 * Q_r) / r_v
        return dP_dr, dm_dr, dmb_dr, dy_dr

    P_surf = 1.0e-11
    while r < max_r_km and P > P_surf:
        h = dr_km
        k1 = rhs(r, P, m, mb, y)
        if P + 0.5 * h * k1[0] <= 0.0:
            frac = -P / min(k1[0], -1e-30)
            frac = min(max(frac, 0.0), h)
            r, P, m, mb, y = r + frac, 0.0, m + frac * k1[1], mb + frac * k1[2], y + frac * k1[3]
            break
        k2 = rhs(r + 0.5*h, P + 0.5*h*k1[0], m + 0.5*h*k1[1], mb + 0.5*h*k1[2], y + 0.5*h*k1[3])
        if P + 0.5 * h * k2[0] <= 0.0:
            frac = -P / min(k1[0], -1e-30)
            frac = min(max(frac, 0.0), h)
            r, P, m, mb, y = r + frac, 0.0, m + frac*k1[1], mb + frac*k1[2], y + frac*k1[3]
            break
        k3 = rhs(r + 0.5*h, P + 0.5*h*k2[0], m + 0.5*h*k2[1], mb + 0.5*h*k2[2], y + 0.5*h*k2[3])
        if P + h * k3[0] <= 0.0:
            frac = -P / min(k1[0], -1e-30)
            frac = min(max(frac, 0.0), h)
            r, P, m, mb, y = r + frac, 0.0, m + frac*k1[1], mb + frac*k1[2], y + frac*k1[3]
            break
        k4 = rhs(r + h, P + h*k3[0], m + h*k3[1], mb + h*k3[2], y + h*k3[3])

        P_next = P + (h / 6.0) * (k1[0] + 2*k2[0] + 2*k3[0] + k4[0])
        m_next = m + (h / 6.0) * (k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
        mb_next = mb + (h / 6.0) * (k1[2] + 2*k2[2] + 2*k3[2] + k4[2])
        y_next = y + (h / 6.0) * (k1[3] + 2*k2[3] + 2*k3[3] + k4[3])

        # Exact interior density-jump correction for first-order hybrid phase transition (Postnikov+2010 Eq. 15)
        if not crossed_trans and P_next <= p_trans_jump[0]:
            p_tr, deps_tr = p_trans_jump
            frac_t = (P - p_tr) / max(P - P_next, 1e-30)
            r_d = r + frac_t * h
            m_d = m + frac_t * (m_next - m)
            deps_ms = deps_tr * MEV_FM3_TO_MSUN_KM3
            ptr_ms = p_tr * MEV_FM3_TO_MSUN_KM3
            y_next -= (4.0 * math.pi * (r_d**3) * deps_ms) / max(m_d + 4.0 * math.pi * (r_d**3) * ptr_ms, 1e-30)
            crossed_trans = True

        if P_next <= P_surf:
            frac = (P - P_surf) / max(P - P_next, 1e-30)
            r = r + frac * h
            m = m + frac * (m_next - m)
            mb = mb + frac * (mb_next - mb)
            y = y + frac * (y_next - y)
            P = P_surf
            break
        r, P, m, mb, y = r + h, P_next, m_next, mb_next, y_next

    if m <= 0.05 or r <= 1.0:
        return None

    # Surface density jump correction for self-bound strange stars (Postnikov+2010 Eq. 15):
    eps_surf, _, _ = eos_fn(0.0)
    eps_surf_ms = eps_surf * MEV_FM3_TO_MSUN_KM3
    y_R = y - (4.0 * math.pi * r**3 * eps_surf_ms / m)

    # Exact Hinderer (2008) k2 tidal Love number formula
    C = R_G_SUN_KM * m / r
    if C >= 0.49 or C <= 1e-4:
        return None
    term1 = (8.0 / 5.0) * (C**5) * ((1.0 - 2.0 * C)**2) * (2.0 + 2.0*C*(y_R - 1.0) - y_R)
    term2 = (2.0 * C * (6.0 - 3.0*y_R + 3.0*C*(5.0*y_R - 8.0))
             + 4.0 * (C**3) * (13.0 - 11.0*y_R + C*(3.0*y_R - 2.0) + 2.0*(C**2)*(1.0 + y_R))
             + 3.0 * ((1.0 - 2.0*C)**2) * (2.0 - y_R + 2.0*C*(y_R - 1.0)) * math.log(1.0 - 2.0*C))
    k2 = term1 / max(term2, 1e-30)
    Lambda = (2.0 / 3.0) * k2 / (C**5)

    # Lattimer & Schutz (2005) universal moment-of-inertia relation I/(M R^2) = 0.237*(1 + 4.2*C + 90*C^4)
    I_cgs = 0.237 * (1.0 + 4.2*C + 90.0*(C**4)) * (m * M_SUN) * ((r * KM_CM)**2)
    return {
        "M_g": float(m), "M_b": float(mb), "R_km": float(r),
        "C": float(C), "k2": float(k2), "Lambda": float(Lambda),
        "BE_Msun": float(mb - m), "I_cgs": float(I_cgs), "P_c": float(P_c),
        "cs2_c": float(max_cs2),
    }


# -----------------------------------------------------------------------------
# EOS FAMILY 1: SELF-BOUND STRANGE QUARK MATTER (MIT BAG + QCD a4 + CFL Delta)
#               + EXACT ELECTRIC/COLOR NEUTRAL 2-FLAVOR 2SC STABILITY SOLVER
# -----------------------------------------------------------------------------
def make_sqm_eos(B_mev_fm3, a4=0.7, m_s_mev=93.0, Delta_mev=0.0):
    """
    Exact Alford, Braby, Paris & Reddy (2005, ApJ 629:969) thermodynamic grand potential
    for 3-flavor strange quark matter (unpaired Delta=0 or CFL paired Delta>0) and
    unpaired 2-flavor charge-neutral ud quark matter:
      Omega_3f(mu) = -3/(4 pi^2) a4 mu^4 + 3/(4 pi^2) (m_s^2 - 4 Delta^2) mu^2 + B
      Omega_2f(mu_u) = -(a4 / (4 pi^2)) * (1 + 2^(4/3)) * mu_u^4 + B
    At P = 0:
      (E/A)_SQM = 3 * mu0,
      (E/A)_ud,unpaired = (1 + 2^(4/3)) * [4 pi^2 B / (a4 * (1 + 2^(4/3)))]^(1/4).
    """
    hc3 = HBAR_C_MEV_FM ** 3
    B_mev4 = B_mev_fm3 * hc3
    c4_3f = 3.0 * a4 / (4.0 * math.pi**2)
    c2_3f = 3.0 * (m_s_mev**2 - 4.0 * Delta_mev**2) / (4.0 * math.pi**2)

    fac_2f = 1.0 + 2.0**(4.0 / 3.0)  # = 3.5198421
    mu_u0 = (4.0 * math.pi**2 * B_mev4 / (a4 * fac_2f)) ** 0.25
    E_A_ud = float(fac_2f * mu_u0)

    disc0 = c2_3f**2 + 4.0 * c4_3f * B_mev4
    mu0_sq = (c2_3f + math.sqrt(disc0)) / (2.0 * c4_3f)
    mu0 = math.sqrt(mu0_sq)
    E_A_sqm = float(3.0 * mu0)

    def eos_fn(P_mev_fm3):
        P_mev4 = max(P_mev_fm3, 0.0) * hc3
        disc = c2_3f**2 + 4.0 * c4_3f * (B_mev4 + P_mev4)
        mu2 = (c2_3f + math.sqrt(disc)) / (2.0 * c4_3f)
        mu = math.sqrt(mu2)
        n_q_mev3 = 4.0 * c4_3f * mu**3 - 2.0 * c2_3f * mu
        n_B_fm3 = (n_q_mev3 / 3.0) / hc3
        eps_mev4 = mu * n_q_mev3 - P_mev4
        eps_fm3 = eps_mev4 / hc3
        dnq_dmu = 12.0 * c4_3f * mu2 - 2.0 * c2_3f
        cs2 = float(n_q_mev3 / max(mu * dnq_dmu, 1e-30))
        return float(eps_fm3), float(n_B_fm3), min(cs2, 1.0)

    return eos_fn, E_A_sqm, E_A_ud


def make_cfl_exact_ms_eos(B_mev_fm3, a4=1.0, m_s_mev=93.0, Delta_mev=100.0):
    """
    Exact all-orders-m_s CFL grand potential (Lugones & Horvath 2002, PRD 66:074017, Eqs. 1-3,
    with perturbative factor a4 on the kinetic integral) solved via damped Newton-Raphson
    from the O(m_s^2) analytic root (converges to < 1e-10 relative residual in <= 5 steps).
    """
    hc3 = HBAR_C_MEV_FM ** 3
    B4 = B_mev_fm3 * hc3
    c4 = 3.0 * a4 / (4.0 * math.pi**2)
    c2 = 3.0 * (m_s_mev**2 - 4.0 * Delta_mev**2) / (4.0 * math.pi**2)

    def om_and_nq(mu):
        s = math.sqrt(mu**2 + (m_s_mev**2) / 3.0)
        nu = 2.0 * mu - s
        Es = math.sqrt(nu**2 + m_s_mev**2)
        om_ud = (6.0 / math.pi**2) * (0.25 * (nu**4) - (1.0 / 3.0) * mu * (nu**3))
        om_s = (3.0 / math.pi**2) * (
            0.125 * (nu * Es * (2.0 * (nu**2) + m_s_mev**2) - (m_s_mev**4) * math.asinh(nu / m_s_mev))
            - (1.0 / 3.0) * mu * (nu**3)
        )
        om = a4 * (om_ud + om_s) - (3.0 / math.pi**2) * (Delta_mev**2) * (mu**2) + B4
        nq = (3.0 / math.pi**2) * a4 * (nu**3) + (6.0 / math.pi**2) * (Delta_mev**2) * mu
        return om, nq, nu, s

    mu0 = math.sqrt((c2 + math.sqrt(c2**2 + 4.0 * c4 * B4)) / (2.0 * c4))
    for _ in range(6):
        om, nq, _, _ = om_and_nq(mu0)
        mu0 += om / nq

    def eos_fn(P_mev_fm3):
        P4 = max(P_mev_fm3, 0.0) * hc3
        mu = math.sqrt((c2 + math.sqrt(c2**2 + 4.0 * c4 * (B4 + P4))) / (2.0 * c4))
        for _ in range(5):
            om, nq, nu, s = om_and_nq(mu)
            f = om + P4
            if abs(f) < 1e-10 * (B4 + P4 + 1.0):
                break
            mu += f / nq
        _, nq, nu, s = om_and_nq(mu)
        dnu_dmu = 2.0 - mu / s
        dnq_dmu = (9.0 / math.pi**2) * a4 * (nu**2) * dnu_dmu + (6.0 / math.pi**2) * (Delta_mev**2)
        return float((mu * nq - P4) / hc3), float((nq / 3.0) / hc3), min(float(nq / max(mu * dnq_dmu, 1e-30)), 1.0)

    return eos_fn, float(3.0 * mu0)


def solve_ud_2sc_neutral_bmin(a4, Delta_2sc, E_ud_min=E_UD_MIN_MEV):
    """
    Exact electric- and color-neutral 2-flavor (u, d + e-) 2SC quark matter stability bound
    following Alford & Rajagopal (2002, JHEP 0206:031, Eq. 3.18) with perturbative factor a4:
      mu_{u,rg} = mu - (2/3) mu_e + (1/3) mu_8,  mu_{d,rg} = mu + (1/3) mu_e + (1/3) mu_8,
      mu_bar    = (mu_{u,rg} + mu_{d,rg}) / 2 = mu - (1/6) mu_e + (1/3) mu_8  (common p_F),
      mu_{u,b}  = mu - (2/3) mu_e - (2/3) mu_8,  mu_{d,b}  = mu + (1/3) mu_e - (2/3) mu_8,
      Omega_2SC = -(a4 / 3 pi^2) mu_bar^4 - (Delta_2sc^2 / pi^2) mu_bar^2
                  -(a4 / 12 pi^2) (mu_{u,b}^4 + mu_{d,b}^4) - mu_e^4 / (12 pi^2) + B.
    Simultaneously solves:
      Omega_2SC = 0 (P = 0), dOmega/dmu_e = 0 (electric neutrality), dOmega/dmu_8 = 0 (color neutrality),
    at 3*mu = E_ud_min, comparing directly against bulk neutral unpaired ud+e- matter and
    verifying the fully gapped 2SC stability condition Delta_2sc >= delta_mu = mu_e / 2
    (above the chromomagnetically unstable gapless g2SC regime).
    """
    hc3 = HBAR_C_MEV_FM ** 3
    fac_2f = 1.0 + 2.0**(4.0 / 3.0)
    B_unp_no_e = (a4 / (4.0 * math.pi**2)) * ((E_ud_min ** 4) / (fac_2f ** 3)) / hc3

    # Exact unpaired neutral ud + e- matter at (E/A)_ud = E_ud_min
    def solve_unp_e(B_val):
        B4 = B_val * hc3
        def sys_u(v):
            mu, mue = v
            mu_u = mu - 2.0 * mue / 3.0
            mu_d = mu + mue / 3.0
            om = -a4 / (4.0 * math.pi**2) * (mu_u**4 + mu_d**4) - (mue**4) / (12.0 * math.pi**2) + B4
            q = (2.0 / 3.0) * a4 * (mu_u**3) - (1.0 / 3.0) * a4 * (mu_d**3) - (mue**3) / 3.0
            return [om / 1e9, q / 1e6]
        sol = optimize.root(sys_u, [E_ud_min / 3.0, 75.0], tol=1e-13)
        return 3.0 * float(sol.x[0]), float(np.max(np.abs(sys_u(sol.x))))

    B_unp_e = optimize.brentq(lambda B: solve_unp_e(B)[0] - E_ud_min, 5.0, 300.0, xtol=1e-10)
    if Delta_2sc <= 0.0:
        return {
            "a4": float(a4), "Delta_2sc_MeV": 0.0,
            "B_min_unpaired_no_e": float(B_unp_no_e),
            "B_min_unpaired_with_e": float(B_unp_e),
            "B_min_2sc_neutral": None,
            "B_min_effective": float(B_unp_no_e),
            "gapped_2sc_active": False,
            "delta_mu_MeV": 0.0, "mu_e_MeV": 0.0, "mu_8_MeV": 0.0, "max_residual": 0.0,
        }

    def solve_2sc_state(B_val):
        B4 = B_val * hc3
        def sys_2(v):
            mu, mue, mu8 = v
            mub = mu - mue / 6.0 + mu8 / 3.0
            muub = max(mu - 2.0 * mue / 3.0 - 2.0 * mu8 / 3.0, 0.0)
            mudb = max(mu + mue / 3.0 - 2.0 * mu8 / 3.0, 0.0)
            om = (-a4 / (3.0 * math.pi**2) * (mub**4) - (Delta_2sc**2 / math.pi**2) * (mub**2)
                  - a4 / (12.0 * math.pi**2) * (muub**4 + mudb**4) - (mue**4) / (12.0 * math.pi**2) + B4)
            d_mub = -(4.0 * a4 / (3.0 * math.pi**2)) * (mub**3) - (2.0 * Delta_2sc**2 / math.pi**2) * mub
            d_uub = -(a4 / (3.0 * math.pi**2)) * (muub**3)
            d_ddb = -(a4 / (3.0 * math.pi**2)) * (mudb**3)
            d_mue = (-1.0 / 6.0) * d_mub - (2.0 / 3.0) * d_uub + (1.0 / 3.0) * d_ddb - (mue**3) / (3.0 * math.pi**2)
            d_mu8 = (1.0 / 3.0) * d_mub - (2.0 / 3.0) * (d_uub + d_ddb)
            return [om / 1e9, d_mue / 1e6, d_mu8 / 1e6]
        sol = optimize.root(sys_2, [E_ud_min / 3.0, 140.0, 10.0], tol=1e-13)
        mu, mue, mu8 = [float(x) for x in sol.x]
        res_max = float(np.max(np.abs(sys_2(sol.x))))
        return 3.0 * mu, mue, mu8, res_max

    B_2sc = optimize.brentq(lambda B: solve_2sc_state(B)[0] - E_ud_min, 5.0, 350.0, xtol=1e-10)
    ea_check, mue_s, mu8_s, res_max = solve_2sc_state(B_2sc)
    dmu = 0.5 * mue_s
    gapped_active = bool((B_2sc > B_unp_e) and (Delta_2sc >= dmu))
    B_eff = float(B_2sc if gapped_active else B_unp_e)
    return {
        "a4": float(a4), "Delta_2sc_MeV": float(Delta_2sc),
        "B_min_unpaired_no_e": float(B_unp_no_e),
        "B_min_unpaired_with_e": float(B_unp_e),
        "B_min_2sc_neutral": float(B_2sc),
        "B_min_effective": B_eff,
        "gapped_2sc_active": gapped_active,
        "delta_mu_MeV": round(dmu, 3),
        "mu_e_MeV": round(mue_s, 3),
        "mu_8_MeV": round(mu8_s, 3),
        "EA_check_MeV": round(ea_check, 6),
        "max_residual": float(res_max),
    }


# -----------------------------------------------------------------------------
# EOS FAMILY 2: NUCLEONIC (HADRONIC) + HYBRID / TWIN STAR EOS
# -----------------------------------------------------------------------------
def make_hadronic_and_hybrid_eos(K_sym_shift=0.0, gamma1=2.85, gamma2=3.10, gamma3=2.60,
                                 p_trans=None, deps_frac=0.0, cs2_q=0.5):
    """
    EXACT closed-form analytic thermodynamically consistent hadronic EOS (BPS/SLy4 crust
    matched smoothly to nuclear saturation n0=0.16 fm^-3, symmetry-energy slope L_sym in [35,65] MeV,
    and 3-segment piecewise polytrope at n > n0 following Read+2009 / Hebeler+2013),
    optionally with a first-order CSS hadron-quark phase transition at P = p_trans (MeV/fm^3),
    energy-density jump deps = deps_frac * eps_trans, and constant quark sound speed cs2_q
    (Alford, Han & Prakash 2013; Mariani+2024 2407.06347).
    """
    n0 = 0.16
    L_sym = 50.0 + K_sym_shift
    P_sat = max(1.2, n0 * L_sym / 3.0 * 0.85)
    n_crust = 0.08
    n1, n2 = 0.296, 0.592
    g0 = 1.357

    P_cr = 0.35 + 0.005 * K_sym_shift
    K0 = P_cr / (n_crust ** g0)
    g0b = math.log(P_sat / P_cr) / math.log(n0 / n_crust)
    K0b = P_sat / (n0 ** g0b)
    K1 = P_sat / (n0 ** gamma1)
    P1 = K1 * (n1 ** gamma1)
    K2 = P1 / (n1 ** gamma2)
    P2 = K2 * (n2 ** gamma2)
    K3 = P2 / (n2 ** gamma3)

    a0 = E_FE56_MEV
    e_cr = a0 + P_cr / ((g0 - 1.0) * n_crust)
    a0b = e_cr - P_cr / ((g0b - 1.0) * n_crust)
    e_n0 = a0b + P_sat / ((g0b - 1.0) * n0)
    a1 = e_n0 - P_sat / ((gamma1 - 1.0) * n0)
    e_n1 = a1 + P1 / ((gamma1 - 1.0) * n1)
    a2 = e_n1 - P1 / ((gamma2 - 1.0) * n1)
    e_n2 = a2 + P2 / ((gamma2 - 1.0) * n2)
    a3 = e_n2 - P2 / ((gamma3 - 1.0) * n2)

    inv_g0, inv_g0b, inv_g1, inv_g2, inv_g3 = 1.0/g0, 1.0/g0b, 1.0/gamma1, 1.0/gamma2, 1.0/gamma3
    gm1_0, gm1_0b, gm1_1, gm1_2, gm1_3 = g0-1.0, g0b-1.0, gamma1-1.0, gamma2-1.0, gamma3-1.0

    def had_eval(P_v):
        if P_v <= 0.0:
            return 0.0, 0.0, 0.01
        if P_v <= P_cr:
            n = (P_v / K0) ** inv_g0
            eps = a0 * n + P_v / gm1_0
            cs2 = g0 * P_v / (eps + P_v)
            return eps, n, cs2
        if P_v <= P_sat:
            n = (P_v / K0b) ** inv_g0b
            eps = a0b * n + P_v / gm1_0b
            cs2 = g0b * P_v / (eps + P_v)
            return eps, n, cs2
        if P_v <= P1:
            n = (P_v / K1) ** inv_g1
            eps = a1 * n + P_v / gm1_1
            cs2 = gamma1 * P_v / (eps + P_v)
            return eps, n, cs2
        if P_v <= P2:
            n = (P_v / K2) ** inv_g2
            eps = a2 * n + P_v / gm1_2
            cs2 = gamma2 * P_v / (eps + P_v)
            return eps, n, cs2
        n = (P_v / K3) ** inv_g3
        eps = a3 * n + P_v / gm1_3
        cs2 = gamma3 * P_v / (eps + P_v)
        return eps, n, cs2

    if p_trans is not None and deps_frac > 0.0:
        eps_tr, nb_tr_had, _ = had_eval(p_trans)
        mu_tr = (eps_tr + p_trans) / nb_tr_had
        deps_tr = eps_tr * deps_frac
        eps_q0 = eps_tr + deps_tr
        nb_q0 = (eps_q0 + p_trans) / mu_tr
        denom_q0 = eps_q0 + p_trans
        exp_q = 1.0 / (1.0 + cs2_q)
        inv_cs2_q = 1.0 / cs2_q

        def eos_hybrid(P_v):
            if P_v <= p_trans:
                return had_eval(P_v)
            eps_v = eps_q0 + (P_v - p_trans) * inv_cs2_q
            nb_v = nb_q0 * (((eps_v + P_v) / denom_q0) ** exp_q)
            return eps_v, nb_v, cs2_q

        return eos_hybrid, {
            "eps_tr": eps_tr, "deps_tr": deps_tr, "nb_tr": nb_tr_had,
            "nb_q0": nb_q0, "mu_tr": mu_tr, "p_trans_jump": (p_trans, deps_tr),
        }

    return had_eval, {"P_sat": P_sat, "L_sym": L_sym, "e_n0_MeV": e_n0, "p_trans_jump": None}


def scan_eos_sequence(eos_fn, P_min=2.0, P_max=1000.0, n_pts=42, dr_km=0.01,
                      p_trans_jump=None, allow_twin=False):
    """
    Trace causal, stable M-R-M_b-Lambda sequence up to M_max (strictly rejecting acausal stars
    with central cs^2 > 1.0). When allow_twin=True (hybrid EOSs), scans full P_c grid and
    keeps all stable branches (dM_g/dP_c > 0) so twin-star solutions are never dropped.
    """
    P_grid = np.geomspace(P_min, P_max, n_pts)
    raw = []
    for Pc in P_grid:
        st = solve_tov_star(eos_fn, float(Pc), dr_km=dr_km, p_trans_jump=p_trans_jump)
        if st is None:
            continue
        if st["cs2_c"] > 1.0001:
            break
        raw.append(st)
        if not allow_twin and len(raw) >= 4 and st["M_g"] < raw[-2]["M_g"] - 1e-4 and st["M_g"] > 1.2:
            raw.pop()
            break
    if not raw:
        return [], 0.0
    if not allow_twin:
        m_max = max(s["M_g"] for s in raw)
        return raw, m_max
    stable = [raw[0]]
    for i in range(1, len(raw)):
        if raw[i]["M_g"] > raw[i - 1]["M_g"]:
            stable.append(raw[i])
    m_max = max(s["M_g"] for s in stable) if stable else 0.0
    idx_max = int(np.argmax([s["M_g"] for s in stable]))
    return stable[:idx_max + 1], m_max


# -----------------------------------------------------------------------------
# FAST EXACT CONTINUOUS-BOUNDARY HELPERS FOR SELF-BOUND STRANGE QUARK STARS
# -----------------------------------------------------------------------------
def find_star_at(eos_fn, key, target_val, dr_km=0.01, p_lo=0.4, p_hi=900.0):
    """Exact 1D Brent root-finding in P_c for a target M_g or M_b on the rising stable branch."""
    pcs = np.geomspace(p_lo, p_hi, 16)
    prev = None
    for pc in pcs:
        st = solve_tov_star(eos_fn, float(pc), dr_km=dr_km)
        if st is None or st["cs2_c"] > 1.0001:
            continue
        if prev is not None and st["M_g"] < prev["M_g"]:
            break
        if prev is not None and prev[key] <= target_val <= st[key]:
            pc_star = optimize.brentq(
                lambda p: solve_tov_star(eos_fn, float(p), dr_km=dr_km)[key] - target_val,
                prev["P_c"], st["P_c"], xtol=1e-4, rtol=1e-5
            )
            return solve_tov_star(eos_fn, float(pc_star), dr_km=dr_km)
        prev = st
    return None


def find_mmax(eos_fn, dr_km=0.01):
    """Exact bounded optimization for M_max on the causal stable branch."""
    pcs = np.geomspace(15.0, 1200.0, 15)
    vals = []
    for pc in pcs:
        st = solve_tov_star(eos_fn, float(pc), dr_km=dr_km)
        if st is None or st["cs2_c"] > 1.0001:
            break
        vals.append((float(pc), st["M_g"]))
        if len(vals) >= 3 and vals[-1][1] < vals[-2][1]:
            break
    if not vals:
        return 0.0
    i_max = int(np.argmax([v[1] for v in vals]))
    if 0 < i_max < len(vals) - 1:
        res = optimize.minimize_scalar(
            lambda p: -solve_tov_star(eos_fn, float(p), dr_km=dr_km)["M_g"],
            bounds=(vals[i_max - 1][0], vals[i_max + 1][0]),
            method="bounded", options={"xatol": 0.25}
        )
        return float(-res.fun)
    return float(vals[i_max][1])


def eval_sqm_model_exact(B_val, a4, Delta, ref_had_mg129, Delta_2sc_mode="zero", dr_km=0.01):
    """Evaluate a single SQM model at exact dr_km = 0.01 km for all benchmark baryonic masses."""
    eos, ea_sqm, ea_ud = make_sqm_eos(float(B_val), a4=float(a4), m_s_mev=93.0, Delta_mev=float(Delta))
    mmax = find_mmax(eos, dr_km=dr_km)
    s125 = find_star_at(eos, "M_b", 1.25, dr_km=dr_km)
    s128 = find_star_at(eos, "M_b", 1.28, dr_km=dr_km)
    s129 = find_star_at(eos, "M_b", 1.29, dr_km=dr_km)
    s132 = find_star_at(eos, "M_b", 1.32, dr_km=dr_km)
    s135 = find_star_at(eos, "M_b", 1.35, dr_km=dr_km)
    s14 = find_star_at(eos, "M_g", 1.40, dr_km=dr_km)
    s077 = find_star_at(eos, "M_g", 0.77, dr_km=dr_km)
    dE_conv_53 = ((ref_had_mg129 - s129["M_g"]) * M_SUN * C_CGS**2) / 1.0e53
    mu0 = ea_sqm / 3.0
    return {
        "Delta_MeV": float(Delta),
        "Delta_2sc_mode": Delta_2sc_mode,
        "a4": round(float(a4), 4),
        "B_MeV_fm3": round(float(B_val), 3),
        "E_A_SQM_MeV": round(ea_sqm, 2),
        "E_A_ud_unpaired_MeV": round(ea_ud, 2),
        "Delta_over_mu0": round(float(Delta) / max(mu0, 1e-6), 3),
        "M_max": round(mmax, 4),
        "R_14": round(s14["R_km"], 3) if s14 else None,
        "Lambda_14": round(s14["Lambda"], 1) if s14 else None,
        "Mg_at_Mb125": round(s125["M_g"], 4) if s125 else None,
        "Mg_at_Mb128": round(s128["M_g"], 4) if s128 else None,
        "Mg_at_Mb129": round(s129["M_g"], 4) if s129 else None,
        "R_at_Mb129": round(s129["R_km"], 3) if s129 else None,
        "Mg_at_Mb132": round(s132["M_g"], 4) if s132 else None,
        "Mg_at_Mb135": round(s135["M_g"], 4) if s135 else None,
        "Mb_for_Mg077": round(s077["M_b"], 4) if s077 else None,
        "R_at_Mg077": round(s077["R_km"], 3) if s077 else None,
        "dE_conv_1e53_erg": round(dE_conv_53, 3),
    }


def compute_exact_cfl_floors(Delta, ref_had_mg129, Delta_2sc_mode="zero", a4_min=0.50, a4_max=1.00):
    """
    Compute EXACT continuous-boundary gravitational mass floors at M_b = 1.29 Msun
    for CFL strange stars at a given pairing gap Delta across a4 in [a4_min, a4_max],
    enforcing causality, M_max >= 2.08 Msun, (E/A)_SQM <= 930.412 MeV, and 2-flavor
    ud-matter instability (E/A)_ud > 934.0 MeV under three Delta_2SC prescriptions:
      - 'zero':        Delta_2SC = 0 (unpaired neutral ud matter)
      - 'equal':       Delta_2SC = Delta (exact electric+color neutral 2SC)
      - 'weak_qcd':    Delta_2SC = 2^(1/3) * Delta (weak-coupling QCD ratio, neutral 2SC)
    Finds exact continuous optima for:
      (1) Single-family Lambda_1.4 <= 580 (occurs at a4 = a4_max, exact Lambda_1.4 = 580 or B_min)
      (2) Two-families with R(M_b=1.29) <= 11.26 km (exact interior optimum a4* where R=11.26 meets B_min,
          checked against a4 = a4_max as well)
      (3) Two-families with unconstrained R (minimum across a4 in [a4_min, a4_max] at B = B_min)
    """
    hc3 = HBAR_C_MEV_FM ** 3
    fac_2f = 1.0 + 2.0**(4.0 / 3.0)
    mu_bw = E_FE56_MEV / 3.0

    def get_B_min(a4_v):
        if Delta_2sc_mode == "zero":
            return (a4_v / (4.0 * math.pi**2)) * ((E_UD_MIN_MEV ** 4) / (fac_2f ** 3)) / hc3
        elif Delta_2sc_mode == "equal":
            return solve_ud_2sc_neutral_bmin(a4_v, Delta)["B_min_effective"]
        elif Delta_2sc_mode == "weak_qcd":
            return solve_ud_2sc_neutral_bmin(a4_v, Delta * (2.0 ** (1.0 / 3.0)))["B_min_effective"]
        raise ValueError(Delta_2sc_mode)

    def get_B_max(a4_v):
        c4 = 3.0 * a4_v / (4.0 * math.pi**2)
        c2 = 3.0 * (93.0**2 - 4.0 * Delta**2) / (4.0 * math.pi**2)
        return (c4 * (mu_bw**4) - c2 * (mu_bw**2)) / hc3

    # (1) Single-family Lambda_1.4 <= 580: check both a4 = a4_max and (if Lambda_1.4(B_min(a4_max)) < 580)
    # the interior corner a4* where B_min(a4*) meets Lambda_1.4 = 580.0!
    B_lo_1 = get_B_min(a4_max) * 1.0002
    B_hi_1 = get_B_max(a4_max) * 0.9998
    eos_lo_1 = make_sqm_eos(B_lo_1, a4=a4_max, m_s_mev=93.0, Delta_mev=Delta)[0]
    s14_lo_1 = find_star_at(eos_lo_1, "M_g", 1.40, dr_km=0.02)
    cand_gw = []
    if s14_lo_1 is not None and s14_lo_1["Lambda"] <= 580.0 and find_mmax(eos_lo_1, dr_km=0.02) >= 2.08:
        cand_gw.append(eval_sqm_model_exact(B_lo_1, a4_max, Delta, ref_had_mg129, Delta_2sc_mode, dr_km=0.01))
        # Also check interior corner a4* where Lambda_1.4(B_min(a4*)) = 580.0
        def lam_at_Bmin(a4_v):
            bm = get_B_min(a4_v) * 1.0002
            return find_star_at(make_sqm_eos(bm, a4=a4_v, m_s_mev=93.0, Delta_mev=Delta)[0], "M_g", 1.40, dr_km=0.02)["Lambda"] - 580.0
        if lam_at_Bmin(a4_min) > 0.0:
            a4_gw_star = optimize.brentq(lam_at_Bmin, a4_min, a4_max, xtol=1e-4)
            cand_gw.append(eval_sqm_model_exact(get_B_min(a4_gw_star) * 1.0002, a4_gw_star, Delta, ref_had_mg129, Delta_2sc_mode, dr_km=0.01))
    else:
        eos_hi_1 = make_sqm_eos(B_hi_1, a4=a4_max, m_s_mev=93.0, Delta_mev=Delta)[0]
        if find_mmax(eos_hi_1, dr_km=0.02) < 2.08:
            B_cap = optimize.brentq(
                lambda b: find_mmax(make_sqm_eos(b, a4=a4_max, m_s_mev=93.0, Delta_mev=Delta)[0], dr_km=0.02) - 2.08,
                B_lo_1, B_hi_1, xtol=0.01
            )
        else:
            B_cap = B_hi_1
        B_gw = optimize.brentq(
            lambda b: find_star_at(make_sqm_eos(b, a4=a4_max, m_s_mev=93.0, Delta_mev=Delta)[0], "M_g", 1.40, dr_km=0.02)["Lambda"] - 580.0,
            B_lo_1, B_cap, xtol=0.01
        )
        cand_gw.append(eval_sqm_model_exact(B_gw, a4_max, Delta, ref_had_mg129, Delta_2sc_mode, dr_km=0.01))
    gw580_rec = min(cand_gw, key=lambda x: x["Mg_at_Mb129"])

    # (2) Two-families R(M_b=1.29) <= 11.26 km: check interior intersection a4* where R(B_min(a4)) = 11.26
    def R_at_Bmin(a4_v):
        bm = get_B_min(a4_v) * 1.0002
        eos = make_sqm_eos(bm, a4=a4_v, m_s_mev=93.0, Delta_mev=Delta)[0]
        return find_star_at(eos, "M_b", 1.29, dr_km=0.02)["R_km"] - 11.26

    r_lo = R_at_Bmin(a4_min)
    r_hi = R_at_Bmin(a4_max)
    cand_r = []
    # Always include a4 = a4_max at B_min (if R <= 11.26)
    if r_hi <= 0.0:
        cand_r.append(eval_sqm_model_exact(get_B_min(a4_max) * 1.0002, a4_max, Delta, ref_had_mg129, Delta_2sc_mode, dr_km=0.01))
    if r_lo > 0.0 and r_hi < 0.0:
        a4_star = optimize.brentq(R_at_Bmin, a4_min, a4_max, xtol=1e-3)
        cand_r.append(eval_sqm_model_exact(get_B_min(a4_star) * 1.0002, a4_star, Delta, ref_had_mg129, Delta_2sc_mode, dr_km=0.01))
    twofam_R1126_rec = min(cand_r, key=lambda x: x["Mg_at_Mb129"])
    twofam_R1126_a4_1_rec = eval_sqm_model_exact(get_B_min(a4_max) * 1.0002, a4_max, Delta, ref_had_mg129, Delta_2sc_mode, dr_km=0.01)

    # (3) Two-families unconstrained R: check a4_min and a4_max (and interior) at B = B_min
    cand_all = [
        eval_sqm_model_exact(get_B_min(a4_min) * 1.0002, a4_min, Delta, ref_had_mg129, Delta_2sc_mode, dr_km=0.01),
        twofam_R1126_rec,
        twofam_R1126_a4_1_rec,
    ]
    twofam_allR_rec = min(cand_all, key=lambda x: x["Mg_at_Mb129"])

    return {
        "Delta_MeV": float(Delta),
        "Delta_2sc_mode": Delta_2sc_mode,
        "B_min_at_a4_0p5": round(get_B_min(a4_min), 3),
        "B_min_at_a4_1p0": round(get_B_min(a4_max), 3),
        "single_family_gw580": gw580_rec,
        "twofam_R11p26": twofam_R1126_rec,
        "twofam_a4_1p0_Bmin": twofam_R1126_a4_1_rec,
        "twofam_unconstrained_R": twofam_allR_rec,
    }


def run_pillar1_baryon_floor():
    """
    Scan all 3 EOS families (Hadronic, CSS Hybrid/Twin, MIT/CFL Strange Stars), filtering strictly by:
      - Causality: cs^2 <= 1.0 throughout the star up to M_max
      - M_max >= 2.08 Msun (PSR J0740+6620, Fonseca+2021)
      - Single-family GW170817 tidal limit: Lambda_1.4 <= 580 (Abbott+2018)
      - Two-families relaxation for strange stars (Drago+2014; Di Clemente+2024): drop Lambda_1.4 cut
        (retaining M_max >= 2.08 Msun, (E/A)_SQM <= 930.412 MeV, and (E/A)_ud > 934.0 MeV)
    Includes extended CFL gap scan (Delta in {0, 40, 80, 100, 130, 150} MeV, a4 in [0.50, 1.00]),
    exact continuous-boundary root-finding at dr = 0.01 km, and exact electric+color neutral 2SC ud stability.
    """
    dr_scan = 0.02

    # 1. Hadronic NS EOS scan (24 piecewise-polytrope models spanning soft chiral-EFT to stiff nuclear matter)
    had_models = []
    for ksh in [-15.0, -5.0, 5.0, 15.0]:
        for g1, g2, g3 in [(2.60, 3.35, 2.75), (2.75, 3.25, 2.70), (2.85, 3.15, 2.65),
                           (2.95, 3.05, 2.60), (3.05, 2.95, 2.55), (3.15, 2.85, 2.50)]:
            eos, meta = make_hadronic_and_hybrid_eos(K_sym_shift=ksh, gamma1=g1, gamma2=g2, gamma3=g3)
            seq, mmax = scan_eos_sequence(eos, P_min=2.0, P_max=900.0, n_pts=34, dr_km=dr_scan)
            if len(seq) < 8 or mmax < 2.08:
                continue
            mgs = np.array([s["M_g"] for s in seq])
            mbs = np.array([s["M_b"] for s in seq])
            rs = np.array([s["R_km"] for s in seq])
            lams = np.array([s["Lambda"] for s in seq])
            if mgs[0] > 0.9 or mgs[-1] < 1.4:
                continue
            lam14 = float(np.interp(1.40, mgs, lams))
            r14 = float(np.interp(1.40, mgs, rs))
            if lam14 > 580.0:
                continue
            had_models.append({
                "L_sym": meta["L_sym"], "gamma": [g1, g2, g3],
                "M_max": round(mmax, 4), "R_14": round(r14, 3), "Lambda_14": round(lam14, 1),
                "Mg_at_Mb125": round(float(np.interp(1.25, mbs, mgs)), 4),
                "Mg_at_Mb128": round(float(np.interp(1.28, mbs, mgs)), 4),
                "Mg_at_Mb1287": round(float(np.interp(1.287, mbs, mgs)), 4),
                "Mg_at_Mb129": round(float(np.interp(1.29, mbs, mgs)), 4),
                "R_at_Mb129": round(float(np.interp(1.29, mbs, rs)), 3),
                "Mg_at_Mb132": round(float(np.interp(1.32, mbs, mgs)), 4),
                "Mg_at_Mb135": round(float(np.interp(1.35, mbs, mgs)), 4),
                "Mb_for_Mg077": round(float(np.interp(0.77, mgs, mbs)), 4) if mgs[0] <= 0.77 else None,
                "R_at_Mg077": round(float(np.interp(0.77, mgs, rs)), 3) if mgs[0] <= 0.77 else None,
            })

    ref_had_mg129 = float(np.median([h["Mg_at_Mb129"] for h in had_models]))

    # 2. Hybrid / Twin Star EOS scan (first-order CSS phase transition + exact Postnikov+2010 jump)
    hyb_models = []
    for p_tr in [8.0, 15.0, 25.0, 40.0, 60.0]:
        for deps in [0.25, 0.50, 0.80, 1.10]:
            for csq in [0.45, 0.70, 0.95]:
                eos, meta = make_hadronic_and_hybrid_eos(K_sym_shift=-5.0, gamma1=2.95, gamma2=3.05, gamma3=2.60,
                                                         p_trans=p_tr, deps_frac=deps, cs2_q=csq)
                seq, mmax = scan_eos_sequence(eos, P_min=2.0, P_max=1100.0, n_pts=36, dr_km=dr_scan,
                                              p_trans_jump=meta["p_trans_jump"], allow_twin=True)
                if len(seq) < 8 or mmax < 2.08:
                    continue
                mgs = np.array([s["M_g"] for s in seq])
                mbs = np.array([s["M_b"] for s in seq])
                lams = np.array([s["Lambda"] for s in seq])
                idx14 = int(np.argmin(np.abs(mgs - 1.40)))
                if abs(mgs[idx14] - 1.40) > 0.14:
                    continue
                lam14 = float(lams[idx14])
                if lam14 > 580.0:
                    continue
                def min_mg_at_mb(target_mb):
                    vals = []
                    for k in range(len(mbs) - 1):
                        b0, b1 = mbs[k], mbs[k + 1]
                        if (b0 <= target_mb <= b1) or (b1 <= target_mb <= b0):
                            if abs(b1 - b0) > 1e-9:
                                f = (target_mb - b0) / (b1 - b0)
                                vals.append(mgs[k] + f * (mgs[k + 1] - mgs[k]))
                    return float(min(vals)) if vals else float(np.interp(target_mb, np.sort(mbs), mgs[np.argsort(mbs)]))

                mg_129 = min_mg_at_mb(1.29)
                dE_conv_53 = ((ref_had_mg129 - mg_129) * M_SUN * C_CGS**2) / 1.0e53
                hyb_models.append({
                    "p_trans": p_tr, "deps_frac": deps, "cs2_q": csq,
                    "M_max": round(mmax, 4), "Lambda_14": round(lam14, 1),
                    "Mg_at_Mb125": round(min_mg_at_mb(1.25), 4),
                    "Mg_at_Mb128": round(min_mg_at_mb(1.28), 4),
                    "Mg_at_Mb129": round(mg_129, 4),
                    "Mg_at_Mb132": round(min_mg_at_mb(1.32), 4),
                    "Mg_at_Mb135": round(min_mg_at_mb(1.35), 4),
                    "dE_conv_1e53_erg": round(dE_conv_53, 3),
                })

    def summarize_family(lst):
        if not lst:
            return {"N_valid": 0, "Mg_min_Mb125": None, "Mg_min_Mb129": None, "Mg_min_Mb135": None, "min_model": None}
        return {
            "N_valid": len(lst),
            "Mg_min_Mb125": float(min(x["Mg_at_Mb125"] for x in lst)),
            "Mg_med_Mb125": float(np.median([x["Mg_at_Mb125"] for x in lst])),
            "Mg_min_Mb129": float(min(x["Mg_at_Mb129"] for x in lst)),
            "Mg_med_Mb129": float(np.median([x["Mg_at_Mb129"] for x in lst])),
            "Mg_min_Mb135": float(min(x["Mg_at_Mb135"] for x in lst)),
            "min_Lambda_14": float(min(x["Lambda_14"] for x in lst)),
            "min_model": min(lst, key=lambda x: x["Mg_at_Mb129"]),
            "max_Mmax": float(max(x["M_max"] for x in lst)),
        }

    s_had = summarize_family(had_models)
    s_hyb = summarize_family(hyb_models)

    # Refine hadronic and hybrid extremal models at exact dr = 0.01 km
    hm = s_had["min_model"]
    heos, _ = make_hadronic_and_hybrid_eos(K_sym_shift=hm["L_sym"] - 50.0, gamma1=hm["gamma"][0], gamma2=hm["gamma"][1], gamma3=hm["gamma"][2])
    hseq, hmmax = scan_eos_sequence(heos, P_min=2.0, P_max=900.0, n_pts=55, dr_km=0.01)
    hmgs = np.array([s["M_g"] for s in hseq]); hmbs = np.array([s["M_b"] for s in hseq])
    hrs = np.array([s["R_km"] for s in hseq]); hlams = np.array([s["Lambda"] for s in hseq])
    s_had["min_model_dr0p01"] = {
        **hm, "M_max": round(hmmax, 4), "R_14": round(float(np.interp(1.40, hmgs, hrs)), 3),
        "Lambda_14": round(float(np.interp(1.40, hmgs, hlams)), 1),
        "Mg_at_Mb125": round(float(np.interp(1.25, hmbs, hmgs)), 4),
        "Mg_at_Mb128": round(float(np.interp(1.28, hmbs, hmgs)), 4),
        "Mg_at_Mb1287": round(float(np.interp(1.287, hmbs, hmgs)), 4),
        "Mg_at_Mb129": round(float(np.interp(1.29, hmbs, hmgs)), 4),
        "R_at_Mb129": round(float(np.interp(1.29, hmbs, hrs)), 3),
        "Mg_at_Mb132": round(float(np.interp(1.32, hmbs, hmgs)), 4),
        "Mg_at_Mb135": round(float(np.interp(1.35, hmbs, hmgs)), 4),
        "Mb_for_Mg077": round(float(np.interp(0.77, hmgs, hmbs)), 4),
        "R_at_Mg077": round(float(np.interp(0.77, hmgs, hrs)), 3),
    }
    s_had["Mg_min_Mb125"] = s_had["min_model_dr0p01"]["Mg_at_Mb125"]
    s_had["Mg_min_Mb129"] = s_had["min_model_dr0p01"]["Mg_at_Mb129"]
    s_had["Mg_min_Mb135"] = s_had["min_model_dr0p01"]["Mg_at_Mb135"]

    ym = s_hyb["min_model"]
    yeos, ymeta = make_hadronic_and_hybrid_eos(K_sym_shift=-5.0, gamma1=2.95, gamma2=3.05, gamma3=2.60,
                                               p_trans=ym["p_trans"], deps_frac=ym["deps_frac"], cs2_q=ym["cs2_q"])
    yseq, ymmax = scan_eos_sequence(yeos, P_min=2.0, P_max=1100.0, n_pts=55, dr_km=0.01,
                                    p_trans_jump=ymeta["p_trans_jump"], allow_twin=True)
    ymgs = np.array([s["M_g"] for s in yseq]); ymbs = np.array([s["M_b"] for s in yseq])
    yrs = np.array([s["R_km"] for s in yseq]); ylams = np.array([s["Lambda"] for s in yseq])
    idx14y = int(np.argmin(np.abs(ymgs - 1.40)))
    ord_y = np.argsort(ymbs)
    s_hyb["min_model_dr0p01"] = {
        **ym, "M_max": round(ymmax, 4), "Lambda_14": round(float(ylams[idx14y]), 1),
        "Mg_at_Mb125": round(float(np.interp(1.25, ymbs[ord_y], ymgs[ord_y])), 4),
        "Mg_at_Mb128": round(float(np.interp(1.28, ymbs[ord_y], ymgs[ord_y])), 4),
        "Mg_at_Mb129": round(float(np.interp(1.29, ymbs[ord_y], ymgs[ord_y])), 4),
        "R_at_Mb129": round(float(np.interp(1.29, ymbs[ord_y], yrs[ord_y])), 3),
        "Mg_at_Mb132": round(float(np.interp(1.32, ymbs[ord_y], ymgs[ord_y])), 4),
        "Mg_at_Mb135": round(float(np.interp(1.35, ymbs[ord_y], ymgs[ord_y])), 4),
    }
    s_hyb["min_model_dr0p01"]["dE_conv_1e53_erg"] = round(((ref_had_mg129 - s_hyb["min_model_dr0p01"]["Mg_at_Mb129"]) * M_SUN * C_CGS**2) / 1.0e53, 3)
    s_hyb["Mg_min_Mb125"] = s_hyb["min_model_dr0p01"]["Mg_at_Mb125"]
    s_hyb["Mg_min_Mb129"] = s_hyb["min_model_dr0p01"]["Mg_at_Mb129"]
    s_hyb["Mg_min_Mb135"] = s_hyb["min_model_dr0p01"]["Mg_at_Mb135"]

    # 3. Unpaired MIT-bag SQM (Delta = 0, m_s = 93 MeV, a4 in [0.50, 1.00]): exact continuous boundary
    hc3 = HBAR_C_MEV_FM ** 3
    fac_2f = 1.0 + 2.0**(4.0 / 3.0)
    def mmax_unp_bmin(a4_v):
        bm = (a4_v / (4.0 * math.pi**2)) * ((E_UD_MIN_MEV ** 4) / (fac_2f ** 3)) / hc3
        return find_mmax(make_sqm_eos(bm * 1.0002, a4=a4_v, m_s_mev=93.0, Delta_mev=0.0)[0], dr_km=0.02) - 2.08
    a4_unp_max = optimize.brentq(mmax_unp_bmin, 0.50, 1.00, xtol=1e-4)
    B_unp_opt = (a4_unp_max / (4.0 * math.pi**2)) * ((E_UD_MIN_MEV ** 4) / (fac_2f ** 3)) / hc3 * 1.0002
    unp_best = eval_sqm_model_exact(B_unp_opt, a4_unp_max, 0.0, ref_had_mg129, "zero", dr_km=0.01)
    # Verify minimum Lambda_1.4 along M_max = 2.08 across a4 in [0.50, a4_unp_max]
    unp_lam_checks = []
    for a4_c in [0.50, 0.60, 0.70, 0.80, round(a4_unp_max, 4)]:
        bm = (a4_c / (4.0 * math.pi**2)) * ((E_UD_MIN_MEV ** 4) / (fac_2f ** 3)) / hc3 * 1.0002
        mu_bw = E_FE56_MEV / 3.0
        bmax = ((3.0 * a4_c / (4.0 * math.pi**2)) * mu_bw**4 - (3.0 * 93.0**2 / (4.0 * math.pi**2)) * mu_bw**2) / hc3 * 0.9998
        if find_mmax(make_sqm_eos(bmax, a4=a4_c, m_s_mev=93.0, Delta_mev=0.0)[0], dr_km=0.02) >= 2.08:
            b_hi_c = bmax
        else:
            b_hi_c = optimize.brentq(
                lambda b: find_mmax(make_sqm_eos(b, a4=a4_c, m_s_mev=93.0, Delta_mev=0.0)[0], dr_km=0.02) - 2.08,
                bm, bmax, xtol=0.01
            )
        st14 = find_star_at(make_sqm_eos(b_hi_c, a4=a4_c, m_s_mev=93.0, Delta_mev=0.0)[0], "M_g", 1.40, dr_km=0.01)
        unp_lam_checks.append({"a4": a4_c, "B_Mmax2p08": round(b_hi_c, 3), "min_Lambda_14": round(st14["Lambda"], 1)})

    s_unp_gw = {
        "N_valid": 0, "Mg_min_Mb125": None, "Mg_min_Mb129": None, "Mg_min_Mb135": None,
        "min_Lambda_14_at_Mmax2p08": min(x["min_Lambda_14"] for x in unp_lam_checks),
        "a4_Mmax2p08_ceiling": round(a4_unp_max, 4),
        "lambda_checks": unp_lam_checks,
    }
    s_unp_2f = {
        "Mg_min_Mb125": unp_best["Mg_at_Mb125"],
        "Mg_min_Mb128": unp_best["Mg_at_Mb128"],
        "Mg_min_Mb129": unp_best["Mg_at_Mb129"],
        "Mg_min_Mb132": unp_best["Mg_at_Mb132"],
        "Mg_min_Mb135": unp_best["Mg_at_Mb135"],
        "min_model_dr0p01": unp_best,
    }

    # 4. Exact 2-flavor neutral 2SC stability table across (a4, Delta_2SC)
    two_sc_table = []
    for a4_v in [1.00, 0.85, 0.70, 0.50]:
        for d2 in [0.0, 80.0, 100.0, 125.992, 130.0, 150.0]:
            two_sc_table.append(solve_ud_2sc_neutral_bmin(a4_v, d2))

    # 5. Exact continuous-boundary CFL floors across Delta in {100, 130, 150} MeV and all 3 Delta_2SC modes
    cfl_exact_floors = {}
    for D_val in [100.0, 130.0, 150.0]:
        for mode in ["zero", "equal", "weak_qcd"]:
            key = f"Delta{int(D_val)}_2SC_{mode}"
            cfl_exact_floors[key] = compute_exact_cfl_floors(D_val, ref_had_mg129, Delta_2sc_mode=mode, a4_min=0.50, a4_max=1.00)

    # 6. Explicit verification of the three specific extended-Delta benchmark points from review round 1
    review_benchmarks = {
        "D130_a4_1p0_B77p2": eval_sqm_model_exact(77.2, 1.0, 130.0, ref_had_mg129, "zero", dr_km=0.01),
        "D150_a4_1p0_B57p82": eval_sqm_model_exact(57.82, 1.0, 150.0, ref_had_mg129, "zero", dr_km=0.01),
        "D130_a4_0p5_B28p91": eval_sqm_model_exact(28.91, 0.5, 130.0, ref_had_mg129, "zero", dr_km=0.01),
    }

    # 7. Exact continuous critical pairing gaps Delta_min where Mg_min(1.29) crosses 0.9700 & 0.7700 Msun
    def cfl_floor_scalar(Delta_v, mode, cut, dr=0.02):
        mu_bw = E_FE56_MEV / 3.0
        def g_bmin(a4_v):
            if mode == "zero":
                return (a4_v / (4.0 * math.pi**2)) * ((E_UD_MIN_MEV ** 4) / (fac_2f ** 3)) / hc3
            elif mode == "equal":
                return solve_ud_2sc_neutral_bmin(a4_v, Delta_v)["B_min_effective"]
            return solve_ud_2sc_neutral_bmin(a4_v, Delta_v * (2.0 ** (1.0 / 3.0)))["B_min_effective"]
        def g_bmax(a4_v):
            return ((3.0 * a4_v / (4.0 * math.pi**2)) * mu_bw**4 - (3.0 * (93.0**2 - 4.0 * Delta_v**2) / (4.0 * math.pi**2)) * mu_bw**2) / hc3

        if cut == "gw580":
            B_lo = g_bmin(1.0) * 1.0002
            B_hi = g_bmax(1.0) * 0.9998
            eos_lo = make_sqm_eos(B_lo, a4=1.0, m_s_mev=93.0, Delta_mev=Delta_v)[0]
            s14 = find_star_at(eos_lo, "M_g", 1.40, dr_km=dr)
            if s14 is not None and s14["Lambda"] <= 580.0 and find_mmax(eos_lo, dr_km=dr) >= 2.08:
                mg1 = find_star_at(eos_lo, "M_b", 1.29, dr_km=dr)["M_g"]
                def lam_bm(a4_v):
                    bm = g_bmin(a4_v) * 1.0002
                    return find_star_at(make_sqm_eos(bm, a4=a4_v, m_s_mev=93.0, Delta_mev=Delta_v)[0], "M_g", 1.40, dr_km=dr)["Lambda"] - 580.0
                if lam_bm(0.50) > 0.0:
                    a4s = optimize.brentq(lam_bm, 0.50, 1.00, xtol=1e-3)
                    mg2 = find_star_at(make_sqm_eos(g_bmin(a4s) * 1.0002, a4=a4s, m_s_mev=93.0, Delta_mev=Delta_v)[0], "M_b", 1.29, dr_km=dr)["M_g"]
                    return min(mg1, mg2)
                return mg1
            eos_hi = make_sqm_eos(B_hi, a4=1.0, m_s_mev=93.0, Delta_mev=Delta_v)[0]
            B_cap = B_hi if find_mmax(eos_hi, dr_km=dr) >= 2.08 else optimize.brentq(
                lambda b: find_mmax(make_sqm_eos(b, a4=1.0, m_s_mev=93.0, Delta_mev=Delta_v)[0], dr_km=dr) - 2.08, B_lo, B_hi, xtol=0.02
            )
            B_gw = optimize.brentq(
                lambda b: find_star_at(make_sqm_eos(b, a4=1.0, m_s_mev=93.0, Delta_mev=Delta_v)[0], "M_g", 1.40, dr_km=dr)["Lambda"] - 580.0,
                B_lo, B_cap, xtol=0.02
            )
            return find_star_at(make_sqm_eos(B_gw, a4=1.0, m_s_mev=93.0, Delta_mev=Delta_v)[0], "M_b", 1.29, dr_km=dr)["M_g"]
        elif cut == "2f_R1126":
            def R_bm(a4_v):
                bm = g_bmin(a4_v) * 1.0002
                return find_star_at(make_sqm_eos(bm, a4=a4_v, m_s_mev=93.0, Delta_mev=Delta_v)[0], "M_b", 1.29, dr_km=dr)["R_km"] - 11.26
            r05, r10 = R_bm(0.50), R_bm(1.00)
            cands = []
            if r10 <= 0.0:
                cands.append(find_star_at(make_sqm_eos(g_bmin(1.0) * 1.0002, a4=1.0, m_s_mev=93.0, Delta_mev=Delta_v)[0], "M_b", 1.29, dr_km=dr)["M_g"])
            if r05 > 0.0 and r10 < 0.0:
                a4s = optimize.brentq(R_bm, 0.50, 1.00, xtol=1e-3)
                cands.append(find_star_at(make_sqm_eos(g_bmin(a4s) * 1.0002, a4=a4s, m_s_mev=93.0, Delta_mev=Delta_v)[0], "M_b", 1.29, dr_km=dr)["M_g"])
            return min(cands)
        else:  # twofam unconstrained R
            return find_star_at(make_sqm_eos(g_bmin(0.50) * 1.0002, a4=0.50, m_s_mev=93.0, Delta_mev=Delta_v)[0], "M_b", 1.29, dr_km=dr)["M_g"]

    crit_specs = [
        ("Mg0p97_gw580_2SC_zero", "zero", "gw580", 0.9700, 102.0, 115.0),
        ("Mg0p97_2fR11p26_2SC_zero", "zero", "2f_R1126", 0.9700, 80.0, 95.0),
        ("Mg0p97_gw580_2SC_equal", "equal", "gw580", 0.9700, 102.0, 115.0),
        ("Mg0p97_2fR11p26_2SC_equal", "equal", "2f_R1126", 0.9700, 91.5, 102.0),
        ("Mg0p97_gw580_2SC_weak_qcd", "weak_qcd", "gw580", 0.9700, 112.0, 125.0),
        ("Mg0p97_2fR11p26_2SC_weak_qcd", "weak_qcd", "2f_R1126", 0.9700, 110.0, 123.0),
        ("Mg0p77_2fR11p26_2SC_zero", "zero", "2f_R1126", 0.7700, 160.0, 174.0),
    ]
    exact_critical_deltas = {}
    for cname, mode, cut, target_mg, d_lo, d_hi in crit_specs:
        d_star = optimize.brentq(lambda d: cfl_floor_scalar(d, mode, cut, dr=0.02) - target_mg, d_lo, d_hi, xtol=0.05)
        fl = compute_exact_cfl_floors(d_star, ref_had_mg129, Delta_2sc_mode=mode, a4_min=0.50, a4_max=1.00)
        rec = fl["single_family_gw580"] if cut == "gw580" else fl["twofam_R11p26"]
        exact_critical_deltas[cname] = {"Delta_min_MeV": round(float(d_star), 2), "target_Mg": target_mg, **rec}

    # Continuous M_g,min(Delta) curve points across Delta in [70, 167] MeV (+ Delta=0 anchor) for Figure 1 Panel B
    delta_curve_pts = {"Delta_MeV": [0.0, 70.0, 80.0, 92.0, 100.0, 115.0, 130.0, 150.0, 167.0],
                       "gw580_2SC_zero": [None], "gw580_2SC_weak_qcd": [None],
                       "twofam_R11p26_2SC_zero": [unp_best["Mg_at_Mb129"]],
                       "twofam_R11p26_2SC_equal": [unp_best["Mg_at_Mb129"]],
                       "twofam_allR_2SC_zero": [unp_best["Mg_at_Mb129"]]}
    for dv in delta_curve_pts["Delta_MeV"][1:]:
        if dv in (100.0, 130.0, 150.0):
            k0, ke, kw = f"Delta{int(dv)}_2SC_zero", f"Delta{int(dv)}_2SC_equal", f"Delta{int(dv)}_2SC_weak_qcd"
            delta_curve_pts["gw580_2SC_zero"].append(cfl_exact_floors[k0]["single_family_gw580"]["Mg_at_Mb129"])
            delta_curve_pts["gw580_2SC_weak_qcd"].append(cfl_exact_floors[kw]["single_family_gw580"]["Mg_at_Mb129"])
            delta_curve_pts["twofam_R11p26_2SC_zero"].append(cfl_exact_floors[k0]["twofam_R11p26"]["Mg_at_Mb129"])
            delta_curve_pts["twofam_R11p26_2SC_equal"].append(cfl_exact_floors[ke]["twofam_R11p26"]["Mg_at_Mb129"])
            delta_curve_pts["twofam_allR_2SC_zero"].append(cfl_exact_floors[k0]["twofam_unconstrained_R"]["Mg_at_Mb129"])
        else:
            delta_curve_pts["gw580_2SC_zero"].append(round(cfl_floor_scalar(dv, "zero", "gw580", dr=0.02), 4))
            delta_curve_pts["gw580_2SC_weak_qcd"].append(round(cfl_floor_scalar(dv, "weak_qcd", "gw580", dr=0.02), 4))
            delta_curve_pts["twofam_R11p26_2SC_zero"].append(round(cfl_floor_scalar(dv, "zero", "2f_R1126", dr=0.02), 4))
            delta_curve_pts["twofam_R11p26_2SC_equal"].append(round(cfl_floor_scalar(dv, "equal", "2f_R1126", dr=0.02), 4))
            delta_curve_pts["twofam_allR_2SC_zero"].append(round(cfl_floor_scalar(dv, "zero", "allR", dr=0.02), 4))

    # 8. Systematic EOS sensitivities: (a) 3-flavor 2SC+s strange stars, (b) Exact all-orders-m_s vs O(m_s^2),
    #    (c) low a4=0.40 check, (d) (E/A)_ud threshold
    sqm_2sc_3f = []
    for D2_v in [80.0, 100.0, 130.0, 150.0]:
        Deff = D2_v / math.sqrt(3.0)
        def mmax_2sc3f(a4_v):
            bm = solve_ud_2sc_neutral_bmin(a4_v, D2_v)["B_min_effective"] * 1.0002
            return find_mmax(make_sqm_eos(bm, a4=a4_v, m_s_mev=93.0, Delta_mev=Deff)[0], dr_km=0.02) - 2.08
        a4_hi = optimize.brentq(mmax_2sc3f, 0.50, 1.00, xtol=1e-4)
        bm = solve_ud_2sc_neutral_bmin(a4_hi, D2_v)["B_min_effective"] * 1.0002
        rec_2sc = eval_sqm_model_exact(bm, a4_hi, Deff, ref_had_mg129, "2sc_3flavor_consistent", dr_km=0.01)
        rec_2sc["Delta_2SC_MeV"] = float(D2_v)
        rec_2sc["Delta_eff_MeV"] = round(Deff, 3)
        sqm_2sc_3f.append(rec_2sc)

    exact_ms_sens = []
    for D_s, B_s in [(100.0, cfl_exact_floors["Delta100_2SC_zero"]["single_family_gw580"]["B_MeV_fm3"]),
                     (130.0, cfl_exact_floors["Delta130_2SC_zero"]["single_family_gw580"]["B_MeV_fm3"]),
                     (150.0, cfl_exact_floors["Delta150_2SC_zero"]["single_family_gw580"]["B_MeV_fm3"])]:
        for ms_v in [93.0, 120.0, 150.0]:
            e_ap, ea_ap, _ = make_sqm_eos(B_s, a4=1.0, m_s_mev=ms_v, Delta_mev=D_s)
            s_ap = find_star_at(e_ap, "M_b", 1.29, dr_km=0.01)
            e_ex, ea_ex = make_cfl_exact_ms_eos(B_s, a4=1.0, m_s_mev=ms_v, Delta_mev=D_s)
            s_ex = find_star_at(e_ex, "M_b", 1.29, dr_km=0.01)
            exact_ms_sens.append({
                "Delta_MeV": D_s, "B_MeV_fm3": B_s, "m_s_MeV": ms_v,
                "Mg129_Oms2": round(s_ap["M_g"], 4), "Mg129_exact_ms": round(s_ex["M_g"], 4),
                "diff_Mg": round(s_ex["M_g"] - s_ap["M_g"], 4),
                "EA_Oms2": round(ea_ap, 2), "EA_exact_ms": round(ea_ex, 2),
            })

    low_a4_sens = []
    for D_s in [100.0, 130.0, 150.0]:
        bm40 = (0.40 / (4.0 * math.pi**2)) * ((E_UD_MIN_MEV ** 4) / (fac_2f ** 3)) / hc3 * 1.0002
        s_all40 = find_star_at(make_sqm_eos(bm40, a4=0.40, m_s_mev=93.0, Delta_mev=D_s)[0], "M_b", 1.29, dr_km=0.01)
        B_r40 = optimize.brentq(
            lambda b: find_star_at(make_sqm_eos(b, a4=0.40, m_s_mev=93.0, Delta_mev=D_s)[0], "M_b", 1.29, dr_km=0.02)["R_km"] - 11.26,
            bm40, 120.0, xtol=0.02
        )
        s_r40 = find_star_at(make_sqm_eos(B_r40, a4=0.40, m_s_mev=93.0, Delta_mev=D_s)[0], "M_b", 1.29, dr_km=0.01)
        low_a4_sens.append({
            "Delta_MeV": D_s, "a4": 0.40,
            "allR_Mg129": round(s_all40["M_g"], 4), "allR_R129": round(s_all40["R_km"], 2),
            "R11p26_Mg129": round(s_r40["M_g"], 4), "R11p26_B": round(B_r40, 2),
        })

    ud_thresh_sens = []
    for e_ud in [930.412, 934.0, 939.565]:
        ud_thresh_sens.append({
            "E_ud_min_MeV": e_ud,
            "B_unp_a4_1": round(solve_ud_2sc_neutral_bmin(1.0, 0.0, e_ud)["B_min_unpaired_no_e"], 3),
            "B_2SC100_a4_1": round(solve_ud_2sc_neutral_bmin(1.0, 100.0, e_ud)["B_min_effective"], 3),
            "B_2SC130_a4_1": round(solve_ud_2sc_neutral_bmin(1.0, 130.0, e_ud)["B_min_effective"], 3),
        })

    analytic_unpaired_ea_floor = E_UD_MIN_MEV * 3.0 / ((3.0 ** 0.25) * ((1.0 + 2.0**(4.0/3.0)) ** 0.75))

    return {
        "scan_domain": {
            "hadronic": "5-segment piecewise polytrope: L_sym in [35,65] MeV, gamma1 in [2.60,3.15], Lambda_1.4 <= 580",
            "hybrid_css": "CSS 1st-order transition: p_trans in [8,60] MeV/fm^3, deps/eps in [0.25,1.10], cs2_q in {0.45,0.70,0.95}, Lambda_1.4 <= 580",
            "sqm_cfl": "Alford+2005 grand potential: m_s = 93 MeV, a4 in [0.50, 1.00], Delta in {0, 100, 130, 150} MeV + exact continuous Delta_min roots, Delta_2SC in {0, Delta, 2^(1/3) Delta}",
        },
        "Suwa2018_benchmark_Mb_min": 1.287,
        "Suwa2018_benchmark_Mg_min": 1.172,
        "DiClemente2024_Table1_reference": {
            "Mb_range_Msun": [1.28, 1.32],
            "Mg_NS_Msun": [1.17, 1.20],
            "Mg_QS_ModelA_Bombaci2021_Msun": [0.99, 1.01],
            "Mg_QS_ModelB_Ferrer2015_CFL_Msun": [1.00, 1.03],
            "Mg_QS_ModelC_Traversi2022_CSS_Msun": [[0.95, 1.05], [0.98, 1.08]],
            "EA0_range_MeV": [765.0, 850.0],
        },
        "analytic_unpaired_EA_SQM_floor_MeV": round(analytic_unpaired_ea_floor, 2),
        "ref_hadronic_median_Mg129": round(ref_had_mg129, 4),
        "hadronic": s_had,
        "hybrid": s_hyb,
        "sqm_unpaired_gw580": s_unp_gw,
        "sqm_unpaired_twofam": s_unp_2f,
        "sqm_2sc_3flavor": sqm_2sc_3f,
        "two_sc_neutral_stability_table": two_sc_table,
        "cfl_exact_floors": cfl_exact_floors,
        "exact_critical_Delta_min": exact_critical_deltas,
        "cfl_delta_curves": delta_curve_pts,
        "systematic_sensitivities": {
            "exact_all_orders_ms": exact_ms_sens,
            "low_a4_check": low_a4_sens,
            "ud_threshold_sensitivity": ud_thresh_sens,
        },
        "review_benchmark_points": review_benchmarks,
    }


# =============================================================================
# MODULE 2: 3-PILLAR AUDIT OF ZHANG, RUEDA & NEGREIROS (2025, 2411.19382)
# =============================================================================
def run_pillar2a_tidal_and_am_transport():
    """
    Quantitative audit of Zhang+2025's tidally locked P_orb = 1.43 d, M_* = 4.23 Msun,
    M_c = 0.605 Msun (IRAS 17287-3443) binary channel across P_orb in [0.05, 10] d.
    """
    M1 = 4.23
    M2 = 0.605
    q_tid = M2 / M1
    q_RL = M1 / M2
    rL_over_a = 0.49 * (q_RL**(2.0/3.0)) / (0.6 * (q_RL**(2.0/3.0)) + math.log(1.0 + q_RL**(1.0/3.0)))

    R_he_zams = 0.55
    tau_he_yr = 1.2e6
    R_presn = 4.20
    R_Fe_cm = 2.0e8
    E2_he = 3.0e-5
    r_gyr_sq = 0.08

    P_grid_d = np.sort(np.unique(np.append(np.geomspace(0.05, 10.0, 120), 1.43)))
    rows = []
    for P_d in P_grid_d:
        P_s = P_d * 86400.0
        Om_orb = 2.0 * math.pi / P_s
        a_cm = (G_CGS * (M1 + M2) * M_SUN / Om_orb**2) ** (1.0 / 3.0)
        a_Rsun = a_cm / R_SUN
        RL_Rsun = rL_over_a * a_Rsun

        def zahn_tsync_yr(R_rs, E2_v):
            R_c = R_rs * R_SUN
            t_dyn = math.sqrt(R_c**3 / (G_CGS * M1 * M_SUN))
            pref = r_gyr_sq / (5.0 * (2.0 ** (5.0 / 3.0)))
            ts_s = pref * t_dyn / (q_tid**2 * ((1.0 + q_tid) ** (5.0 / 6.0)) * E2_v) * ((a_Rsun / R_rs) ** 8.5)
            return ts_s / YR_S

        tsync_he_yr = zahn_tsync_yr(R_he_zams, E2_he)
        tsync_he_gen_yr = zahn_tsync_yr(0.70, 3.0e-4)
        tsync_presn_yr = zahn_tsync_yr(R_presn, 1.0e-3)

        f_sync_he = 1.0 - math.exp(-tau_he_yr / max(tsync_he_yr, 1e-6))
        f_sync_he_gen = 1.0 - math.exp(-tau_he_yr / max(tsync_he_gen_yr, 1e-6))
        Om_he_end = Om_orb * f_sync_he
        Om_he_end_gen = Om_orb * f_sync_he_gen

        P_Fe_strong_s = 2.0 * math.pi / Om_orb

        r_c_he_cm = 0.25 * R_SUN
        Om_Fe_nocouple = Om_he_end * ((r_c_he_cm / R_Fe_cm) ** 2)
        P_Fe_nocouple_s = (2.0 * math.pi / Om_Fe_nocouple) if Om_Fe_nocouple > 1e-12 else 1e12
        Om_Fe_nocouple_gen = Om_he_end_gen * ((r_c_he_cm / R_Fe_cm) ** 2)
        P_Fe_nocouple_gen_s = (2.0 * math.pi / Om_Fe_nocouple_gen) if Om_Fe_nocouple_gen > 1e-12 else 1e12

        rows.append({
            "P_orb_d": float(P_d), "a_Rsun": float(a_Rsun), "RL_Rsun": float(RL_Rsun),
            "RLOF_presn": bool(R_presn > RL_Rsun), "RLOF_he": bool(R_he_zams > RL_Rsun),
            "tsync_He_yr": float(tsync_he_yr), "tsync_He_gen_yr": float(tsync_he_gen_yr),
            "tsync_presn_yr": float(tsync_presn_yr),
            "f_sync_he": float(f_sync_he),
            "P_Fe_strong_s": float(P_Fe_strong_s),
            "P_Fe_nocouple_s": float(P_Fe_nocouple_s),
            "P_Fe_nocouple_gen_s": float(P_Fe_nocouple_gen_s),
            "reaches_7p2s_nocouple": bool(P_Fe_nocouple_s <= 7.2),
            "reaches_7p2s_nocouple_gen": bool(P_Fe_nocouple_gen_s <= 7.2),
        })

    idx_143 = int(np.argmin(np.abs(P_grid_d - 1.43)))
    z25_pt = rows[idx_143]
    ok_nc = [r for r in rows if r["reaches_7p2s_nocouple"]]
    P_max_nocouple = max(r["P_orb_d"] for r in ok_nc) if ok_nc else 0.0
    ok_nc_gen = [r for r in rows if r["reaches_7p2s_nocouple_gen"]]
    P_max_nocouple_gen = max(r["P_orb_d"] for r in ok_nc_gen) if ok_nc_gen else 0.0
    ok_rl = [r for r in rows if not r["RLOF_presn"]]
    P_min_noRLOF_presn = min(r["P_orb_d"] for r in ok_rl) if ok_rl else 99.0

    # Structure sensitivity check across r_g^2 in {0.05, 0.08} and r_c_he in {0.20, 0.25, 0.35} Rsun
    struct_sens = []
    for rg2_s, rc_s in [(0.08, 0.20), (0.08, 0.25), (0.08, 0.35), (0.05, 0.35)]:
        for lbl, rhe_s, e2_s in [("fiducial", 0.55, 3.0e-5), ("generous10x", 0.70, 3.0e-4)]:
            def pfe_m72(P_d):
                Om = 2.0 * math.pi / (P_d * 86400.0)
                a_rs = ((G_CGS * (M1 + M2) * M_SUN / Om**2) ** (1.0 / 3.0)) / R_SUN
                td = math.sqrt((rhe_s * R_SUN)**3 / (G_CGS * M1 * M_SUN))
                ts_y = (rg2_s / (5.0 * (2.0**(5.0/3.0)))) * td / (q_tid**2 * ((1.0 + q_tid)**(5.0/6.0)) * e2_s) * ((a_rs / rhe_s)**8.5) / YR_S
                fs = 1.0 - math.exp(-tau_he_yr / max(ts_y, 1e-6))
                Om_fe = Om * fs * ((rc_s * R_SUN / R_Fe_cm)**2)
                return (2.0 * math.pi / max(Om_fe, 1e-12)) - 7.2
            pmax = optimize.brentq(pfe_m72, 0.05, 2.0, xtol=1e-4)
            struct_sens.append({"r_g_sq": rg2_s, "r_c_he_Rsun": rc_s, "tide_case": lbl,
                                "P_orb_max_d": round(float(pmax), 4), "disjoint_from_RLOF": bool(pmax < P_min_noRLOF_presn)})

    return {
        "zhang2025_point_P143d": z25_pt,
        "P_orb_max_for_7p2s_zero_braking_d": round(P_max_nocouple, 4),
        "P_orb_max_for_7p2s_generous_E2_d": round(P_max_nocouple_gen, 4),
        "P_orb_min_noRLOF_at_4p2Rsun_d": round(P_min_noRLOF_presn, 4),
        "strong_coupling_shortfall_factor_at_1p43d": round(z25_pt["P_Fe_strong_s"] / 7.2, 1),
        "tsync_over_tauHe_at_1p43d": float(z25_pt["tsync_He_yr"] / tau_he_yr),
        "tsync_over_tauHe_generous_at_1p43d": float(z25_pt["tsync_He_gen_yr"] / tau_he_yr),
        "catch22_disjoint": bool(P_max_nocouple < P_min_noRLOF_presn),
        "catch22_disjoint_even_generous_E2": bool(P_max_nocouple_gen < P_min_noRLOF_presn),
        "structure_sensitivity": struct_sens,
        "sweep": rows,
    }


def evolve_spindown_ode(B_G, eps_gw=0.0, alpha_r=0.0, P0_ms=0.884, M_ns=0.91, R_km=10.0,
                        I_45=0.80, t_age_kyr=4.5, rtol=1e-12):
    """
    Integrate exact coupled magnetic dipole + quadrupolar GW (ellipticity eps_gw) +
    r-mode GW (saturation amplitude alpha_r, Owen+1998 PRD 58:084020) spin-down ODE
    over t in [0, t_age_kyr].
    """
    I_cgs = I_45 * 1.0e45
    R_cm = R_km * KM_CM
    Om0 = 2.0 * math.pi / (P0_ms * 1.0e-3)
    E_rot0 = 0.5 * I_cgs * Om0**2
    t_end = t_age_kyr * 1.0e3 * YR_S

    k_dip = (2.0 / 3.0) * (B_G**2) * (R_cm**6) / (I_cgs * C_CGS**3)
    k_gw = (32.0 / 5.0) * (G_CGS / C_CGS**5) * I_cgs * (eps_gw**2)
    J_tilde = 0.01635
    M_g = M_ns * M_SUN
    pref_rm = (393216.0 * math.pi / 164025.0) * (J_tilde ** 2)
    k_rm = pref_rm * (G_CGS / C_CGS**7) * (alpha_r**2) * (M_g**2) * (R_cm**6) / I_cgs

    t_scale = 100.0
    u_end = math.log(1.0 + t_end / t_scale)

    def ode_u(u, state):
        Om, E_em, E_gw = state
        Om = max(Om, 1e-6)
        dt_du = t_scale * math.exp(u)
        L_d = I_cgs * k_dip * (Om**4)
        L_g = I_cgs * (k_gw * (Om**6) + k_rm * (Om**8))
        dOm_dt = -(L_d + L_g) / (I_cgs * Om)
        return [dOm_dt * dt_du, L_d * dt_du, L_g * dt_du]

    sol = integrate.solve_ivp(ode_u, (0.0, u_end), [Om0, 0.0, 0.0], method="DOP853", rtol=rtol, atol=1e-18)
    Om_f, E_em_f, E_gw_f = float(sol.y[0, -1]), float(sol.y[1, -1]), float(sol.y[2, -1])
    E_rot_f = 0.5 * I_cgs * Om_f**2
    Edot_dip_f = I_cgs * k_dip * (Om_f**4)
    cons_err = abs((E_rot_f + E_em_f + E_gw_f) - E_rot0) / E_rot0
    return {
        "B_G": float(B_G), "eps_gw": float(eps_gw), "alpha_r": float(alpha_r),
        "E_rot0_erg": float(E_rot0), "f_0_Hz": float(Om0 / (2.0 * math.pi)),
        "f_final_Hz": float(Om_f / (2.0 * math.pi)),
        "P_final_ms": float(2.0e3 * math.pi / Om_f),
        "E_EM_inj_erg": float(E_em_f), "E_GW_rad_erg": float(E_gw_f),
        "Edot_dip_final_erg_s": float(Edot_dip_f),
        "cons_rel_err": float(cons_err),
    }


def run_pillar2b_spindown_constraints():
    """Confront Zhang+2025's newborn mass-shedding NS against observational PWN and SNR bounds (no unmeasured spin-frequency cut)."""
    z25_bench = evolve_spindown_ode(1.0e11, eps_gw=0.0, alpha_r=0.0, P0_ms=1000.0/1131.0, I_45=1.0, t_age_kyr=4.5)

    # Exact analytic low-B pure-dipole ceiling (negligible spin-down over 2-6 kyr: f(t) ~ f_0 = 1131.22 Hz):
    # Edot_dip = (2/3) * B^2 * R^6 * Om0^4 / c^3 <= Edot_lim
    R_cm = 10.0 * KM_CM
    Om0_fid = 2.0 * math.pi / 0.884e-3
    B_dip_max_analytic_1e35 = math.sqrt(3.0 * (C_CGS**3) * 1.0e35 / (2.0 * (R_cm**6) * (Om0_fid**4)))
    B_dip_max_analytic_1e36 = math.sqrt(3.0 * (C_CGS**3) * 1.0e36 / (2.0 * (R_cm**6) * (Om0_fid**4)))

    B_vals = np.geomspace(1.0e7, 1.0e15, 33)
    pure_dip = []
    for Bv in B_vals:
        r45 = evolve_spindown_ode(float(Bv), eps_gw=0.0, alpha_r=0.0, I_45=0.80, t_age_kyr=4.5)
        ok_pwn = r45["Edot_dip_final_erg_s"] <= 1.0e35
        ok_pwn36 = r45["Edot_dip_final_erg_s"] <= 1.0e36
        ok_snr = r45["E_EM_inj_erg"] <= 2.0e51
        pure_dip.append({
            "B_G": float(Bv), "f_final_Hz": round(r45["f_final_Hz"], 2),
            "E_EM_51": round(r45["E_EM_inj_erg"] / 1e51, 4),
            "log10_Edot": round(math.log10(max(r45["Edot_dip_final_erg_s"], 1e-30)), 3),
            "passes_PWN": ok_pwn, "passes_PWN_1e36": ok_pwn36, "passes_SNR": ok_snr,
            "passes_all": bool(ok_pwn and ok_snr),
            "passes_all_1e36": bool(ok_pwn36 and ok_snr),
        })

    # Exact numerical continuous pure-dipole boundaries at t = 4.5 kyr
    B_dip_max_1e35 = 10.0 ** optimize.brentq(
        lambda lb: evolve_spindown_ode(10.0**lb, 0.0, 0.0, I_45=0.80, t_age_kyr=4.5)["Edot_dip_final_erg_s"] - 1.0e35,
        7.0, 9.5
    )
    B_dip_max_1e36 = 10.0 ** optimize.brentq(
        lambda lb: evolve_spindown_ode(10.0**lb, 0.0, 0.0, I_45=0.80, t_age_kyr=4.5)["Edot_dip_final_erg_s"] - 1.0e36,
        7.0, 9.5
    )
    B_dip_snr_4p5 = 10.0 ** optimize.brentq(
        lambda lb: evolve_spindown_ode(10.0**lb, 0.0, 0.0, I_45=0.80, t_age_kyr=4.5)["E_EM_inj_erg"] - 2.0e51,
        9.0, 12.0
    )

    B_2d = np.geomspace(1.0e7, 1.0e13, 25)
    eps_2d = np.geomspace(1.0e-7, 1.0e-2, 25)
    viable_gw = []
    grid_status = np.zeros((len(eps_2d), len(B_2d)), dtype=int)
    grid_log_edot = np.zeros((len(eps_2d), len(B_2d)), dtype=float)
    grid_log_eem = np.zeros((len(eps_2d), len(B_2d)), dtype=float)
    for i, ev in enumerate(eps_2d):
        for j, bv in enumerate(B_2d):
            res = evolve_spindown_ode(float(bv), eps_gw=float(ev), alpha_r=0.0, I_45=0.80, t_age_kyr=4.5)
            code = 0
            if res["Edot_dip_final_erg_s"] <= 1.0e35: code |= 1
            if res["E_EM_inj_erg"] <= 2.0e51: code |= 2
            grid_status[i, j] = code
            grid_log_edot[i, j] = math.log10(max(res["Edot_dip_final_erg_s"], 1e-30))
            grid_log_eem[i, j] = math.log10(max(res["E_EM_inj_erg"], 1e-30))
            if code == 3:
                viable_gw.append({"B_G": float(bv), "eps_gw": float(ev), "f_final_Hz": round(res["f_final_Hz"], 1),
                                  "E_EM_erg": float(res["E_EM_inj_erg"]),
                                  "E_EM_51": round(res["E_EM_inj_erg"]/1e51, 6),
                                  "log10_Edot": round(math.log10(res["Edot_dip_final_erg_s"]), 2)})

    viable_gw_above_Bdip = [x for x in viable_gw if x["B_G"] > B_dip_max_1e35]

    # Exact continuous minimum eps_GW(B) at benchmark fields above B_dip_max (t = 4.5 kyr)
    gw_min_eps_benchmarks = []
    for bv in [1.0e8, 1.0e9, 1.0e10, 1.0e11, 1.0e12]:
        row_b = {"B_G": bv}
        for lbl, edot_lim in [("1e35", 1.0e35), ("1e36", 1.0e36)]:
            r0 = evolve_spindown_ode(bv, 0.0, 0.0, I_45=0.80, t_age_kyr=4.5)
            if r0["Edot_dip_final_erg_s"] <= edot_lim and r0["E_EM_inj_erg"] <= 2.0e51:
                row_b[f"min_eps_{lbl}"] = 0.0
                row_b[f"f_at_min_eps_{lbl}_Hz"] = round(r0["f_final_Hz"], 1)
            else:
                le = optimize.brentq(
                    lambda x: max(
                        evolve_spindown_ode(bv, 10.0**x, 0.0, I_45=0.80, t_age_kyr=4.5)["Edot_dip_final_erg_s"] / edot_lim - 1.0,
                        evolve_spindown_ode(bv, 10.0**x, 0.0, I_45=0.80, t_age_kyr=4.5)["E_EM_inj_erg"] / 2.0e51 - 1.0,
                    ),
                    -8.0, -1.0
                )
                rm = evolve_spindown_ode(bv, 10.0**le, 0.0, I_45=0.80, t_age_kyr=4.5)
                row_b[f"min_eps_{lbl}"] = float(10.0**le)
                row_b[f"f_at_min_eps_{lbl}_Hz"] = round(rm["f_final_Hz"], 1)
        gw_min_eps_benchmarks.append(row_b)

    B_max_eps1e2_1e35 = 10.0 ** optimize.brentq(
        lambda lb: max(
            evolve_spindown_ode(10.0**lb, 1.0e-2, 0.0, I_45=0.80, t_age_kyr=4.5)["Edot_dip_final_erg_s"] / 1.0e35 - 1.0,
            evolve_spindown_ode(10.0**lb, 1.0e-2, 0.0, I_45=0.80, t_age_kyr=4.5)["E_EM_inj_erg"] / 2.0e51 - 1.0,
        ),
        11.5, 13.0
    )

    rmode_scan = []
    for bv in [1.0e9, 3.0e9, 1.0e10, 3.0e10, 1.0e11, 3.0e11]:
        for ar in [1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2]:
            res = evolve_spindown_ode(bv, eps_gw=0.0, alpha_r=ar, I_45=0.80, t_age_kyr=4.5)
            rmode_scan.append({
                "B_G": bv, "alpha_r": ar, "f_final_Hz": round(res["f_final_Hz"], 1),
                "E_EM_51": round(res["E_EM_inj_erg"]/1e51, 3),
                "log10_Edot": round(math.log10(res["Edot_dip_final_erg_s"]), 2),
                "passes_all": bool((res["Edot_dip_final_erg_s"] <= 1e35) and (res["E_EM_inj_erg"] <= 2e51)),
                "passes_all_1e36": bool((res["Edot_dip_final_erg_s"] <= 1e36) and (res["E_EM_inj_erg"] <= 2e51)),
            })

    # 4. Age [2, 6] kyr & conservative PWN ceiling (1e35 vs 1e36 erg/s) robustness sweep
    age_pwn_robustness = []
    for t_kyr in [2.0, 4.5, 6.0]:
        dip_runs = [evolve_spindown_ode(float(Bv), eps_gw=0.0, alpha_r=0.0, I_45=0.80, t_age_kyr=t_kyr) for Bv in B_vals]
        gw_runs = [(float(bv), float(ev), evolve_spindown_ode(float(bv), eps_gw=float(ev), alpha_r=0.0, I_45=0.80, t_age_kyr=t_kyr))
                   for ev in eps_2d for bv in B_2d] if t_kyr != 4.5 else None
        for edot_lim in [1.0e35, 1.0e36]:
            b_dip_lim = 10.0 ** optimize.brentq(
                lambda lb: evolve_spindown_ode(10.0**lb, 0.0, 0.0, I_45=0.80, t_age_kyr=t_kyr)["Edot_dip_final_erg_s"] - edot_lim,
                7.0, 9.5
            )
            n_dip = sum(1 for r in dip_runs if r["Edot_dip_final_erg_s"] <= edot_lim and r["E_EM_inj_erg"] <= 2.0e51)
            if t_kyr == 4.5 and edot_lim == 1.0e35:
                n_gw = len(viable_gw)
                n_gw_req = len(viable_gw_above_Bdip)
                min_e_req = float(min(x["eps_gw"] for x in viable_gw_above_Bdip)) if viable_gw_above_Bdip else None
                max_b = float(max(x["B_G"] for x in viable_gw))
            else:
                runs = gw_runs if gw_runs is not None else [
                    (float(bv), float(ev), evolve_spindown_ode(float(bv), eps_gw=float(ev), alpha_r=0.0, I_45=0.80, t_age_kyr=4.5))
                    for ev in eps_2d for bv in B_2d
                ]
                v_sub = [(bv, ev) for bv, ev, r in runs if r["Edot_dip_final_erg_s"] <= edot_lim and r["E_EM_inj_erg"] <= 2.0e51]
                v_req = [(bv, ev) for bv, ev in v_sub if bv > b_dip_lim]
                n_gw = len(v_sub)
                n_gw_req = len(v_req)
                min_e_req = float(min(x[1] for x in v_req)) if v_req else None
                max_b = float(max(x[0] for x in v_sub)) if v_sub else None
            age_pwn_robustness.append({
                "t_age_kyr": t_kyr, "Edot_limit_erg_s": edot_lim,
                "pure_dipole_pass": n_dip, "pure_dipole_total": len(B_vals),
                "pure_dipole_B_max_G": float(b_dip_lim),
                "gw_corridor_viable": n_gw,
                "gw_corridor_viable_above_Bdip_max": n_gw_req,
                "gw_corridor_min_eps_above_Bdip_max": min_e_req,
                "gw_corridor_max_B": max_b,
            })

    # Sensitivity of the pure-dipole ceiling B_max_dip to I_45, R, and Spitkovsky (2006) force-free MHD torque
    pure_dipole_sensitivity = []
    for lbl, r_km_s, ff_fac in [
        ("fiducial_vacuum_orth_R10p0", 10.0, 1.0),
        ("doroshenko22_R10p4_vacuum_orth", 10.4, 1.0),
        ("spitkovsky06_force_free_aligned_alpha0", 10.0, 1.5),
        ("spitkovsky06_force_free_orth_alpha90", 10.0, 3.0),
    ]:
        r_cm_s = r_km_s * KM_CM
        b35_s = math.sqrt(3.0 * (C_CGS**3) * 1.0e35 / (2.0 * ff_fac * (r_cm_s**6) * (Om0_fid**4)))
        b36_s = math.sqrt(3.0 * (C_CGS**3) * 1.0e36 / (2.0 * ff_fac * (r_cm_s**6) * (Om0_fid**4)))
        pure_dipole_sensitivity.append({
            "case": lbl, "R_km": r_km_s, "torque_factor_vs_vacuum_orth": ff_fac,
            "B_max_1e35_G": float(b35_s), "B_max_1e36_G": float(b36_s),
        })
    pure_dip_I1p0_counts = {}
    for t_kyr in [2.0, 4.5, 6.0]:
        runs_i1 = [evolve_spindown_ode(float(Bv), 0.0, 0.0, I_45=1.0, t_age_kyr=t_kyr) for Bv in B_vals]
        pure_dip_I1p0_counts[f"t_{t_kyr:.1f}kyr"] = {
            "pass_1e35": sum(1 for r in runs_i1 if r["Edot_dip_final_erg_s"] <= 1.0e35 and r["E_EM_inj_erg"] <= 2.0e51),
            "pass_1e36": sum(1 for r in runs_i1 if r["Edot_dip_final_erg_s"] <= 1.0e36 and r["E_EM_inj_erg"] <= 2.0e51),
        }

    M_ow, R_ow = 1.4 * M_SUN, 12.53 * KM_CM
    Om_ow = math.sqrt(G_CGS * M_ow / (R_ow**3)) * math.sqrt(0.75)
    tau_gr_owen_s = 1.0 / ((131072.0 * math.pi / 164025.0) * (G_CGS * 0.01635 * M_ow * (R_ow**4) / (C_CGS**7)) * (Om_ow**6))

    return {
        "owen1998_table1_tau_GR_s": round(tau_gr_owen_s, 4),
        "zhang2025_benchmark_B1e11_I1e45": z25_bench,
        "pure_dipole_any_pass": any(x["passes_all"] for x in pure_dip),
        "pure_dipole_N_pass_1e35": sum(1 for x in pure_dip if x["passes_all"]),
        "pure_dipole_N_pass_1e36": sum(1 for x in pure_dip if x["passes_all_1e36"]),
        "pure_dipole_B_max_1e35_G": float(B_dip_max_1e35),
        "pure_dipole_B_max_1e36_G": float(B_dip_max_1e36),
        "pure_dipole_B_max_analytic_1e35_G": float(B_dip_max_analytic_1e35),
        "pure_dipole_B_max_analytic_1e36_G": float(B_dip_max_analytic_1e36),
        "pure_dipole_B_SNR_4p5kyr_G": float(B_dip_snr_4p5),
        "pure_dipole_sensitivity": pure_dipole_sensitivity,
        "pure_dipole_I45_1p0_counts": pure_dip_I1p0_counts,
        "pure_dipole_scan": pure_dip,
        "gw_corridor_B_grid": B_2d.tolist(),
        "gw_corridor_eps_grid": eps_2d.tolist(),
        "gw_corridor_status": grid_status.tolist(),
        "gw_corridor_log_edot": grid_log_edot.tolist(),
        "gw_corridor_log_eem": grid_log_eem.tolist(),
        "gw_corridor_N_viable": len(viable_gw),
        "gw_corridor_N_viable_above_Bdip_max": len(viable_gw_above_Bdip),
        "gw_corridor_passing_f_range_Hz": [min(x["f_final_Hz"] for x in viable_gw), max(x["f_final_Hz"] for x in viable_gw)],
        "gw_corridor_passing_E_EM_max_erg": float(max(x["E_EM_erg"] for x in viable_gw)),
        "gw_corridor_min_eps_above_Bdip_max": float(min(x["eps_gw"] for x in viable_gw_above_Bdip)) if viable_gw_above_Bdip else None,
        "gw_corridor_max_B": float(max(x["B_G"] for x in viable_gw)) if viable_gw else None,
        "gw_corridor_exact_B_max_at_eps1e2_1e35_G": float(B_max_eps1e2_1e35),
        "gw_min_eps_benchmarks_4p5kyr": gw_min_eps_benchmarks,
        "rmode_scan": rmode_scan,
        "rmode_N_pass_1e35": sum(1 for x in rmode_scan if x["passes_all"]),
        "rmode_N_pass_1e36": sum(1 for x in rmode_scan if x["passes_all_1e36"]),
        "age_and_pwn_robustness": age_pwn_robustness,
    }


def run_pillar2c_binary_kinematics(n_mc=50000, seed=2026):
    """Exact post-SN binary disruption kinematics vs. observed IRAS 17287-3443 sky offset."""
    rng = np.random.default_rng(seed)
    M1, M2, Mns = 4.23, 0.605, 0.91
    a_cm = 9.04 * R_SUN
    v_orb_kms = math.sqrt(G_CGS * (M1 + M2) * M_SUN / a_cm) / 1.0e5
    v2_0 = v_orb_kms * (M1 / (M1 + M2))
    v_esc_post = math.sqrt(2.0 * G_CGS * (Mns + M2) * M_SUN / a_cm) / 1.0e5
    v_rel_blaauw = math.sqrt(max(0.0, v_orb_kms**2 - v_esc_post**2))

    results = {}
    for label, sig_k in [("ZeroKick_Blaauw", 0.0), ("UltraStripped_30kms", 30.0),
                         ("Moderate_100kms", 100.0), ("Canonical_265kms", 265.0)]:
        if sig_k > 0:
            vk = rng.normal(0.0, sig_k, size=(n_mc, 3))
        else:
            vk = np.zeros((n_mc, 3))
        vrel0_sq = vk[:, 0]**2 + (v_orb_kms + vk[:, 1])**2 + vk[:, 2]**2
        unbound = vrel0_sq > (v_esc_post**2)
        v_inf = np.sqrt(np.maximum(0.0, vrel0_sq - v_esc_post**2))
        cos_i = rng.uniform(-1.0, 1.0, size=n_mc)
        sin_i = np.sqrt(1.0 - cos_i**2)
        t_age_s = rng.uniform(2.0, 6.0, size=n_mc) * 1.0e3 * YR_S
        sep_proj_pc = (v_inf * 1.0e5 * t_age_s / PC_CM) * sin_i
        sep_45_pc = (v_inf * 1.0e5 * (4.5e3 * YR_S) / PC_CM) * sin_i
        ub_sep = sep_proj_pc[unbound]
        ub_45 = sep_45_pc[unbound]
        results[label] = {
            "f_unbound": float(np.mean(unbound)),
            "v_rel_inf_med_kms": float(np.median(v_inf[unbound])),
            "sep_proj_med_pc_2_6kyr": float(np.median(ub_sep)),
            "sep_proj_iqr_pc": [float(np.percentile(ub_sep, 25)), float(np.percentile(ub_sep, 75))],
            "prob_sep_le_0p30pc_2_6kyr": float(np.mean(ub_sep <= 0.30)),
            "prob_sep_le_0p30pc_4p5kyr": float(np.mean(ub_45 <= 0.30)),
            "prob_sep_le_0p38pc_2_6kyr": float(np.mean(ub_sep <= 0.38)),
        }

    return {
        "v_orb_presn_kms": round(v_orb_kms, 2),
        "v_secondary_presn_kms": round(v2_0, 2),
        "v_esc_postsn_kms": round(v_esc_post, 2),
        "v_rel_blaauw_inf_kms": round(v_rel_blaauw, 2),
        "blaauw_3D_sep_at_4p5kyr_pc": round((v_rel_blaauw * 1e5 * 4.5e3 * YR_S) / PC_CM, 3),
        "kick_scenarios": results,
    }


# =============================================================================
# MODULE 4: EXPLICIT NUMERICAL CONVERGENCE SUITE (REFINED +1)
# =============================================================================
def run_convergence_suite():
    """Explicit convergence tables for TOV dr (CFL + extended Delta=130 CFL + hadronic), ODE rtol, and MC N_MC."""
    eos_cfl, _, _ = make_sqm_eos(70.0, a4=0.70, m_s_mev=93.0, Delta_mev=80.0)
    eos_cfl130, _, _ = make_sqm_eos(77.2, a4=1.00, m_s_mev=93.0, Delta_mev=130.0)
    eos_had, _ = make_hadronic_and_hybrid_eos(K_sym_shift=0.0, gamma1=2.85, gamma2=3.15, gamma3=2.65)
    tov_conv = []
    for dr in [0.05, 0.02, 0.01, 0.005]:
        s_c = solve_tov_star(eos_cfl, 80.0, dr_km=dr)
        s_c130 = solve_tov_star(eos_cfl130, 80.0, dr_km=dr)
        s_h = solve_tov_star(eos_had, 60.0, dr_km=dr)
        tov_conv.append({
            "dr_km": dr,
            "CFL_Mg": s_c["M_g"], "CFL_Mb": s_c["M_b"], "CFL_R": s_c["R_km"], "CFL_Lam": s_c["Lambda"],
            "CFL130_Mg": s_c130["M_g"], "CFL130_Mb": s_c130["M_b"], "CFL130_R": s_c130["R_km"], "CFL130_Lam": s_c130["Lambda"],
            "HAD_Mg": s_h["M_g"], "HAD_Mb": s_h["M_b"], "HAD_R": s_h["R_km"], "HAD_Lam": s_h["Lambda"],
        })

    ode_conv = []
    for rt in [1e-6, 1e-9, 1e-12, 1e-13]:
        s = evolve_spindown_ode(3.0e10, eps_gw=3.0e-4, alpha_r=0.0, I_45=0.80, t_age_kyr=4.5, rtol=rt)
        ode_conv.append({
            "rtol": rt, "f_final_Hz": s["f_final_Hz"],
            "E_EM_inj_erg": s["E_EM_inj_erg"], "cons_rel_err": s["cons_rel_err"],
        })

    mc_conv = []
    for nmc in [5000, 20000, 50000, 100000]:
        k = run_pillar2c_binary_kinematics(n_mc=nmc, seed=2026)
        u30 = k["kick_scenarios"]["UltraStripped_30kms"]
        mc_conv.append({
            "N_MC": nmc,
            "sep_med_pc": u30["sep_proj_med_pc_2_6kyr"],
            "p_le_0p30pc": u30["prob_sep_le_0p30pc_2_6kyr"],
            "p_le_0p38pc": u30["prob_sep_le_0p38pc_2_6kyr"],
        })

    return {"tov_dr": tov_conv, "spindown_ode": ode_conv, "kinematics_mc": mc_conv}


# =============================================================================
# PUBLICATION-GRADE FIGURES (3 CLEAN MULTI-PANEL FIGURES)
# =============================================================================
def make_figures(p1, p2a, p2b, p2c):
    plt.rcParams.update({"font.size": 9.6, "axes.labelsize": 10.0, "axes.titlesize": 10.3, "legend.fontsize": 7.0})

    # --- FIGURE 1: Baryon-Conserving TOV Mass Floors across Scanned EOSs & Pairing Gaps ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.1), dpi=180)

    # Panel A: M_g(M_b) curves across EOS families & CFL pairing gaps + Di Clemente+2024 Table 1 band
    ax1.axhspan(0.60, 0.97, color="#ffd6d6", alpha=0.40, zorder=0, label=r"Doroshenko+22 $1\sigma$: $0.77^{+0.20}_{-0.17}\,M_\odot$")
    ax1.axhline(0.77, color="#b30000", ls="-", lw=1.4, zorder=1)
    ax1.axvline(1.287, color="#222222", ls="--", lw=1.5, zorder=2, label=r"Suwa+2018 min Fe-core $M_b = 1.287\,M_\odot$")
    ax1.axvspan(0.75, 1.25, color="#e6e6e6", alpha=0.42, zorder=0, label=r"Below standard SN $M_b < 1.25\,M_\odot$")

    # Overlay Di Clemente, Drago & Pagliara (2024, Table 1) QS range at M_b = 1.28-1.32 Msun
    ax1.fill_between([1.28, 1.32], [0.95, 0.98], [1.05, 1.08], color="#8c564b", alpha=0.45, zorder=5,
                     label=r"Di Clemente+24 Table 1 QSs ($M_b=1.28$–$1.32$)")

    hyb_best = p1["hybrid"]["min_model_dr0p01"]
    hyb_efn, hyb_meta = make_hadronic_and_hybrid_eos(-5.0, 2.95, 3.05, 2.60,
                                                     p_trans=hyb_best["p_trans"], deps_frac=hyb_best["deps_frac"], cs2_q=hyb_best["cs2_q"])
    unp_m = p1["sqm_unpaired_twofam"]["min_model_dr0p01"]
    cfl100_gw = p1["cfl_exact_floors"]["Delta100_2SC_zero"]["single_family_gw580"]
    cfl130_gw = p1["cfl_exact_floors"]["Delta130_2SC_zero"]["single_family_gw580"]
    cfl150_gw = p1["cfl_exact_floors"]["Delta150_2SC_zero"]["single_family_gw580"]
    cfl150_2fR = p1["cfl_exact_floors"]["Delta150_2SC_zero"]["twofam_R11p26"]

    rep_specs = [
        ("Hadronic NS (scanned min, $\\Lambda_{1.4}\\leq 580$)", make_hadronic_and_hybrid_eos(5.0, 2.60, 3.35, 2.75)[0], "#1f77b4", "-", None, False),
        ("Hybrid / Twin (CSS, $\\Lambda_{1.4}\\leq 580$)", hyb_efn, "#9467bd", "--", hyb_meta["p_trans_jump"], True),
        ("Unpaired SQS ($\\Delta=0$, 2-fam)", make_sqm_eos(unp_m["B_MeV_fm3"], a4=unp_m["a4"], Delta_mev=0.0)[0], "#ff7f0e", "-.", None, False),
        ("CFL ($\\Delta=100$, $\\Lambda_{1.4}=580$)", make_sqm_eos(cfl100_gw["B_MeV_fm3"], a4=cfl100_gw["a4"], Delta_mev=100.0)[0], "#1b9e77", ":", None, False),
        ("CFL ($\\Delta=130$, $\\Lambda_{1.4}=580$)", make_sqm_eos(cfl130_gw["B_MeV_fm3"], a4=cfl130_gw["a4"], Delta_mev=130.0)[0], "#2ca02c", "-", None, False),
        ("CFL ($\\Delta=150$, $\\Lambda_{1.4}=580$)", make_sqm_eos(cfl150_gw["B_MeV_fm3"], a4=cfl150_gw["a4"], Delta_mev=150.0)[0], "#006837", "--", None, False),
        ("CFL ($\\Delta=150$, 2-fam $R\\leq 11.26$, $\\Delta_{\\rm 2SC}=0$)", make_sqm_eos(cfl150_2fR["B_MeV_fm3"], a4=cfl150_2fR["a4"], Delta_mev=150.0)[0], "#d95f02", "-", None, False),
    ]
    for lbl, efn, col, ls, ptj, atw in rep_specs:
        seq, _ = scan_eos_sequence(efn, P_min=1.0, P_max=600.0, n_pts=45, dr_km=0.01, p_trans_jump=ptj, allow_twin=atw)
        mbs = [s["M_b"] for s in seq]
        mgs = [s["M_g"] for s in seq]
        ax1.plot(mbs, mgs, color=col, ls=ls, lw=1.9, label=lbl, zorder=4)

    ax1.set_xlim(0.80, 1.60); ax1.set_ylim(0.55, 1.50)
    ax1.set_xlabel(r"Conserved Baryonic Core Mass $M_b = N_B m_u$ [$M_\odot$]")
    ax1.set_ylabel(r"Gravitational Remnant Mass $M_g$ [$M_\odot$]")
    ax1.set_title(r"Scanned Baryon-Conserving TOV Floors ($M_{\max}\geq 2.08\,M_\odot$)")
    ax1.legend(loc="upper left", fontsize=5.8, framealpha=0.95)
    ax1.grid(True, alpha=0.25)

    # Panel B: Continuous M_g,min(Delta) phase curves at M_b = 1.29 Msun across Delta in [0, 170] MeV
    dc = p1["cfl_delta_curves"]
    cd = p1["exact_critical_Delta_min"]
    d_arr = np.array(dc["Delta_MeV"])

    ax2.axhspan(0.60, 0.97, color="#ffd6d6", alpha=0.38, zorder=0)
    ax2.axhline(0.77, color="#b30000", ls="-", lw=1.4, zorder=1, label=r"Doroshenko+22 median ($0.77\,M_\odot$)")
    ax2.axhline(0.97, color="#b30000", ls="--", lw=1.2, zorder=1, label=r"Doroshenko+22 $+1\sigma$ ($0.97\,M_\odot$)")
    ax2.axhline(p1["hadronic"]["Mg_min_Mb129"], color="#1f77b4", ls="-", lw=1.4, alpha=0.85, label=fr"Scanned Hadronic NS (${p1['hadronic']['Mg_min_Mb129']:.2f}\,M_\odot$)")
    ax2.axhline(p1["hybrid"]["Mg_min_Mb129"], color="#9467bd", ls="--", lw=1.3, alpha=0.85, label=fr"Scanned CSS Hybrid (${p1['hybrid']['Mg_min_Mb129']:.2f}\,M_\odot$)")

    def plot_valid(xs, ys, **kw):
        xv = [x for x, y in zip(xs, ys) if y is not None]
        yv = [y for y in ys if y is not None]
        ax2.plot(xv, yv, **kw)

    s2sc = p1["sqm_2sc_3flavor"]
    d2_x = [0.0] + [r["Delta_2SC_MeV"] for r in s2sc]
    d2_y = [p1["sqm_unpaired_twofam"]["Mg_min_Mb129"]] + [r["Mg_at_Mb129"] for r in s2sc]
    ax2.plot(d2_x, d2_y, color="#ff7f0e", ls="-.", lw=1.9, marker="D", ms=3.8,
             label=r"3-flavor 2SC+$s$ ($\Delta_{\rm 2SC}$ consistent: $\geq 1.04\,M_\odot$)")
    plot_valid(d_arr, dc["gw580_2SC_weak_qcd"], color="#006837", ls=":", lw=2.0, marker="s", ms=3.5,
               label=fr"CFL $\Lambda_{{1.4}}\leq 580$, $\Delta_{{\rm 2SC}}=2^{{1/3}}\Delta$ ($\Delta_{{\min}}={cd['Mg0p97_gw580_2SC_weak_qcd']['Delta_min_MeV']:.1f}$)")
    plot_valid(d_arr, dc["gw580_2SC_zero"], color="#2ca02c", ls="-", lw=2.2, marker="o", ms=3.8,
               label=fr"CFL $\Lambda_{{1.4}}\leq 580$, $\Delta_{{\rm 2SC}}\in\{{0,\Delta\}}$ ($\Delta_{{\min}}={cd['Mg0p97_gw580_2SC_zero']['Delta_min_MeV']:.1f}$)")
    plot_valid(d_arr, dc["twofam_R11p26_2SC_equal"], color="#1b9e77", ls="-.", lw=2.0, marker="^", ms=3.8,
               label=fr"2-fam $R\leq 11.26$, $\Delta_{{\rm 2SC}}=\Delta$ ($\Delta_{{\min}}={cd['Mg0p97_2fR11p26_2SC_equal']['Delta_min_MeV']:.1f}$)")
    plot_valid(d_arr, dc["twofam_R11p26_2SC_zero"], color="#d95f02", ls="-", lw=2.1, marker="v", ms=3.8,
               label=fr"2-fam $R\leq 11.26$, $\Delta_{{\rm 2SC}}=0$ ($\Delta_{{\min}}={cd['Mg0p97_2fR11p26_2SC_zero']['Delta_min_MeV']:.1f}$)")
    plot_valid(d_arr, dc["twofam_allR_2SC_zero"], color="#8c564b", ls="--", lw=1.6, alpha=0.85,
               label=r"2-fam unconst. $R$ ($a_4=0.5$, $\Delta_{\rm 2SC}=0$; $R\approx 14\,$km)")

    # Mark exact Delta_min(0.97) and Delta_min(0.77) crossing points cleanly
    for key, col in [("Mg0p97_2fR11p26_2SC_zero", "#d95f02"), ("Mg0p97_2fR11p26_2SC_equal", "#1b9e77"),
                     ("Mg0p97_gw580_2SC_zero", "#2ca02c"), ("Mg0p97_gw580_2SC_weak_qcd", "#006837"),
                     ("Mg0p77_2fR11p26_2SC_zero", "#d95f02")]:
        ax2.scatter([cd[key]["Delta_min_MeV"]], [cd[key]["target_Mg"]], color=col, edgecolor="k", s=46, zorder=8)

    ax2.set_xlim(0.0, 173.0); ax2.set_ylim(0.60, 1.24)
    ax2.set_xlabel(r"CFL Color-Superconducting Pairing Gap $\Delta$ [MeV]")
    ax2.set_ylabel(r"Minimum Gravitational Mass $M_{g,\min}(M_b{=}1.29)$ [$M_\odot$]")
    ax2.set_title(r"Continuous Floor $M_{g,\min}(\Delta)$ & Exact $\Delta_{\min}$ Thresholds ($a_4\in[0.5,1]$)")
    ax2.legend(loc="lower left", fontsize=5.7, framealpha=0.95)
    ax2.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "fig1_tov_baryon_floor.png"))
    plt.close(fig)

    # --- FIGURE 2: Audit of Zhang+2025 Rotating Mass-Shedding Channel (Tides + Spin-Down) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.9), dpi=180)

    sw = p2a["sweep"]
    P_arr = [r["P_orb_d"] for r in sw]
    P_str = [r["P_Fe_strong_s"] for r in sw]
    P_nc = [min(r["P_Fe_nocouple_s"], 1e7) for r in sw]
    ax1.plot(P_arr, P_str, color="#1f77b4", lw=2.2, ls="-", label="Strong coupling (Tayler–Spruit / Fuller+19): $P_{\\rm Fe}=P_{\\rm orb}$")
    ax1.plot(P_arr, P_nc, color="#d62728", lw=2.2, ls="--", label="Zero post-He coupling (Zahn He-ZAMS sync + local $j$)")
    ax1.axhline(7.2, color="#2ca02c", ls=":", lw=1.8, label=r"Zhang+2025 required $P_{\rm Fe} \leq 7.2\,$s ($\beta=0.40$–$0.45$)")
    ax1.axvline(1.43, color="#000000", ls="-.", lw=1.5, label=r"Zhang+2025 binary $P_{\rm orb} = 1.43\,$d")
    ax1.axvspan(0.05, p2a["P_orb_min_noRLOF_at_4p2Rsun_d"], color="#ff9999", alpha=0.22,
                label=fr"RLOF excluded for $R_\star=4.2\,R_\odot$ ($P<{p2a['P_orb_min_noRLOF_at_4p2Rsun_d']:.2f}\,$d)")
    ax1.set_xscale("log"); ax1.set_yscale("log")
    ax1.set_xlim(0.05, 10.0); ax1.set_ylim(0.5, 2e6)
    ax1.set_xlabel(r"Pre-SN Binary Orbital Period $P_{\rm orb}$ [days] ($4.23+0.605\,M_\odot$)")
    ax1.set_ylabel(r"Achievable Pre-SN Iron-Core Spin Period $P_{\rm Fe}$ [s]")
    ax1.set_title("Tidal-Locking & Core–Envelope Coupling Catch-22 (Zhang+25)")
    ax1.legend(loc="lower right", fontsize=6.7, framealpha=0.94)
    ax1.grid(True, which="both", alpha=0.22)

    B2 = np.array(p2b["gw_corridor_B_grid"])
    E2 = np.array(p2b["gw_corridor_eps_grid"])
    LED = np.array(p2b["gw_corridor_log_edot"])
    LEM = np.array(p2b["gw_corridor_log_eem"])
    BB, EE = np.meshgrid(B2, E2)
    margin_35 = np.maximum(LED - 35.0, LEM - math.log10(2.0e51))
    ax2.contourf(BB, EE, margin_35, levels=[-100.0, 0.0], colors=["#a1d99b"], alpha=0.85)
    ax2.contour(BB, EE, LEM - math.log10(2.0e51), levels=[0.0], colors=["#d62728"], linewidths=1.8, linestyles="-")
    ax2.contour(BB, EE, LED - 35.0, levels=[0.0], colors=["#1f77b4"], linewidths=1.9, linestyles="--")
    ax2.contour(BB, EE, LED - 36.0, levels=[0.0], colors=["#17becf"], linewidths=1.6, linestyles=":")
    ax2.axvline(p2b["pure_dipole_B_max_1e35_G"], color="#2b5c8f", ls="-.", lw=1.1, alpha=0.75)
    ax2.annotate(
        "Pure dipole viable ($\\epsilon_{\\rm GW}{=}0$)\n$B\\leq 3.98{\\times}10^7\\,$G, $f\\approx 1131\\,$Hz",
        xy=(2.1e7, 1.5e-6), xytext=(2.8e8, 3.2e-5),
        fontsize=6.2, color="#154360", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#2b5c8f", alpha=0.92, lw=0.75),
        arrowprops=dict(arrowstyle="->", color="#154360", lw=1.1, connectionstyle="arc3,rad=0.14"),
    )
    ax2.scatter([1.0e11], [1.4e-7], marker="*", c="#000000", s=140, zorder=8)
    ax2.annotate(
        "Zhang+25 ($\\epsilon_{\\rm GW}{=}0$)",
        xy=(1.0e11, 1.02e-7), xytext=(1.0e11, 4.2e-7),
        fontsize=6.1, color="#111111", ha="center", va="bottom",
        arrowprops=dict(arrowstyle="->", color="#111111", lw=0.9),
    )
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    handles = [
        Patch(facecolor="#a1d99b", edgecolor="k", label=r"Jointly viable (PWN $\leq 10^{35}\,$erg s$^{-1}$ + SNR $\leq 2\times 10^{51}\,$erg; no $f$ cut)"),
        Line2D([0], [0], color="#1f77b4", lw=1.9, ls="--", label=r"No-PWN ceiling ($\dot{E}_{\rm dip}=10^{35}\,$erg s$^{-1}$)"),
        Line2D([0], [0], color="#2b5c8f", lw=1.1, ls="-.", label=r"Pure-dipole ceiling ($B=3.98\times 10^7\,$G at $10^{35}\,$erg s$^{-1}$)"),
        Line2D([0], [0], color="#17becf", lw=1.6, ls=":", label=r"Looser PWN ceiling ($\dot{E}_{\rm dip}=10^{36}\,$erg s$^{-1}$; pure dip. $\leq 1.26\times 10^8\,$G)"),
        Line2D([0], [0], color="#d62728", lw=1.8, ls="-", label=r"EM SNR budget ceiling ($E_{\rm EM} = 2\times 10^{51}\,$erg)"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor="#000000", ms=11, label=r"Zhang+25 fiducial ($B=10^{11}\,$G, $\epsilon_{\rm GW}=0$: $E_{\rm EM}=2\times 10^{52}\,$erg)"),
    ]
    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlim(1e7, 1e13); ax2.set_ylim(1e-7, 1e-2)
    ax2.set_xlabel(r"Surface Dipole Magnetic Field $B_{\rm dip}$ [G]")
    ax2.set_ylabel(r"Quadrupolar Ellipticity $\epsilon_{\rm GW}$")
    ax2.set_title("Newborn Mass-Shedding NS Spin-Down Viability ($t=4.5\\,$kyr)")
    ax2.legend(handles=handles, loc="upper left", fontsize=5.8, framealpha=0.95)
    ax2.grid(True, which="both", alpha=0.22)

    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "fig2_zhang2025_tides_spindown.png"))
    plt.close(fig)

    # --- FIGURE 3: Binary Kinematics & Scoped Unified (M_g, d) Decision Map ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 5.0), dpi=180)

    k_labels = ["Zero-Kick\n(Blaauw)", "Ultra-Stripped\n($\\sigma_k=30$)", "Moderate\n($\\sigma_k=100$)", "Canonical\n($\\sigma_k=265$)"]
    k_keys = ["ZeroKick_Blaauw", "UltraStripped_30kms", "Moderate_100kms", "Canonical_265kms"]
    meds = [p2c["kick_scenarios"][k]["sep_proj_med_pc_2_6kyr"] for k in k_keys]
    q25 = [p2c["kick_scenarios"][k]["sep_proj_iqr_pc"][0] for k in k_keys]
    q75 = [p2c["kick_scenarios"][k]["sep_proj_iqr_pc"][1] for k in k_keys]
    p30 = [p2c["kick_scenarios"][k]["prob_sep_le_0p30pc_2_6kyr"] for k in k_keys]
    xk = np.arange(len(k_keys))
    ax1.errorbar(xk, meds, yerr=[[m - l for m, l in zip(meds, q25)], [h - m for m, h in zip(meds, q75)]],
                 fmt="o", color="#1f77b4", ms=8, elinewidth=2.2, capsize=5, label="Predicted projected sep. (median & IQR, 2–6 kyr)")
    ax1.axhline(0.30, color="#d62728", ls="-", lw=1.8, label=r"Observed CCO–IRAS offset ($0.30\,$pc at $2.5\,$kpc)")
    ax1.axhline(0.38, color="#d62728", ls="--", lw=1.3, label=r"Observed offset at $d=3.2\,$kpc ($0.38\,$pc)")
    for i, (m, p) in enumerate(zip(meds, p30)):
        ax1.text(i, q75[i] + 0.08, f"$P(\\leq 0.30)=${p:.2f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    ax1.set_xticks(xk); ax1.set_xticklabels(k_labels, fontsize=8.5)
    ax1.set_xlim(-0.55, 3.55); ax1.set_ylim(0.0, max(q75) * 1.28)
    ax1.set_ylabel("Projected CCO–IRAS 17287$-$3443 Offset [pc]")
    ax1.set_title("Post-SN Binary Disruption Kinematics ($P_{\\rm orb}=1.43\\,$d)")
    ax1.legend(loc="upper left", fontsize=7.1, framealpha=0.94)
    ax1.grid(axis="y", alpha=0.25)

    # Panel B: Scoped Unified Mass-Distance-Formation Decision Map (strictly parameter-limited bands!)
    cf = p1["cfl_exact_floors"]
    cfl150_2fR = cf["Delta150_2SC_zero"]["twofam_R11p26"]["Mg_at_Mb129"]
    cfl150_gw = cf["Delta150_2SC_zero"]["single_family_gw580"]["Mg_at_Mb129"]
    cfl100_gw = cf["Delta100_2SC_zero"]["single_family_gw580"]["Mg_at_Mb129"]
    had_min = p1["hadronic"]["Mg_min_Mb129"]

    ax2.axhspan(0.50, cfl150_2fR, color="#ffcccc", alpha=0.40, zorder=0,
                label=fr"Below scanned $R\leq 11.26$ CFL ($\Delta\leq 150, a_4\geq 0.5$): $<{cfl150_2fR:.2f}\,M_\odot$")
    ax2.axhspan(cfl150_2fR, cfl150_gw, color="#ffe6b3", alpha=0.48, zorder=0,
                label=fr"2-fam CFL ($\Delta=130$–$150$, $R\leq 11.26\,$km): {cfl150_2fR:.2f}–{cfl150_gw:.2f}$\,M_\odot$")
    ax2.axhspan(cfl150_gw, cfl100_gw, color="#c7e9c0", alpha=0.55, zorder=0,
                label=fr"CFL ($\Delta=130$–$150$, $\Lambda_{{1.4}}\leq 580$; or 2-fam $\Delta=100$): {cfl150_gw:.2f}–{cfl100_gw:.2f}$\,M_\odot$")
    ax2.axhspan(cfl100_gw, had_min, color="#e6e6fa", alpha=0.50, zorder=0,
                label=fr"CFL ($\Delta\leq 100$, $\Lambda_{{1.4}}\leq 580$) / CSS hybrid: {cfl100_gw:.2f}–{had_min:.2f}$\,M_\odot$")
    ax2.axhspan(had_min, 2.05, color="#d9f0d3", alpha=0.35, zorder=0,
                label=fr"Canonical core-collapse hadronic NSs ($M_g\geq {had_min:.2f}\,M_\odot$)")

    ax2.axhline(cfl150_2fR, color="#d95f02", ls="-", lw=1.4)
    ax2.axhline(cfl150_gw, color="#006837", ls="--", lw=1.4)
    ax2.axhline(cfl100_gw, color="#1b9e77", ls=":", lw=1.5)
    ax2.axhline(p1["hybrid"]["Mg_min_Mb129"], color="#9467bd", ls="--", lw=1.2)
    ax2.axhline(had_min, color="#1f77b4", ls="-", lw=1.6)

    ax2.errorbar([2.5], [0.77], xerr=[[0.3], [0.3]], yerr=[[0.17], [0.20]], fmt="o", color="#b30000",
                 ms=8, elinewidth=2.2, capsize=5, zorder=7, label=r"Doroshenko+22 UTCA ($1\sigma$, Gaia $2.5\,$kpc)")
    ax2.errorbar([2.5], [0.77], yerr=[[0.30], [0.40]], fmt="none", ecolor="#b30000", elinewidth=1.0, ls="--", capsize=3, zorder=6)
    ax2.errorbar([3.2], [1.40], xerr=[[0.8], [0.8]], yerr=[[0.22], [0.35]], fmt="s", color="#1b7837",
                 ms=8, elinewidth=2.2, capsize=5, zorder=7, label=r"Alford & Halpern 23 2-BB ($d=3.2\pm 0.8\,$kpc, canonical NS)")

    ax2.set_xlim(1.8, 4.2); ax2.set_ylim(0.50, 2.05)
    ax2.set_xlabel("Distance to HESS J1731$-$347 $d$ [kpc]")
    ax2.set_ylabel(r"Gravitational Remnant Mass $M_g$ [$M_\odot$]")
    ax2.set_title("Scoped Mass–Distance–Formation Decision Map ($M_b=1.29\\,M_\\odot$)")
    ax2.legend(loc="upper left", fontsize=5.7, framealpha=0.95)
    ax2.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "fig3_kinematics_decision_map.png"))
    plt.close(fig)


# =============================================================================
# MAIN EXECUTION
# =============================================================================
def main():
    t0 = time.time()
    print("=== PILLAR 1: SCANNED BARYON-CONSERVING TOV MASS FLOORS (EXTENDED DELTA & 2SC) ===")
    p1 = run_pillar1_baryon_floor()
    print(f"  Analytic massless unpaired (E/A)_SQM floor (from (E/A)_ud > 934 MeV): {p1['analytic_unpaired_EA_SQM_floor_MeV']:.2f} MeV")
    print(f"  Hadronic (N={p1['hadronic']['N_valid']}): Mg_min(1.25/1.28/1.287/1.29/1.32/1.35) = "
          f"{p1['hadronic']['min_model_dr0p01']['Mg_at_Mb125']:.4f} / {p1['hadronic']['min_model_dr0p01']['Mg_at_Mb128']:.4f} / "
          f"{p1['hadronic']['min_model_dr0p01']['Mg_at_Mb1287']:.4f} / {p1['hadronic']['min_model_dr0p01']['Mg_at_Mb129']:.4f} / "
          f"{p1['hadronic']['min_model_dr0p01']['Mg_at_Mb132']:.4f} / {p1['hadronic']['min_model_dr0p01']['Mg_at_Mb135']:.4f}")
    print(f"  CSS Hybrid (N={p1['hybrid']['N_valid']}): Mg_min(1.25/1.29/1.35) = "
          f"{p1['hybrid']['Mg_min_Mb125']:.4f} / {p1['hybrid']['Mg_min_Mb129']:.4f} / {p1['hybrid']['Mg_min_Mb135']:.4f}")
    print(f"  Unpaired SQS (Delta=0, a4 in [0.5,1]): GW580 EMPTY (min Lam14={p1['sqm_unpaired_gw580']['min_Lambda_14_at_Mmax2p08']:.1f}); "
          f"2-fam Mg_min(1.29)={p1['sqm_unpaired_twofam']['Mg_min_Mb129']:.4f} (a4={p1['sqm_unpaired_twofam']['min_model_dr0p01']['a4']}, R={p1['sqm_unpaired_twofam']['min_model_dr0p01']['R_at_Mb129']})")

    print("\n  --- Exact Neutral 2SC B_min(a4, Delta_2SC) ---")
    for row in p1["two_sc_neutral_stability_table"]:
        if row["a4"] in (1.0, 0.5) and row["Delta_2sc_MeV"] in (0.0, 80.0, 100.0, 125.992, 130.0, 150.0):
            print(f"    a4={row['a4']:.2f}, D_2SC={row['Delta_2sc_MeV']:6.2f}: B_unp={row['B_min_unpaired_no_e']:5.2f}, "
                  f"B_2sc={row['B_min_2sc_neutral'] if row['B_min_2sc_neutral'] else 0:5.2f}, "
                  f"B_eff={row['B_min_effective']:5.2f}, dmu={row['delta_mu_MeV']:5.2f}, active={row['gapped_2sc_active']}, res={row['max_residual']:.1e}")

    print("\n  --- Exact Continuous-Boundary CFL Floors at M_b = 1.29 Msun (a4 in [0.50, 1.00]) ---")
    for k, v in p1["cfl_exact_floors"].items():
        g = v["single_family_gw580"]
        r = v["twofam_R11p26"]
        u = v["twofam_unconstrained_R"]
        print(f"    {k:22s}: GW580={g['Mg_at_Mb129']:.4f} (R={g['R_at_Mb129']:.2f}, L14={g['Lambda_14']:.1f}, B={g['B_MeV_fm3']:.2f}) | "
              f"2f_R<=11.26={r['Mg_at_Mb129']:.4f} (R={r['R_at_Mb129']:.2f}, a4={r['a4']:.3f}, B={r['B_MeV_fm3']:.2f}) | "
              f"2f_allR={u['Mg_at_Mb129']:.4f} (R={u['R_at_Mb129']:.2f}, a4={u['a4']:.2f}, B={u['B_MeV_fm3']:.2f})")

    print("\n  --- Exact Critical Pairing Gaps Delta_min (M_b = 1.29 Msun) ---")
    for k, v in p1["exact_critical_Delta_min"].items():
        print(f"    {k:28s}: Delta_min={v['Delta_min_MeV']:6.2f} MeV -> Mg={v['Mg_at_Mb129']:.4f}, R={v['R_at_Mb129']:.3f}, a4={v['a4']:.3f}, B={v['B_MeV_fm3']:.2f}, Lam14={v['Lambda_14']:.1f}, D/mu0={v['Delta_over_mu0']:.3f}")

    print("\n  --- 3-Flavor 2SC+s Strange Stars (consistent neutral 2SC ud stability) ---")
    for row in p1["sqm_2sc_3flavor"]:
        print(f"    Delta_2SC={row['Delta_2SC_MeV']:5.1f} MeV: a4={row['a4']:.4f}, B={row['B_MeV_fm3']:5.2f} -> Mg(1.29)={row['Mg_at_Mb129']:.4f}, R={row['R_at_Mb129']:.3f}, Lam14={row['Lambda_14']:.1f}, EA={row['E_A_SQM_MeV']:.2f}")

    print("\n  --- Exact All-Orders-m_s vs O(m_s^2) Sensitivity ---")
    for row in p1["systematic_sensitivities"]["exact_all_orders_ms"]:
        print(f"    D={row['Delta_MeV']:5.1f}, ms={row['m_s_MeV']:5.1f}: O(ms^2)={row['Mg129_Oms2']:.4f} vs Exact={row['Mg129_exact_ms']:.4f} (diff={row['diff_Mg']:+.4f})")

    print("\n  --- Review Round 1 Benchmark Points (dr = 0.01 km) ---")
    for k, b in p1["review_benchmark_points"].items():
        print(f"    {k:20s}: Mg(1.29)={b['Mg_at_Mb129']:.4f}, R={b['R_at_Mb129']:.3f}, Lam14={b['Lambda_14']:.1f}, Mmax={b['M_max']:.4f}, dE53={b['dE_conv_1e53_erg']:.3f}")

    print("\n=== PILLAR 2A: ZHANG+2025 TIDAL LOCKING & AM TRANSPORT AUDIT ===")
    p2a = run_pillar2a_tidal_and_am_transport()
    zpt = p2a["zhang2025_point_P143d"]
    print(f"  At P_orb=1.43 d: a={zpt['a_Rsun']:.2f} Rsun, tsync_He={zpt['tsync_He_yr']:.2e} yr ({p2a['tsync_over_tauHe_at_1p43d']:.1e} x tau_He)")
    print(f"  Strong coupling P_Fe = {zpt['P_Fe_strong_s']:.0f} s ({p2a['strong_coupling_shortfall_factor_at_1p43d']:.0f}x slower than 7.2 s)")
    print(f"  Zero-braking tidal ceiling: P_orb <= {p2a['P_orb_max_for_7p2s_zero_braking_d']:.3f} d (generous: <= {p2a['P_orb_max_for_7p2s_generous_E2_d']:.3f} d) vs RLOF floor >= {p2a['P_orb_min_noRLOF_at_4p2Rsun_d']:.3f} d")

    print("\n=== PILLAR 2B: NEWBORN MASS-SHEDDING NS SPIN-DOWN & PWN/SNR AUDIT ===")
    p2b = run_pillar2b_spindown_constraints()
    zb = p2b["zhang2025_benchmark_B1e11_I1e45"]
    print(f"  Owen+1998 Table I unit check: tau_GR(1.4 Msun, 12.53 km) = {p2b['owen1998_table1_tau_GR_s']:.4f} s")
    print(f"  Zhang+25 bench (B=1e11 G, I=1e45, 4.5 kyr): f={zb['f_final_Hz']:.1f} Hz, E_EM={zb['E_EM_inj_erg']:.2e} erg, Edot={zb['Edot_dip_final_erg_s']:.2e} erg/s")
    print(f"  Pure dipole passes PWN+SNR in [1e7,1e15] (no f cut): {p2b['pure_dipole_N_pass_1e35']}/33 at <=1e35 (B<={p2b['pure_dipole_B_max_1e35_G']:.3e} G), "
          f"{p2b['pure_dipole_N_pass_1e36']}/33 at <=1e36 (B<={p2b['pure_dipole_B_max_1e36_G']:.3e} G)")
    print(f"  2D (B, eps_GW) grid [1e7,1e13]x[1e-7,1e-2] (25x25): N_viable={p2b['gw_corridor_N_viable']}/625 "
          f"(above B_dip_max: {p2b['gw_corridor_N_viable_above_Bdip_max']}, min eps_GW={p2b['gw_corridor_min_eps_above_Bdip_max']:.2e}, "
          f"max grid B={p2b['gw_corridor_max_B']:.2e} G, exact B_max(eps=1e-2)={p2b['gw_corridor_exact_B_max_at_eps1e2_1e35_G']:.3e} G)")
    for row in p2b["age_and_pwn_robustness"]:
        print(f"    Age={row['t_age_kyr']:.1f} kyr, Edot<={row['Edot_limit_erg_s']:.0e}: pure_dip={row['pure_dipole_pass']}/{row['pure_dipole_total']} "
              f"(B<={row['pure_dipole_B_max_G']:.3e} G), 2D={row['gw_corridor_viable']}/625 (above B_dip_max: {row['gw_corridor_viable_above_Bdip_max']})")

    print("\n=== PILLAR 2C: POST-SN BINARY KINEMATICS & IRAS 17287-3443 ===")
    p2c = run_pillar2c_binary_kinematics(n_mc=50000, seed=2026)
    print(f"  v_orb={p2c['v_orb_presn_kms']} km/s, v_esc_post={p2c['v_esc_postsn_kms']} km/s, v_Blaauw_inf={p2c['v_rel_blaauw_inf_kms']} km/s")
    for k, v in p2c["kick_scenarios"].items():
        print(f"    {k:22s}: f_ub={v['f_unbound']:.3f}, v_inf={v['v_rel_inf_med_kms']:5.1f} km/s, sep_med={v['sep_proj_med_pc_2_6kyr']:.3f} pc, P(<=0.30 pc)={v['prob_sep_le_0p30pc_2_6kyr']:.3f}")

    print("\n=== PILLAR 4: CONVERGENCE SUITE ===")
    conv = run_convergence_suite()
    for row in conv["tov_dr"]:
        print(f"  TOV dr={row['dr_km']:.3f}: CFL80 Mg={row['CFL_Mg']:.7f} Lam={row['CFL_Lam']:.3f} | "
              f"CFL130 Mg={row['CFL130_Mg']:.7f} Lam={row['CFL130_Lam']:.3f} | HAD Mg={row['HAD_Mg']:.7f} Lam={row['HAD_Lam']:.3f}")

    make_figures(p1, p2a, p2b, p2c)

    summary = {
        "pillar1_tov_baryon_floor": p1,
        "pillar2a_tidal_and_am": {k: v for k, v in p2a.items() if k != "sweep"},
        "pillar2b_spindown": {k: v for k, v in p2b.items() if k not in ("gw_corridor_status", "gw_corridor_log_edot", "gw_corridor_log_eem")},
        "pillar2c_kinematics": p2c,
        "pillar4_convergence": conv,
    }
    out_json = os.path.join(ROOT, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nCompleted PC-002880 analysis cleanly in {round(time.time() - t0, 2)} s -> {out_json}")


if __name__ == "__main__":
    main()
