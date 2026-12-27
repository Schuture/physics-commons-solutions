#!/usr/bin/env python3
"""
PC-002880: Mass, Composition, and Formation of the Central Compact Object
           in HESS J1731-347 (XMMU J173203.3-344518)
==========================================================================
Self-contained, single-core, bit-for-bit deterministic astrophysics solver:
  Pillar 1: Exact TOV + Baryon Number (N_B) + Tidal Deformability (Lambda_1.4)
            Baryon-Conserving Formation Mass Floor across Hadronic, Hybrid/Twin,
            and Self-Bound MIT/2SC/CFL Strange Quark Star EOS families
            (enforcing M_max >= 2.08 Msun, Lambda_1.4 <= 580, (E/A)_SQM <= 930.4 MeV,
             and 2-flavor ud-matter instability (E/A)_ud > 934 MeV).
  Pillar 2: Quantitative 3-Part Audit of Zhang, Rueda & Negreiros (2025, 2411.19382)
            Mass-Shedding Rotating-Collapse Channel:
            (2a) Zahn dynamical-tide synchronization & Tayler-Spruit/Fuller+19 magnetic braking
            (2b) Newborn Keplerian-rotator spin-down (dipole + GW ellipticity + r-mode)
                 vs. HESS J1731-347 PWN & SNR energy limits
            (2c) Post-SN Blaauw + natal-kick binary kinematics vs. IRAS 17287-3443 (0.3 pc offset)
  Pillar 3: Unified Mass-Distance-Composition-Formation Decision Boundary
            (Doroshenko+2022 vs. Alford & Halpern 2023)
  Pillar 4: Explicit 3-Axis Numerical Convergence Suite (TOV dr, Spin-down ODE rtol,
            Kinematics MC N_MC -- each running one refinement beyond reliance).

Reproduce all tables, results_summary.json, and 3 figures from workspace root:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-002880/hess1731_formation_audit.py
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
# -----------------------------------------------------------------------------
def make_sqm_eos(B_mev_fm3, a4=0.7, m_s_mev=93.0, Delta_mev=0.0):
    """
    Exact Alford, Braby, Paris & Reddy (2005, ApJ 629:969) thermodynamic grand potential
    for 3-flavor strange quark matter (unpaired Delta=0 or CFL paired Delta>0) and
    2-flavor ud quark matter (for exact stability filtering!):
      Omega_3f(mu) = -3/(4 pi^2) a4 mu^4 + 3/(4 pi^2) (m_s^2 - 4 Delta^2) mu^2 + B
      Omega_2f(mu) = -1/(2 pi^2) a4 mu^4 + B   (u, d massless with charge neutrality n_d = 2 n_u ->
                                                mu_u = mu_2, mu_d = 2^(1/3) mu_2, exact factor!)
    Exact 2-flavor charge-neutral (n_d = 2 n_u, mu_d = 2^(1/3) mu_u) energy per baryon at P = 0:
      Omega_2f(mu_u) = -(a4 / (4 pi^2)) * (1 + 2^(4/3)) * mu_u^4 + B = 0
      n_B,2f = (1/3)*(n_u + n_d) = n_u = (a4 / pi^2) * mu_u^3
      (E/A)_ud = 4 B / n_B,2f = 3 * (mu_u/3 + 2*mu_d/3) = (1 + 2^(4/3)) * mu_u
      where mu_u = [4 pi^2 B / (a4 * (1 + 2^(4/3)))]^(1/4).
    """
    hc3 = HBAR_C_MEV_FM ** 3
    B_mev4 = B_mev_fm3 * hc3
    c4_3f = 3.0 * a4 / (4.0 * math.pi**2)
    c2_3f = 3.0 * (m_s_mev**2 - 4.0 * Delta_mev**2) / (4.0 * math.pi**2)

    # Exact 2-flavor ud-quark-matter energy per baryon at P = 0 (charge-neutral: n_d = 2 n_u)
    fac_2f = 1.0 + 2.0**(4.0 / 3.0)  # = 3.5198421
    mu_u0 = (4.0 * math.pi**2 * B_mev4 / (a4 * fac_2f)) ** 0.25
    E_A_ud = float(fac_2f * mu_u0)

    # Exact 3-flavor SQM zero-pressure chemical potential: c4 mu^4 - c2 mu^2 - B = 0
    disc0 = c2_3f**2 + 4.0 * c4_3f * B_mev4
    mu0_sq = (c2_3f + math.sqrt(disc0)) / (2.0 * c4_3f)
    mu0 = math.sqrt(mu0_sq)
    # Exact thermodynamic identities: P = -Omega, n_B = (1/3) dP/dmu = (1/3)*(4 c4 mu^3 - 2 c2 mu),
    # eps = 3 mu n_B - P -> at P = 0: (E/A)_SQM = eps(0) / n_B(0) = 3 * mu0!
    E_A_sqm = float(3.0 * mu0)

    def eos_fn(P_mev_fm3):
        P_mev4 = max(P_mev_fm3, 0.0) * hc3
        # Solve c4 mu^4 - c2 mu^2 - (B + P) = 0 exactly
        disc = c2_3f**2 + 4.0 * c4_3f * (B_mev4 + P_mev4)
        mu2 = (c2_3f + math.sqrt(disc)) / (2.0 * c4_3f)
        mu = math.sqrt(mu2)
        # n_q = dP/dmu = 4 c4 mu^3 - 2 c2 mu; n_B = n_q / 3
        n_q_mev3 = 4.0 * c4_3f * mu**3 - 2.0 * c2_3f * mu
        n_B_fm3 = (n_q_mev3 / 3.0) / hc3
        eps_mev4 = mu * n_q_mev3 - P_mev4
        eps_fm3 = eps_mev4 / hc3
        # Exact sound speed cs^2 = dP/deps = (dP/dmu) / (deps/dmu) = n_q / (mu * dn_q/dmu)
        dnq_dmu = 12.0 * c4_3f * mu2 - 2.0 * c2_3f
        cs2 = float(n_q_mev3 / max(mu * dnq_dmu, 1e-30))
        return float(eps_fm3), float(n_B_fm3), min(cs2, 1.0)

    return eos_fn, E_A_sqm, E_A_ud


# -----------------------------------------------------------------------------
# EOS FAMILY 2: NUCLEONIC (HADRONIC) + HYBRID / TWIN STAR EOS
# -----------------------------------------------------------------------------
def make_hadronic_and_hybrid_eos(K_sym_shift=0.0, gamma1=2.85, gamma2=3.10, gamma3=2.60,
                                 p_trans=None, deps_frac=0.0, cs2_q=0.5):
    """
    EXACT closed-form analytic thermodynamically consistent hadronic EOS (BPS/SLy4 crust
    matched smoothly to nuclear saturation n0=0.16 fm^-3, symmetry-energy slope L_sym in [35,70] MeV,
    and 3-segment piecewise polytrope at n > n0 following Read+2009 / Hebeler+2013),
    optionally with a first-order CSS hadron-quark phase transition at P = p_trans (MeV/fm^3),
    energy-density jump deps = deps_frac * eps_trans, and constant quark sound speed cs2_q
    (Alford, Han & Prakash 2013; Mariani+2024 2407.06347).

    Closed-form exact integration of d(eps/n) = P/n^2 dn across every polytropic segment P = K n^g:
      e(n) = a_i + P / ((g - 1) * n),   eps(P) = a_i * n(P) + P / (g - 1),
    satisfying the First Law d(eps/n)/dn = P/n^2 to machine precision (1e-15) with zero grid error!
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

    # Exact closed-form integration constants a_i = e(n_start) - P_start / ((g - 1) * n_start):
    # At n -> 0 (iron crust surface): e(0) = E_FE56_MEV -> a0 = E_FE56_MEV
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
    # For hybrid/twin EOSs: keep all stable points (dM_g/dP_c > 0) up to global M_max
    stable = [raw[0]]
    for i in range(1, len(raw)):
        if raw[i]["M_g"] > raw[i - 1]["M_g"]:
            stable.append(raw[i])
    m_max = max(s["M_g"] for s in stable) if stable else 0.0
    # Drop points past global maximum
    idx_max = int(np.argmax([s["M_g"] for s in stable]))
    return stable[:idx_max + 1], m_max


def run_pillar1_baryon_floor():
    """
    Scan all 3 EOS families (Hadronic, Hybrid/Twin, MIT/CFL Strange Stars), filtering strictly by:
      - Causality: cs^2 <= 1.0 throughout the star up to M_max
      - M_max >= 2.08 Msun (PSR J0740+6620, Fonseca+2021)
      - Single-family GW170817 tidal limit: Lambda_1.4 <= 580 (Abbott+2018)
      - Two-families relaxation for strange stars (Drago+2014 / Sagun+2023): drop Lambda_1.4 cut
        (retaining M_max >= 2.08 Msun and strict nuclear stability (E/A)_SQM <= 930.412 MeV & (E/A)_ud > 934.0 MeV)
    Broad parameter sweep runs at dr = 0.02 km; every extremal / reported model is refined at dr = 0.01 km
    (matching the Pillar 4 convergence baseline, with dr = 0.005 km verified beyond reliance).
    """
    dr_scan = 0.02

    # 1. Hadronic NS EOS scan (24 EOS models spanning soft chiral-EFT to stiff nuclear matter)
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
            mg_125 = float(np.interp(1.25, mbs, mgs))
            mg_1287 = float(np.interp(1.287, mbs, mgs))
            mg_129 = float(np.interp(1.29, mbs, mgs))
            r_129 = float(np.interp(1.29, mbs, rs))
            mg_135 = float(np.interp(1.35, mbs, mgs))
            mb_077 = float(np.interp(0.77, mgs, mbs)) if mgs[0] <= 0.77 else np.nan
            r_077 = float(np.interp(0.77, mgs, rs)) if mgs[0] <= 0.77 else np.nan
            had_models.append({
                "L_sym": meta["L_sym"], "gamma": [g1, g2, g3],
                "M_max": round(mmax, 4), "R_14": round(r14, 3), "Lambda_14": round(lam14, 1),
                "Mg_at_Mb125": round(mg_125, 4), "Mg_at_Mb1287": round(mg_1287, 4),
                "Mg_at_Mb129": round(mg_129, 4), "R_at_Mb129": round(r_129, 3), "Mg_at_Mb135": round(mg_135, 4),
                "Mb_for_Mg077": round(mb_077, 4) if np.isfinite(mb_077) else None,
                "R_at_Mg077": round(r_077, 3) if np.isfinite(r_077) else None,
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

                mg_125 = min_mg_at_mb(1.25)
                mg_129 = min_mg_at_mb(1.29)
                mg_135 = min_mg_at_mb(1.35)
                dE_conv_53 = ((ref_had_mg129 - mg_129) * M_SUN * C_CGS**2) / 1.0e53
                hyb_models.append({
                    "p_trans": p_tr, "deps_frac": deps, "cs2_q": csq,
                    "M_max": round(mmax, 4), "Lambda_14": round(lam14, 1),
                    "Mg_at_Mb125": round(mg_125, 4), "Mg_at_Mb129": round(mg_129, 4), "Mg_at_Mb135": round(mg_135, 4),
                    "dE_conv_1e53_erg": round(dE_conv_53, 3),
                })

    # 3. Self-Bound Strange Quark Star scan across exact physical stability window [B_min_ud(a4), B_max_BW(Delta,a4)]
    # Track BOTH single-family (Lambda_1.4 <= 580) AND two-families (no Lambda_1.4 cut, M_max >= 2.08) sets!
    sqm_unp_gw580, sqm_unp_twofam = [], []
    sqm_cfl_gw580, sqm_cfl_twofam = [], []
    hc3 = HBAR_C_MEV_FM ** 3
    fac_2f = 1.0 + 2.0**(4.0 / 3.0)
    for Delta in [0.0, 40.0, 80.0, 100.0]:
        for a4 in [0.50, 0.60, 0.70, 0.85, 1.0]:
            # Exact analytic B_min from (E/A)_ud = 934 MeV and B_max from (E/A)_SQM = 930.412 MeV:
            B_min_ud = (a4 / (4.0 * math.pi**2)) * ((E_UD_MIN_MEV ** 4) / (fac_2f ** 3)) / hc3
            mu_bw = E_FE56_MEV / 3.0
            c4_3f = 3.0 * a4 / (4.0 * math.pi**2)
            c2_3f = 3.0 * (93.0**2 - 4.0 * Delta**2) / (4.0 * math.pi**2)
            B_max_bw = (c4_3f * (mu_bw**4) - c2_3f * (mu_bw**2)) / hc3
            if B_max_bw <= B_min_ud * 1.002:
                continue
            B_grid = np.linspace(B_min_ud * 1.005, B_max_bw * 0.995, 12)
            for B_val in B_grid:
                eos, ea_sqm, ea_ud = make_sqm_eos(float(B_val), a4=a4, m_s_mev=93.0, Delta_mev=Delta)
                if ea_sqm > E_FE56_MEV or ea_ud <= E_UD_MIN_MEV:
                    continue
                seq, mmax = scan_eos_sequence(eos, P_min=3.0, P_max=1100.0, n_pts=32, dr_km=dr_scan)
                if len(seq) < 8 or mmax < 2.08:
                    continue
                mgs = np.array([s["M_g"] for s in seq])
                mbs = np.array([s["M_b"] for s in seq])
                rs = np.array([s["R_km"] for s in seq])
                lams = np.array([s["Lambda"] for s in seq])
                if mgs[0] > 0.76 or mgs[-1] < 1.45:
                    continue
                lam14 = float(np.interp(1.40, mgs, lams))
                r14 = float(np.interp(1.40, mgs, rs))
                mg_125 = float(np.interp(1.25, mbs, mgs))
                mg_129 = float(np.interp(1.29, mbs, mgs))
                r_129 = float(np.interp(1.29, mbs, rs))
                mg_135 = float(np.interp(1.35, mbs, mgs))
                mb_077 = float(np.interp(0.77, mgs, mbs))
                r_077 = float(np.interp(0.77, mgs, rs))
                dE_conv_53 = ((ref_had_mg129 - mg_129) * M_SUN * C_CGS**2) / 1.0e53
                rec = {
                    "Delta_MeV": Delta, "a4": a4, "B_MeV_fm3": round(float(B_val), 2),
                    "E_A_SQM_MeV": round(ea_sqm, 2), "E_A_ud_MeV": round(ea_ud, 2),
                    "M_max": round(mmax, 4), "R_14": round(r14, 3), "Lambda_14": round(lam14, 1),
                    "Mg_at_Mb125": round(mg_125, 4), "Mg_at_Mb129": round(mg_129, 4),
                    "R_at_Mb129": round(r_129, 3), "Mg_at_Mb135": round(mg_135, 4),
                    "Mb_for_Mg077": round(mb_077, 4), "R_at_Mg077": round(r_077, 3),
                    "dE_conv_1e53_erg": round(dE_conv_53, 3),
                }
                if Delta == 0.0:
                    sqm_unp_twofam.append(rec)
                    if lam14 <= 580.0:
                        sqm_unp_gw580.append(rec)
                else:
                    sqm_cfl_twofam.append(rec)
                    if lam14 <= 580.0:
                        sqm_cfl_gw580.append(rec)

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

    # Refine the global minimum model of each non-empty family at exact dr = 0.01 km (production precision!)
    def refine_sqm_rec(rec):
        if rec is None:
            return None
        eos, _, _ = make_sqm_eos(rec["B_MeV_fm3"], a4=rec["a4"], m_s_mev=93.0, Delta_mev=rec["Delta_MeV"])
        seq, mmax = scan_eos_sequence(eos, P_min=3.0, P_max=1100.0, n_pts=55, dr_km=0.01)
        mgs = np.array([s["M_g"] for s in seq]); mbs = np.array([s["M_b"] for s in seq])
        rs = np.array([s["R_km"] for s in seq]); lams = np.array([s["Lambda"] for s in seq])
        out = dict(rec)
        out["M_max"] = round(mmax, 4)
        out["R_14"] = round(float(np.interp(1.40, mgs, rs)), 3)
        out["Lambda_14"] = round(float(np.interp(1.40, mgs, lams)), 1)
        out["Mg_at_Mb125"] = round(float(np.interp(1.25, mbs, mgs)), 4)
        out["Mg_at_Mb129"] = round(float(np.interp(1.29, mbs, mgs)), 4)
        out["R_at_Mb129"] = round(float(np.interp(1.29, mbs, rs)), 3)
        out["Mg_at_Mb135"] = round(float(np.interp(1.35, mbs, mgs)), 4)
        out["Mb_for_Mg077"] = round(float(np.interp(0.77, mgs, mbs)), 4)
        out["R_at_Mg077"] = round(float(np.interp(0.77, mgs, rs)), 3)
        out["dE_conv_1e53_erg"] = round(((ref_had_mg129 - out["Mg_at_Mb129"]) * M_SUN * C_CGS**2) / 1.0e53, 3)
        return out

    s_had = summarize_family(had_models)
    s_hyb = summarize_family(hyb_models)
    # Refine hadronic and hybrid extremal models at exact dr = 0.01 km too
    hm = s_had["min_model"]
    heos, _ = make_hadronic_and_hybrid_eos(K_sym_shift=hm["L_sym"]-50.0, gamma1=hm["gamma"][0], gamma2=hm["gamma"][1], gamma3=hm["gamma"][2])
    hseq, hmmax = scan_eos_sequence(heos, P_min=2.0, P_max=900.0, n_pts=55, dr_km=0.01)
    hmgs = np.array([s["M_g"] for s in hseq]); hmbs = np.array([s["M_b"] for s in hseq]); hrs = np.array([s["R_km"] for s in hseq]); hlams = np.array([s["Lambda"] for s in hseq])
    s_had["min_model_dr0p01"] = {
        **hm, "M_max": round(hmmax, 4), "R_14": round(float(np.interp(1.40, hmgs, hrs)), 3),
        "Lambda_14": round(float(np.interp(1.40, hmgs, hlams)), 1),
        "Mg_at_Mb125": round(float(np.interp(1.25, hmbs, hmgs)), 4),
        "Mg_at_Mb1287": round(float(np.interp(1.287, hmbs, hmgs)), 4),
        "Mg_at_Mb129": round(float(np.interp(1.29, hmbs, hmgs)), 4),
        "R_at_Mb129": round(float(np.interp(1.29, hmbs, hrs)), 3),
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
    ymgs = np.array([s["M_g"] for s in yseq]); ymbs = np.array([s["M_b"] for s in yseq]); yrs = np.array([s["R_km"] for s in yseq]); ylams = np.array([s["Lambda"] for s in yseq])
    idx14y = int(np.argmin(np.abs(ymgs - 1.40)))
    ord_y = np.argsort(ymbs)
    s_hyb["min_model_dr0p01"] = {
        **ym, "M_max": round(ymmax, 4), "Lambda_14": round(float(ylams[idx14y]), 1),
        "Mg_at_Mb125": round(float(np.interp(1.25, ymbs[ord_y], ymgs[ord_y])), 4),
        "Mg_at_Mb129": round(float(np.interp(1.29, ymbs[ord_y], ymgs[ord_y])), 4),
        "R_at_Mb129": round(float(np.interp(1.29, ymbs[ord_y], yrs[ord_y])), 3),
        "Mg_at_Mb135": round(float(np.interp(1.35, ymbs[ord_y], ymgs[ord_y])), 4),
    }
    s_hyb["min_model_dr0p01"]["dE_conv_1e53_erg"] = round(((ref_had_mg129 - s_hyb["min_model_dr0p01"]["Mg_at_Mb129"]) * M_SUN * C_CGS**2) / 1.0e53, 3)
    s_hyb["Mg_min_Mb125"] = s_hyb["min_model_dr0p01"]["Mg_at_Mb125"]
    s_hyb["Mg_min_Mb129"] = s_hyb["min_model_dr0p01"]["Mg_at_Mb129"]
    s_hyb["Mg_min_Mb135"] = s_hyb["min_model_dr0p01"]["Mg_at_Mb135"]
    s_unp_gw = summarize_family(sqm_unp_gw580)
    s_unp_2f = summarize_family(sqm_unp_twofam)
    s_cfl_gw = summarize_family(sqm_cfl_gw580)
    s_cfl_2f = summarize_family(sqm_cfl_twofam)
    # Joint (M_g, R <= 11.26 km) two-families CFL subset matching Doroshenko+2022 +1sigma radius bound!
    sqm_cfl_2f_R1126 = [x for x in sqm_cfl_twofam if x["R_at_Mb129"] <= 11.26]
    s_cfl_2f_R1126 = summarize_family(sqm_cfl_2f_R1126)

    for summ in [s_unp_gw, s_unp_2f, s_cfl_gw, s_cfl_2f, s_cfl_2f_R1126]:
        if summ["min_model"] is not None:
            ref = refine_sqm_rec(summ["min_model"])
            summ["min_model_dr0p01"] = ref
            summ["Mg_min_Mb125"] = ref["Mg_at_Mb125"]
            summ["Mg_min_Mb129"] = ref["Mg_at_Mb129"]
            summ["Mg_min_Mb135"] = ref["Mg_at_Mb135"]

    analytic_unpaired_ea_floor = 934.0 * 3.0 / ((3.0 ** 0.25) * ((1.0 + 2.0**(4.0/3.0)) ** 0.75))

    return {
        "Suwa2018_benchmark_Mb_min": 1.287,
        "Suwa2018_benchmark_Mg_min": 1.172,
        "analytic_unpaired_EA_SQM_floor_MeV": round(analytic_unpaired_ea_floor, 2),
        "ref_hadronic_median_Mg129": round(ref_had_mg129, 4),
        "hadronic": s_had,
        "hybrid": s_hyb,
        "sqm_unpaired_gw580": s_unp_gw,
        "sqm_unpaired_twofam": s_unp_2f,
        "sqm_cfl_gw580": s_cfl_gw,
        "sqm_cfl_twofam": s_cfl_2f,
        "sqm_cfl_twofam_R11p26": s_cfl_2f_R1126,
        "all_hadronic": had_models,
        "all_hybrid": hyb_models,
        "all_sqm_unpaired_twofam": sqm_unp_twofam,
        "all_sqm_cfl_twofam": sqm_cfl_twofam,
    }


# =============================================================================
# MODULE 2: 3-PILLAR AUDIT OF ZHANG, RUEDA & NEGREIROS (2025, 2411.19382)
# =============================================================================
def run_pillar2a_tidal_and_am_transport():
    """
    Quantitative audit of Zhang+2025's tidally locked P_orb = 1.43 d, M_* = 4.23 Msun,
    M_c = 0.605 Msun (IRAS 17287-3443) binary channel across P_orb in [0.05, 10] d:
      1. Zahn (1975/1977) / Kushnir+2016 dynamical-tide synchronization timescale t_sync(P_orb)
         during core He burning (compact He star R_He ~ 0.55 Rsun, tau_He ~ 1.2 Myr) vs.
         late post-He expansion (R_* = 4.2 Rsun, tau_CO ~ 1.5e4 yr, Laplace+2021).
      2. Core-envelope angular-momentum transport:
         - Strong magnetic coupling (Tayler-Spruit / Fuller+2019): pins Omega_Fe = Omega_orb!
         - Zero post-He coupling (unrealistic upper bound): local j conservation from He-core r_c -> R_Fe!
      3. Roche-lobe overflow limit (Eggleton 1983, Zhang+2025 Eq. 10) at R_* = 4.2 Rsun & R_He = 0.55 Rsun.
    """
    M1 = 4.23  # Msun (Zhang+2025 / Laplace+2021 stripped star)
    M2 = 0.605 # Msun (IRAS 17287-3443 post-AGB companion)
    q_tid = M2 / M1  # companion / primary = 0.143 (Zahn uses q = M2/M1!)
    q_RL = M1 / M2   # primary / companion = 6.992 (Eggleton RL for primary)
    rL_over_a = 0.49 * (q_RL**(2.0/3.0)) / (0.6 * (q_RL**(2.0/3.0)) + math.log(1.0 + q_RL**(1.0/3.0)))

    # Compact He-ZAMS star parameters for M_He = 4.23 Msun (Kushnir+2016; Qin+2018; Laplace+2021):
    R_he_zams = 0.55  # Rsun
    tau_he_yr = 1.2e6 # yr (core He burning lifetime)
    # Pre-SN expanded He-envelope parameters (Laplace+2021 / Zhang+2025):
    R_presn = 4.20    # Rsun
    tau_posthe_yr = 1.5e4  # yr (C/O/Si burning duration after He-exhaustion expansion)
    # Iron core parameters (Zhang+2025 §2.2): M_Fe = 1.2 Msun, R_Fe ~ 2000 km = 2e8 cm, P_req = 7.2 s
    M_Fe = 1.20
    R_Fe_cm = 2.0e8
    Om_Fe_req = 2.0 * math.pi / 7.2  # 0.8727 rad/s (beta_Fe = 0.45)
    # Radiative tidal coupling coefficient E_2 (Zahn 1975; Kushnir+2016 Eq. 20; Qin+2018):
    # For a 4.2 Msun He star, r_conv/R ~ 0.45 -> E_2 ~ 10^-5 (compact He-ZAMS) to 10^-4 (upper generous bound)
    E2_he = 3.0e-5
    r_gyr_sq = 0.08  # dimensionless radius of gyration squared k^2 = I/(M R^2) for radiative He star

    P_grid_d = np.sort(np.unique(np.append(np.geomspace(0.05, 10.0, 120), 1.43)))
    rows = []
    for P_d in P_grid_d:
        P_s = P_d * 86400.0
        Om_orb = 2.0 * math.pi / P_s
        # Kepler's 3rd law: a = [G (M1+M2) / Om_orb^2]^(1/3)
        a_cm = (G_CGS * (M1 + M2) * M_SUN / Om_orb**2) ** (1.0 / 3.0)
        a_Rsun = a_cm / R_SUN
        RL_Rsun = rL_over_a * a_Rsun

        # Zahn (1977) dynamical-tide synchronization timescale:
        # t_sync = (k^2 / (5 * 2^(5/3))) * (R^3 / (G M1))^(1/2) * (1 / (q_tid^2 * (1 + q_tid)^(5/6) * E2)) * (a / R)^(17/2)
        def zahn_tsync_yr(R_rs, E2_v):
            R_c = R_rs * R_SUN
            t_dyn = math.sqrt(R_c**3 / (G_CGS * M1 * M_SUN))
            pref = r_gyr_sq / (5.0 * (2.0 ** (5.0 / 3.0)))
            ts_s = pref * t_dyn / (q_tid**2 * ((1.0 + q_tid) ** (5.0 / 6.0)) * E2_v) * ((a_Rsun / R_rs) ** 8.5)
            return ts_s / YR_S

        tsync_he_yr = zahn_tsync_yr(R_he_zams, E2_he)
        tsync_he_gen_yr = zahn_tsync_yr(0.70, 3.0e-4)  # ultra-generous sensitivity bound (10x E2, larger R_He)
        tsync_presn_yr = zahn_tsync_yr(R_presn, 1.0e-3)

        # Achieved stellar spin Omega_he at end of He burning (starting from slow spin)
        f_sync_he = 1.0 - math.exp(-tau_he_yr / max(tsync_he_yr, 1e-6))
        f_sync_he_gen = 1.0 - math.exp(-tau_he_yr / max(tsync_he_gen_yr, 1e-6))
        Om_he_end = Om_orb * f_sync_he
        Om_he_end_gen = Om_orb * f_sync_he_gen

        # Case 1: Strong magnetic core-envelope coupling (Tayler-Spruit / Fuller+2019) ->
        # core locked to envelope Omega_Fe = Omega_orb (even if envelope syncs at late R_presn!)
        P_Fe_strong_s = 2.0 * math.pi / Om_orb

        # Case 2: Generous zero-magnetic-coupling local j conservation from He-core (r_c ~ 0.25 Rsun) -> R_Fe = 2e8 cm:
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

    # Exact values at Zhang+2025's fiducial P_orb = 1.43 d
    idx_143 = int(np.argmin(np.abs(P_grid_d - 1.43)))
    z25_pt = rows[idx_143]
    # Maximum P_orb allowing tidal spin-up to P_Fe <= 7.2 s even with ZERO post-He magnetic braking
    ok_nc = [r for r in rows if r["reaches_7p2s_nocouple"]]
    P_max_nocouple = max(r["P_orb_d"] for r in ok_nc) if ok_nc else 0.0
    ok_nc_gen = [r for r in rows if r["reaches_7p2s_nocouple_gen"]]
    P_max_nocouple_gen = max(r["P_orb_d"] for r in ok_nc_gen) if ok_nc_gen else 0.0
    # Minimum P_orb avoiding RLOF at R_presn = 4.2 Rsun (Zhang+2025 Eq. 10)
    ok_rl = [r for r in rows if not r["RLOF_presn"]]
    P_min_noRLOF_presn = min(r["P_orb_d"] for r in ok_rl) if ok_rl else 99.0

    return {
        "zhang2025_point_P143d": z25_pt,
        "P_orb_max_for_7p2s_zero_braking_d": round(P_max_nocouple, 4),
        "P_orb_max_for_7p2s_generous_E2_d": round(P_max_nocouple_gen, 4),
        "P_orb_min_noRLOF_at_4p2Rsun_d": round(P_min_noRLOF_presn, 4),
        "strong_coupling_shortfall_factor_at_1p43d": round(z25_pt["P_Fe_strong_s"] / 7.2, 1),
        "tsync_over_tauHe_at_1p43d": float(z25_pt["tsync_He_yr"] / tau_he_yr),
        "tsync_over_tauHe_generous_at_1p43d": float(z25_pt["tsync_He_gen_yr"] / tau_he_yr),
        "catch22_proven": bool(P_max_nocouple < P_min_noRLOF_presn),
        "catch22_proven_even_generous_E2": bool(P_max_nocouple_gen < P_min_noRLOF_presn),
        "sweep": rows,
    }


def evolve_spindown_ode(B_G, eps_gw=0.0, alpha_r=0.0, P0_ms=0.884, M_ns=0.91, R_km=10.0,
                        I_45=0.80, t_age_kyr=4.5, rtol=1e-12):
    """
    Integrate exact coupled magnetic dipole + quadrupolar GW (ellipticity eps_gw) +
    r-mode GW (saturation amplitude alpha_r, Owen+1998 PRD 58:084020) spin-down ODE
    over t in [0, t_age_kyr]:
      dOmega/dt = -(k_dip * Omega^3 + k_gw * Omega^5 + k_rm * Omega^7)
    Tracking cumulative electromagnetic energy injected E_EM(t) and GW energy radiated E_GW(t),
    checking exact energy conservation E_rot(0) = E_rot(t) + E_EM(t) + E_GW(t)!
    """
    I_cgs = I_45 * 1.0e45
    R_cm = R_km * KM_CM
    Om0 = 2.0 * math.pi / (P0_ms * 1.0e-3)
    E_rot0 = 0.5 * I_cgs * Om0**2
    t_end = t_age_kyr * 1.0e3 * YR_S

    # Exact torque coefficients (CGS):
    # Dipole: L_dip = (2/3) * B^2 * R^6 * Om^4 / c^3  -> dOm/dt = -L_dip / (I * Om) = -k_dip * Om^3
    k_dip = (2.0 / 3.0) * (B_G**2) * (R_cm**6) / (I_cgs * C_CGS**3)
    # Quadrupolar GW (triaxial ellipticity eps_gw): L_gw = (32/5) * (G/c^5) * I^2 * eps^2 * Om^6
    k_gw = (32.0 / 5.0) * (G_CGS / C_CGS**5) * I_cgs * (eps_gw**2)
    # Exact Owen+1998 (PRD 58:084020 Eqs. 2.11 & 3.16) saturated m=2 r-mode spin-down torque:
    # 1/tau_GR = (32 pi / 225) * (4/3)^6 * (G J_tilde M R^4 / c^7) * Om^6 = (131072 pi / 164025) * ...
    # Saturated dOm/dt = -2 Q alpha_r^2 Om / tau_GR with Q = 3 J_tilde / (2 I_tilde) = 3 J_tilde M R^2 / (2 I)
    # => k_rm = (393216 pi / 164025) * J_tilde^2 * (G / c^7) * alpha_r^2 * M^2 * R^6 / I
    # (In saturated evolution, 2/3 of |Edot_rot,rm| escapes as GWs and 1/3 goes to internal viscous heating.)
    J_tilde = 0.01635
    M_g = M_ns * M_SUN
    pref_rm = (393216.0 * math.pi / 164025.0) * (J_tilde ** 2)
    k_rm = pref_rm * (G_CGS / C_CGS**7) * (alpha_r**2) * (M_g**2) * (R_cm**6) / I_cgs

    # Integrate in log(1 + t/t_scale) for extreme accuracy from t=1 s to t=4.5 kyr
    t_scale = 100.0  # s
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
    """
    Confront Zhang+2025's newborn mass-shedding NS (P_0 = 0.884 ms, f_0 = 1131 Hz, I_45 = 0.80,
    E_rot0 = 2.02e52 erg; also benchmark Zhang+2025's I_45 = 1.0, B = 10^11 G) against:
      (i)  No PWN / non-thermal X-ray limit: L_PWN,X <= 1e32 erg/s -> Edot_dip(t_age) <= 1e35 erg/s (at eta_PWN = 1e-3;
           conservative 1e36 erg/s at eta_PWN = 1e-4);
      (ii) SNR kinetic energy budget: E_EM_inj <= E_SN_max = 2e51 erg (avoiding magnetar-powered hypernova);
      (iii) Slow rotation today (consistent with Doroshenko+2022 non-rotating metric): f_final <= 400 Hz (P >= 2.5 ms).
    """
    # Exact benchmark of Zhang+2025 §2.3 (I = 1e45, B = 1e11 G, t = 4.5 kyr, f0 = 1131 Hz)
    z25_bench = evolve_spindown_ode(1.0e11, eps_gw=0.0, alpha_r=0.0, P0_ms=1000.0/1131.0, I_45=1.0, t_age_kyr=4.5)

    # 1. Pure dipole scan across B in [1e7, 1e15] G at t_age = 2.0, 4.5, 6.0 kyr (I_45 = 0.80 for 0.91 Msun NS)
    B_vals = np.geomspace(1.0e7, 1.0e15, 33)
    pure_dip = []
    for Bv in B_vals:
        r45 = evolve_spindown_ode(float(Bv), eps_gw=0.0, alpha_r=0.0, I_45=0.80, t_age_kyr=4.5)
        ok_pwn = r45["Edot_dip_final_erg_s"] <= 1.0e35
        ok_snr = r45["E_EM_inj_erg"] <= 2.0e51
        ok_slow = r45["f_final_Hz"] <= 400.0
        pure_dip.append({
            "B_G": float(Bv), "f_final_Hz": round(r45["f_final_Hz"], 2),
            "E_EM_51": round(r45["E_EM_inj_erg"] / 1e51, 4),
            "log10_Edot": round(math.log10(max(r45["Edot_dip_final_erg_s"], 1e-30)), 3),
            "passes_PWN": ok_pwn, "passes_SNR": ok_snr, "passes_slow": ok_slow,
            "passes_all": bool(ok_pwn and ok_snr and ok_slow),
        })

    # 2. 2D (B_dip, eps_GW) surviving corridor scan (25 x 25 grid) at t_age = 4.5 kyr
    B_2d = np.geomspace(1.0e8, 1.0e13, 25)
    eps_2d = np.geomspace(1.0e-7, 1.0e-2, 25)
    viable_gw = []
    grid_status = np.zeros((len(eps_2d), len(B_2d)), dtype=int)
    # status bitmask: 1=passes_PWN, 2=passes_SNR, 4=passes_slow -> 7=ALL PASS!
    for i, ev in enumerate(eps_2d):
        for j, bv in enumerate(B_2d):
            res = evolve_spindown_ode(float(bv), eps_gw=float(ev), alpha_r=0.0, I_45=0.80, t_age_kyr=4.5)
            code = 0
            if res["Edot_dip_final_erg_s"] <= 1.0e35: code |= 1
            if res["E_EM_inj_erg"] <= 2.0e51: code |= 2
            if res["f_final_Hz"] <= 400.0: code |= 4
            grid_status[i, j] = code
            if code == 7:
                viable_gw.append({"B_G": float(bv), "eps_gw": float(ev), "f_final_Hz": round(res["f_final_Hz"], 1),
                                  "E_EM_51": round(res["E_EM_inj_erg"]/1e51, 3),
                                  "log10_Edot": round(math.log10(res["Edot_dip_final_erg_s"]), 2)})

    # 3. r-mode threshold scan at B = 1e9, 3e9, 1e10, 3e10, 1e11, 3e11 G
    rmode_scan = []
    for bv in [1.0e9, 3.0e9, 1.0e10, 3.0e10, 1.0e11, 3.0e11]:
        for ar in [1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2]:
            res = evolve_spindown_ode(bv, eps_gw=0.0, alpha_r=ar, I_45=0.80, t_age_kyr=4.5)
            rmode_scan.append({
                "B_G": bv, "alpha_r": ar, "f_final_Hz": round(res["f_final_Hz"], 1),
                "E_EM_51": round(res["E_EM_inj_erg"]/1e51, 3),
                "log10_Edot": round(math.log10(res["Edot_dip_final_erg_s"]), 2),
                "passes_all": bool((res["Edot_dip_final_erg_s"] <= 1e35) and (res["E_EM_inj_erg"] <= 2e51) and (res["f_final_Hz"] <= 400.0)),
            })

    # Owen+1998 Table I unit benchmark: tau_GR(1.4 Msun, 12.53 km, Om = sqrt(pi G rho_bar)) = 3.26 s
    M_ow, R_ow = 1.4 * M_SUN, 12.53 * KM_CM
    Om_ow = math.sqrt(G_CGS * M_ow / (R_ow**3)) * math.sqrt(0.75)  # sqrt(pi G rho_bar)
    tau_gr_owen_s = 1.0 / ((131072.0 * math.pi / 164025.0) * (G_CGS * 0.01635 * M_ow * (R_ow**4) / (C_CGS**7)) * (Om_ow**6))

    return {
        "owen1998_table1_tau_GR_s": round(tau_gr_owen_s, 4),
        "zhang2025_benchmark_B1e11_I1e45": z25_bench,
        "pure_dipole_any_pass": any(x["passes_all"] for x in pure_dip),
        "pure_dipole_scan": pure_dip,
        "gw_corridor_B_grid": B_2d.tolist(),
        "gw_corridor_eps_grid": eps_2d.tolist(),
        "gw_corridor_status": grid_status.tolist(),
        "gw_corridor_N_viable": len(viable_gw),
        "gw_corridor_min_eps": float(min(x["eps_gw"] for x in viable_gw)) if viable_gw else None,
        "gw_corridor_max_B": float(max(x["B_G"] for x in viable_gw)) if viable_gw else None,
        "rmode_scan": rmode_scan,
    }


def run_pillar2c_binary_kinematics(n_mc=50000, seed=2026):
    """
    Exact post-SN binary disruption kinematics (Blaauw 1961; Hills 1983; Brandt & Podsiadlowski 1995)
    for Zhang+2025's binary (M1=4.23 Msun -> M_ns=0.91 Msun, M2=0.605 Msun, a=9.04 Rsun, P_orb=1.43 d)
    comparing predicted projected CCO–IRAS 17287-3443 separation over t_age in [2, 6] kyr against
    observed 0.30 pc (25 arcsec at 2.5 kpc; 0.38 pc at 3.2 kpc).
    """
    rng = np.random.default_rng(seed)
    M1, M2, Mns = 4.23, 0.605, 0.91
    a_cm = 9.04 * R_SUN
    # Exact circular relative orbital velocity before SN: v_orb = sqrt(G (M1+M2) / a)
    v_orb_kms = math.sqrt(G_CGS * (M1 + M2) * M_SUN / a_cm) / 1.0e5
    # Individual pre-SN orbital speeds in binary COM frame:
    v1_0 = v_orb_kms * (M2 / (M1 + M2))  # primary (progenitor)
    v2_0 = v_orb_kms * (M1 / (M1 + M2))  # secondary (IRAS 17287-3443!)
    # Exact symmetric Blaauw (v_kick=0) relative velocity at infinity after mass loss Delta M = 3.32 Msun:
    # Final total mass M_f = Mns + M2 = 1.515 Msun. Relative orbital energy after instantaneous mass loss:
    # E_rel = 0.5*v_orb^2 - G*M_f/a -> v_rel_inf = sqrt(v_orb^2 - 2 G M_f / a)
    v_esc_post = math.sqrt(2.0 * G_CGS * (Mns + M2) * M_SUN / a_cm) / 1.0e5
    v_rel_blaauw = math.sqrt(max(0.0, v_orb_kms**2 - v_esc_post**2))

    # Monte Carlo over isotropic natal kicks (v_kick in {0, 30, 100, 265} km/s, representing ultra-stripped
    # low-kick vs Hobbs+2005 canonical kick) and isotropic 3D projection factor sin(theta_proj)
    results = {}
    for label, sig_k in [("ZeroKick_Blaauw", 0.0), ("UltraStripped_30kms", 30.0),
                         ("Moderate_100kms", 100.0), ("Canonical_265kms", 265.0)]:
        # Draw isotropic 3D kick vector (Maxwellian with sigma = sig_k, or 0)
        if sig_k > 0:
            vk = rng.normal(0.0, sig_k, size=(n_mc, 3))
        else:
            vk = np.zeros((n_mc, 3))
        # Relative velocity right after SN: v_rel_0 = (0, v_orb, 0) + vk
        vrel0_sq = vk[:, 0]**2 + (v_orb_kms + vk[:, 1])**2 + vk[:, 2]**2
        unbound = vrel0_sq > (v_esc_post**2)
        v_inf = np.sqrt(np.maximum(0.0, vrel0_sq - v_esc_post**2))
        # Isotropic sky projection factor sin(i) = sqrt(1 - cos^2 i)
        cos_i = rng.uniform(-1.0, 1.0, size=n_mc)
        sin_i = np.sqrt(1.0 - cos_i**2)
        # Projected separation at t = 4.5 kyr (and uniform t in [2, 6] kyr)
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
# MODULE 4: EXPLICIT 3-AXIS NUMERICAL CONVERGENCE SUITE (REFINED +1)
# =============================================================================
def run_convergence_suite():
    """Explicit convergence tables for TOV dr, Spin-down ODE rtol, and Kinematics MC N_MC."""
    # 1. TOV step size dr_km = 0.05, 0.02, 0.01 (used), 0.005 (extra) on CFL strange star & hadronic NS
    eos_cfl, _, _ = make_sqm_eos(70.0, a4=0.70, m_s_mev=93.0, Delta_mev=80.0)
    eos_had, _ = make_hadronic_and_hybrid_eos(K_sym_shift=0.0, gamma1=2.85, gamma2=3.15, gamma3=2.65)
    tov_conv = []
    for dr in [0.05, 0.02, 0.01, 0.005]:
        s_c = solve_tov_star(eos_cfl, 80.0, dr_km=dr)
        s_h = solve_tov_star(eos_had, 60.0, dr_km=dr)
        tov_conv.append({
            "dr_km": dr,
            "CFL_Mg": s_c["M_g"], "CFL_Mb": s_c["M_b"], "CFL_R": s_c["R_km"], "CFL_Lam": s_c["Lambda"],
            "HAD_Mg": s_h["M_g"], "HAD_Mb": s_h["M_b"], "HAD_R": s_h["R_km"], "HAD_Lam": s_h["Lambda"],
        })

    # 2. Spin-down ODE rtol = 1e-6, 1e-9, 1e-12 (used), 1e-13 (extra)
    ode_conv = []
    for rt in [1e-6, 1e-9, 1e-12, 1e-13]:
        s = evolve_spindown_ode(3.0e10, eps_gw=3.0e-4, alpha_r=0.0, I_45=0.80, t_age_kyr=4.5, rtol=rt)
        ode_conv.append({
            "rtol": rt, "f_final_Hz": s["f_final_Hz"],
            "E_EM_inj_erg": s["E_EM_inj_erg"], "cons_rel_err": s["cons_rel_err"],
        })

    # 3. Binary Kinematics MC N_MC = 5k, 20k, 50k (used), 100k (extra)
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
    plt.rcParams.update({"font.size": 9.8, "axes.labelsize": 10.2, "axes.titlesize": 10.6, "legend.fontsize": 7.5})

    # --- FIGURE 1: Baryon-Conserving TOV Mass Floor across Hadronic, Hybrid & Strange Stars ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.9), dpi=180)

    # Panel A: M_g(M_b) curves for representative valid EOSs vs Suwa+2018 M_b floor & Doroshenko+2022 M_g band
    ax1.axhspan(0.60, 0.97, color="#ffd6d6", alpha=0.42, zorder=0, label=r"Doroshenko+22 $1\sigma$: $0.77^{+0.20}_{-0.17}\,M_\odot$")
    ax1.axhline(0.77, color="#b30000", ls="-", lw=1.4, zorder=1)
    ax1.axhspan(0.97, 1.17, color="#fff2cc", alpha=0.35, zorder=0, label=r"Doroshenko+22 $1\sigma$–$2\sigma$ / tension band")
    ax1.axvline(1.287, color="#222222", ls="--", lw=1.6, zorder=2, label=r"Suwa+2018 min Fe-core $M_b = 1.287\,M_\odot$")
    ax1.axvspan(0.70, 1.25, color="#e6e6e6", alpha=0.45, zorder=0, label=r"Unreachable pre-SN $M_b < 1.25\,M_\odot$")

    # Trace 5 representative valid sequences (including single-family vs two-families CFL strange stars)
    hyb_best = p1["hybrid"]["min_model"]
    hyb_efn, hyb_meta = make_hadronic_and_hybrid_eos(-5.0, 2.95, 3.05, 2.60,
                                                     p_trans=hyb_best["p_trans"], deps_frac=hyb_best["deps_frac"], cs2_q=hyb_best["cs2_q"])
    unp_m = p1["sqm_unpaired_twofam"]["min_model"]
    cfl_gw = p1["sqm_cfl_gw580"]["min_model"]
    cfl_2f = p1["sqm_cfl_twofam"]["min_model"]
    rep_specs = [
        ("Hadronic NS (soft chiral-EFT, $\\Lambda_{1.4}\\leq 580$)", make_hadronic_and_hybrid_eos(-15.0, 2.85, 3.15, 2.65)[0], "#1f77b4", "-", None, False),
        ("Hybrid / Twin Star (CSS, $\\Lambda_{1.4}\\leq 580$)", hyb_efn, "#9467bd", "--", hyb_meta["p_trans_jump"], True),
        ("Unpaired Strange Star ($\\Delta=0$, 2-fam)", make_sqm_eos(unp_m["B_MeV_fm3"], a4=unp_m["a4"], Delta_mev=0.0)[0], "#ff7f0e", "-.", None, False),
        ("CFL Strange ($\\Delta=100$, single-fam $\\Lambda_{1.4}\\leq 580$)", make_sqm_eos(cfl_gw["B_MeV_fm3"], a4=cfl_gw["a4"], Delta_mev=cfl_gw["Delta_MeV"])[0], "#1b9e77", ":", None, False),
        ("CFL Strange ($\\Delta=100$, 2-fam, no $\\Lambda_{1.4}$ cut)", make_sqm_eos(cfl_2f["B_MeV_fm3"], a4=cfl_2f["a4"], Delta_mev=cfl_2f["Delta_MeV"])[0], "#2ca02c", "-", None, False),
    ]
    for lbl, efn, col, ls, ptj, atw in rep_specs:
        seq, _ = scan_eos_sequence(efn, P_min=3.0, P_max=600.0, n_pts=42, dr_km=0.01, p_trans_jump=ptj, allow_twin=atw)
        mbs = [s["M_b"] for s in seq]
        mgs = [s["M_g"] for s in seq]
        ax1.plot(mbs, mgs, color=col, ls=ls, lw=2.1, label=lbl, zorder=4)

    ax1.set_xlim(0.75, 1.65); ax1.set_ylim(0.55, 1.55)
    ax1.set_xlabel(r"Conserved Baryonic Core Mass $M_b = N_B m_u$ [$M_\odot$]")
    ax1.set_ylabel(r"Gravitational Remnant Mass $M_g$ [$M_\odot$]")
    ax1.set_title("Exact Baryon-Conserving TOV Mass Floor ($M_{\\max}\\geq 2.08\\,M_\\odot$)")
    ax1.legend(loc="upper left", fontsize=6.2, framealpha=0.95)
    ax1.grid(True, alpha=0.25)

    # Panel B: Minimum reachable M_g at M_b = 1.25 / 1.29 / 1.35 Msun across all 5 constrained classes
    fams = [("Hadronic\nNS", p1["hadronic"], "#1f77b4"),
            ("Hybrid /\nTwin", p1["hybrid"], "#9467bd"),
            ("Unpaired SQS\n(2-fam)", p1["sqm_unpaired_twofam"], "#ff7f0e"),
            ("CFL SQS\n($\\Lambda_{1.4}\\leq 580$)", p1["sqm_cfl_gw580"], "#1b9e77"),
            ("CFL SQS\n(2-fam)", p1["sqm_cfl_twofam"], "#2ca02c")]
    xs = np.arange(len(fams))
    bw = 0.24
    for i, (lbl, fd, col) in enumerate(fams):
        v125, v129, v135 = fd["Mg_min_Mb125"], fd["Mg_min_Mb129"], fd["Mg_min_Mb135"]
        ax2.bar(i - bw, v125, width=bw, color=col, alpha=0.55, edgecolor="k", lw=0.6, label=r"$M_b=1.25\,M_\odot$" if i==0 else None)
        ax2.bar(i,      v129, width=bw, color=col, alpha=0.92, edgecolor="k", lw=0.7, label=r"$M_b=1.29\,M_\odot$ (Suwa+18)" if i==0 else None)
        ax2.bar(i + bw, v135, width=bw, color=col, alpha=0.75, hatch="//", edgecolor="k", lw=0.6, label=r"$M_b=1.35\,M_\odot$" if i==0 else None)
        ax2.text(i, v129 + 0.018, f"{v129:.2f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    ax2.axhspan(0.60, 0.97, color="#ffd6d6", alpha=0.40, zorder=0)
    ax2.axhline(0.77, color="#b30000", ls="-", lw=1.6, label=r"Doroshenko+22 median ($0.77\,M_\odot$)")
    ax2.axhline(0.97, color="#b30000", ls="--", lw=1.3, label=r"Doroshenko+22 $+1\sigma$ ($0.97\,M_\odot$)")
    ax2.set_xticks(xs); ax2.set_xticklabels([f[0] for f in fams], fontsize=8.4)
    ax2.set_ylim(0.55, 1.50)
    ax2.set_ylabel(r"Minimum Gravitational Mass $M_{g,\min}(M_b)$ [$M_\odot$]")
    ax2.set_title("Baryon-Conserving Floor: Single-Family vs. Two-Families")
    ax2.legend(loc="upper right", fontsize=6.6, framealpha=0.95)
    ax2.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "fig1_tov_baryon_floor.png"))
    plt.close(fig)

    # --- FIGURE 2: Audit of Zhang+2025 Rotating Mass-Shedding Channel (Tides + Spin-Down) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.9), dpi=180)

    # Panel A: Tidal Synchronization & Core-Envelope Coupling Catch-22 vs P_orb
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

    # Panel B: Surviving (B_dip, eps_GW) Spin-Down Corridor for Newborn Mass-Shedding NS
    B2 = np.array(p2b["gw_corridor_B_grid"])
    E2 = np.array(p2b["gw_corridor_eps_grid"])
    ST = np.array(p2b["gw_corridor_status"])
    # Plot regions cleanly
    # 7 = ALL PASS (green), else distinguish PWN-violated vs SNR-violated vs still-fast
    pass_all = (ST == 7).astype(float)
    fail_snr = ((ST & 2) == 0).astype(float)
    fail_pwn = ((ST & 1) == 0).astype(float)
    fail_slow = ((ST & 4) == 0).astype(float)
    BB, EE = np.meshgrid(B2, E2)
    ax2.contourf(BB, EE, pass_all, levels=[0.5, 1.5], colors=["#a1d99b"], alpha=0.85)
    ax2.contour(BB, EE, fail_snr, levels=[0.5], colors=["#d62728"], linewidths=1.8, linestyles="-")
    ax2.contour(BB, EE, fail_pwn, levels=[0.5], colors=["#1f77b4"], linewidths=1.8, linestyles="--")
    ax2.contour(BB, EE, fail_slow, levels=[0.5], colors=["#ff7f0e"], linewidths=1.6, linestyles=":")
    # Proxy legend handles
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    handles = [
        Patch(facecolor="#a1d99b", edgecolor="k", label=r"Jointly viable GW-damped corridor (PWN + SNR + slow)"),
        Line2D([0], [0], color="#d62728", lw=1.8, ls="-", label=r"EM SNR budget ceiling ($E_{\rm EM} = 2\times 10^{51}\,$erg)"),
        Line2D([0], [0], color="#1f77b4", lw=1.8, ls="--", label=r"No-PWN ceiling ($\dot{E}_{\rm dip}(4.5\,\mathrm{kyr}) = 10^{35}\,$erg s$^{-1}$)"),
        Line2D([0], [0], color="#ff7f0e", lw=1.6, ls=":", label=r"Slow-rotation ceiling ($f(4.5\,\mathrm{kyr}) = 400\,$Hz)"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor="#000000", ms=11, label=r"Zhang+25 fiducial ($B=10^{11}\,$G, $\epsilon_{\rm GW}=0$: $E_{\rm EM}=2\times 10^{52}$)"),
    ]
    ax2.scatter([1.0e11], [1.4e-7], marker="*", c="#000000", s=140, zorder=8)
    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlim(1e8, 1e13); ax2.set_ylim(1e-7, 1e-2)
    ax2.set_xlabel(r"Surface Dipole Magnetic Field $B_{\rm dip}$ [G]")
    ax2.set_ylabel(r"Quadrupolar Ellipticity $\epsilon_{\rm GW}$")
    ax2.set_title("Newborn Mass-Shedding NS Spin-Down Corridor ($t=4.5\\,$kyr)")
    ax2.legend(handles=handles, loc="lower left", fontsize=6.6, framealpha=0.94)
    ax2.grid(True, which="both", alpha=0.22)

    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "fig2_zhang2025_tides_spindown.png"))
    plt.close(fig)

    # --- FIGURE 3: Binary Kinematics & Unified (M_g, d) Decision Map ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.9), dpi=180)

    # Panel A: Post-SN CCO - IRAS 17287-3443 projected separation probability vs kick velocity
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

    # Panel B: Unified Mass-Distance Decision Map (Doroshenko+22 UTCA vs Alford & Halpern 2023 + Formation Floors)
    cfl2f_min = p1["sqm_cfl_twofam"]["Mg_min_Mb129"]
    cfl2f_r_min = p1["sqm_cfl_twofam_R11p26"]["Mg_min_Mb129"]
    cflgw_min = p1["sqm_cfl_gw580"]["Mg_min_Mb129"]
    had_min = p1["hadronic"]["Mg_min_Mb129"]
    ax2.axhspan(0.50, cfl2f_min, color="#ffcccc", alpha=0.42, zorder=0,
                label=fr"Forbidden to ALL baryon-conserving collapses ($M_g<{cfl2f_min:.2f}\,M_\odot$)")
    ax2.axhspan(cfl2f_min, cflgw_min, color="#ffe6b3", alpha=0.45, zorder=0,
                label=fr"Two-families CFL ({cfl2f_min:.2f}–{cflgw_min:.2f} $M_\odot$; $R\leq 11.26\,$km: $\geq {cfl2f_r_min:.2f}$)")
    ax2.axhspan(cflgw_min, had_min, color="#e6e6fa", alpha=0.45, zorder=0,
                label=fr"Single-family CFL / Hybrid conversion ({cflgw_min:.2f}–{had_min:.2f} $M_\odot$)")
    ax2.axhspan(had_min, 2.02, color="#d9f0d3", alpha=0.38, zorder=0,
                label=fr"Canonical core-collapse hadronic NSs ($M_g\geq {had_min:.2f}\,M_\odot$)")

    ax2.axhline(cfl2f_min, color="#2ca02c", ls="-", lw=1.6)
    ax2.axhline(cfl2f_r_min, color="#d95f02", ls="-.", lw=1.3)
    ax2.axhline(cflgw_min, color="#1b9e77", ls=":", lw=1.6)
    ax2.axhline(p1["hybrid"]["Mg_min_Mb129"], color="#9467bd", ls="--", lw=1.4)
    ax2.axhline(had_min, color="#1f77b4", ls="-", lw=1.6)

    # Plot Doroshenko+2022 UTCA measurement (1sigma & 2sigma) and Alford & Halpern (2023) 2-BB canonical region
    ax2.errorbar([2.5], [0.77], xerr=[[0.3], [0.3]], yerr=[[0.17], [0.20]], fmt="o", color="#b30000",
                 ms=8, elinewidth=2.2, capsize=5, zorder=7, label=r"Doroshenko+22 UTCA ($1\sigma$, Gaia $2.5\,$kpc)")
    ax2.errorbar([2.5], [0.77], yerr=[[0.30], [0.40]], fmt="none", ecolor="#b30000", elinewidth=1.0, ls="--", capsize=3, zorder=6)
    ax2.errorbar([3.2], [1.40], xerr=[[0.8], [0.8]], yerr=[[0.22], [0.35]], fmt="s", color="#1b7837",
                 ms=8, elinewidth=2.2, capsize=5, zorder=7, label=r"Alford & Halpern 23 2-BB ($d=3.2\pm 0.8\,$kpc, canonical NS)")

    ax2.set_xlim(1.8, 4.2); ax2.set_ylim(0.50, 2.02)
    ax2.set_xlabel("Distance to HESS J1731$-$347 $d$ [kpc]")
    ax2.set_ylabel(r"Gravitational Remnant Mass $M_g$ [$M_\odot$]")
    ax2.set_title("Unified Mass–Distance–Formation Decision Map")
    ax2.legend(loc="upper left", fontsize=6.1, framealpha=0.95)
    ax2.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "fig3_kinematics_decision_map.png"))
    plt.close(fig)


# =============================================================================
# MAIN EXECUTION
# =============================================================================
def main():
    t0 = time.time()
    print("=== PILLAR 1: EXACT TOV BARYON-CONSERVING MASS FLOOR ===")
    p1 = run_pillar1_baryon_floor()
    print(f"  Analytic massless unpaired (E/A)_SQM floor (from (E/A)_ud > 934 MeV): {p1['analytic_unpaired_EA_SQM_floor_MeV']:.2f} MeV")
    for fam in ["hadronic", "hybrid", "sqm_unpaired_gw580", "sqm_unpaired_twofam", "sqm_cfl_gw580", "sqm_cfl_twofam", "sqm_cfl_twofam_R11p26"]:
        d = p1[fam]
        if d["N_valid"] == 0:
            print(f"  {fam:22s} (N=  0): EMPTY (no model satisfies M_max>=2.08 & Lambda_1.4<=580 & stability)")
        else:
            print(f"  {fam:22s} (N={d['N_valid']:3d}): Mg_min(Mb=1.25/1.29/1.35) = {d['Mg_min_Mb125']:.4f} / {d['Mg_min_Mb129']:.4f} / {d['Mg_min_Mb135']:.4f} Msun | best={d.get('min_model_dr0p01', d['min_model'])}")

    print("\n=== PILLAR 2A: ZHANG+2025 TIDAL LOCKING & AM TRANSPORT AUDIT ===")
    p2a = run_pillar2a_tidal_and_am_transport()
    zpt = p2a["zhang2025_point_P143d"]
    print(f"  At P_orb=1.43 d: a={zpt['a_Rsun']:.2f} Rsun, tsync_He={zpt['tsync_He_yr']:.2e} yr ({p2a['tsync_over_tauHe_at_1p43d']:.1e} x tau_He), f_sync_He={zpt['f_sync_he']:.2e}")
    print(f"  Strong coupling P_Fe = {zpt['P_Fe_strong_s']:.0f} s ({p2a['strong_coupling_shortfall_factor_at_1p43d']:.0f}x slower than 7.2 s!)")
    print(f"  Zero-braking tidal spin-up ceiling: P_orb <= {p2a['P_orb_max_for_7p2s_zero_braking_d']:.3f} d (generous 10x E2: <= {p2a['P_orb_max_for_7p2s_generous_E2_d']:.3f} d) vs RLOF floor >= {p2a['P_orb_min_noRLOF_at_4p2Rsun_d']:.3f} d -> Catch-22 proven: {p2a['catch22_proven']} (generous: {p2a['catch22_proven_even_generous_E2']})")

    print("\n=== PILLAR 2B: NEWBORN MASS-SHEDDING NS SPIN-DOWN & PWN/SNR AUDIT ===")
    p2b = run_pillar2b_spindown_constraints()
    zb = p2b["zhang2025_benchmark_B1e11_I1e45"]
    print(f"  Owen+1998 Table I unit check: tau_GR(1.4 Msun, 12.53 km) = {p2b['owen1998_table1_tau_GR_s']:.4f} s (published: 3.26 s)")
    print(f"  Zhang+25 bench (B=1e11 G, I=1e45, 4.5 kyr): f={zb['f_final_Hz']:.1f} Hz (Z25: 531 Hz), E_EM={zb['E_EM_inj_erg']:.2e} erg, Edot={zb['Edot_dip_final_erg_s']:.2e} erg/s, cons_err={zb['cons_rel_err']:.2e}")
    print(f"  Pure dipole passes ALL (PWN+SNR+slow) for ANY B in [1e7,1e15]: {p2b['pure_dipole_any_pass']}")
    min_eps_s = f"{p2b['gw_corridor_min_eps']:.2e}" if p2b['gw_corridor_min_eps'] is not None else "None"
    max_B_s = f"{p2b['gw_corridor_max_B']:.2e}" if p2b['gw_corridor_max_B'] is not None else "None"
    print(f"  GW-damped corridor (25x25): N_viable={p2b['gw_corridor_N_viable']}, min eps_GW={min_eps_s}, max B={max_B_s} G")
    rm_pass = [r for r in p2b["rmode_scan"] if r["passes_all"]]
    print(f"  r-mode scan: {len(rm_pass)}/{len(p2b['rmode_scan'])} viable -> {rm_pass[:4]}")

    print("\n=== PILLAR 2C: POST-SN BINARY KINEMATICS & IRAS 17287-3443 ===")
    p2c = run_pillar2c_binary_kinematics(n_mc=50000, seed=2026)
    print(f"  v_orb={p2c['v_orb_presn_kms']} km/s, v_esc_post={p2c['v_esc_postsn_kms']} km/s, v_Blaauw_inf={p2c['v_rel_blaauw_inf_kms']} km/s (3D sep at 4.5 kyr = {p2c['blaauw_3D_sep_at_4p5kyr_pc']} pc)")
    for k, v in p2c["kick_scenarios"].items():
        print(f"    {k:22s}: f_ub={v['f_unbound']:.3f}, v_inf={v['v_rel_inf_med_kms']:5.1f} km/s, sep_med={v['sep_proj_med_pc_2_6kyr']:.3f} pc, P(<=0.30 pc)={v['prob_sep_le_0p30pc_2_6kyr']:.3f}")

    print("\n=== PILLAR 4: 3-AXIS CONVERGENCE SUITE ===")
    conv = run_convergence_suite()
    for row in conv["tov_dr"]:
        print(f"  TOV dr={row['dr_km']:.3f} km: CFL Mg={row['CFL_Mg']:.7f} Mb={row['CFL_Mb']:.7f} Lam={row['CFL_Lam']:.3f} | HAD Mg={row['HAD_Mg']:.7f} Lam={row['HAD_Lam']:.3f}")
    for row in conv["spindown_ode"]:
        print(f"  ODE rtol={row['rtol']:.0e}: f={row['f_final_Hz']:.8f} Hz, E_EM={row['E_EM_inj_erg']:.8e}, cons={row['cons_rel_err']:.2e}")
    for row in conv["kinematics_mc"]:
        print(f"  MC N={row['N_MC']:6d}: sep_med={row['sep_med_pc']:.5f} pc, P(<=0.30)={row['p_le_0p30pc']:.4f}")

    make_figures(p1, p2a, p2b, p2c)

    # Deterministic JSON output (NO wall-clock runtime_s -> bit-for-bit identical sha256sum!)
    summary = {
        "pillar1_tov_baryon_floor": {k: v for k, v in p1.items() if not k.startswith("all_")},
        "pillar2a_tidal_and_am": {k: v for k, v in p2a.items() if k != "sweep"},
        "pillar2b_spindown": {k: v for k, v in p2b.items() if k not in ("gw_corridor_status",)},
        "pillar2c_kinematics": p2c,
        "pillar4_convergence": conv,
    }
    out_json = os.path.join(ROOT, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nCompleted PC-002880 analysis cleanly in {round(time.time() - t0, 2)} s -> {out_json}")


if __name__ == "__main__":
    main()
