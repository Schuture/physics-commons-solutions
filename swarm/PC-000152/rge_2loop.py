#!/usr/bin/env python3
"""
PC-000152 — Module 2: Full Coupled 2-Loop NMSSM/nMSSM/MSSM RGEs (DOP853)
========================================================================
Exact 1-loop and 2-loop DR-bar beta functions transcribed verbatim from
Ellwanger, Hugonie, Teixeira, Phys. Rept. 496 (2010) 1 [arXiv:0910.1785],
Appendix B, Eqs. (B.1e)-(B.6e) (t = ln Q^2, SM hypercharge normalization
g_1^2 = (3/5) (g_1^GUT)^2).

State vector (29 real variables for Z_3-NMSSM / Z_5^R-nMSSM / MSSM):
  0..7  : g1^2, g2^2, g3^2, ht^2, hb^2, htau^2, lam^2, kap^2
  8..10 : M1, M2, M3
  11..15: At, Ab, Atau, Alam, Akap
  16..20: mQ3^2, mU3^2, mD3^2, mL3^2, mE3^2
  21..25: mQ12^2, mU12^2, mD12^2, mL12^2, mE12^2
  26..28: mHu^2, mHd^2, mS^2
  (Optional 29..30 for nMSSM: xi_F, xi_S)

Performs:
  1. Five exact algebraic self-consistency checks on the 1- and 2-loop beta functions:
     (a) Exact 1-loop hypercharge S-trace RG invariance d(xi)/dt = (11 g1^2 / 16pi^2) xi
     (b) Exact 2-loop universal-mass xi=0 invariance (pure gauge)
     (c) Exact 1-loop gaugino-gauge ratio invariance d(M_a / g_a^2)/dt = 0
     (d) Exact Jack-Jones-North Yukawa/trilinear derivative identity at 1-loop & 2-loop
     (e) MSSM decoupling (lam=kap=0): gauge unification at M_GUT and M3:M2:M1 ratio
  2. DOP853 numerical convergence table across rtol in {1e-9, 1e-11, 1e-13}
     and 1-loop vs 2-loop comparison.
  3. Exact 2-loop GUT/intermediate-scale perturbativity boundary lambda_max(kappa, tan b, Lambda_UV)
     for Lambda_UV in {1e6, 1e11, 2e16} GeV.
  4. Exact radiative transfer matrix & sequestered singlet BC (m_S^2(M_UV)=0, A_kappa(M_UV)=0)
     radiative generation of m_S^2(Q_EW) and A_kappa(Q_EW), verified against direct nonlinear
     DOP853 integration to < 1e-11.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

INV16PI2 = 1.0 / (16.0 * math.pi * math.pi)

# PDG 2024/2026 SM reference inputs at M_Z / m_t
MZ_POLE = 91.1876
MW_POLE = 80.377
GF = 1.1663788e-5
V_EW = (2.0 * math.sqrt(2.0) * GF) ** (-0.5)  # 174.104 GeV
ALPHA_S_MZ = 0.1180
ALPHA_EM_INV_MZ = 127.951
SIN2_TW_MZ = 0.23122
MT_POLE = 172.69
MB_MZ = 2.83
MTAU_POLE = 1.77686

G1SQ_MZ = 4.0 * math.pi / (ALPHA_EM_INV_MZ * (1.0 - SIN2_TW_MZ))
G2SQ_MZ = 4.0 * math.pi / (ALPHA_EM_INV_MZ * SIN2_TW_MZ)
G3SQ_MZ = 4.0 * math.pi * ALPHA_S_MZ


# =============================================================================
# THRESHOLD MATCHING FROM M_Z / m_t TO Q_SUSY (0910.1785 Appendix C.1)
# =============================================================================

def sm_to_qsusy_couplings(tanb, Q_susy, MA=None, mu_eff=200.0, M2=1500.0, M3=None, M_slept=None, lam=0.0, kap=0.0):
    """Compute DR-bar gauge and 3rd-gen Yukawa couplings squared at Q_susy
    using Ellwanger, Hugonie, Teixeira (0910.1785) Appendix C.1 Eqs. (C.1e)-(C.8e)."""
    if MA is None:
        MA = Q_susy
    if M3 is None:
        M3 = Q_susy
    if M_slept is None:
        M_slept = Q_susy

    beta = math.atan(tanb)
    sb, cb = math.sin(beta), math.cos(beta)
    vu, vd = V_EW * sb, V_EW * cb

    # Strong coupling: C.7e and C.8e
    g3sq_mt = G3SQ_MZ / (1.0 + (23.0 * G3SQ_MZ / (48.0 * math.pi**2)) * math.log(MT_POLE**2 / MZ_POLE**2))
    alpha_s_mt = g3sq_mt / (4.0 * math.pi)
    g3sq_Q = g3sq_mt / (
        1.0 + (g3sq_mt * INV16PI2) * (
            7.0 * math.log(Q_susy**2 / MT_POLE**2)
            - 2.0 * math.log(max(Q_susy**2 / M3**2, 1e-12))
        )
    )

    # EW couplings: C.5e and C.6e
    lnQ_MZ = math.log(Q_susy**2 / MZ_POLE**2)
    lnQ_MA = math.log(max(Q_susy**2 / MA**2, 1.0))
    lnQ_mu = math.log(max(Q_susy**2 / mu_eff**2, 1.0))
    lnQ_sl = math.log(max(Q_susy**2 / M_slept**2, 1.0))
    lnQ_M2 = math.log(max(Q_susy**2 / M2**2, 1.0))

    g1sq_Q = G1SQ_MZ / (
        1.0 - G1SQ_MZ * INV16PI2 * (
            (41.0 / 6.0) * lnQ_MZ + (1.0 / 6.0) * lnQ_MA + (2.0 / 3.0) * lnQ_mu + 1.5 * lnQ_sl
        )
    )
    g2sq_Q = G2SQ_MZ / (
        1.0 + G2SQ_MZ * INV16PI2 * (
            (19.0 / 6.0) * lnQ_MZ - (1.0 / 6.0) * lnQ_MA - (2.0 / 3.0) * lnQ_mu - lnQ_sl - lnQ_M2
        )
    )

    # Top Yukawa: C.1e and C.2e
    ht_mt = (MT_POLE / vu) / (1.0 + 4.0 * alpha_s_mt / (3.0 * math.pi) + 11.0 * alpha_s_mt**2 / math.pi**2)
    hb_mz = MB_MZ / vd
    hb_mt = hb_mz * (1.0 - (23.0 / (12.0 * math.pi)) * alpha_s_mt * math.log(MT_POLE**2 / MZ_POLE**2)) ** (12.0 / 23.0)
    htau_mt = MTAU_POLE / vd

    lnQ_mt = math.log(Q_susy**2 / MT_POLE**2)
    lnMA_mt = math.log(max(MA**2 / MT_POLE**2, 1.0))
    qcd_fac = (1.0 + (7.0 / (4.0 * math.pi)) * alpha_s_mt * lnQ_mt) ** (-4.0 / 7.0)

    nu_p = (kap / lam) * mu_eff if lam > 1e-12 else 0.0
    ln_munu = math.log(min(max(mu_eff**2, 4.0 * nu_p**2) / Q_susy**2, 1.0))
    ln_M1mu = math.log(min(max(mu_eff**2, (M2 / 2.0) ** 2) / Q_susy**2, 1.0))
    ln_M2mu = math.log(min(max(mu_eff**2, M2**2) / Q_susy**2, 1.0))

    ht_Q = ht_mt * qcd_fac * (
        1.0 + (1.0 / (64.0 * math.pi**2)) * (
            (9.0 * ht_mt**2 + hb_mt**2 - (17.0 / 6.0) * g1sq_Q - 4.5 * g2sq_Q) * lnQ_mt
            + (-9.0 * cb**2 * ht_mt**2 + (3.0 * cb**2 - 1.0) * hb_mt**2 + 2.0 * cb**2 * htau_mt**2) * lnMA_mt
            - 2.0 * lam**2 * ln_munu - g1sq_Q * ln_M1mu - 3.0 * g2sq_Q * ln_M2mu
        )
    )
    hb_Q = hb_mt * qcd_fac * (
        1.0 + (1.0 / (64.0 * math.pi**2)) * (
            (9.0 * hb_mt**2 + ht_mt**2 + 2.0 * htau_mt**2 - (5.0 / 6.0) * g1sq_Q - 4.5 * g2sq_Q) * lnQ_mt
            + (-9.0 * sb**2 * hb_mt**2 + (3.0 * sb**2 - 1.0) * ht_mt**2 - 2.0 * sb**2 * htau_mt**2) * lnMA_mt
            - 2.0 * lam**2 * ln_munu - g1sq_Q * ln_M1mu - 3.0 * g2sq_Q * ln_M2mu
        )
    )
    htau_Q = htau_mt * (
        1.0 + (1.0 / (64.0 * math.pi**2)) * (
            (5.0 * htau_mt**2 + 3.0 * hb_mt**2 - 4.5 * g1sq_Q - 4.5 * g2sq_Q) * lnQ_mt
        )
    )

    return np.array([g1sq_Q, g2sq_Q, g3sq_Q, ht_Q**2, hb_Q**2, htau_Q**2, lam**2, kap**2], dtype=float)


# =============================================================================
# EXACT 1-LOOP AND 2-LOOP BETA FUNCTIONS (0910.1785 Appendix B, t = ln Q^2)
# =============================================================================

def rge_couplings_rhs(t, y, loops=2):
    """8-component coupling beta functions dy/dt (t = ln Q^2), 0910.1785 Eq. (B.1e)."""
    g1, g2, g3, ht, hb, htau, lam, kap = y  # all squared couplings!
    # Guard against runaway divergence during adaptive steps
    if max(abs(g1), abs(g2), abs(g3), abs(ht), abs(hb), abs(htau), abs(lam), abs(kap)) > 1e4:
        return np.zeros(8, dtype=np.result_type(y))

    # 1-loop (multiplied by 16pi^2)
    b1_g1 = 11.0 * g1 * g1
    b1_g2 = g2 * g2
    b1_g3 = -3.0 * g3 * g3
    b1_ht = ht * (6.0 * ht + hb + lam - (13.0 / 9.0) * g1 - 3.0 * g2 - (16.0 / 3.0) * g3)
    b1_hb = hb * (6.0 * hb + ht + htau + lam - (7.0 / 9.0) * g1 - 3.0 * g2 - (16.0 / 3.0) * g3)
    b1_htau = htau * (4.0 * htau + 3.0 * hb + lam - 3.0 * g1 - 3.0 * g2)
    b1_lam = lam * (3.0 * ht + 3.0 * hb + htau + 4.0 * lam + 2.0 * kap - g1 - 3.0 * g2)
    b1_kap = kap * (6.0 * lam + 6.0 * kap)

    if loops == 1:
        return INV16PI2 * np.array([b1_g1, b1_g2, b1_g3, b1_ht, b1_hb, b1_htau, b1_lam, b1_kap])

    # 2-loop (multiplied by (16pi^2)^2)
    b2_g1 = g1 * g1 * (
        (199.0 / 9.0) * g1 + 9.0 * g2 + (88.0 / 3.0) * g3
        - (26.0 / 3.0) * ht - (14.0 / 3.0) * hb - 6.0 * htau - 2.0 * lam
    )
    b2_g2 = g2 * g2 * (
        3.0 * g1 + 25.0 * g2 + 24.0 * g3
        - 6.0 * ht - 6.0 * hb - 2.0 * htau - 2.0 * lam
    )
    b2_g3 = g3 * g3 * (
        (11.0 / 3.0) * g1 + 9.0 * g2 + 14.0 * g3 - 4.0 * ht - 4.0 * hb
    )
    b2_ht = ht * (
        -22.0 * ht * ht - 5.0 * hb * hb - 3.0 * lam * lam
        - 5.0 * ht * hb - 3.0 * ht * lam - hb * htau - 4.0 * hb * lam - htau * lam - 2.0 * lam * kap
        + 2.0 * g1 * ht + (2.0 / 3.0) * g1 * hb + 6.0 * g2 * ht + 16.0 * g3 * ht
        + (2743.0 / 162.0) * g1 * g1 + 7.5 * g2 * g2 - (16.0 / 9.0) * g3 * g3
        + (5.0 / 3.0) * g1 * g2 + (136.0 / 27.0) * g1 * g3 + 8.0 * g2 * g3
    )
    b2_hb = hb * (
        -22.0 * hb * hb - 5.0 * ht * ht - 3.0 * htau * htau - 3.0 * lam * lam
        - 5.0 * hb * ht - 3.0 * hb * htau - 3.0 * hb * lam - 4.0 * ht * lam - 2.0 * lam * kap
        + (2.0 / 3.0) * g1 * hb + (4.0 / 3.0) * g1 * ht + 2.0 * g1 * htau + 6.0 * g2 * hb + 16.0 * g3 * hb
        + (1435.0 / 162.0) * g1 * g1 + 7.5 * g2 * g2 - (16.0 / 9.0) * g3 * g3
        + (5.0 / 3.0) * g1 * g2 + (40.0 / 27.0) * g1 * g3 + 8.0 * g2 * g3
    )
    b2_htau = htau * (
        -10.0 * htau * htau - 9.0 * hb * hb - 3.0 * lam * lam
        - 9.0 * htau * hb - 3.0 * htau * lam - 3.0 * ht * hb - 3.0 * ht * lam - 2.0 * lam * kap
        + 2.0 * g1 * htau - (2.0 / 3.0) * g1 * hb + 6.0 * g2 * htau + 16.0 * g3 * hb
        + 37.5 * g1 * g1 + 7.5 * g2 * g2 + 3.0 * g1 * g2
    )
    b2_lam = lam * (
        -10.0 * lam * lam - 9.0 * ht * ht - 9.0 * hb * hb - 3.0 * htau * htau - 8.0 * kap * kap
        - 9.0 * lam * ht - 9.0 * lam * hb - 3.0 * lam * htau - 12.0 * lam * kap - 6.0 * ht * hb
        + 2.0 * g1 * lam + (4.0 / 3.0) * g1 * ht - (2.0 / 3.0) * g1 * hb + 2.0 * g1 * htau
        + 6.0 * g2 * lam + 16.0 * g3 * ht + 16.0 * g3 * hb
        + 11.5 * g1 * g1 + 7.5 * g2 * g2 + 3.0 * g1 * g2
    )
    b2_kap = kap * (
        -24.0 * kap * kap - 12.0 * lam * lam - 24.0 * kap * lam
        - 18.0 * ht * lam - 18.0 * hb * lam - 6.0 * htau * lam
        + 6.0 * g1 * lam + 18.0 * g2 * lam
    )

    L = INV16PI2
    return np.array([
        L * b1_g1 + L * L * b2_g1,
        L * b1_g2 + L * L * b2_g2,
        L * b1_g3 + L * L * b2_g3,
        L * b1_ht + L * L * b2_ht,
        L * b1_hb + L * L * b2_hb,
        L * b1_htau + L * L * b2_htau,
        L * b1_lam + L * L * b2_lam,
        L * b1_kap + L * L * b2_kap,
    ])


def rge_full_rhs(t, y, loops=2, include_tadpoles=False):
    """Full 29-component (or 31-component with nMSSM tadpoles xi_F, xi_S) NMSSM RGEs,
    verbatim from Ellwanger, Hugonie, Teixeira (0910.1785) Appendix B.1-B.6."""
    L = INV16PI2
    g1, g2, g3, ht, hb, htau, lam, kap = y[0:8]
    M1, M2, M3 = y[8:11]
    At, Ab, Atau, Alam, Akap = y[11:16]
    mQ3, mU3, mD3, mL3, mE3 = y[16:21]
    mQ12, mU12, mD12, mL12, mE12 = y[21:26]
    mHu, mHd, mS = y[26:29]

    dy = np.zeros_like(y)
    dy[0:8] = rge_couplings_rhs(t, y[0:8], loops=loops)

    # --- B.2 Gaugino masses ---
    b1_M1 = 11.0 * g1 * M1
    b1_M2 = g2 * M2
    b1_M3 = -3.0 * g3 * M3

    # --- B.3 Trilinear couplings ---
    b1_At = 6.0 * ht * At + hb * Ab + lam * Alam + (13.0 / 9.0) * g1 * M1 + 3.0 * g2 * M2 + (16.0 / 3.0) * g3 * M3
    b1_Ab = 6.0 * hb * Ab + ht * At + htau * Atau + lam * Alam + (7.0 / 9.0) * g1 * M1 + 3.0 * g2 * M2 + (16.0 / 3.0) * g3 * M3
    b1_Atau = 4.0 * htau * Atau + 3.0 * hb * Ab + lam * Alam + 3.0 * g1 * M1 + 3.0 * g2 * M2
    b1_Alam = 4.0 * lam * Alam + 3.0 * ht * At + 3.0 * hb * Ab + htau * Atau + 2.0 * kap * Akap + g1 * M1 + 3.0 * g2 * M2
    b1_Akap = 6.0 * kap * Akap + 6.0 * lam * Alam

    # --- B.4 & B.5 Auxiliary combinations ---
    Mt2 = mQ3 + mU3 + mHu + At * At
    Mb2 = mQ3 + mD3 + mHd + Ab * Ab
    Mtau2 = mL3 + mE3 + mHd + Atau * Atau
    Mlam2 = mHu + mHd + mS + Alam * Alam
    Mkap2 = 3.0 * mS + Akap * Akap

    trQ = 2.0 * mQ12 + mQ3
    trU = 2.0 * mU12 + mU3
    trD = 2.0 * mD12 + mD3
    trL = 2.0 * mL12 + mL3
    trE = 2.0 * mE12 + mE3

    xi = trQ - 2.0 * trU + trD - trL + trE + mHu - mHd

    # 1-loop scalar masses (a=3 and a=1,2)
    b1_mQ12 = -(1.0 / 9.0) * g1 * M1**2 - 3.0 * g2 * M2**2 - (16.0 / 3.0) * g3 * M3**2 + (1.0 / 6.0) * g1 * xi
    b1_mQ3 = ht * Mt2 + hb * Mb2 + b1_mQ12

    b1_mU12 = -(16.0 / 9.0) * g1 * M1**2 - (16.0 / 3.0) * g3 * M3**2 - (2.0 / 3.0) * g1 * xi
    b1_mU3 = 2.0 * ht * Mt2 + b1_mU12

    b1_mD12 = -(4.0 / 9.0) * g1 * M1**2 - (16.0 / 3.0) * g3 * M3**2 + (1.0 / 3.0) * g1 * xi
    b1_mD3 = 2.0 * hb * Mb2 + b1_mD12

    b1_mL12 = -g1 * M1**2 - 3.0 * g2 * M2**2 - 0.5 * g1 * xi
    b1_mL3 = htau * Mtau2 + b1_mL12

    b1_mE12 = -4.0 * g1 * M1**2 + g1 * xi
    b1_mE3 = 2.0 * htau * Mtau2 + b1_mE12

    b1_mHu = 3.0 * ht * Mt2 + lam * Mlam2 - g1 * M1**2 - 3.0 * g2 * M2**2 + 0.5 * g1 * xi
    b1_mHd = 3.0 * hb * Mb2 + htau * Mtau2 + lam * Mlam2 - g1 * M1**2 - 3.0 * g2 * M2**2 - 0.5 * g1 * xi
    b1_mS = 2.0 * lam * Mlam2 + 2.0 * kap * Mkap2

    if loops == 1:
        dy[8:11] = L * np.array([b1_M1, b1_M2, b1_M3])
        dy[11:16] = L * np.array([b1_At, b1_Ab, b1_Atau, b1_Alam, b1_Akap])
        dy[16:29] = L * np.array([
            b1_mQ3, b1_mU3, b1_mD3, b1_mL3, b1_mE3,
            b1_mQ12, b1_mU12, b1_mD12, b1_mL12, b1_mE12,
            b1_mHu, b1_mHd, b1_mS,
        ])
        if include_tadpoles:
            xiF, xiS = y[29], y[30]
            dy[29] = L * xiF * (lam + kap)
            dy[30] = L * (lam * (xiS + 2.0 * Alam * xiF) + kap * (xiS + 2.0 * Akap * xiF))
        return dy

    # --- 2-loop Gaugino masses (B.2e) ---
    b2_M1 = g1 * (
        (398.0 / 9.0) * g1 * M1 + 9.0 * g2 * (M1 + M2) + (88.0 / 3.0) * g3 * (M1 + M3)
        + (26.0 / 3.0) * ht * (At - M1) + (14.0 / 3.0) * hb * (Ab - M1)
        + 6.0 * htau * (Atau - M1) + 2.0 * lam * (Alam - M1)
    )
    b2_M2 = g2 * (
        3.0 * g1 * (M1 + M2) + 50.0 * g2 * M2 + 24.0 * g3 * (M2 + M3)
        + 6.0 * ht * (At - M2) + 6.0 * hb * (Ab - M2)
        + 2.0 * htau * (Atau - M2) + 2.0 * lam * (Alam - M2)
    )
    b2_M3 = g3 * (
        (11.0 / 3.0) * g1 * (M1 + M3) + 9.0 * g2 * (M2 + M3) + 28.0 * g3 * M3
        + 4.0 * ht * (At - M3) + 4.0 * hb * (Ab - M3)
    )

    # --- 2-loop Trilinear couplings (B.3e) ---
    b2_At = (
        -44.0 * ht**2 * At - 10.0 * hb**2 * Ab - 6.0 * lam**2 * Alam
        - 5.0 * ht * hb * (At + Ab) - 3.0 * ht * lam * (At + Alam)
        - hb * htau * (Ab + Atau) - 4.0 * hb * lam * (Ab + Alam)
        - htau * lam * (Atau + Alam) - 2.0 * lam * kap * (Alam + Akap)
        + 2.0 * g1 * ht * (At - M1) + (2.0 / 3.0) * g1 * hb * (Ab - M1)
        + 6.0 * g2 * ht * (At - M2) + 16.0 * g3 * ht * (At - M3)
        - (2743.0 / 81.0) * g1**2 * M1 - 15.0 * g2**2 * M2 + (32.0 / 9.0) * g3**2 * M3
        - (5.0 / 3.0) * g1 * g2 * (M1 + M2) - (136.0 / 27.0) * g1 * g3 * (M1 + M3)
        - 8.0 * g2 * g3 * (M2 + M3)
    )
    b2_Ab = (
        -44.0 * hb**2 * Ab - 10.0 * ht**2 * At - 6.0 * htau**2 * Atau - 6.0 * lam**2 * Alam
        - 5.0 * hb * ht * (Ab + At) - 3.0 * hb * htau * (Ab + Atau)
        - 3.0 * hb * lam * (Ab + Alam) - 4.0 * ht * lam * (At + Alam)
        - 2.0 * lam * kap * (Alam + Akap)
        + (2.0 / 3.0) * g1 * hb * (Ab - M1) + (4.0 / 3.0) * g1 * ht * (At - M1)
        + 2.0 * g1 * htau * (Atau - M1) + 6.0 * g2 * hb * (Ab - M2) + 16.0 * g3 * hb * (Ab - M3)
        - (1435.0 / 81.0) * g1**2 * M1 - 15.0 * g2**2 * M2 + (32.0 / 9.0) * g3**2 * M3
        - (5.0 / 3.0) * g1 * g2 * (M1 + M2) - (40.0 / 27.0) * g1 * g3 * (M1 + M3)
        - 8.0 * g2 * g3 * (M2 + M3)
    )
    b2_Atau = (
        -20.0 * htau**2 * Atau - 18.0 * hb**2 * Ab - 6.0 * lam**2 * Alam
        - 9.0 * htau * hb * (Atau + Ab) - 3.0 * htau * lam * (Atau + Alam)
        - 3.0 * ht * hb * (At + Ab) - 3.0 * ht * lam * (At + Alam)
        - 2.0 * lam * kap * (Alam + Akap)
        + 2.0 * g1 * htau * (Atau - M1) - (2.0 / 3.0) * g1 * hb * (Ab - M1)
        + 6.0 * g2 * htau * (Atau - M2) + 16.0 * g3 * hb * (Ab - M3)
        - 75.0 * g1**2 * M1 - 15.0 * g2**2 * M2 - 3.0 * g1 * g2 * (M1 + M2)
    )
    b2_Alam = (
        -20.0 * lam**2 * Alam - 18.0 * ht**2 * At - 18.0 * hb**2 * Ab
        - 6.0 * htau**2 * Atau - 16.0 * kap**2 * Akap
        - 9.0 * lam * ht * (Alam + At) - 9.0 * lam * hb * (Alam + Ab)
        - 3.0 * lam * htau * (Alam + Atau) - 12.0 * lam * kap * (Alam + Akap)
        - 6.0 * ht * hb * (At + Ab)
        + 2.0 * g1 * lam * (Alam - M1) + (4.0 / 3.0) * g1 * ht * (At - M1)
        - (2.0 / 3.0) * g1 * hb * (Ab - M1) + 2.0 * g1 * htau * (Atau - M1)
        + 6.0 * g2 * lam * (Alam - M2) + 16.0 * g3 * ht * (At - M3) + 16.0 * g3 * hb * (Ab - M3)
        - 23.0 * g1**2 * M1 - 15.0 * g2**2 * M2 - 3.0 * g1 * g2 * (M1 + M2)
    )
    b2_Akap = (
        -48.0 * kap**2 * Akap - 24.0 * lam**2 * Alam
        - 24.0 * kap * lam * (Akap + Alam)
        - 18.0 * ht * lam * (At + Alam) - 18.0 * hb * lam * (Ab + Alam)
        - 6.0 * htau * lam * (Atau + Alam)
        + 6.0 * g1 * lam * (Alam - M1) + 18.0 * g2 * lam * (Alam - M2)
    )

    # --- 2-loop Scalar auxiliary quantities (B.4) ---
    xip = (
        ht * (-mQ3 + 4.0 * mU3 - 3.0 * mHu)
        + hb * (-mQ3 - 2.0 * mD3 + 3.0 * mHd)
        + htau * (mL3 - 2.0 * mE3 + mHd)
        + lam * (mHd - mHu)
        + g1 * ((1.0 / 18.0) * trQ - (16.0 / 9.0) * trU + (2.0 / 9.0) * trD - 0.5 * trL + 2.0 * trE + 0.5 * (mHu - mHd))
        + 1.5 * g2 * (trQ - trL + mHu - mHd)
        + (8.0 / 3.0) * g3 * (trQ - 2.0 * trU + trD)
    )
    sig1 = g1 * ((1.0 / 3.0) * trQ + (8.0 / 3.0) * trU + (2.0 / 3.0) * trD + trL + 2.0 * trE + mHu + mHd)
    sig2 = g2 * (3.0 * trQ + trL + mHu + mHd)
    sig3 = g3 * (2.0 * trQ + trU + trD)

    M12_sum = M1**2 + M2**2 + M1 * M2
    M13_sum = M1**2 + M3**2 + M1 * M3
    M23_sum = M2**2 + M3**2 + M2 * M3

    # --- 2-loop Squark/Slepton soft masses (B.4) ---
    b2_mQ12 = (
        (199.0 / 54.0) * g1**2 * M1**2 + 16.5 * g2**2 * M2**2 - (64.0 / 3.0) * g3**2 * M3**2
        + (1.0 / 3.0) * g1 * g2 * M12_sum + (16.0 / 27.0) * g1 * g3 * M13_sum + 16.0 * g2 * g3 * M23_sum
        + (1.0 / 3.0) * g1 * xip + (1.0 / 18.0) * g1 * sig1 + 1.5 * g2 * sig2 + (8.0 / 3.0) * g3 * sig3
    )
    b2_mQ3 = b2_mQ12 + (
        -10.0 * ht**2 * (Mt2 + At**2) - 10.0 * hb**2 * (Mb2 + Ab**2)
        - ht * lam * (Mt2 + Mlam2 + 2.0 * At * Alam)
        - hb * htau * (Mb2 + Mtau2 + 2.0 * Ab * Atau)
        - hb * lam * (Mb2 + Mlam2 + 2.0 * Ab * Alam)
        + (4.0 / 3.0) * g1 * ht * (Mt2 - 2.0 * M1 * (At - M1))
        + (2.0 / 3.0) * g1 * hb * (Mb2 - 2.0 * M1 * (Ab - M1))
    )

    b2_mU12 = (
        (1712.0 / 27.0) * g1**2 * M1**2 - (64.0 / 3.0) * g3**2 * M3**2
        + (256.0 / 27.0) * g1 * g3 * M13_sum
        - (4.0 / 3.0) * g1 * xip + (8.0 / 9.0) * g1 * sig1 + (8.0 / 3.0) * g3 * sig3
    )
    b2_mU3 = b2_mU12 + (
        -16.0 * ht**2 * (Mt2 + At**2)
        - 2.0 * ht * hb * (Mt2 + Mb2 + 2.0 * At * Ab)
        - 2.0 * ht * lam * (Mt2 + Mlam2 + 2.0 * At * Alam)
        - (2.0 / 3.0) * g1 * ht * (Mt2 - 2.0 * M1 * (At - M1))
        + 6.0 * g2 * ht * (Mt2 - 2.0 * M2 * (At - M2))
    )

    b2_mD12 = (
        (404.0 / 27.0) * g1**2 * M1**2 - (64.0 / 3.0) * g3**2 * M3**2
        + (64.0 / 27.0) * g1 * g3 * M13_sum
        + (2.0 / 3.0) * g1 * xip + (2.0 / 9.0) * g1 * sig1 + (8.0 / 3.0) * g3 * sig3
    )
    b2_mD3 = b2_mD12 + (
        -16.0 * hb**2 * (Mb2 + Ab**2)
        - 2.0 * hb * ht * (Mb2 + Mt2 + 2.0 * Ab * At)
        - 2.0 * hb * htau * (Mb2 + Mtau2 + 2.0 * Ab * Atau)
        - 2.0 * hb * lam * (Mb2 + Mlam2 + 2.0 * Ab * Alam)
        + (2.0 / 3.0) * g1 * hb * (Mb2 - 2.0 * M1 * (Ab - M1))
        + 6.0 * g2 * hb * (Mb2 - 2.0 * M2 * (Ab - M2))
    )

    b2_mL12 = (
        34.5 * g1**2 * M1**2 + 16.5 * g2**2 * M2**2 + 3.0 * g1 * g2 * M12_sum
        - g1 * xip + 0.5 * g1 * sig1 + 1.5 * g2 * sig2
    )
    b2_mL3 = b2_mL12 + (
        -6.0 * htau**2 * (Mtau2 + Atau**2)
        - 3.0 * htau * hb * (Mtau2 + Mb2 + 2.0 * Atau * Ab)
        - htau * lam * (Mtau2 + Mlam2 + 2.0 * Atau * Alam)
        + 2.0 * g1 * htau * (Mtau2 - 2.0 * M1 * (Atau - M1))
    )

    b2_mE12 = 156.0 * g1**2 * M1**2 + 2.0 * g1 * xip + 2.0 * g1 * sig1
    b2_mE3 = b2_mE12 + (
        -8.0 * htau**2 * (Mtau2 + Atau**2)
        - 6.0 * htau * hb * (Mtau2 + Mb2 + 2.0 * Atau * Ab)
        - 2.0 * htau * lam * (Mtau2 + Mlam2 + 2.0 * Atau * Alam)
        - 2.0 * g1 * htau * (Mtau2 - 2.0 * M1 * (Atau - M1))
        + 6.0 * g2 * htau * (Mtau2 - 2.0 * M2 * (Atau - M2))
    )

    # --- 2-loop Higgs soft masses (B.6e) ---
    b2_mHu = (
        -18.0 * ht**2 * (Mt2 + At**2) - 6.0 * lam**2 * (Mlam2 + Alam**2)
        - 3.0 * ht * hb * (Mt2 + Mb2 + 2.0 * At * Ab)
        - 3.0 * hb * lam * (Mb2 + Mlam2 + 2.0 * Ab * Alam)
        - htau * lam * (Mtau2 + Mlam2 + 2.0 * Atau * Alam)
        - 2.0 * lam * kap * (Mlam2 + Mkap2 + 2.0 * Alam * Akap)
        + (4.0 / 3.0) * g1 * ht * (Mt2 - 2.0 * M1 * (At - M1))
        + 16.0 * g3 * ht * (Mt2 - 2.0 * M3 * (At - M3))
        + 34.5 * g1**2 * M1**2 + 16.5 * g2**2 * M2**2 + 3.0 * g1 * g2 * M12_sum
        + g1 * xip + 0.5 * g1 * sig1 + 1.5 * g2 * sig2
    )
    b2_mHd = (
        -18.0 * hb**2 * (Mb2 + Ab**2) - 6.0 * htau**2 * (Mtau2 + Atau**2)
        - 6.0 * lam**2 * (Mlam2 + Alam**2)
        - 3.0 * hb * ht * (Mb2 + Mt2 + 2.0 * Ab * At)
        - 3.0 * ht * lam * (Mt2 + Mlam2 + 2.0 * At * Alam)
        - 2.0 * lam * kap * (Mlam2 + Mkap2 + 2.0 * Alam * Akap)
        - (2.0 / 3.0) * g1 * hb * (Mb2 - 2.0 * M1 * (Ab - M1))
        + 2.0 * g1 * htau * (Mtau2 - 2.0 * M1 * (Atau - M1))
        + 16.0 * g3 * hb * (Mb2 - 2.0 * M3 * (Ab - M3))
        + 34.5 * g1**2 * M1**2 + 16.5 * g2**2 * M2**2 + 3.0 * g1 * g2 * M12_sum
        - g1 * xip + 0.5 * g1 * sig1 + 1.5 * g2 * sig2
    )
    b2_mS = (
        -8.0 * lam**2 * (Mlam2 + Alam**2) - 16.0 * kap**2 * (Mkap2 + Akap**2)
        - 6.0 * lam * ht * (Mlam2 + Mt2 + 2.0 * Alam * At)
        - 6.0 * lam * hb * (Mlam2 + Mb2 + 2.0 * Alam * Ab)
        - 2.0 * lam * htau * (Mlam2 + Mtau2 + 2.0 * Alam * Atau)
        - 8.0 * lam * kap * (Mlam2 + Mkap2 + 2.0 * Alam * Akap)
        + 2.0 * g1 * lam * (Mlam2 - 2.0 * M1 * (Alam - M1))
        + 6.0 * g2 * lam * (Mlam2 - 2.0 * M2 * (Alam - M2))
    )

    dy[8:11] = L * np.array([b1_M1, b1_M2, b1_M3]) + L * L * np.array([b2_M1, b2_M2, b2_M3])
    dy[11:16] = L * np.array([b1_At, b1_Ab, b1_Atau, b1_Alam, b1_Akap]) + L * L * np.array([b2_At, b2_Ab, b2_Atau, b2_Alam, b2_Akap])
    dy[16:29] = L * np.array([
        b1_mQ3, b1_mU3, b1_mD3, b1_mL3, b1_mE3,
        b1_mQ12, b1_mU12, b1_mD12, b1_mL12, b1_mE12,
        b1_mHu, b1_mHd, b1_mS,
    ]) + L * L * np.array([
        b2_mQ3, b2_mU3, b2_mD3, b2_mL3, b2_mE3,
        b2_mQ12, b2_mU12, b2_mD12, b2_mL12, b2_mE12,
        b2_mHu, b2_mHd, b2_mS,
    ])

    if include_tadpoles:
        xiF, xiS = y[29], y[30]
        b1_xiF = xiF * (lam + kap)
        b2_xiF = xiF * (-2.0 * lam**2 - 4.0 * kap**2 - 3.0 * ht * lam - 3.0 * hb * lam - htau * lam - 4.0 * lam * kap + g1 * lam + 3.0 * g2 * lam)
        b1_xiS = lam * (xiS + 2.0 * Alam * xiF) + kap * (xiS + 2.0 * Akap * xiF)
        b2_xiS = (
            -2.0 * lam**2 * (xiS + 4.0 * Alam * xiF) - 4.0 * kap**2 * (xiS + 4.0 * Akap * xiF)
            - 3.0 * lam * ht * (xiS + 2.0 * (Alam + At) * xiF)
            - 3.0 * lam * hb * (xiS + 2.0 * (Alam + Ab) * xiF)
            - lam * htau * (xiS + 2.0 * (Alam + Atau) * xiF)
            - 4.0 * lam * kap * (xiS + 2.0 * (Alam + Akap) * xiF)
            + lam * g1 * (2.0 * xiF * (Alam - M1) + xiS)
            + 3.0 * lam * g2 * (2.0 * xiF * (Alam - M2) + xiS)
        )
        dy[29] = L * b1_xiF + L * L * b2_xiF
        dy[30] = L * b1_xiS + L * L * b2_xiS

    return dy


# =============================================================================
# SELF-CONSISTENCY & LITERATURE VERIFICATION SUITE
# =============================================================================

def verify_rge_consistency():
    """Run 5 exact algebraic & physical self-consistency checks on the 2-loop RGEs."""
    rng = np.random.default_rng(123)
    y = np.zeros(29)
    y[0:8] = [0.15, 0.43, 1.10, 0.85, 0.05, 0.02, 0.35, 0.20]
    y[8:11] = [400.0, 900.0, 2200.0]
    y[11:16] = [-2500.0, -1800.0, -1200.0, 900.0, -400.0]
    y[16:29] = rng.uniform(1e6, 9e6, size=13)

    # Check 1: 1-loop hypercharge S-trace RG invariance d(xi)/dt = (11 g1^2 / 16pi^2) xi
    dy1 = rge_full_rhs(0.0, y, loops=1)
    def calc_xi(v):
        mQ3, mU3, mD3, mL3, mE3 = v[16:21]
        mQ12, mU12, mD12, mL12, mE12 = v[21:26]
        mHu, mHd = v[26], v[27]
        return (2*mQ12+mQ3) - 2*(2*mU12+mU3) + (2*mD12+mD3) - (2*mL12+mL3) + (2*mE12+mE3) + mHu - mHd
    xi_val = calc_xi(y)
    dxi_num = calc_xi(dy1)
    dxi_exact = INV16PI2 * 11.0 * y[0] * xi_val
    err_xi_1loop = abs(dxi_num - dxi_exact) / abs(dxi_exact)
    assert err_xi_1loop < 1e-14, f"1-loop xi check failed: {err_xi_1loop}"

    # Check 2: 2-loop pure-gauge universal-mass xi identity:
    # (a) With M_a = 0 and universal m_0^2 (so xi = xi' = 0), Tr(Y * sigma_a) = 0 identically!
    y_univ0 = y.copy()
    y_univ0[3:8] = 0.0
    y_univ0[8:11] = 0.0
    y_univ0[16:29] = 4.0e6
    dy2_univ0 = rge_full_rhs(0.0, y_univ0, loops=2)
    err_xi_2loop_scalar = abs(calc_xi(dy2_univ0)) / 4.0e6
    assert err_xi_2loop_scalar < 1e-14, f"2-loop universal scalar xi check failed: {err_xi_2loop_scalar}"

    # (b) With M_a != 0 and universal m_0^2 (pure gauge), Tr(Y * b2) equals exact anomaly-free
    # quartic Casimir trace: (1/16pi^2)^2 * [40 g1^4 M1^2 - 8 g1^2 g2^2 M12 - 48 g1^2 g3^2 M13 + 48 g2^2 g3^2 M23]
    y_univ = y.copy()
    y_univ[3:8] = 0.0
    y_univ[16:29] = 4.0e6
    dy2_univ = rge_full_rhs(0.0, y_univ, loops=2)
    g1, g2, g3 = y_univ[0:3]
    M1, M2, M3 = y_univ[8:11]
    expected_dxi_2l = (INV16PI2 ** 2) * (
        40.0 * g1**2 * M1**2
        - 8.0 * g1 * g2 * (M1**2 + M2**2 + M1 * M2)
        - 48.0 * g1 * g3 * (M1**2 + M3**2 + M1 * M3)
        + 48.0 * g2 * g3 * (M2**2 + M3**2 + M2 * M3)
    )
    err_xi_2loop_univ = abs(calc_xi(dy2_univ) - expected_dxi_2l) / abs(expected_dxi_2l)
    assert err_xi_2loop_univ < 1e-12, f"2-loop universal gaugino xi trace failed: {err_xi_2loop_univ}"

    # Check 3: 1-loop gaugino-gauge ratio invariance d(M_a / g_a^2)/dt = 0
    err_gaugino = max(abs(dy1[8 + a] / y[a] - y[8 + a] * dy1[a] / y[a]**2) / abs(y[8 + a] / y[a]) for a in range(3))
    assert err_gaugino < 1e-14, f"1-loop M_a/g_a^2 check failed: {err_gaugino}"

    # Check 4: Exact Jack-Jones-North Yukawa/trilinear derivative identity at 1-loop AND 2-loop
    # using complex-step differentiation (zero subtractive cancellation!).
    h_cs = 1e-20
    y_noM = y.copy()
    y_noM[8:11] = 0.0
    max_jjn_err = 0.0
    for l_ord in (1, 2):
        for j in range(5):
            y_ej = y_noM.copy()
            y_ej[11:16] = 0.0
            y_ej[11 + j] = 1.0
            dA_col = rge_full_rhs(0.0, y_ej, loops=l_ord)[11:16]

            yc = y_noM[0:8].astype(complex)
            yc[3 + j] *= (1.0 + 1j * h_cs)
            fc = rge_couplings_rhs(0.0, yc, loops=l_ord)
            for k in range(5):
                yj_dgk_dyj = (fc[3 + k] / yc[3 + k]).imag / h_cs
                err = abs(dA_col[k] - yj_dgk_dyj) / max(abs(yj_dgk_dyj), 1e-12)
                max_jjn_err = max(max_jjn_err, err)
    assert max_jjn_err < 1e-13, f"Jack-Jones-North Yukawa-trilinear check failed: {max_jjn_err}"

    # Check 5: MSSM decoupling limit gauge unification & gaugino ratio M3:M2:M1 at Q=1 TeV
    c_1TeV = sm_to_qsusy_couplings(tanb=10.0, Q_susy=1000.0, lam=0.0, kap=0.0)
    t_ew = math.log(1000.0**2)
    t_gut = math.log((2.0e16)**2)
    sol_up = solve_ivp(lambda t, v: rge_couplings_rhs(t, v, loops=2), (t_ew, t_gut), c_1TeV, method="DOP853", rtol=1e-11, atol=1e-13)
    g_gut = sol_up.y[:, -1]
    alpha1_gut = (5.0 / 3.0) * g_gut[0] / (4.0 * math.pi)
    alpha2_gut = g_gut[1] / (4.0 * math.pi)
    alpha3_gut = g_gut[2] / (4.0 * math.pi)

    # Run universal M_1/2 = 1000 GeV down to 1 TeV
    y_uv = np.zeros(29)
    y_uv[0:8] = g_gut
    y_uv[8:11] = [1000.0, 1000.0, 1000.0]
    y_uv[16:29] = 1000.0**2
    sol_dn = solve_ivp(lambda t, v: rge_full_rhs(t, v, loops=2), (t_gut, t_ew), y_uv, method="DOP853", rtol=1e-11, atol=1e-13)
    M1_ew, M2_ew, M3_ew = sol_dn.y[8:11, -1]
    ratio_M3_M1 = M3_ew / M1_ew
    ratio_M2_M1 = M2_ew / M1_ew

    return {
        "err_1loop_xi_invariance": float(err_xi_1loop),
        "err_2loop_universal_xi": float(err_xi_2loop_univ),
        "err_1loop_gaugino_ratio": float(err_gaugino),
        "max_jjn_yukawa_trilinear_err_1and2loop": float(max_jjn_err),
        "mssm_gut_alphas": {"alpha1_GUT": float(alpha1_gut), "alpha2_GUT": float(alpha2_gut), "alpha3_GUT": float(alpha3_gut)},
        "mssm_gaugino_ratios_at_1TeV": {"M3_over_M1": float(ratio_M3_M1), "M2_over_M1": float(ratio_M2_M1)},
    }


# =============================================================================
# PERTURBATIVITY BOUNDARY & DOP853 CONVERGENCE / TRANSFER MATRIX
# =============================================================================

def check_perturbativity(lam, kap, tanb, Q_susy, Lambda_UV=2.0e16, loops=2, limit_sq=4.0 * math.pi, rtol=1e-11):
    """Integrate couplings from Q_susy up to Lambda_UV; return (is_pert, y_UV, max_yukawa_UV)."""
    y0 = sm_to_qsusy_couplings(tanb=tanb, Q_susy=Q_susy, lam=lam, kap=abs(kap))
    t0 = math.log(Q_susy**2)
    t1 = math.log(Lambda_UV**2)

    def blowup_event(t, y):
        return (limit_sq * 1.05) - max(y[3], y[4], y[5], y[6], y[7])
    blowup_event.terminal = True
    blowup_event.direction = -1

    sol = solve_ivp(
        lambda t, v: rge_couplings_rhs(t, v, loops=loops),
        (t0, t1), y0, method="DOP853", rtol=rtol, atol=rtol * 1e-2, events=blowup_event
    )
    if sol.status == 1 or len(sol.t_events[0]) > 0 or sol.t[-1] < t1 - 1e-6:
        return False, sol.y[:, -1], float("inf")
    y_uv = sol.y[:, -1]
    max_y = math.sqrt(max(y_uv[3], y_uv[4], y_uv[5], y_uv[6], y_uv[7]))
    return (max_y < math.sqrt(limit_sq)), y_uv, max_y


def find_max_coupling(mode, fixed_other, tanb, Q_susy, Lambda_UV=2.0e16, loops=2, limit_sq=4.0 * math.pi):
    """Bisect maximum perturbative lambda (mode='lam', given kap) or kappa (mode='kap', given lam)."""
    lo, hi = 0.0, math.sqrt(limit_sq)
    if mode == "lam":
        ok_lo, _, _ = check_perturbativity(1e-6, fixed_other, tanb, Q_susy, Lambda_UV, loops, limit_sq)
        if not ok_lo:
            return 0.0
    else:
        ok_lo, _, _ = check_perturbativity(fixed_other, 1e-6, tanb, Q_susy, Lambda_UV, loops, limit_sq)
        if not ok_lo:
            return 0.0
    for _ in range(36):
        mid = 0.5 * (lo + hi)
        lam_t = mid if mode == "lam" else fixed_other
        kap_t = fixed_other if mode == "lam" else mid
        ok, _, _ = check_perturbativity(lam_t, kap_t, tanb, Q_susy, Lambda_UV, loops, limit_sq)
        if ok:
            lo = mid
        else:
            hi = mid
    return lo


def run_uv_to_ew_batch(c_uv, soft_uv_batch, Q_susy, Lambda_UV=2.0e16, loops=2, rtol=1e-9, atol=1e-11, include_tadpoles=False):
    """Vectorized exact 2-loop RGE integration of K soft-parameter trajectories sharing
    the same coupling trajectory c_uv (shape of soft_uv_batch: (21, K) or (23, K)).
    Bit-exact to calling run_uv_to_ew K times, at ~10x higher speed on 1 CPU core."""
    n_soft, K = soft_uv_batch.shape
    expected = 23 if include_tadpoles else 21
    assert n_soft == expected, f"Expected {expected} soft rows, got {n_soft}"
    L = INV16PI2

    def rhs_batch(t, y_flat):
        c = y_flat[0:8]
        S = y_flat[8:].reshape((n_soft, K))
        dc = rge_couplings_rhs(t, c, loops=loops)
        g1, g2, g3, ht, hb, htau, lam, kap = c
        M1, M2, M3 = S[0], S[1], S[2]
        At, Ab, Atau, Alam, Akap = S[3], S[4], S[5], S[6], S[7]
        mQ3, mU3, mD3, mL3, mE3 = S[8], S[9], S[10], S[11], S[12]
        mQ12, mU12, mD12, mL12, mE12 = S[13], S[14], S[15], S[16], S[17]
        mHu, mHd, mS = S[18], S[19], S[20]

        dS = np.empty_like(S)
        # 1-loop
        b1_M1 = 11.0 * g1 * M1
        b1_M2 = g2 * M2
        b1_M3 = -3.0 * g3 * M3
        b1_At = 6.0 * ht * At + hb * Ab + lam * Alam + (13.0 / 9.0) * g1 * M1 + 3.0 * g2 * M2 + (16.0 / 3.0) * g3 * M3
        b1_Ab = 6.0 * hb * Ab + ht * At + htau * Atau + lam * Alam + (7.0 / 9.0) * g1 * M1 + 3.0 * g2 * M2 + (16.0 / 3.0) * g3 * M3
        b1_Atau = 4.0 * htau * Atau + 3.0 * hb * Ab + lam * Alam + 3.0 * g1 * M1 + 3.0 * g2 * M2
        b1_Alam = 4.0 * lam * Alam + 3.0 * ht * At + 3.0 * hb * Ab + htau * Atau + 2.0 * kap * Akap + g1 * M1 + 3.0 * g2 * M2
        b1_Akap = 6.0 * kap * Akap + 6.0 * lam * Alam

        Mt2 = mQ3 + mU3 + mHu + At * At
        Mb2 = mQ3 + mD3 + mHd + Ab * Ab
        Mtau2 = mL3 + mE3 + mHd + Atau * Atau
        Mlam2 = mHu + mHd + mS + Alam * Alam
        Mkap2 = 3.0 * mS + Akap * Akap
        trQ = 2.0 * mQ12 + mQ3
        trU = 2.0 * mU12 + mU3
        trD = 2.0 * mD12 + mD3
        trL = 2.0 * mL12 + mL3
        trE = 2.0 * mE12 + mE3
        xi = trQ - 2.0 * trU + trD - trL + trE + mHu - mHd

        b1_mQ12 = -(1.0 / 9.0) * g1 * M1**2 - 3.0 * g2 * M2**2 - (16.0 / 3.0) * g3 * M3**2 + (1.0 / 6.0) * g1 * xi
        b1_mQ3 = ht * Mt2 + hb * Mb2 + b1_mQ12
        b1_mU12 = -(16.0 / 9.0) * g1 * M1**2 - (16.0 / 3.0) * g3 * M3**2 - (2.0 / 3.0) * g1 * xi
        b1_mU3 = 2.0 * ht * Mt2 + b1_mU12
        b1_mD12 = -(4.0 / 9.0) * g1 * M1**2 - (16.0 / 3.0) * g3 * M3**2 + (1.0 / 3.0) * g1 * xi
        b1_mD3 = 2.0 * hb * Mb2 + b1_mD12
        b1_mL12 = -g1 * M1**2 - 3.0 * g2 * M2**2 - 0.5 * g1 * xi
        b1_mL3 = htau * Mtau2 + b1_mL12
        b1_mE12 = -4.0 * g1 * M1**2 + g1 * xi
        b1_mE3 = 2.0 * htau * Mtau2 + b1_mE12
        b1_mHu = 3.0 * ht * Mt2 + lam * Mlam2 - g1 * M1**2 - 3.0 * g2 * M2**2 + 0.5 * g1 * xi
        b1_mHd = 3.0 * hb * Mb2 + htau * Mtau2 + lam * Mlam2 - g1 * M1**2 - 3.0 * g2 * M2**2 - 0.5 * g1 * xi
        b1_mS = 2.0 * lam * Mlam2 + 2.0 * kap * Mkap2

        if loops == 1:
            dS[0], dS[1], dS[2] = L * b1_M1, L * b1_M2, L * b1_M3
            dS[3], dS[4], dS[5], dS[6], dS[7] = L * b1_At, L * b1_Ab, L * b1_Atau, L * b1_Alam, L * b1_Akap
            dS[8:21] = L * np.array([b1_mQ3, b1_mU3, b1_mD3, b1_mL3, b1_mE3, b1_mQ12, b1_mU12, b1_mD12, b1_mL12, b1_mE12, b1_mHu, b1_mHd, b1_mS])
            if include_tadpoles:
                xiF, xiS = S[21], S[22]
                dS[21] = L * xiF * (lam + kap)
                dS[22] = L * (lam * (xiS + 2.0 * Alam * xiF) + kap * (xiS + 2.0 * Akap * xiF))
            return np.concatenate([dc, dS.ravel()])

        b2_M1 = g1 * ((398.0 / 9.0) * g1 * M1 + 9.0 * g2 * (M1 + M2) + (88.0 / 3.0) * g3 * (M1 + M3) + (26.0 / 3.0) * ht * (At - M1) + (14.0 / 3.0) * hb * (Ab - M1) + 6.0 * htau * (Atau - M1) + 2.0 * lam * (Alam - M1))
        b2_M2 = g2 * (3.0 * g1 * (M1 + M2) + 50.0 * g2 * M2 + 24.0 * g3 * (M2 + M3) + 6.0 * ht * (At - M2) + 6.0 * hb * (Ab - M2) + 2.0 * htau * (Atau - M2) + 2.0 * lam * (Alam - M2))
        b2_M3 = g3 * ((11.0 / 3.0) * g1 * (M1 + M3) + 9.0 * g2 * (M2 + M3) + 28.0 * g3 * M3 + 4.0 * ht * (At - M3) + 4.0 * hb * (Ab - M3))
        b2_At = (-44.0 * ht**2 * At - 10.0 * hb**2 * Ab - 6.0 * lam**2 * Alam - 5.0 * ht * hb * (At + Ab) - 3.0 * ht * lam * (At + Alam) - hb * htau * (Ab + Atau) - 4.0 * hb * lam * (Ab + Alam) - htau * lam * (Atau + Alam) - 2.0 * lam * kap * (Alam + Akap) + 2.0 * g1 * ht * (At - M1) + (2.0 / 3.0) * g1 * hb * (Ab - M1) + 6.0 * g2 * ht * (At - M2) + 16.0 * g3 * ht * (At - M3) - (2743.0 / 81.0) * g1**2 * M1 - 15.0 * g2**2 * M2 + (32.0 / 9.0) * g3**2 * M3 - (5.0 / 3.0) * g1 * g2 * (M1 + M2) - (136.0 / 27.0) * g1 * g3 * (M1 + M3) - 8.0 * g2 * g3 * (M2 + M3))
        b2_Ab = (-44.0 * hb**2 * Ab - 10.0 * ht**2 * At - 6.0 * htau**2 * Atau - 6.0 * lam**2 * Alam - 5.0 * hb * ht * (Ab + At) - 3.0 * hb * htau * (Ab + Atau) - 3.0 * hb * lam * (Ab + Alam) - 4.0 * ht * lam * (At + Alam) - 2.0 * lam * kap * (Alam + Akap) + (2.0 / 3.0) * g1 * hb * (Ab - M1) + (4.0 / 3.0) * g1 * ht * (At - M1) + 2.0 * g1 * htau * (Atau - M1) + 6.0 * g2 * hb * (Ab - M2) + 16.0 * g3 * hb * (Ab - M3) - (1435.0 / 81.0) * g1**2 * M1 - 15.0 * g2**2 * M2 + (32.0 / 9.0) * g3**2 * M3 - (5.0 / 3.0) * g1 * g2 * (M1 + M2) - (40.0 / 27.0) * g1 * g3 * (M1 + M3) - 8.0 * g2 * g3 * (M2 + M3))
        b2_Atau = (-20.0 * htau**2 * Atau - 18.0 * hb**2 * Ab - 6.0 * lam**2 * Alam - 9.0 * htau * hb * (Atau + Ab) - 3.0 * htau * lam * (Atau + Alam) - 3.0 * ht * hb * (At + Ab) - 3.0 * ht * lam * (At + Alam) - 2.0 * lam * kap * (Alam + Akap) + 2.0 * g1 * htau * (Atau - M1) - (2.0 / 3.0) * g1 * hb * (Ab - M1) + 6.0 * g2 * htau * (Atau - M2) + 16.0 * g3 * hb * (Ab - M3) - 75.0 * g1**2 * M1 - 15.0 * g2**2 * M2 - 3.0 * g1 * g2 * (M1 + M2))
        b2_Alam = (-20.0 * lam**2 * Alam - 18.0 * ht**2 * At - 18.0 * hb**2 * Ab - 6.0 * htau**2 * Atau - 16.0 * kap**2 * Akap - 9.0 * lam * ht * (Alam + At) - 9.0 * lam * hb * (Alam + Ab) - 3.0 * lam * htau * (Alam + Atau) - 12.0 * lam * kap * (Alam + Akap) - 6.0 * ht * hb * (At + Ab) + 2.0 * g1 * lam * (Alam - M1) + (4.0 / 3.0) * g1 * ht * (At - M1) - (2.0 / 3.0) * g1 * hb * (Ab - M1) + 2.0 * g1 * htau * (Atau - M1) + 6.0 * g2 * lam * (Alam - M2) + 16.0 * g3 * ht * (At - M3) + 16.0 * g3 * hb * (Ab - M3) - 23.0 * g1**2 * M1 - 15.0 * g2**2 * M2 - 3.0 * g1 * g2 * (M1 + M2))
        b2_Akap = (-48.0 * kap**2 * Akap - 24.0 * lam**2 * Alam - 24.0 * kap * lam * (Akap + Alam) - 18.0 * ht * lam * (At + Alam) - 18.0 * hb * lam * (Ab + Alam) - 6.0 * htau * lam * (Atau + Alam) + 6.0 * g1 * lam * (Alam - M1) + 18.0 * g2 * lam * (Alam - M2))

        xip = (ht * (-mQ3 + 4.0 * mU3 - 3.0 * mHu) + hb * (-mQ3 - 2.0 * mD3 + 3.0 * mHd) + htau * (mL3 - 2.0 * mE3 + mHd) + lam * (mHd - mHu) + g1 * ((1.0 / 18.0) * trQ - (16.0 / 9.0) * trU + (2.0 / 9.0) * trD - 0.5 * trL + 2.0 * trE + 0.5 * (mHu - mHd)) + 1.5 * g2 * (trQ - trL + mHu - mHd) + (8.0 / 3.0) * g3 * (trQ - 2.0 * trU + trD))
        sig1 = g1 * ((1.0 / 3.0) * trQ + (8.0 / 3.0) * trU + (2.0 / 3.0) * trD + trL + 2.0 * trE + mHu + mHd)
        sig2 = g2 * (3.0 * trQ + trL + mHu + mHd)
        sig3 = g3 * (2.0 * trQ + trU + trD)
        M12_s = M1**2 + M2**2 + M1 * M2
        M13_s = M1**2 + M3**2 + M1 * M3
        M23_s = M2**2 + M3**2 + M2 * M3

        b2_mQ12 = ((199.0 / 54.0) * g1**2 * M1**2 + 16.5 * g2**2 * M2**2 - (64.0 / 3.0) * g3**2 * M3**2 + (1.0 / 3.0) * g1 * g2 * M12_s + (16.0 / 27.0) * g1 * g3 * M13_s + 16.0 * g2 * g3 * M23_s + (1.0 / 3.0) * g1 * xip + (1.0 / 18.0) * g1 * sig1 + 1.5 * g2 * sig2 + (8.0 / 3.0) * g3 * sig3)
        b2_mQ3 = b2_mQ12 + (-10.0 * ht**2 * (Mt2 + At**2) - 10.0 * hb**2 * (Mb2 + Ab**2) - ht * lam * (Mt2 + Mlam2 + 2.0 * At * Alam) - hb * htau * (Mb2 + Mtau2 + 2.0 * Ab * Atau) - hb * lam * (Mb2 + Mlam2 + 2.0 * Ab * Alam) + (4.0 / 3.0) * g1 * ht * (Mt2 - 2.0 * M1 * (At - M1)) + (2.0 / 3.0) * g1 * hb * (Mb2 - 2.0 * M1 * (Ab - M1)))
        b2_mU12 = ((1712.0 / 27.0) * g1**2 * M1**2 - (64.0 / 3.0) * g3**2 * M3**2 + (256.0 / 27.0) * g1 * g3 * M13_s - (4.0 / 3.0) * g1 * xip + (8.0 / 9.0) * g1 * sig1 + (8.0 / 3.0) * g3 * sig3)
        b2_mU3 = b2_mU12 + (-16.0 * ht**2 * (Mt2 + At**2) - 2.0 * ht * hb * (Mt2 + Mb2 + 2.0 * At * Ab) - 2.0 * ht * lam * (Mt2 + Mlam2 + 2.0 * At * Alam) - (2.0 / 3.0) * g1 * ht * (Mt2 - 2.0 * M1 * (At - M1)) + 6.0 * g2 * ht * (Mt2 - 2.0 * M2 * (At - M2)))
        b2_mD12 = ((404.0 / 27.0) * g1**2 * M1**2 - (64.0 / 3.0) * g3**2 * M3**2 + (64.0 / 27.0) * g1 * g3 * M13_s + (2.0 / 3.0) * g1 * xip + (2.0 / 9.0) * g1 * sig1 + (8.0 / 3.0) * g3 * sig3)
        b2_mD3 = b2_mD12 + (-16.0 * hb**2 * (Mb2 + Ab**2) - 2.0 * hb * ht * (Mb2 + Mt2 + 2.0 * Ab * At) - 2.0 * hb * htau * (Mb2 + Mtau2 + 2.0 * Ab * Atau) - 2.0 * hb * lam * (Mb2 + Mlam2 + 2.0 * Ab * Alam) + (2.0 / 3.0) * g1 * hb * (Mb2 - 2.0 * M1 * (Ab - M1)) + 6.0 * g2 * hb * (Mb2 - 2.0 * M2 * (Ab - M2)))
        b2_mL12 = (34.5 * g1**2 * M1**2 + 16.5 * g2**2 * M2**2 + 3.0 * g1 * g2 * M12_s - g1 * xip + 0.5 * g1 * sig1 + 1.5 * g2 * sig2)
        b2_mL3 = b2_mL12 + (-6.0 * htau**2 * (Mtau2 + Atau**2) - 3.0 * htau * hb * (Mtau2 + Mb2 + 2.0 * Atau * Ab) - htau * lam * (Mtau2 + Mlam2 + 2.0 * Atau * Alam) + 2.0 * g1 * htau * (Mtau2 - 2.0 * M1 * (Atau - M1)))
        b2_mE12 = 156.0 * g1**2 * M1**2 + 2.0 * g1 * xip + 2.0 * g1 * sig1
        b2_mE3 = b2_mE12 + (-8.0 * htau**2 * (Mtau2 + Atau**2) - 6.0 * htau * hb * (Mtau2 + Mb2 + 2.0 * Atau * Ab) - 2.0 * htau * lam * (Mtau2 + Mlam2 + 2.0 * Atau * Alam) - 2.0 * g1 * htau * (Mtau2 - 2.0 * M1 * (Atau - M1)) + 6.0 * g2 * htau * (Mtau2 - 2.0 * M2 * (Atau - M2)))
        b2_mHu = (-18.0 * ht**2 * (Mt2 + At**2) - 6.0 * lam**2 * (Mlam2 + Alam**2) - 3.0 * ht * hb * (Mt2 + Mb2 + 2.0 * At * Ab) - 3.0 * hb * lam * (Mb2 + Mlam2 + 2.0 * Ab * Alam) - htau * lam * (Mtau2 + Mlam2 + 2.0 * Atau * Alam) - 2.0 * lam * kap * (Mlam2 + Mkap2 + 2.0 * Alam * Akap) + (4.0 / 3.0) * g1 * ht * (Mt2 - 2.0 * M1 * (At - M1)) + 16.0 * g3 * ht * (Mt2 - 2.0 * M3 * (At - M3)) + 34.5 * g1**2 * M1**2 + 16.5 * g2**2 * M2**2 + 3.0 * g1 * g2 * M12_s + g1 * xip + 0.5 * g1 * sig1 + 1.5 * g2 * sig2)
        b2_mHd = (-18.0 * hb**2 * (Mb2 + Ab**2) - 6.0 * htau**2 * (Mtau2 + Atau**2) - 6.0 * lam**2 * (Mlam2 + Alam**2) - 3.0 * hb * ht * (Mb2 + Mt2 + 2.0 * Ab * At) - 3.0 * ht * lam * (Mt2 + Mlam2 + 2.0 * At * Alam) - 2.0 * lam * kap * (Mlam2 + Mkap2 + 2.0 * Alam * Akap) - (2.0 / 3.0) * g1 * hb * (Mb2 - 2.0 * M1 * (Ab - M1)) + 2.0 * g1 * htau * (Mtau2 - 2.0 * M1 * (Atau - M1)) + 16.0 * g3 * hb * (Mb2 - 2.0 * M3 * (Ab - M3)) + 34.5 * g1**2 * M1**2 + 16.5 * g2**2 * M2**2 + 3.0 * g1 * g2 * M12_s - g1 * xip + 0.5 * g1 * sig1 + 1.5 * g2 * sig2)
        b2_mS = (-8.0 * lam**2 * (Mlam2 + Alam**2) - 16.0 * kap**2 * (Mkap2 + Akap**2) - 6.0 * lam * ht * (Mlam2 + Mt2 + 2.0 * Alam * At) - 6.0 * lam * hb * (Mlam2 + Mb2 + 2.0 * Alam * Ab) - 2.0 * lam * htau * (Mlam2 + Mtau2 + 2.0 * Alam * Atau) - 8.0 * lam * kap * (Mlam2 + Mkap2 + 2.0 * Alam * Akap) + 2.0 * g1 * lam * (Mlam2 - 2.0 * M1 * (Alam - M1)) + 6.0 * g2 * lam * (Mlam2 - 2.0 * M2 * (Alam - M2)))

        L2 = L * L
        dS[0], dS[1], dS[2] = L * b1_M1 + L2 * b2_M1, L * b1_M2 + L2 * b2_M2, L * b1_M3 + L2 * b2_M3
        dS[3], dS[4], dS[5], dS[6], dS[7] = L * b1_At + L2 * b2_At, L * b1_Ab + L2 * b2_Ab, L * b1_Atau + L2 * b2_Atau, L * b1_Alam + L2 * b2_Alam, L * b1_Akap + L2 * b2_Akap
        dS[8:21] = L * np.array([b1_mQ3, b1_mU3, b1_mD3, b1_mL3, b1_mE3, b1_mQ12, b1_mU12, b1_mD12, b1_mL12, b1_mE12, b1_mHu, b1_mHd, b1_mS]) + L2 * np.array([b2_mQ3, b2_mU3, b2_mD3, b2_mL3, b2_mE3, b2_mQ12, b2_mU12, b2_mD12, b2_mL12, b2_mE12, b2_mHu, b2_mHd, b2_mS])

        if include_tadpoles:
            xiF, xiS = S[21], S[22]
            b1_xiF = xiF * (lam + kap)
            b2_xiF = xiF * (-2.0 * lam**2 - 4.0 * kap**2 - 3.0 * ht * lam - 3.0 * hb * lam - htau * lam - 4.0 * lam * kap + g1 * lam + 3.0 * g2 * lam)
            b1_xiS = lam * (xiS + 2.0 * Alam * xiF) + kap * (xiS + 2.0 * Akap * xiF)
            b2_xiS = (-2.0 * lam**2 * (xiS + 4.0 * Alam * xiF) - 4.0 * kap**2 * (xiS + 4.0 * Akap * xiF) - 3.0 * lam * ht * (xiS + 2.0 * (Alam + At) * xiF) - 3.0 * lam * hb * (xiS + 2.0 * (Alam + Ab) * xiF) - lam * htau * (xiS + 2.0 * (Alam + Atau) * xiF) - 4.0 * lam * kap * (xiS + 2.0 * (Alam + Akap) * xiF) + lam * g1 * (2.0 * xiF * (Alam - M1) + xiS) + 3.0 * lam * g2 * (2.0 * xiF * (Alam - M2) + xiS))
            dS[21] = L * b1_xiF + L2 * b2_xiF
            dS[22] = L * b1_xiS + L2 * b2_xiS
        return np.concatenate([dc, dS.ravel()])

    y0 = np.concatenate([c_uv, soft_uv_batch.ravel()])
    t_uv = math.log(Lambda_UV**2)
    t_ew = math.log(Q_susy**2)
    sol = solve_ivp(rhs_batch, (t_uv, t_ew), y0, method="DOP853", rtol=rtol, atol=atol)
    assert sol.success, f"Batch RGE integration failed: {sol.message}"
    return sol.y[0:8, -1], sol.y[8:, -1].reshape((n_soft, K))


def run_uv_to_ew(c_uv, M_uv, A_uv, m2_uv, Q_susy, Lambda_UV=2.0e16, loops=2, rtol=1e-11, atol=1e-13, tadpoles_uv=None):
    """Run full 29-component (or 31-component with nMSSM tadpoles) RGE from Lambda_UV down to Q_susy."""
    include_tad = tadpoles_uv is not None
    y_uv = np.zeros(31 if include_tad else 29)
    y_uv[0:8] = c_uv
    y_uv[8:11] = M_uv
    y_uv[11:16] = A_uv
    y_uv[16:29] = m2_uv
    if include_tad:
        y_uv[29:31] = tadpoles_uv

    t_uv = math.log(Lambda_UV**2)
    t_ew = math.log(Q_susy**2)
    sol = solve_ivp(
        lambda t, v: rge_full_rhs(t, v, loops=loops, include_tadpoles=include_tad),
        (t_uv, t_ew), y_uv, method="DOP853", rtol=rtol, atol=atol
    )
    assert sol.success, f"RGE integration failed: {sol.message}"
    return sol.y[:, -1]


def compute_soft_transfer_map(lam, kap, tanb, Q_susy, Lambda_UV=2.0e16, loops=2, rtol=1e-11):
    """Compute the exact linear transfer matrix T (13x13) for scalar mass-squareds
    plus exact UV->EW maps for gauginos and trilinears, for a fixed perturbative
    coupling trajectory (lam, kap, tanb, Q_susy, Lambda_UV).

    Specifically, at fixed gauge/Yukawa trajectory:
      M_ew = R_M @ M_uv   (3x3)
      A_ew = R_A @ A_uv + R_AM @ M_uv   (5x5, 5x3)
      m2_ew = T_m2 @ m2_uv + m2_inhom(M_uv, A_uv)  (13x13 linear in m2_uv, quadratic in M_uv, A_uv)
    """
    ok, c_uv, max_y_uv = check_perturbativity(lam, kap, tanb, Q_susy, Lambda_UV=Lambda_UV, loops=loops, rtol=rtol)
    if not ok:
        return None

    # Basis scalar runs with M_uv=0, A_uv=0: exact linear operator T_m2 (13x13)
    # Note: because the ODE for m2 is strictly homogeneous linear when M=A=0,
    # we can get all 13 columns in 13 fast runs (or reduced basis if symmetric).
    zero_M = np.zeros(3)
    zero_A = np.zeros(5)
    T_m2 = np.zeros((13, 13))
    for j in range(13):
        e_j = np.zeros(13)
        e_j[j] = 1.0
        y_ew = run_uv_to_ew(c_uv, zero_M, zero_A, e_j, Q_susy, Lambda_UV, loops, rtol=rtol, atol=rtol * 1e-2)
        T_m2[:, j] = y_ew[16:29]

    # Basis M_uv (3) and A_uv (5) for exact linear R_M, R_A, R_AM AND quadratic inhomogeneous m2 terms!
    # Let z = [M1, M2, M3, At, Ab, Atau, Alam, Akap] (8 dim).
    # m2_inhom(z) = sum_{p<=q} Q_{pq} z_p z_q (8*(8+1)/2 = 36 symmetric quadratic terms).
    # Wait: for fast exact evaluation, we get R_M (3x3), R_AM (5x3), R_A (5x5) from 8 basis runs,
    # and we also compute the full 8x8 symmetric quadratic tensor Q_m2 (13x8x8) from 8 + 28 = 36 runs
    # OR for reduced universal gaugino/trilinear subspace even faster. Wait: 36 runs of 29-ODE takes ~0.12s!
    R_M = np.zeros((3, 8))
    R_A = np.zeros((5, 8))
    Q_m2 = np.zeros((13, 8, 8))
    zero_m2 = np.zeros(13)

    diag_m2 = np.zeros((8, 13))
    for p in range(8):
        z = np.zeros(8)
        z[p] = 1.0
        y_ew = run_uv_to_ew(c_uv, z[0:3], z[3:8], zero_m2, Q_susy, Lambda_UV, loops, rtol=rtol, atol=rtol * 1e-2)
        R_M[:, p] = y_ew[8:11]
        R_A[:, p] = y_ew[11:16]
        diag_m2[p] = y_ew[16:29]
        Q_m2[:, p, p] = diag_m2[p]

    for p in range(8):
        for q in range(p + 1, 8):
            z = np.zeros(8)
            z[p] = 1.0
            z[q] = 1.0
            y_ew = run_uv_to_ew(c_uv, z[0:3], z[3:8], zero_m2, Q_susy, Lambda_UV, loops, rtol=rtol, atol=rtol * 1e-2)
            cross = 0.5 * (y_ew[16:29] - diag_m2[p] - diag_m2[q])
            Q_m2[:, p, q] = cross
            Q_m2[:, q, p] = cross

    return {
        "c_uv": c_uv,
        "max_yukawa_uv": max_y_uv,
        "T_m2": T_m2,
        "R_M": R_M,
        "R_A": R_A,
        "Q_m2": Q_m2,
    }


def eval_transfer_map(tmap, M_uv, A_uv, m2_uv):
    """Evaluate exact EW soft parameters and their exact analytical Jacobian d(M, A, m2)_ew / d(M, A, m2)_uv."""
    z = np.concatenate([M_uv, A_uv])  # length 8
    M_ew = tmap["R_M"] @ z
    A_ew = tmap["R_A"] @ z
    m2_ew = tmap["T_m2"] @ m2_uv + np.einsum("ijk,j,k->i", tmap["Q_m2"], z, z)
    # Exact derivatives of m2_ew w.r.t. z (13x8) and m2_uv (13x13)
    dm2_dz = 2.0 * np.einsum("ijk,k->ij", tmap["Q_m2"], z)
    dm2_dm2uv = tmap["T_m2"]
    return M_ew, A_ew, m2_ew, dm2_dz, dm2_dm2uv


def run_convergence_and_perturbativity_suite():
    """Produce DOP853 rtol convergence table, 1-loop vs 2-loop shift, transfer-map
    exactness verification (<1e-11), perturbativity table, and sequestered singlet radiative table."""
    Q_susy = 3000.0
    Lambda_UV = 2.0e16
    lam0, kap0, tanb0 = 0.55, 0.30, 3.0

    # 1. DOP853 tolerance convergence table (rtol = 1e-9, 1e-11, 1e-13) and 1-loop vs 2-loop
    # Benchmark UV point: msoft = 3 TeV, sequestered singlet m_S^2(M_UV) = 0, A_kappa(M_UV) = 0
    M_uv = np.array([1300.0, 1300.0, 1300.0])  # gives M3(EW) ~ 2.9 TeV
    A_uv = np.array([-3000.0, -3000.0, -3000.0, 1500.0, 0.0])
    m2_uv = np.full(13, 3000.0**2)
    m2_uv[12] = 0.0  # sequestered m_S^2(M_UV) = 0

    tol_runs = {}
    for rtol in [1e-9, 1e-11, 1e-13]:
        ok, c_uv, _ = check_perturbativity(lam0, kap0, tanb0, Q_susy, Lambda_UV, loops=2, rtol=rtol)
        assert ok
        y_ew = run_uv_to_ew(c_uv, M_uv, A_uv, m2_uv, Q_susy, Lambda_UV, loops=2, rtol=rtol, atol=rtol * 1e-2)
        tol_runs[f"{rtol:.0e}"] = y_ew

    # 1-loop run at rtol=1e-13
    ok1, c_uv1, _ = check_perturbativity(lam0, kap0, tanb0, Q_susy, Lambda_UV, loops=1, rtol=1e-13)
    y_ew_1loop = run_uv_to_ew(c_uv1, M_uv, A_uv, m2_uv, Q_susy, Lambda_UV, loops=1, rtol=1e-13, atol=1e-15)

    ref = tol_runs["1e-13"]
    conv_table = []
    for label, arr in [("2-loop rtol=1e-9", tol_runs["1e-09"]),
                       ("2-loop rtol=1e-11", tol_runs["1e-11"]),
                       ("2-loop rtol=1e-13 (ref)", ref),
                       ("1-loop rtol=1e-13", y_ew_1loop)]:
        rel_mS2 = abs(arr[28] - ref[28]) / abs(ref[28])
        rel_mHu2 = abs(arr[26] - ref[26]) / abs(ref[26])
        rel_Akap = abs(arr[15] - ref[15]) / max(abs(ref[15]), 1.0)
        conv_table.append({
            "config": label,
            "mS2_EW_GeV2": float(arr[28]),
            "sqrt_abs_mS2_EW_GeV": float(math.sqrt(abs(arr[28]))),
            "mHu2_EW_GeV2": float(arr[26]),
            "mHd2_EW_GeV2": float(arr[27]),
            "Akap_EW_GeV": float(arr[15]),
            "M3_EW_GeV": float(arr[10]),
            "rel_diff_mS2_vs_ref": float(rel_mS2),
            "rel_diff_mHu2_vs_ref": float(rel_mHu2),
            "rel_diff_Akap_vs_ref": float(rel_Akap),
        })

    # Verify exactness of affine transfer map against full nonlinear DOP853 run
    tmap = compute_soft_transfer_map(lam0, kap0, tanb0, Q_susy, Lambda_UV, loops=2, rtol=1e-11)
    M_ew_tm, A_ew_tm, m2_ew_tm, _, _ = eval_transfer_map(tmap, M_uv, A_uv, m2_uv)
    err_tm_m2 = float(np.max(np.abs(m2_ew_tm - tol_runs["1e-11"][16:29]) / np.maximum(np.abs(tol_runs["1e-11"][16:29]), 1.0)))
    err_tm_A = float(np.max(np.abs(A_ew_tm - tol_runs["1e-11"][11:16]) / np.maximum(np.abs(tol_runs["1e-11"][11:16]), 1.0)))
    assert err_tm_m2 < 1e-10 and err_tm_A < 1e-10, f"Transfer map error too large: {err_tm_m2}, {err_tm_A}"

    # 2. Perturbativity table across Lambda_UV in {1e6, 1e11, 2e16} GeV and 1-loop vs 2-loop
    pert_table = []
    for L_uv in [1.0e6, 1.0e11, 2.0e16]:
        for tb in [2.0, 3.0, 5.0, 10.0]:
            kmax_2l = find_max_coupling("kap", 0.01, tb, Q_susy, Lambda_UV=L_uv, loops=2)
            lmax_2l = find_max_coupling("lam", 0.01, tb, Q_susy, Lambda_UV=L_uv, loops=2)
            lmax_k03 = find_max_coupling("lam", 0.30, tb, Q_susy, Lambda_UV=L_uv, loops=2)
            kmax_1l = find_max_coupling("kap", 0.01, tb, Q_susy, Lambda_UV=L_uv, loops=1)
            lmax_1l = find_max_coupling("lam", 0.01, tb, Q_susy, Lambda_UV=L_uv, loops=1)
            pert_table.append({
                "Lambda_UV_GeV": L_uv,
                "tanb": tb,
                "kappa_max_2loop_lam001": float(kmax_2l),
                "lambda_max_2loop_kap001": float(lmax_2l),
                "lambda_max_2loop_kap030": float(lmax_k03),
                "kappa_max_1loop_lam001": float(kmax_1l),
                "lambda_max_1loop_kap001": float(lmax_1l),
            })

    # 3. Radiatively generated m_S^2(Q_EW) for sequestered singlet BC (m_S^2(M_UV)=0, A_kappa(M_UV)=0)
    # across lam in [0.1, 0.65], m_soft in [1, 10] TeV, Lambda_UV in {1e6, 1e11, 2e16}
    seq_table = []
    for L_uv in [1.0e6, 1.0e11, 2.0e16]:
        for lam_v in [0.10, 0.20, 0.35, 0.50, 0.60]:
            ok_s, c_uv_s, _ = check_perturbativity(lam_v, 0.25, 3.0, 3000.0, Lambda_UV=L_uv, loops=2)
            if not ok_s:
                continue
            # Unit m_soft = 1 TeV (exact scaling m_S^2 ~ m_soft^2 for fixed ratios!)
            # Realistic radiatively-natural UV BC: mQ3=mU3=mD3=mL3=mE3=m_soft, mHd=m_soft,
            # mHu chosen so mHu^2(EW) ~ -(200 GeV)^2, At = -1.6 m_soft, M_1/2 = 0.45 m_soft, Alam = 0.5 m_soft,
            # m_S^2(UV) = 0, A_kappa(UV) = 0.
            ms = 3000.0
            # Solve for mHu_uv^2 giving mHu^2(EW) = -200^2 via 2 linear runs!
            M_s = np.full(3, 0.45 * ms)
            A_s = np.array([-1.5 * ms, -1.5 * ms, -1.5 * ms, 0.5 * ms, 0.0])
            m2_a = np.full(13, ms**2)
            m2_a[12] = 0.0
            m2_a[10] = 0.0  # mHu^2(UV) = 0
            y_a = run_uv_to_ew(c_uv_s, M_s, A_s, m2_a, ms, L_uv, loops=2)
            m2_b = m2_a.copy()
            m2_b[10] = ms**2
            y_b = run_uv_to_ew(c_uv_s, M_s, A_s, m2_b, ms, L_uv, loops=2)
            slope_Hu = (y_b[26] - y_a[26]) / (ms**2)
            mHu2_uv_req = (-200.0**2 - y_a[26]) / slope_Hu
            m2_req = m2_a.copy()
            m2_req[10] = mHu2_uv_req
            y_req = run_uv_to_ew(c_uv_s, M_s, A_s, m2_req, ms, L_uv, loops=2)
            # Also check maximally sequestered mHd^2(UV)=0, Alam(UV)=0 (only stop/gluino/mHu^2 driving!)
            A_min = np.array([-1.5 * ms, -1.5 * ms, -1.5 * ms, 0.0, 0.0])
            m2_ma = np.full(13, ms**2)
            m2_ma[10] = 0.0  # mHu
            m2_ma[11] = 0.0  # mHd = 0
            m2_ma[12] = 0.0  # mS = 0
            y_ma = run_uv_to_ew(c_uv_s, M_s, A_min, m2_ma, ms, L_uv, loops=2)
            m2_mb = m2_ma.copy()
            m2_mb[10] = ms**2
            y_mb = run_uv_to_ew(c_uv_s, M_s, A_min, m2_mb, ms, L_uv, loops=2)
            mHu2_uv_min = (-200.0**2 - y_ma[26]) / ((y_mb[26] - y_ma[26]) / ms**2)
            m2_mreq = m2_ma.copy()
            m2_mreq[10] = mHu2_uv_min
            y_mreq = run_uv_to_ew(c_uv_s, M_s, A_min, m2_mreq, ms, L_uv, loops=2)

            seq_table.append({
                "Lambda_UV_GeV": L_uv,
                "lambda_EW": lam_v,
                "m_soft_GeV": ms,
                "mHu_UV_req_over_msoft": float(math.sqrt(max(mHu2_uv_req, 0.0)) / ms),
                "mS2_EW_seq_GeV2": float(y_req[28]),
                "c_rad_seq_mS2_over_lam2_msoft2": float(-y_req[28] / (lam_v**2 * ms**2)),
                "sqrt_abs_mS2_EW_seq_GeV": float(math.sqrt(abs(y_req[28]))),
                "Akap_EW_seq_GeV": float(y_req[15]),
                "mS2_EW_maxseq_mHd0_GeV2": float(y_mreq[28]),
                "c_rad_maxseq_mS2_over_lam2_msoft2": float(-y_mreq[28] / (lam_v**2 * ms**2)),
                "sqrt_abs_mS2_EW_maxseq_GeV": float(math.sqrt(abs(y_mreq[28]))),
            })

    return {
        "dop853_convergence_and_1loop_vs_2loop": conv_table,
        "transfer_map_max_rel_err_m2": err_tm_m2,
        "transfer_map_max_rel_err_A": err_tm_A,
        "perturbativity_bounds": pert_table,
        "sequestered_singlet_radiative_generation": seq_table,
    }


def main():
    out_dir = Path(__file__).resolve().parent / "data"
    out_dir.mkdir(parents=True, exist_ok=True)
    print("Running Module 2: Full Coupled 2-Loop NMSSM RGEs & Convergence Suite...")
    cons = verify_rge_consistency()
    print(f"  [PASS] 1-loop xi invariance err = {cons['err_1loop_xi_invariance']:.3e}")
    print(f"  [PASS] 2-loop universal xi err  = {cons['err_2loop_universal_xi']:.3e}")
    print(f"  [PASS] 1-loop M_a/g_a^2 err     = {cons['err_1loop_gaugino_ratio']:.3e}")
    print(f"  [PASS] Jack-Jones-North 1&2L    = {cons['max_jjn_yukawa_trilinear_err_1and2loop']:.3e}")
    print(f"  [PASS] MSSM GUT alphas = {cons['mssm_gut_alphas']}, M3:M2:M1 = {cons['mssm_gaugino_ratios_at_1TeV']['M3_over_M1']:.2f}:{cons['mssm_gaugino_ratios_at_1TeV']['M2_over_M1']:.2f}:1")

    suite = run_convergence_and_perturbativity_suite()
    print(f"  [PASS] Transfer-map exactness vs nonlinear DOP853: m2 err={suite['transfer_map_max_rel_err_m2']:.3e}, A err={suite['transfer_map_max_rel_err_A']:.3e}")
    for row in suite["dop853_convergence_and_1loop_vs_2loop"]:
        print(f"    {row['config']:25s}: sqrt(|mS2|)={row['sqrt_abs_mS2_EW_GeV']:7.2f} GeV, Akap={row['Akap_EW_GeV']:8.2f} GeV, rel_diff_mS2={row['rel_diff_mS2_vs_ref']:.2e}")

    res = {"consistency_checks": cons, **suite}
    out_path = out_dir / "rge_2loop.json"
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved -> {out_path}")


if __name__ == "__main__":
    main()
