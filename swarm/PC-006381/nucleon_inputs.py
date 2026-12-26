#!/usr/bin/env python3
"""
nucleon_inputs.py - Modern quark-mass derivatives of single-nucleon magnetic
moments (in both running nuclear magnetons mu_N(X_q, X_s) = e hbar / (2 M_N c)
and fixed physical nuclear magnetons mu_N^0 = e hbar / (2 M_N^phys c)) and
chiral EFT hadronic inputs for 87Rb and 133Cs nuclear g-factor calculations.

Sources (all opened locally in .tmp/PC-006381/papers/):
  - FLTY 2004: Flambaum, Leinweber, Thomas, Young, PRD 69, 115006 (hep-ph/0402098)
  - LLT 1999:  Leinweber, Lu, Thomas, PRD 60, 034014 (hep-lat/9810005)
  - Geng 2008: Geng et al., PRL 101, 222002 (arXiv:0805.1419)
  - Xiao 2018: Xiao, Ren, Lu, Geng, Meissner, PRD 98, 074003 / arXiv:1803.04251
  - Mainz/CLS 2024: Djukanovic et al., PRD 109, 094510 (arXiv:2309.06590)
  - Mainz strange 2019: Djukanovic et al., PRL 123, 212001 (arXiv:1903.12566)
  - ETMC strange 2020:  Alexandrou et al., PRD 101, 031501 (arXiv:1909.10744)
  - Agadjanov 2023: PRL 131, 261902 (arXiv:2303.08741) [sigma_piN, sigma_s]
  - Hoferichter 2023: arXiv:2305.07045 [Roy-Steiner sigma_piN + IV shift]
  - Berengut 2013: PRD 87, 085018 (arXiv:1301.1738) [K_pi, K_Fpi, K_rho, K_sigma]
  - CalLat 2018: Chang et al., Nature 558, 91 (arXiv:1805.12130) [g_A(m_pi)]
"""

import json
import math
import os
import numpy as np

# ---------------------------------------------------------------------------
# Physical constants (isospin-symmetric limit where relevant)
# ---------------------------------------------------------------------------
M_P_EXP = 938.272088  # MeV
M_N_EXP = 939.565420  # MeV
M_AVG_N = 938.918754  # MeV
MU_P_EXP = 2.79284734463
MU_N_EXP = -1.91304273
G_P_EXP = 2.0 * MU_P_EXP   # 5.585694689
G_N_EXP = 2.0 * MU_N_EXP   # -3.82608546

M_PI_PHYS = 0.13804   # GeV (avg pion mass)
M_PI_ISO = 0.1348     # GeV (isospin-limit pion mass, Djukanovic 2024)
M_K_PHYS = 0.49564    # GeV (avg kaon mass)
M_ETA_PHYS = math.sqrt((4.0 * M_K_PHYS**2 - M_PI_PHYS**2) / 3.0)  # GMOR: 0.5666 GeV
M_ETA_EXP = 0.54786   # GeV
F_PI_PHYS = 0.0922    # GeV
F_PHI_XIAO = 0.108    # GeV (Xiao 2018)
M0_XIAO = 0.94        # GeV (Xiao 2018)
MU_REN_XIAO = 1.0     # GeV (Xiao 2018)
D_AX = 0.80
F_AX = 0.46
BD = 0.066            # GeV^-1
BF = -0.21            # GeV^-1
# Set I (Xiao 2018)
B9_I, B10_I, B11_I = 0.43, 0.86, 0.45
# Set II (Xiao 2018)
B9_II, B10_II, B11_II = 1.36, 1.24, 0.46

# ---------------------------------------------------------------------------
# 1. Geng (2008) / Xiao (2018) covariant SU(3) EOMS BChPT up to NNLO O(p^4)
#    Formulas taken directly from 0805.1419 & 1803.04251 Appendix.
# ---------------------------------------------------------------------------
def H_b_full(m_phi, m=M0_XIAO):
    r = m_phi / (2.0 * m)
    s = math.sqrt(4.0 * m**2 - m_phi**2)
    return (
        -m**2
        + 2.0 * m_phi**2
        + (m_phi**2 / m**2) * (2.0 * m**2 - m_phi**2) * math.log(m_phi**2 / m**2)
        + (2.0 * m_phi * (m_phi**4 - 4.0 * m_phi**2 * m**2 + 2.0 * m**4) / (m**2 * s))
        * math.acos(r)
    )

def H_c_full(m_phi, m=M0_XIAO):
    r = m_phi / (2.0 * m)
    s = math.sqrt(4.0 * m**2 - m_phi**2)
    return (
        m**2
        + 2.0 * m_phi**2
        + (m_phi**2 / m**2) * (m**2 - m_phi**2) * math.log(m_phi**2 / m**2)
        + (2.0 * m_phi**3 * (m_phi**2 - 3.0 * m**2) / (m**2 * s)) * math.acos(r)
    )

def H_b_EOMS(m_phi, m=M0_XIAO):
    # Subtract O(p^2) PCB term (-m^2)
    return H_b_full(m_phi, m) + m**2

def H_c_EOMS(m_phi, m=M0_XIAO):
    # Subtract O(p^2) PCB term (+m^2)
    return H_c_full(m_phi, m) - m**2

def H_b_HB(m_phi, m=M0_XIAO):
    # Leading O(p^3) heavy-baryon limit: m -> inf gives +pi * m * m_phi
    return math.pi * m * m_phi

def H_c_HB(m_phi, m=M0_XIAO):
    # O(p^3) HB limit vanishes (starts at O(p^4))
    return 0.0

def mu_pn_NLO_EOMS(m_pi, m_K, m_eta, b6D, b6F, F_phi=F_PHI_XIAO, m=M0_XIAO, scheme="EOMS"):
    D, F = D_AX, F_AX
    Hb = H_b_EOMS if scheme == "EOMS" else H_b_HB
    Hc = H_c_EOMS if scheme == "EOMS" else H_c_HB
    pref = 1.0 / (8.0 * math.pi**2 * F_phi**2)

    # From 0805.1419 Table I
    kp2 = (1.0 / 3.0) * b6D + b6F
    kn2 = (-2.0 / 3.0) * b6D

    kp3 = pref * (
        -(D + F)**2 * Hb(m_pi, m)
        - (2.0 / 3.0) * (D**2 + 3.0 * F**2) * Hb(m_K, m)
        - 0.5 * (D + F)**2 * Hc(m_pi, m)
        - (D - F)**2 * Hc(m_K, m)
        - (1.0 / 6.0) * (D - 3.0 * F)**2 * Hc(m_eta, m)
    )
    kn3 = pref * (
        (D + F)**2 * Hb(m_pi, m)
        - (D - F)**2 * Hb(m_K, m)
        - (D + F)**2 * Hc(m_pi, m)
        + (D - F)**2 * Hc(m_K, m)
    )
    return (1.0 + kp2, kp3), (kn2, kn3)

# NNLO loop functions (1803.04251, Eq. after Appendix)
def f_4e(m_phi, F_phi=F_PHI_XIAO, mu=MU_REN_XIAO):
    return m_phi**2 / (16.0 * math.pi**2 * F_phi**2) * math.log(m_phi**2 / mu**2)

def f_4f(m_phi, F_phi=F_PHI_XIAO, m=M0_XIAO, mu=MU_REN_XIAO):
    s = math.sqrt(4.0 * m**2 - m_phi**2)
    ac = math.acos(m_phi / (2.0 * m))
    num = (
        (2.0 * m_phi**5 - 4.0 * m**2 * m_phi**3) * ac
        + s * (m**2 * m_phi**2 * (math.log(m_phi**2 / mu**2) + 2.0) - m_phi**4 * math.log(m_phi**2 / m**2))
    )
    return -num / (16.0 * math.pi**2 * F_phi**2 * m**2 * s)

def f_4g(m_phi, F_phi=F_PHI_XIAO, m=M0_XIAO, mu=MU_REN_XIAO):
    s = math.sqrt(4.0 * m**2 - m_phi**2)
    ac = math.acos(m_phi / (2.0 * m))
    num = (
        (4.0 * m**2 - m_phi**2) * (m**2 * (math.log(mu**2 / m**2) - 4.0) + (2.0 * m_phi**2 - 3.0 * m**2) * math.log(m_phi**2 / m**2))
        + 4.0 * m_phi * (3.0 * m**2 - m_phi**2) * s * ac
    )
    return m_phi**2 * num / (16.0 * math.pi**2 * F_phi**2 * m**2 * (4.0 * m**2 - m_phi**2))

def f_4h(m_phi, F_phi=F_PHI_XIAO, m=M0_XIAO, mu=MU_REN_XIAO):
    return m * m_phi**2 * math.log(m_phi**2 / mu**2) / (8.0 * math.pi**2 * F_phi**2)

def f_4i(m_phi, F_phi=F_PHI_XIAO, m=M0_XIAO):
    s = math.sqrt(4.0 * m**2 - m_phi**2)
    ac = math.acos(m_phi / (2.0 * m))
    num = (
        2.0 * m_phi * (-16.0 * m**6 + 30.0 * m**4 * m_phi**2 - 10.0 * m**2 * m_phi**4 + m_phi**6) * ac
        + s * (4.0 * m**6 - 13.0 * m**4 * m_phi**2 + 2.0 * m**2 * m_phi**4 - (m_phi**3 - 4.0 * m**2 * m_phi)**2 * math.log(m_phi**2 / m**2))
    )
    return num / (4.0 * math.pi**2 * m**3 * F_phi**2 * s**3)

def f_4j(m_phi, F_phi=F_PHI_XIAO, m=M0_XIAO):
    s = math.sqrt(4.0 * m**2 - m_phi**2)
    ac = math.acos(m_phi / (2.0 * m))
    num = (
        s * (-20.0 * m**6 + 15.0 * m**4 * m_phi**2 - 2.0 * m**2 * m_phi**4 - (4.0 * m**6 - 21.0 * m**4 * m_phi**2 + 9.0 * m**2 * m_phi**4 - m_phi**6) * math.log(m_phi**2 / m**2))
        - 2.0 * m_phi * (-32.0 * m**6 + 37.0 * m**4 * m_phi**2 - 11.0 * m**2 * m_phi**4 + m_phi**6) * ac
    )
    return num / (4.0 * math.pi**2 * F_phi**2 * m**3 * s**3)

def mu_pn_NNLO_EOMS(m_pi, m_K, m_eta, lecs, bset=(B9_I, B10_I, B11_I),
                    F_phi=F_PHI_XIAO, m=M0_XIAO, mu=MU_REN_XIAO):
    """
    Evaluate Xiao et al. (2018) 1803.04251 EOMS up to O(p^4) for p and n.
    lecs = dict with b6D, b6F, a1, a2, a3, a4, beta1, b6Dp, b6Fp.
    """
    D, F = D_AX, F_AX
    b6D, b6F = lecs["b6D"], lecs["b6F"]
    a1, a2, a3, a4, beta1 = lecs["a1"], lecs["a2"], lecs["a3"], lecs["a4"], lecs["beta1"]
    b6Dp, b6Fp = lecs["b6Dp"], lecs["b6Fp"]
    b9, b10, b11 = bset

    # LO + NLO
    (mup2, mup3), (mun2, mun3) = mu_pn_NLO_EOMS(m_pi, m_K, m_eta, b6D, b6F, F_phi, m, scheme="EOMS")
    kp2 = mup2 - 1.0
    kn2 = mun2

    # Tree NNLO (4,d)
    mup_4d = (2.0 / 3.0) * (
        3.0 * b6Fp * (2.0 * m_K**2 + m_pi**2)
        + b6Dp * (2.0 * m_K**2 + m_pi**2)
        + 2.0 * (3.0 * a2 * m_K**2 + a3 * m_K**2 + a4 * m_K**2 - beta1 * m_K**2
                 + 3.0 * a1 * (m_K**2 - m_pi**2) - a3 * m_pi**2 + beta1 * m_pi**2)
    )
    mun_4d = -(4.0 / 3.0) * (
        b6Dp * (2.0 * m_K**2 + m_pi**2)
        + 2.0 * a4 * m_K**2 + beta1 * m_K**2
        + 2.0 * a3 * (m_K**2 - m_pi**2) - beta1 * m_pi**2
    )

    # (4,e)
    mup_4e = (-0.5 * (b6F + b6D)) * f_4e(m_pi, F_phi, mu) + (-b6F) * f_4e(m_K, F_phi, mu)
    mun_4e = (0.5 * (b6D + b6F)) * f_4e(m_pi, F_phi, mu) + (0.5 * (b6D - b6F)) * f_4e(m_K, F_phi, mu)

    # (4,f)
    Cfp_pi = -0.25 * (D + F)**2 * (b6D - b6F)
    Cfp_K = 0.5 * ((D**2 / 9.0 - 2.0 * D * F + F**2) * b6D + (D - F)**2 * b6F)
    Cfp_eta = (1.0 / 36.0) * (D - 3.0 * F)**2 * (b6D + 3.0 * b6F)
    Cfn_pi = 0.5 * (D + F)**2 * b6F
    Cfn_K = -0.5 * ((-7.0 / 9.0 * D**2 + 2.0 / 3.0 * D * F + F**2) * b6D + (D - F)**2 * b6F)
    Cfn_eta = -(1.0 / 18.0) * (D - 3.0 * F)**2 * b6D
    mup_4f = Cfp_pi * f_4f(m_pi, F_phi, m, mu) + Cfp_K * f_4f(m_K, F_phi, m, mu) + Cfp_eta * f_4f(m_eta, F_phi, m, mu)
    mun_4f = Cfn_pi * f_4f(m_pi, F_phi, m, mu) + Cfn_K * f_4f(m_K, F_phi, m, mu) + Cfn_eta * f_4f(m_eta, F_phi, m, mu)

    # (4,g) wavefunction renormalization multiplies LO anomalous magnetic moment kappa_B^{(2)}
    CN_pi = 0.75 * (D + F)**2
    CN_K = (5.0 / 6.0) * D**2 - D * F + 1.5 * F**2
    CN_eta = (1.0 / 12.0) * (D - 3.0 * F)**2
    Z_shift = CN_pi * f_4g(m_pi, F_phi, m, mu) + CN_K * f_4g(m_K, F_phi, m, mu) + CN_eta * f_4g(m_eta, F_phi, m, mu)
    mup_4g = kp2 * Z_shift
    mun_4g = kn2 * Z_shift

    # (4,h)
    mup_4h = 2.0 * (b10 + b11) * f_4h(m_pi, F_phi, m, mu) + (b9 + 4.0 * b11) * f_4h(m_K, F_phi, m, mu)
    mun_4h = -2.0 * (b10 + b11) * f_4h(m_pi, F_phi, m, mu) + (-2.0 * b10 + 2.0 * b11) * f_4h(m_K, F_phi, m, mu)

    # (4,i)
    Cip_pi = -(D + F)**2 * (BD * m_K**2 + BF * (m_pi**2 - m_K**2))
    Cip_K = -2.0 * BD * m_pi**2 * (D - F)**2
    Cip_eta = -(1.0 / 3.0) * (D - 3.0 * F)**2 * (BD * m_K**2 + BF * (m_pi**2 - m_K**2))
    Cin_pi = -2.0 * (D + F)**2 * (m_K**2 * (BD - BF) + BF * m_pi**2)
    Cin_K = 2.0 * BD * m_pi**2 * (D - F)**2
    mup_4i = Cip_pi * f_4i(m_pi, F_phi, m) + Cip_K * f_4i(m_K, F_phi, m) + Cip_eta * f_4i(m_eta, F_phi, m)
    mun_4i = Cin_pi * f_4i(m_pi, F_phi, m) + Cin_K * f_4i(m_K, F_phi, m)

    # (4,j)
    Cjp_pi = 2.0 * (D + F)**2 * (m_K**2 * BD + (m_pi**2 - m_K**2) * BF)
    Cjp_K = (1.0 / 3.0) * ((3.0 * F + D)**2 * m_eta**2 + 3.0 * (D - F)**2 * m_pi**2) * BD
    Cjn_pi = -2.0 * (D + F)**2 * (m_K**2 * BD + (m_pi**2 - m_K**2) * BF)
    Cjn_K = 2.0 * (D - F)**2 * m_pi**2 * BD
    mup_4j = Cjp_pi * f_4j(m_pi, F_phi, m) + Cjp_K * f_4j(m_K, F_phi, m)
    mun_4j = Cjn_pi * f_4j(m_pi, F_phi, m) + Cjn_K * f_4j(m_K, F_phi, m)

    mup4 = mup_4d + mup_4e + mup_4f + mup_4g + mup_4h + mup_4i + mup_4j
    mun4 = mun_4d + mun_4e + mun_4f + mun_4g + mun_4h + mun_4i + mun_4j
    return (mup2, mup3, mup4), (mun2, mun3, mun4)

def deriv_GMOR(func, eps=1e-4, m_pi0=M_PI_PHYS, m_K0=M_K_PHYS):
    """
    Compute d ln |mu| / d ln m_q (at fixed m_s) and d ln |mu| / d ln m_s (at fixed m_q)
    using LO GMOR: m_pi^2 ~ m_q, m_K^2 ~ (m_q + m_s)/2, m_eta^2 = (4 m_K^2 - m_pi^2)/3.
    Returns (mu_p0, mu_n0, kp_q, kn_q, kp_s, kn_s).
    """
    # Quark mass ratio from GMOR: m_s / m_q = 2 m_K^2 / m_pi^2 - 1
    r_sq = 2.0 * (m_K0 / m_pi0)**2 - 1.0

    def eval_at(xq, xs):
        mp2 = m_pi0**2 * xq
        mk2 = m_K0**2 * (xq + r_sq * xs) / (1.0 + r_sq)
        me2 = (4.0 * mk2 - mp2) / 3.0
        mp, mk, me = math.sqrt(mp2), math.sqrt(mk2), math.sqrt(me2)
        return func(mp, mk, me)

    p0, n0 = eval_at(1.0, 1.0)
    ppq, npq = eval_at(math.exp(eps), 1.0)
    pmq, nmq = eval_at(math.exp(-eps), 1.0)
    pps, nps = eval_at(1.0, math.exp(eps))
    pms, nms = eval_at(1.0, math.exp(-eps))

    # Logarithmic derivative d ln|mu| / d ln X = (1/mu) d mu / d ln X
    kp_q = (ppq - pmq) / (2.0 * eps * p0)
    kn_q = (npq - nmq) / (2.0 * eps * n0)
    kp_s = (pps - pms) / (2.0 * eps * p0)
    kn_s = (nps - nms) / (2.0 * eps * n0)
    return p0, n0, kp_q, kn_q, kp_s, kn_s

# ---------------------------------------------------------------------------
# 2. Modern Mainz/CLS 2024 N_f=2+1 Lattice QCD (Djukanovic et al., 2309.06590)
#    Ensemble z-expansion data (Q^2_cut = 0.6 and 0.7 GeV^2) in RUNNING mu_N(M_pi)!
# ---------------------------------------------------------------------------
# Format: (ID, beta, t0_over_a2, sqrt_t0_Mpi, err_t0Mpi, sqrt_t0_MN, err_t0MN, L_over_a)
CLS_ENSEMBLES = {
    "C101": (3.40, 2.860, 0.1662, 0.0010, 0.7160, 0.0035, 48),
    "N101": (3.40, 2.860, 0.20777, 0.00078, 0.7555, 0.0022, 48),
    "D450": (3.46, 3.659, 0.16010, 0.00062, 0.7160, 0.0040, 64),
    "N451": (3.46, 3.659, 0.21167, 0.00060, 0.7728, 0.0022, 48),
    "E250": (3.55, 5.164, 0.09560, 0.00059, 0.6882, 0.0021, 96),
    "D200": (3.55, 5.164, 0.15162, 0.00074, 0.7261, 0.0023, 64),
    "N200": (3.55, 5.164, 0.20626, 0.00093, 0.7796, 0.0027, 48),
    "E300": (3.70, 8.595, 0.12898, 0.00070, 0.7151, 0.0023, 96),
    "J303": (3.70, 8.595, 0.19476, 0.00064, 0.7667, 0.0022, 64),
}
SQRT_T0_PHYS_FM = 0.14464  # fm (2309.06590 Eq. 197)
HBARC_GEV_FM = 0.1973269804
SQRT_T0_PHYS_GEV_INV = SQRT_T0_PHYS_FM / HBARC_GEV_FM  # 0.73300 GeV^-1
T0_M_PI_PHYS = SQRT_T0_PHYS_GEV_INV * M_PI_ISO  # 0.09881

# (ID, Q2_cut): mu_M and err from 2309.06590 Appendix z_expansion.tex
CLS_MU_P = {
    ("C101", 0.6): (2.61, 0.11), ("C101", 0.7): (2.66, 0.11),
    ("N101", 0.6): (2.703, 0.065), ("N101", 0.7): (2.701, 0.064),
    ("D450", 0.6): (2.58, 0.12), ("D450", 0.7): (2.58, 0.11),
    ("N451", 0.6): (2.699, 0.082), ("N451", 0.7): (2.702, 0.074),
    ("E250", 0.6): (2.47, 0.27), ("E250", 0.7): (2.42, 0.26),
    ("D200", 0.6): (2.49, 0.18), ("D200", 0.7): (2.59, 0.17),
    ("N200", 0.6): (2.08, 0.30), ("N200", 0.7): (2.08, 0.30),
    ("E300", 0.6): (2.33, 0.21), ("E300", 0.7): (2.36, 0.21),
    ("J303", 0.6): (3.07, 0.33), ("J303", 0.7): (2.68, 0.24),
}
CLS_MU_N = {
    ("C101", 0.6): (-1.660, 0.073), ("C101", 0.7): (-1.726, 0.067),
    ("N101", 0.6): (-1.709, 0.049), ("N101", 0.7): (-1.717, 0.049),
    ("D450", 0.6): (-1.576, 0.076), ("D450", 0.7): (-1.577, 0.075),
    ("N451", 0.6): (-1.624, 0.060), ("N451", 0.7): (-1.640, 0.054),
    ("E250", 0.6): (-1.46, 0.21), ("E250", 0.7): (-1.43, 0.20),
    ("D200", 0.6): (-1.75, 0.12), ("D200", 0.7): (-1.83, 0.12),
    ("N200", 0.6): (-1.18, 0.21), ("N200", 0.7): (-1.18, 0.21),
    ("E300", 0.6): (-1.59, 0.14), ("E300", 0.7): (-1.62, 0.14),
    ("J303", 0.6): (-2.05, 0.21), ("J303", 0.7): (-1.74, 0.16),
}
CLS_MU_IV = {
    ("C101", 0.6): (4.21, 0.16), ("C101", 0.7): (4.36, 0.15),
    ("N101", 0.6): (4.385, 0.097), ("N101", 0.7): (4.385, 0.096),
    ("D450", 0.6): (4.20, 0.17), ("D450", 0.7): (4.23, 0.16),
    ("N451", 0.6): (4.34, 0.13), ("N451", 0.7): (4.37, 0.12),
    ("E250", 0.6): (3.98, 0.39), ("E250", 0.7): (4.03, 0.37),
    ("D200", 0.6): (4.26, 0.28), ("D200", 0.7): (4.42, 0.26),
    ("N200", 0.6): (3.27, 0.47), ("N200", 0.7): (3.27, 0.47),
    ("E300", 0.6): (3.97, 0.33), ("E300", 0.7): (4.02, 0.32),
    ("J303", 0.6): (5.15, 0.50), ("J303", 0.7): (4.43, 0.37),
}

def fit_cls_slope(data_dict, mu_phys, chi_fixed=None, q2_cut=0.6, include_exp=True, include_a2=True):
    """
    Weighted least-squares chiral+continuum fit to Mainz/CLS 2024 z-expansion data
    (note: CLS ensembles lie on tr M_q = const, so d/d ln m_q at tr M_q = const
    differs from fixed m_s only by -(2 m_q / m_s) * d/d ln m_s ~ -0.07 * K_s!).
    Model: mu(M_pi, a) = A + B * (M_pi - M_pi_phys) + E * (a^2 / t0)
           OR with chi_fixed (HBChPT linear term): mu = A + chi_fixed * M_pi + C * M_pi^2 + E * a^2/t0
    Returns dict with slope d ln|mu| / d ln m_q (= 0.5 * d ln|mu| / d ln M_pi).
    """
    rows = []
    ys = []
    sigs = []
    for eid, (beta, t0a2, t0mp, _, _, _, La) in CLS_ENSEMBLES.items():
        mp = t0mp / SQRT_T0_PHYS_GEV_INV
        val, err = data_dict[(eid, q2_cut)]
        a2_t0 = 1.0 / t0a2
        if chi_fixed is None:
            row = [1.0, mp]
            if include_a2:
                row.append(a2_t0)
            rows.append(row)
            ys.append(val)
        else:
            row = [1.0, mp**2]
            if include_a2:
                row.append(a2_t0)
            rows.append(row)
            ys.append(val - chi_fixed * mp)
        sigs.append(err)

    if include_exp:
        mp = M_PI_ISO
        if chi_fixed is None:
            row = [1.0, mp] + ([0.0] if include_a2 else [])
            rows.append(row)
            ys.append(mu_phys)
        else:
            row = [1.0, mp**2] + ([0.0] if include_a2 else [])
            rows.append(row)
            ys.append(mu_phys - chi_fixed * mp)
        sigs.append(0.001)

    X = np.array(rows)
    y = np.array(ys)
    w = 1.0 / np.array(sigs)**2
    W = np.diag(w)
    cov = np.linalg.inv(X.T @ W @ X)
    beta_hat = cov @ (X.T @ W @ y)
    resid = y - X @ beta_hat
    chi2 = float(resid @ W @ resid)
    dof = len(y) - X.shape[1]

    mp0 = M_PI_ISO
    if chi_fixed is None:
        mu0 = beta_hat[0] + beta_hat[1] * mp0
        dmu_dmp = beta_hat[1]
        dmu_dmp_err = math.sqrt(cov[1, 1])
    else:
        mu0 = beta_hat[0] + chi_fixed * mp0 + beta_hat[1] * mp0**2
        dmu_dmp = chi_fixed + 2.0 * mp0 * beta_hat[1]
        dmu_dmp_err = 2.0 * mp0 * math.sqrt(cov[1, 1])

    k_q = 0.5 * (mp0 / mu0) * dmu_dmp
    k_q_err = 0.5 * abs(mp0 / mu0) * dmu_dmp_err
    return {
        "mu0": float(mu0),
        "dmu_dmp": float(dmu_dmp),
        "dmu_dmp_err": float(dmu_dmp_err),
        "K_q_run": float(k_q),
        "K_q_run_err": float(k_q_err),
        "chi2_dof": chi2 / dof if dof > 0 else float("nan"),
        "dof": dof,
        "params": beta_hat.tolist(),
    }

# ---------------------------------------------------------------------------
# 3. CalLat (2018) Nature g_A(m_pi) table (1805.12130 tab:ga_extrap)
#    eps_pi = m_pi / (4 pi F_pi). At physical point eps_pi = 0.13804 / (4 pi * 0.0922) = 0.1191
# ---------------------------------------------------------------------------
CALLAT_GA = [
    # (eps_pi, err_eps, m_pi_L, a_over_w0, g_A, err_gA)
    (0.30374, 0.00053, 4.8451, 0.8804, 1.216, 0.006),
    (0.27411, 0.00050, 4.2359, 0.8804, 1.198, 0.013),
    (0.24957, 0.00036, 3.7772, 0.8804, 1.215, 0.012),
    (0.18084, 0.00030, 3.9673, 0.8804, 1.274, 0.014),
    (0.11340, 0.00074, 3.2270, 0.8804, 1.270, 0.072),
    (0.29841, 0.00052, 5.8428, 0.7036, 1.217, 0.010),
    (0.27063, 0.00069, 5.1352, 0.7036, 1.236, 0.014),
    (0.24485, 0.00050, 4.5282, 0.7036, 1.214, 0.013),
    (0.18419, 0.00057, 3.2523, 0.7036, 1.272, 0.028),
    (0.18221, 0.00042, 4.2959, 0.7036, 1.259, 0.015),
    (0.18156, 0.00044, 5.3604, 0.7036, 1.252, 0.021),
    (0.11347, 0.00050, 3.8990, 0.7036, 1.292, 0.030),
    (0.29818, 0.00053, 5.7965, 0.5105, 1.210, 0.008),
    (0.26949, 0.00057, 5.0502, 0.5105, 1.228, 0.015),
    (0.24619, 0.00044, 4.5035, 0.5105, 1.236, 0.011),
    (0.18197, 0.00037, 4.6990, 0.5105, 1.253, 0.009),
]

def fit_callat_gA():
    eps0 = M_PI_PHYS / (4.0 * math.pi * F_PI_PHYS)
    # Note: eps_pi = m_pi / (4 pi F_pi), so d ln eps_pi / d ln m_q = K_pi^q - K_Fpi^q = 0.494 - 0.065 = 0.429
    dln_eps_dln_mq = 0.494 - 0.065
    results = {}
    for model in ["linear_eps", "quad_eps2", "poly_eps_eps2"]:
        rows, ys, sigs = [], [], []
        for ep, _, mL, aw0, ga, err in CALLAT_GA:
            if model == "linear_eps":
                row = [1.0, ep, aw0**2]
            elif model == "quad_eps2":
                row = [1.0, ep**2, aw0**2]
            else:
                row = [1.0, ep, ep**2, aw0**2]
            rows.append(row)
            ys.append(ga)
            sigs.append(err)
        X = np.array(rows)
        y = np.array(ys)
        W = np.diag(1.0 / np.array(sigs)**2)
        cov = np.linalg.inv(X.T @ W @ X)
        b = cov @ (X.T @ W @ y)
        chi2 = float((y - X @ b) @ W @ (y - X @ b))
        dof = len(y) - X.shape[1]
        if model == "linear_eps":
            ga0 = b[0] + b[1] * eps0
            dga_dep = b[1]
            dga_dep_err = math.sqrt(cov[1, 1])
        elif model == "quad_eps2":
            ga0 = b[0] + b[1] * eps0**2
            dga_dep = 2.0 * eps0 * b[1]
            dga_dep_err = 2.0 * eps0 * math.sqrt(cov[1, 1])
        else:
            ga0 = b[0] + b[1] * eps0 + b[2] * eps0**2
            dga_dep = b[1] + 2.0 * eps0 * b[2]
            gvec = np.array([0.0, 1.0, 2.0 * eps0, 0.0])
            dga_dep_err = math.sqrt(float(gvec @ cov @ gvec))
        K_gA_q = (eps0 / ga0) * dga_dep * dln_eps_dln_mq
        K_gA_q_err = abs(eps0 / ga0) * dga_dep_err * dln_eps_dln_mq
        results[model] = {
            "gA0": float(ga0),
            "K_gA_q": float(K_gA_q),
            "K_gA_q_err": float(K_gA_q_err),
            "chi2_dof": chi2 / dof,
        }
    return results

# ---------------------------------------------------------------------------
# 4. FLTY 2004 / LLT 1999 encapsulating Padé formula reproduction
# ---------------------------------------------------------------------------
def mu_LLT1999(m_pi):
    # hep-lat/9810005 Table I: alpha, beta in GeV^-1, GeV^-2
    mup = 3.31 / (1.0 + 1.37 * m_pi + 0.452 * m_pi**2)
    mun = -2.39 / (1.0 + 1.85 * m_pi + 0.271 * m_pi**2)
    return mup, mun

def run_all():
    out = {}

    # A. Verify Xiao et al. (2018) Table II & Table III
    xiao_exp_lecs = {
        "b6D": 3.54, "b6F": 1.17,
        "a1": 0.08, "a2": 0.48, "a3": 0.08, "a4": 0.83, "beta1": -0.90,
        "b6Dp": -1.69, "b6Fp": -0.21,
    }
    xiao_lat_lecs = {
        "b6D": 3.03, "b6F": 1.40,
        "a1": 0.17, "a2": 0.30, "a3": 0.15, "a4": 0.60, "beta1": -0.56,
        "b6Dp": -0.69, "b6Fp": -0.59,
    }

    (mup2, mup3, mup4), (mun2, mun3, mun4) = mu_pn_NNLO_EOMS(
        M_PI_PHYS, M_K_PHYS, M_ETA_PHYS, xiao_exp_lecs, bset=(B9_I, B10_I, B11_I)
    )
    print("=== Xiao et al. (2018) 1803.04251 NNLO EOMS Validation (Set I, exp LECs) ===")
    print(f"  p: mu2={mup2:.3f}, mu3={mup3:.3f}, mu4={mup4:.3f}, sum={mup2+mup3+mup4:.3f} (exp {MU_P_EXP:.3f})")
    print(f"     ratios: mu3/mu2={mup3/mup2:.3f} (paper -0.27), mu4/mu3={mup4/mup3:.3f} (paper -0.38)")
    print(f"  n: mu2={mun2:.3f}, mu3={mun3:.3f}, mu4={mun4:.3f}, sum={mun2+mun3+mun4:.3f} (exp {MU_N_EXP:.3f})")
    print(f"     ratios: mu3/mu2={mun3/mun2:.3f} (paper -0.19), mu4/mu3={mun4/mun3:.3f} (paper +0.02)")

    # Check also with experimental m_eta = 0.54786 GeV
    (mup2e, mup3e, mup4e), (mun2e, mun3e, mun4e) = mu_pn_NNLO_EOMS(
        0.138, 0.495, 0.548, xiao_exp_lecs, bset=(B9_I, B10_I, B11_I)
    )
    print(f"  (with m_eta=0.548: p sum={mup2e+mup3e+mup4e:.3f}, mu3/mu2={mup3e/mup2e:.3f}, mu4/mu3={mup4e/mup3e:.3f}; n sum={mun2e+mun3e+mun4e:.3f}, mu3/mu2={mun3e/mun2e:.3f}, mu4/mu3={mun4e/mun3e:.3f})")

    # Check also lattice-fitted LECs
    (lmup2, lmup3, lmup4), (lmun2, lmun3, lmun4) = mu_pn_NNLO_EOMS(
        M_PI_PHYS, M_K_PHYS, M_ETA_PHYS, xiao_lat_lecs, bset=(B9_I, B10_I, B11_I)
    )
    print("=== Xiao et al. (2018) Lattice-fit LECs Validation (Set I) ===")
    print(f"  p: sum={lmup2+lmup3+lmup4:.3f}, mu3/mu2={lmup3/lmup2:.3f} (paper -0.26), mu4/mu3={lmup4/lmup3:.3f} (paper -0.12)")
    print(f"  n: sum={lmun2+lmun3+lmun4:.3f}, mu3/mu2={lmun3/lmun2:.3f} (paper -0.22), mu4/mu3={lmun4/lmun3:.3f} (paper -1.09)")

    # Derivatives from Xiao (2018) NNLO EOMS (fixed m_0 = 0.94 GeV -> fixed magneton!)
    # Check both running (adding K_N) and fixed conventions!
    sigma_piN_mainz = 43.7   # Agadjanov 2023 PRL
    sigma_piN_RS = 55.9      # Hoferichter 2023: 59.0 - 3.1 (isospin-limit convention)
    sigma_piN_mid = 0.5 * (sigma_piN_mainz + sigma_piN_RS)  # 49.8 MeV
    K_N_q = sigma_piN_mid / M_AVG_N   # 0.0530
    K_N_q_err = math.sqrt((0.5 * (sigma_piN_RS - sigma_piN_mainz) / M_AVG_N)**2 + (3.6 / M_AVG_N)**2)

    sigma_s_mainz = 28.6     # Agadjanov 2023 PRL (28.6 +- 9.3 MeV)
    K_N_s = sigma_s_mainz / M_AVG_N   # 0.0305
    K_N_s_err = 9.3 / M_AVG_N         # 0.0099

    xiao_results = {}
    for label, lecs, bset in [
        ("EOMS_NNLO_exp_SetI", xiao_exp_lecs, (B9_I, B10_I, B11_I)),
        ("EOMS_NNLO_exp_SetII", xiao_exp_lecs, (B9_II, B10_II, B11_II)),
        ("EOMS_NNLO_lat_SetI", xiao_lat_lecs, (B9_I, B10_I, B11_I)),
        ("EOMS_NNLO_lat_SetII", xiao_lat_lecs, (B9_II, B10_II, B11_II)),
    ]:
        fn = lambda mp, mk, me, L=lecs, B=bset: (
            sum(mu_pn_NNLO_EOMS(mp, mk, me, L, B)[0]),
            sum(mu_pn_NNLO_EOMS(mp, mk, me, L, B)[1]),
        )
        p0, n0, kpq, knq, kps, kns = deriv_GMOR(fn)
        xiao_results[label] = {
            "mu_p": p0, "mu_n": n0,
            "kp_q_fix": kpq, "kn_q_fix": knq, "kp_s_fix": kps, "kn_s_fix": kns,
            "kp_q_run": kpq + K_N_q, "kn_q_run": knq + K_N_q,
            "kp_s_run": kps + K_N_s, "kn_s_run": kns + K_N_s,
        }

    # Also Geng 2008 NLO EOMS (0805.1419): fit b6D, b6F to physical p, n exactly
    # Using Table II of 1209.0538 / 0805.1419: b6D=3.82, b6F=1.30? Fit directly to exp p, n:
    (_, kp3_0), (_, kn3_0) = mu_pn_NLO_EOMS(M_PI_PHYS, M_K_PHYS, M_ETA_PHYS, 0.0, 0.0, F_phi=1.17*F_PI_PHYS, m=0.94, scheme="EOMS")
    b6D_nlo = (MU_N_EXP - kn3_0) / (-2.0 / 3.0)
    b6F_nlo = (MU_P_EXP - 1.0 - kp3_0) - (1.0 / 3.0) * b6D_nlo
    fn_nlo = lambda mp, mk, me: (
        sum(mu_pn_NLO_EOMS(mp, mk, me, b6D_nlo, b6F_nlo, F_phi=1.17*F_PI_PHYS, m=0.94, scheme="EOMS")[0]),
        sum(mu_pn_NLO_EOMS(mp, mk, me, b6D_nlo, b6F_nlo, F_phi=1.17*F_PI_PHYS, m=0.94, scheme="EOMS")[1]),
    )
    p0, n0, kpq, knq, kps, kns = deriv_GMOR(fn_nlo)
    xiao_results["EOMS_NLO_SU3_exact_pn"] = {
        "b6D": b6D_nlo, "b6F": b6F_nlo,
        "mu_p": p0, "mu_n": n0,
        "kp_q_fix": kpq, "kn_q_fix": knq, "kp_s_fix": kps, "kn_s_fix": kns,
        "kp_q_run": kpq + K_N_q, "kn_q_run": knq + K_N_q,
        "kp_s_run": kps + K_N_s, "kn_s_run": kns + K_N_s,
    }

    # Check also SU(2) HBChPT O(p^3) leading non-analytic slope (running = exact O(p^3) with g_A, F_pi fixed)
    # mu_V = mu_V0 - (g_A^2 M_N)/(4 pi F_pi^2) * m_pi  (here m_N = m_0 -> fixed; running adds K_N^q!)
    gA = 1.2754
    chi_V = -(gA**2 * M_AVG_N / 1000.0) / (4.0 * math.pi * F_PI_PHYS**2)  # -14.28 GeV^-1
    chi_p = chi_V / 2.0  # -7.14 GeV^-1
    chi_n = -chi_V / 2.0 # +7.14 GeV^-1

    # Notice LLT 1999 Padé reproduction
    mup0, mun0, kpq_llt, knq_llt, _, _ = deriv_GMOR(lambda mp, mk, me: mu_LLT1999(mp))
    print("\n=== LLT (1999) / FLTY (2004) Padé reproduction (FIXED magneton!) ===")
    print(f"  mu_p={mup0:.3f}, kp_q_fix={kpq_llt:.4f} (FLTY -0.087), kp_q_run={kpq_llt+K_N_q:.4f}")
    print(f"  mu_n={mun0:.3f}, kn_q_fix={knq_llt:.4f} (FLTY -0.107/-0.118), kn_q_run={knq_llt+K_N_q:.4f}")

    # Notice SU(3) EOMS results
    print("\n=== Covariant SU(3) EOMS BChPT derivatives (fixed vs running magneton) ===")
    print(f"  K_N^q = {K_N_q:.4f} +/- {K_N_q_err:.4f} (sigma_piN = {sigma_piN_mid:.1f} MeV; Mainz 43.7, RS-iso 55.9)")
    print(f"  K_N^s = {K_N_s:.4f} +/- {K_N_s_err:.4f} (sigma_s = {sigma_s_mainz:.1f} +/- 9.3 MeV, Mainz 2023)")
    print(f"  {'Model':24s} {'kp_q(fix)':>10s} {'kn_q(fix)':>10s} {'kp_s(fix)':>10s} {'kn_s(fix)':>10s} | {'kp_q(run)':>10s} {'kn_q(run)':>10s} {'kp_s(run)':>10s} {'kn_s(run)':>10s}")
    for k, v in xiao_results.items():
        print(f"  {k:24s} {v['kp_q_fix']:10.4f} {v['kn_q_fix']:10.4f} {v['kp_s_fix']:10.4f} {v['kn_s_fix']:10.4f} | "
              f"{v['kp_q_run']:10.4f} {v['kn_q_run']:10.4f} {v['kp_s_run']:10.4f} {v['kn_s_run']:10.4f}")

    # Also test SU(2) EOMS O(p^3) with p, n exact (no K/eta loops)
    Hb_pi_0 = H_b_EOMS(M_PI_PHYS, M_AVG_N / 1000.0)
    Hc_pi_0 = H_c_EOMS(M_PI_PHYS, M_AVG_N / 1000.0)
    pref_su2 = gA**2 / (8.0 * math.pi**2 * F_PI_PHYS**2)
    # In SU(2): (D+F)^2 -> g_A^2; kappa_p = kappa_p0 - pref*(Hb + 0.5 Hc), kappa_n = kappa_n0 + pref*(Hb - Hc)
    kp0_su2 = (MU_P_EXP - 1.0) + pref_su2 * (Hb_pi_0 + 0.5 * Hc_pi_0)
    kn0_su2 = MU_N_EXP - pref_su2 * (Hb_pi_0 - Hc_pi_0)
    fn_su2 = lambda mp, mk, me: (
        1.0 + kp0_su2 - pref_su2 * (H_b_EOMS(mp, M_AVG_N / 1000.0) + 0.5 * H_c_EOMS(mp, M_AVG_N / 1000.0)),
        kn0_su2 + pref_su2 * (H_b_EOMS(mp, M_AVG_N / 1000.0) - H_c_EOMS(mp, M_AVG_N / 1000.0)),
    )
    p0, n0, kpq, knq, _, _ = deriv_GMOR(fn_su2)
    print(f"  {'EOMS_NLO_SU2_exact_pn':24s} {kpq:10.4f} {knq:10.4f} {0.0:10.4f} {0.0:10.4f} | "
          f"{kpq+K_N_q:10.4f} {knq+K_N_q:10.4f} {K_N_s:10.4f} {K_N_s:10.4f}")
    # Also SU(2) EOMS O(p^3) with running g_A(m_pi) and F_pi(m_pi) (check sensitivity to higher order)
    # F_pi = F (1 + m_pi^2/(16 pi^2 F^2) lbar4), F=0.0862, lbar4=4.3 -> K_Fpi^q = 0.065
    # With fixed F_pi vs running F_pi:
    xiao_results["EOMS_NLO_SU2_exact_pn"] = {
        "mu_p": p0, "mu_n": n0,
        "kp_q_fix": kpq, "kn_q_fix": knq, "kp_s_fix": 0.0, "kn_s_fix": 0.0,
        "kp_q_run": kpq + K_N_q, "kn_q_run": knq + K_N_q, "kp_s_run": K_N_s, "kn_s_run": K_N_s,
    }

    # Note: Also check pure SU(2) O(p^3) EOMS including chiral-limit M_N(m_pi) = m_0 + sigma_piN/m_pi^2 * m_pi^2
    # Wait: in EOMS, kappa_p is F_2^p(0) in units of e/(2 M_N(m_pi)) already?
    # Let's check by fitting Mainz/CLS 2024 N_f=2+1 lattice data (which IS strictly in running mu_N(m_pi)!)
    print("\n=== Mainz/CLS 2024 (2309.06590) Direct Lattice Fits (RUNNING mu_N(M_pi)) ===")
    cls_fits = {}
    for q2c in [0.6, 0.7]:
        for name, ddict, mu_ph, chi in [
            ("p_lin", CLS_MU_P, MU_P_EXP, None),
            ("n_lin", CLS_MU_N, MU_N_EXP, None),
            ("iv_lin", CLS_MU_IV, MU_P_EXP - MU_N_EXP, None),
            ("p_HB", CLS_MU_P, MU_P_EXP, chi_p),
            ("n_HB", CLS_MU_N, MU_N_EXP, chi_n),
            ("iv_HB", CLS_MU_IV, MU_P_EXP - MU_N_EXP, chi_V),
        ]:
            # lattice-only (no exp) and with exp
            r_lat = fit_cls_slope(ddict, mu_ph, chi_fixed=chi, q2_cut=q2c, include_exp=False, include_a2=True)
            r_exp = fit_cls_slope(ddict, mu_ph, chi_fixed=chi, q2_cut=q2c, include_exp=True, include_a2=True)
            r_noa = fit_cls_slope(ddict, mu_ph, chi_fixed=chi, q2_cut=q2c, include_exp=True, include_a2=False)
            cls_fits[f"{name}_Q{q2c}_lat"] = r_lat
            cls_fits[f"{name}_Q{q2c}_exp_a2"] = r_exp
            cls_fits[f"{name}_Q{q2c}_exp_noa2"] = r_noa
            print(f"  {name:7s} Q2<{q2c}: lat-only K_q={r_lat['K_q_run']:+.4f}+/-{r_lat['K_q_run_err']:.4f} (chi2/dof={r_lat['chi2_dof']:.2f}) | "
                  f"+exp+a2 K_q={r_exp['K_q_run']:+.4f}+/-{r_exp['K_q_run_err']:.4f} (chi2/dof={r_exp['chi2_dof']:.2f}) | "
                  f"+exp K_q={r_noa['K_q_run']:+.4f}+/-{r_noa['K_q_run_err']:.4f} (chi2/dof={r_noa['chi2_dof']:.2f})")

    # Fit Mainz/CLS 2024 with SU(2) EOMS + a^2 + O(M_pi^2) counterterm (floating c_0, c_2, E_a)
    print("\n=== Mainz/CLS 2024 fit to SU(2) EOMS O(p^3) + c_2 M_pi^2 (+ a^2) ===")
    eoms_cls_fits = {}
    for ch, ddict, mu_ph, sgn in [("p", CLS_MU_P, MU_P_EXP, -1.0), ("n", CLS_MU_N, MU_N_EXP, +1.0)]:
        for q2c in [0.6, 0.7]:
            rows, ys, sigs = [], [], []
            for eid, (beta, t0a2, t0mp, _, _, _, La) in CLS_ENSEMBLES.items():
                mp = t0mp / SQRT_T0_PHYS_GEV_INV
                val, err = ddict[(eid, q2c)]
                if ch == "p":
                    loop = 1.0 - pref_su2 * (H_b_EOMS(mp, M_AVG_N / 1000.0) + 0.5 * H_c_EOMS(mp, M_AVG_N / 1000.0))
                else:
                    loop = pref_su2 * (H_b_EOMS(mp, M_AVG_N / 1000.0) - H_c_EOMS(mp, M_AVG_N / 1000.0))
                rows.append([1.0, mp**2, 1.0 / t0a2])
                ys.append(val - loop)
                sigs.append(err)
            # include physical point
            mp = M_PI_ISO
            loop0 = (1.0 - pref_su2 * (H_b_EOMS(mp, M_AVG_N / 1000.0) + 0.5 * H_c_EOMS(mp, M_AVG_N / 1000.0))) if ch == "p" else (
                pref_su2 * (H_b_EOMS(mp, M_AVG_N / 1000.0) - H_c_EOMS(mp, M_AVG_N / 1000.0)))
            rows.append([1.0, mp**2, 0.0])
            ys.append(mu_ph - loop0)
            sigs.append(0.001)
            X = np.array(rows)
            y = np.array(ys)
            W = np.diag(1.0 / np.array(sigs)**2)
            cov = np.linalg.inv(X.T @ W @ X)
            b = cov @ (X.T @ W @ y)
            chi2 = float((y - X @ b) @ W @ (y - X @ b))
            dof = len(y) - 3
            def eval_eoms_cls(mp_v, ch_=ch, b_=b):
                lp = (1.0 - pref_su2 * (H_b_EOMS(mp_v, M_AVG_N / 1000.0) + 0.5 * H_c_EOMS(mp_v, M_AVG_N / 1000.0))) if ch_ == "p" else (
                    pref_su2 * (H_b_EOMS(mp_v, M_AVG_N / 1000.0) - H_c_EOMS(mp_v, M_AVG_N / 1000.0)))
                return lp + b_[0] + b_[1] * mp_v**2
            eps = 1e-4
            mu0 = eval_eoms_cls(M_PI_ISO)
            dmu_dlnmp = (eval_eoms_cls(M_PI_ISO * math.exp(eps)) - eval_eoms_cls(M_PI_ISO * math.exp(-eps))) / (2.0 * eps)
            K_q_run = 0.5 * dmu_dlnmp / mu0
            # Error from c_2 uncertainty
            K_q_err = abs(M_PI_ISO**2 / mu0) * math.sqrt(cov[1, 1])
            eoms_cls_fits[f"{ch}_Q{q2c}"] = {
                "c0": float(b[0]), "c2_GeV-2": float(b[1]), "c2_err": math.sqrt(cov[1, 1]),
                "Ea": float(b[2]), "K_q_run": float(K_q_run), "K_q_run_err": float(K_q_err),
                "chi2_dof": chi2 / dof,
            }
            print(f"  {ch} Q2<{q2c}: c2={b[1]:+.2f}+/-{math.sqrt(cov[1,1]):.2f} GeV^-2, Ea={b[2]:+.3f}, "
                  f"K_q(run)={K_q_run:+.4f}+/-{K_q_err:.4f} (chi2/dof={chi2/dof:.2f})")

    # Check also SU(2) EOMS fitted to CLS with lattice-ONLY (no exp anchor)
    # Wait: test consistency between SU(3) EOMS NNLO (exp/lat), SU(2) EOMS+CLS2024, and LLT1999/FLTY2004!
    # Also check CalLat 2018 g_A(m_pi)
    callat_res = fit_callat_gA()
    print("\n=== CalLat (2018) Nature 558, 91 g_A(m_pi) Fits ===")
    for mname, mv in callat_res.items():
        print(f"  {mname:15s}: g_A(phys)={mv['gA0']:.4f}, K_gA^q={mv['K_gA_q']:+.4f}+/-{mv['K_gA_q_err']:.4f}, chi2/dof={mv['chi2_dof']:.2f}")

    # Strange magnetic moment note from Mainz 2019 & ETMC 2020:
    # mu^s = -0.020(13) [Mainz 2019], mu^s = -0.017(4)_stat [ETMC 2020].
    # Note: this is the strange electromagnetic form factor G_M^s(0) (derivative wrt e_s),
    # NOT directly d mu / d ln m_s (which comes from kaon loops + O(p^4) LECs alpha_i, beta_1, b6Dp, b6Fp).
    # However, notice how small the kaon-loop contribution is in SU(3) EOMS vs HB!

    # Recommended nucleon derivative inputs (both running and fixed!) for downstream Monte Carlo:
    # Look at the actual spread across ALL modern covariant/lattice determinations!
    kp_q_run_vals = [
        xiao_results["EOMS_NNLO_exp_SetI"]["kp_q_run"],
        xiao_results["EOMS_NNLO_exp_SetII"]["kp_q_run"],
        xiao_results["EOMS_NNLO_lat_SetI"]["kp_q_run"],
        xiao_results["EOMS_NNLO_lat_SetII"]["kp_q_run"],
        xiao_results["EOMS_NLO_SU3_exact_pn"]["kp_q_run"],
        xiao_results["EOMS_NLO_SU2_exact_pn"]["kp_q_run"],
        eoms_cls_fits["p_Q0.6"]["K_q_run"],
        eoms_cls_fits["p_Q0.7"]["K_q_run"],
        kpq_llt + K_N_q,
    ]
    kn_q_run_vals = [
        xiao_results["EOMS_NNLO_exp_SetI"]["kn_q_run"],
        xiao_results["EOMS_NNLO_exp_SetII"]["kn_q_run"],
        xiao_results["EOMS_NNLO_lat_SetI"]["kn_q_run"],
        xiao_results["EOMS_NNLO_lat_SetII"]["kn_q_run"],
        xiao_results["EOMS_NLO_SU3_exact_pn"]["kn_q_run"],
        xiao_results["EOMS_NLO_SU2_exact_pn"]["kn_q_run"],
        eoms_cls_fits["n_Q0.6"]["K_q_run"],
        eoms_cls_fits["n_Q0.7"]["K_q_run"],
        knq_llt + K_N_q,
    ]
    print("\n=== SUMMARY: Running-magneton nucleon derivatives (mu_N = e hbar / 2 M_N(X_q, X_s) c) ===")
    print(f"  kp_q(run) across 9 models: mean={np.mean(kp_q_run_vals):+.4f}, std={np.std(kp_q_run_vals):.4f}, range=[{min(kp_q_run_vals):+.4f}, {max(kp_q_run_vals):+.4f}]")
    print(f"  kn_q(run) across 9 models: mean={np.mean(kn_q_run_vals):+.4f}, std={np.std(kn_q_run_vals):.4f}, range=[{min(kn_q_run_vals):+.4f}, {max(kn_q_run_vals):+.4f}]")

    # Compare running vs fixed for p and n
    kp_q_fix_vals = [v - K_N_q for v in kp_q_run_vals]
    kn_q_fix_vals = [v - K_N_q for v in kn_q_run_vals]
    print(f"  kp_q(fix) across 9 models: mean={np.mean(kp_q_fix_vals):+.4f}, std={np.std(kp_q_fix_vals):.4f}, range=[{min(kp_q_fix_vals):+.4f}, {max(kp_q_fix_vals):+.4f}]")
    print(f"  kn_q(fix) across 9 models: mean={np.mean(kn_q_fix_vals):+.4f}, std={np.std(kn_q_fix_vals):.4f}, range=[{min(kn_q_fix_vals):+.4f}, {max(kn_q_fix_vals):+.4f}]")

    out = {
        "hadronic": {
            "sigma_piN_mainz2023_MeV": [43.7, 3.6],
            "sigma_piN_RS2023_iso_MeV": [55.9, 3.5],
            "K_N_q": [K_N_q, K_N_q_err],
            "sigma_s_mainz2023_MeV": [28.6, 9.3],
            "K_N_s": [K_N_s, K_N_s_err],
            "K_pi_q": [0.494, 0.013],
            "K_pi_s": [0.00, 0.05],
            "K_Fpi_q": [0.060, 0.015],  # covers Berengut2013 0.048(12) & NLO ChPT 0.065
            "K_Fpi_s": [0.00, 0.06],
            "K_rho_q": [0.058, 0.002],
            "K_rho_s": [0.02, 0.04],
            "K_sigma_q": [0.081, 0.007],
            "K_sigma_s": [0.01, 0.05],
            "K_gA_q_callat": callat_res,
        },
        "LLT1999_fixed": {
            "mu_p": mup0, "mu_n": mun0,
            "kp_q_fix": kpq_llt, "kn_q_fix": knq_llt,
            "kp_q_run": kpq_llt + K_N_q, "kn_q_run": knq_llt + K_N_q,
        },
        "EOMS_SU3_SU2": xiao_results,
        "CLS2024_linear_HB": cls_fits,
        "CLS2024_EOMS_O_p3": eoms_cls_fits,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "nucleon_inputs.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")

if __name__ == "__main__":
    run_all()
