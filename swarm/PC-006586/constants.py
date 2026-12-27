"""Physical constants and experimental inputs for PC-006586.

Every numerical value is traced to an opened source:
- PDG 2024 masses/widths (Phys. Rev. D 110, 030001) as cited in arXiv:2605.03021, 2509.12133, 1711.03110
- HFLAV 2024 (arXiv:2411.18639) via arXiv:2605.03021
- Belle 2022 (arXiv:2211.09833)
- Belle 2004 (arXiv:hep-ex/0410091, PRL 94, 221805 [2005]) Table I
- Belle 2003 (arXiv:hep-ex/0307021, PRD 69, 112002 [2004])
- BaBar 2015 (arXiv:1507.08303)
- Belle 2012 (arXiv:1207.6244) & BaBar 2010 (arXiv:1012.4158) via arXiv:2605.03021
- Liu et al. 2012 (arXiv:1208.4535) Tables IV, V, VI, VII, VIII
- Albaladejo et al. 2016 (arXiv:1610.06727) Table I
- Du et al. 2017 (arXiv:1712.07957) Tables I, II
- BLR 2017 (arXiv:1711.03110) Tables I, III
- BLPR 2017 (arXiv:1703.05330) FitTable & App. A
- GKPY 2011 (arXiv:1102.2183) App. A CFD tables
- Belle II 2025 (arXiv:2512.08056) Table I
"""

import numpy as np

# Conversion factors
HBAR_GEV_S = 6.582119569e-25       # GeV * s
HBARC_GEV_FM = 0.1973269804        # GeV * fm
G_F = 1.1663787e-5                 # GeV^-2
V_CB = 40.5e-3                     # nominal |V_cb| (cancels in ratios, noted explicitly)
V_CB_ERR = 1.5e-3                  # conservative spread across incl./excl.

# Lifetimes [s] (PDG 2024)
TAU_BP = 1.638e-12
TAU_B0 = 1.519e-12
TAU_RATIO_BP_B0 = 1.076            # arXiv:2605.03021 (HFLAV 2024)
TAU_RATIO_ERR = 0.004

# Meson masses [GeV] (PDG 2024)
M_BP = 5.27934
M_B0 = 5.27966
M_B_AVG = 5.2795

M_D0 = 1.86484
M_DP = 1.86966
M_D_AVG = 1.86725

M_DST0 = 2.00685
M_DSTP = 2.01026
M_DST_AVG = 2.00856

M_DS = 1.96835
M_DSST = 2.11220

M_PIP = 0.13957039
M_PI0 = 0.1349768
M_PI_AVG = 0.13804

M_KP = 0.493677
M_K0 = 0.497611
M_K_AVG = 0.49564

M_ETA = 0.547862
M_ETAP = 0.95778

M_RHO = 0.7736                     # GKPY 2011 value (used in P-wave phase)
M_RHO_ERR = 0.0009
M_OMEGA = 0.78266
GAMMA_OMEGA = 0.00868

# Excited charm resonances [GeV] (PDG 2024 & arXiv:1711.03110)
M_D1_2420 = 2.4221
M_D1_2420_ERR = 0.0006
GAMMA_D1_2420 = 0.0313
GAMMA_D1_2420_ERR = 0.0019

M_D2_2460 = 2.4611
M_D2_2460_ERR = 0.0008
GAMMA_D2_2460 = 0.0473
GAMMA_D2_2460_ERR = 0.0008

# Broad 1/2+ states as used in BLR 2017 (RPP single-BW effective params)
M_D0S_BLR = 2.318
GAMMA_D0S_BLR = 0.267
M_D1P_BLR = 2.427
GAMMA_D1P_BLR = 0.384

# Higher vector charm resonances (PDG 2024)
M_D1S_2600 = 2.623
M_D1S_2600_ERR = 0.012
GAMMA_D1S_2600 = 0.141
GAMMA_D1S_2600_ERR = 0.030

M_D1S_2760 = 2.781
M_D1S_2760_ERR = 0.022
GAMMA_D1S_2760 = 0.177
GAMMA_D1S_2760_ERR = 0.038

# D* width and D* D pi coupling
GAMMA_DSTP = 83.4e-6               # GeV (PDG 2024)
BR_DSTP_D0PIP = 0.677
BR_DSTP_DPP0 = 0.307
GAMMA_DST0_RAD = 19.6e-6           # approx radiative width for D*0 (from isospin + BR(D0 gamma)=0.353)
# g_{D*Dpi}: convention difference!
#   arXiv:2509.12133 Sec. II.B quotes g_1 = 4.877 GeV with Gamma(D*+ -> D0 pi+) = g_1^2 q^3 / (2 pi M_D*^2).
#   In the PDG / charged-coupling convention Gamma = g_1^2 q^3 / (6 pi M_D*^2), g_1 = sqrt(3)*4.877 = 8.409 GeV (from PDG Gamma).
#   (d_eta_beyond_swave.py computes g1_sq directly from PDG Gamma(D*+ -> D0 pi+), so numerics are convention-independent.)
G_DST_D_PI_DIM = 4.877             # GeV, arXiv:2509.12133 Sec. II.B (2 pi M^2 normalization)
# Dimensionless HHChPT coupling g_pi (Falk & Luke 1992): Gamma(D*+ -> D0 pi+) = g^2 |p|^3 / (6 pi f_pi^2)
# with f_pi = sqrt(2) * F_pi = 0.1304 GeV (F_pi = 0.09221 GeV)
F_PI = 0.09221                     # GeV (Liu et al. 2012, F = 92.21 MeV)
f_PI_FL = np.sqrt(2.0) * F_PI      # 0.13040 GeV (Falk & Luke 1992 convention)

# Subthreshold B_c poles [GeV] for Blaschke factors (1+ axial-vector, 1- vector, 2+ tensor)
M_BC_1M = [6.329, 6.920, 7.020]    # B_c* states below (M_B + M_D)
M_BC_1P = [6.730, 6.736, 7.135, 7.142]  # axial-vector B_c(1+) states (Gustafson et al. 2023)

# eta-eta' mixing angle in quark-flavor basis (Feldmann-Kroll-Stech)
# |eta> = cos(phi_P) |eta_q> - sin(phi_P) |eta_s>, phi_P ~ 39.3 +- 3.0 deg
# Pure octet limit: sin(theta_P) = 0 -> phi_P = arctan(sqrt(2)) = 54.7356 deg -> cos(phi_P)/sqrt(2) = 1/sqrt(6)
PHI_P_DEG = 39.3
PHI_P_ERR_DEG = 3.0
PHI_P_OCTET_DEG = np.degrees(np.arctan(np.sqrt(2.0)))

# HQET / BLR 2017 (arXiv:1711.03110) parameters
MB_QUARK = 4.71                    # GeV (m_b^1S from BLPR 2017 FitTable)
MC_QUARK = 4.71 - 3.40             # 1.31 GeV (m_b - delta m_bc from BLPR 2017 FitTable)
ALPHA_S_MU = 0.258                 # alpha_s(sqrt(m_b m_c) ~ 2.48 GeV)
LAM_BAR = 0.40                     # GeV (BLR Table I)
LAM_BAR_P = 0.80                   # GeV (3/2+ doublet)
LAM_BAR_S = 0.76                   # GeV (1/2+ doublet)

# BLR 2017 Approximation C fit (arXiv:1711.03110 Table III)
BLR_32_MEAN = np.array([0.70, -1.6, -0.5, 2.9])    # tau(1), tau', tau_hat_1, tau_hat_2
BLR_32_ERR = np.array([0.07, 0.2, 0.3, 1.4])
BLR_32_CORR = np.array([
    [1.00, -0.85,  0.53, -0.49],
    [-0.85, 1.00, -0.17,  0.086],
    [0.53, -0.17,  1.00, -0.89],
    [-0.49, 0.086, -0.89, 1.00],
])
BLR_32_COV = np.outer(BLR_32_ERR, BLR_32_ERR) * BLR_32_CORR

BLR_12_MEAN = np.array([0.70, 0.2, 0.6])           # zeta(1), zeta', zeta_hat_1
BLR_12_ERR = np.array([0.21, 1.4, 0.3])
BLR_12_CORR = np.array([
    [1.00, -0.95, -0.44],
    [-0.95, 1.00,  0.61],
    [-0.44, 0.61,  1.00],
])
BLR_12_COV = np.outer(BLR_12_ERR, BLR_12_ERR) * BLR_12_CORR

# BLPR 2017 (arXiv:1703.05330) for B -> D* l nu (FitTable "L+X+w+Q" col 6)
BLPR_G1 = 1.061
BLPR_F1 = 0.895
BLPR_RHO2 = 1.24
BLPR_CHI2_1 = -0.06
BLPR_CHI2P_1 = 0.00
BLPR_CHI3P_1 = 0.05
BLPR_ETA_1 = 0.30
BLPR_ETAP_1 = -0.05

# Experimental branching fractions and ratios (opened sources)
EXP = {
    # HFLAV 2024 via arXiv:2605.03021 Eq. (1)
    "BF_BP_D0": (0.0212, np.hypot(0.0002, 0.0006)),
    "BF_B0_DP": (0.0221, np.hypot(0.0002, 0.0006)),
    "BF_BP_DST0": (0.0553, np.hypot(0.0007, 0.0021)),
    "BF_B0_DSTP": (0.0490, np.hypot(0.0001, 0.0012)),
    # Belle 2022 ratios r_pi, r_pipi [fraction, not %] (arXiv:2211.09833 / 2605.03021)
    "r_pi_BP": (0.0678, np.hypot(0.0024, 0.0015)),
    "r_pi_B0": (0.0724, np.hypot(0.0036, 0.0012)),
    "r_pis_BP": (0.0950, np.hypot(0.0033, 0.0027)),
    "r_pis_B0": (0.1110, np.hypot(0.0048, 0.0020)),
    "r_pipi_BP": (0.0310, np.hypot(0.0026, 0.0021)),
    "r_pipi_B0": (0.0291, np.hypot(0.0037, 0.0025)),
    "r_pipis_BP": (0.0125, np.hypot(0.0027, 0.0015)),
    "r_pipis_B0": (0.0103, np.hypot(0.0043, 0.0018)),
    # Belle 2022 direct BFs (arXiv:2211.09833 macros)
    "BF_BP_D0_pipi": (0.00173, np.hypot(0.00014, 0.00013)),
    "BF_B0_DP_pipi": (0.00145, np.hypot(0.00018, 0.00013)),
    "BF_BP_DST0_pipi": (0.00070, np.hypot(0.00015, 0.00008)),
    "BF_B0_DSTP_pipi": (0.00051, np.hypot(0.00021, 0.00009)),
    # Belle 2022 exclusive D** products (arXiv:2211.09833 abstract)
    "BF_BP_D1_Dstpi": (0.00249, np.hypot(0.00023, 0.00014)),
    "BF_B0_D1_Dstpi": (0.00306, np.hypot(0.00050, 0.00028)),
    "BF_BP_D1p_Dstpi": (0.00138, np.hypot(0.00036, 0.00008)),
    "BF_B0_D1p_Dstpi": (0.00206, np.hypot(0.00068, 0.00025)),
    "BF_BP_D2_Dstpi": (0.00137, np.hypot(0.00026, 0.00009)),
    "BF_B0_D2_Dstpi": (0.00051, np.hypot(0.00040, 0.00010)),
    "BF_BP_D2_Dpi": (0.00163, np.hypot(0.00011, 0.00007)),
    "BF_B0_D2_Dpi": (0.00157, np.hypot(0.00015, 0.00005)),
    "BF_BP_D1_Dpipi": (0.00105, np.hypot(0.00011, 0.00008)),
    "BF_B0_D1_Dpipi": (0.00102, np.hypot(0.00013, 0.00009)),
    # BaBar 2015 ratios (arXiv:1507.08303 via 2605.03021)
    "r_pipi_D_BP_babar": (0.071, np.hypot(0.013, 0.008)),
    "r_pipi_D_B0_babar": (0.058, np.hypot(0.018, 0.012)),
    "r_pipis_BP_babar": (0.014, np.hypot(0.007, 0.004)),
    "r_pipis_B0_babar": (0.028, np.hypot(0.008, 0.006)),
    # Ds(*) K l nu (arXiv:2605.03021)
    "BF_BP_DsK": (3.05e-4, 1.15e-4),
    "BF_BP_DssK": (3.01e-4, 1.24e-4),
    "BF_BP_DsK_DssK_corr": -0.69,
    # arXiv:2605.03021 S-wave fit outputs (App. D & Eq. 19)
    "BF_BP_Dpi_S_2605": (1.23e-3, 0.27e-3),
    "BF_BP_Deta_S_2605": (0.56e-4, 0.26e-4),
    "BF_BP_DsK_S_2605": (1.58e-4, 0.78e-4),
    "BF_BP_Dpi_P_lt25_2605": (1.10e-3, 0.10e-3),
    "BF_BP_D2_Dpi_2605": (1.71e-3, 0.15e-3),
    # Belle II 2025 gap assumptions (arXiv:2512.08056 Table I)
    "BF_BP_Deta_BelleII": (0.0090, 0.0090),
    "BF_BP_Dsteta_BelleII": (0.0090, 0.0090),
    "BF_BP_Dpipi_BelleII": (0.0007, 0.0009),
    "BF_BP_Dstpipi_BelleII": (0.0022, 0.0010),
    # Inclusive B -> X_c l nu (Finauri & Gambino 2023 via 2605.03021)
    "BF_incl_Xc": (0.1063, 0.0015),
    # BaBar 2007 semi-inclusive fractions (arXiv:hep-ex/0703027 via 2605.03021)
    "f_D_BP": (0.227, np.hypot(0.014, 0.016)),
    "f_D_B0": (0.215, np.hypot(0.016, 0.013)),
    "f_Dst_BP": (0.582, np.hypot(0.018, 0.030)),
    "f_Dst_B0": (0.537, np.hypot(0.031, 0.036)),
    "f_Dstst_BP": (0.191, np.hypot(0.013, 0.019)),
    "f_Dstst_B0": (0.248, np.hypot(0.032, 0.030)),
    # Hadronic B -> D1/D2* pi reference modes & 90% CL upper limits:
    # Belle 2004 (arXiv:hep-ex/0410091, PRL 94, 221805 [2005]) Table I:
    #   B- -> D1^0 pi-, D1^0 -> D^0 pi+ pi- = (1.85 +- 0.29 +- 0.35 +0.0/-0.46) x 10^-4
    #   B0bar -> D1^+ pi-, D1^+ -> D^+ pi+ pi- = (0.89 +- 0.15 +- 0.17 +0.0/-0.26) x 10^-4
    "BF_Bm_D1_Dpipi_Belle04": (1.85e-4, np.hypot(0.29e-4, 0.35e-4), np.sqrt(0.29**2 + 0.35**2 + 0.46**2) * 1e-4),
    "BF_B0b_D1_Dpipi_Belle04": (0.89e-4, np.hypot(0.15e-4, 0.17e-4), np.sqrt(0.15**2 + 0.17**2 + 0.26**2) * 1e-4),
    "UL90_Bm_D1_Dstpipi_Belle04": 0.06e-4,   # N_sig < 1.2, eps = 2.2%
    "UL90_B0b_D1_Dstpipi_Belle04": 0.33e-4,  # N_sig < 12.0, eps = 3.4%
    "UL90_Bm_D2_Dstpipi_Belle04": 0.22e-4,   # N_sig < 4.4, eps = 2.2%
    "UL90_B0b_D2_Dstpipi_Belle04": 0.24e-4,  # N_sig < 9.0, eps = 3.4%
    # Belle 2003 (arXiv:hep-ex/0307021, PRD 69, 112002 [2004]):
    "BF_Bm_D1_Dstpi_Belle03": (6.8e-4, np.sqrt(0.7**2 + 1.3**2 + 0.3**2) * 1e-4),
    "BF_Bm_D2_Dpi_Belle03": (3.4e-4, np.sqrt(0.3**2 + 0.6**2 + 0.4**2) * 1e-4),
    "BF_Bm_D2_Dstpi_Belle03": (1.8e-4, np.sqrt(0.3**2 + 0.3**2 + 0.2**2) * 1e-4),
    # PDG 2024 world averages (PRD 110, 030001 [2024]):
    "BF_Bm_D1_Dstpi_PDG24": (7.4e-4, 1.0e-4),       # LHCb 20D + Belle 04D
    "BF_Bm_D2_Dpi_PDG24": (3.56e-4, 0.24e-4),       # LHCb 16AH + BaBar 09AB + Belle 04D
    "BF_Bm_D2_Dstpi_PDG24": (1.98e-4, 0.30e-4),     # LHCb 20D + Belle 04D
    "BF_B0b_D2_Dpi_PDG24": (2.38e-4, 0.16e-4),      # LHCb 15Y + Belle 07
    "R_D2_Dpi_over_Dstpi_PDG24": (1.52, 0.14),      # PDG 2024 Gamma(D pi-)/Gamma(D* pi-)
}

# Note on D1(2420)0 decay ratio Gamma(D*+ pi-) / Gamma(D0 pi+ pi-):
#   Belle 2022 semileptonic B+ (arXiv:2211.09833): 0.249/0.105 = 2.37 +- 0.40  (B0: 0.306/0.102 = 3.00 +- 0.73)
#   Belle 2003/2004 hadronic B- (hep-ex/0307021, 0410091): 6.8/1.85 = 3.68 +1.53/-1.21
#   (All-charge ratio D*pi / Dpipi with s1=3/2, s2=9/4 gives 2.45 in hadronic vs 1.58 in B+ semileptonic.)
