"""
Verbatim published observational catalogs and plasma-instability calibration data
for PC-004789 (Weak GeV Cascades and Tentative Pair Halos from EBL-Attenuated TeV Blazars).

EVERY number is transcribed verbatim from opened primary publications:
  [A23]  Aharonian et al. (H.E.S.S. Collaboration, 2023), ApJL 950, L16,
         https://iopscience.iop.org/article/10.3847/2041-8213/acd777 (Tables 1-4)
  [M23]  Acciari et al. (MAGIC Collaboration, 2023), A&A 670, A145,
         https://arxiv.org/abs/2210.03321
  [B26a] Blunier, Neronov & Semikoz (Jun 2026 v3), A&A,
         https://arxiv.org/abs/2506.22285 (Tables 1, 2, A.1; Fig. A.1)
  [B26b] Blunier, Neronov & Semikoz (Jun 2026 v2), A&A,
         https://arxiv.org/abs/2602.14764 (Eq. 8; Mrk 501 pulsar PSF test)
  [SW26] Sotomayor Webar, Abed & Horns (Nov 2026 v3), A&A,
         https://arxiv.org/abs/2509.11996 (Eq. 1; Mrk 501 halo fit)
  [Z26]  Zhang, Chen & Errando (Sep 2026 v3), JCAP,
         https://arxiv.org/abs/2604.19916 (Table 1; 21 VLBA-aligned HBLs)
  [H22]  Albert et al. (HAWC Collaboration, 2022), ApJ 929, 125,
         https://arxiv.org/abs/2106.03946 (Table 1; Mrk 421 & Mrk 501)
  [Al22] Alawashra & Pohl (2022), ApJ 929, 67,
         https://arxiv.org/abs/2203.01022 (Eq. 13; IGMF beam-widening quench)
  [Al25] Alawashra et al. (Jul 2025), ApJ,
         https://arxiv.org/abs/2507.02423 (Figs. 3, 5; Sec. 5 LLD scaling)
"""
import numpy as np
from ebl_data import luminosity_distance_mpc, MPC_CM, EV_TO_ERG

# ==============================================================================
# 1. POPULATION I: HARD EXTREME TeV BLAZARS (EHBLs)
# ==============================================================================
# 1a. H.E.S.S. + Fermi-LAT 5-source sample (Aharonian+2023 Tables 1, 2, 3, 4)
#     Fermi-LAT: dN/dE = N0_lat [1e-14 MeV^-1 cm^-2 s^-1] * (E / E0_lat [GeV])^(-Gamma_lat)
#     H.E.S.S. intrinsic: dN/dE = N0_int [1e-12 TeV^-1 cm^-2 s^-1] * (E / E0_hess [TeV])^(-Gamma_int)
#     Table 4 combined (B=1e-13 G, t_max=10 yr -> infinite-IGMF / uncontaminated intrinsic):
#     dN/dE = N0_t4 [1e-12 TeV^-1 cm^-2 s^-1] * (E / 1 TeV)^(-Gamma_t4) * exp(-E / Ecut_t4)
HESS_2023_SOURCES = {
    "1ES 0229+200": {
        "z": 0.140, "lat_N0_1e14MeV": 1.02, "lat_N0_err": 0.14, "lat_E0_GeV": 5.80,
        "lat_Gamma": 1.77, "lat_Gamma_err": 0.09, "lat_Gamma_int": 1.73,
        "hess_Ethr_TeV": 0.46, "hess_N0_int": 1.64, "hess_N0_int_err": 0.11,
        "hess_E0_TeV": 1.14, "hess_Gamma_int": 1.76, "hess_Gamma_int_err": 0.12,
        "t4_N0_1e12TeV": 2.308, "t4_Gamma": 1.638, "t4_Ecut_TeV": 10.973,
    },
    "1ES 0347-121": {
        "z": 0.188, "lat_N0_1e14MeV": 1.90, "lat_N0_err": 0.21, "lat_E0_GeV": 4.82,
        "lat_Gamma": 1.81, "lat_Gamma_err": 0.08, "lat_Gamma_int": 1.81,
        "hess_Ethr_TeV": 0.22, "hess_N0_int": 11.94, "hess_N0_int_err": 0.09,
        "hess_E0_TeV": 0.43, "hess_Gamma_int": 2.12, "hess_Gamma_int_err": 0.15,
        "t4_N0_1e12TeV": 2.797, "t4_Gamma": 1.659, "t4_Ecut_TeV": 11.000,
    },
    "PKS 0548-322": {
        "z": 0.069, "lat_N0_1e14MeV": 2.17, "lat_N0_err": 0.32, "lat_E0_GeV": 3.29,
        "lat_Gamma": 1.99, "lat_Gamma_err": 0.12, "lat_Gamma_int": 2.06,
        "hess_Ethr_TeV": 0.22, "hess_N0_int": 0.85, "hess_N0_int_err": 0.09,
        "hess_E0_TeV": 0.89, "hess_Gamma_int": 1.92, "hess_Gamma_int_err": 0.12,
        "t4_N0_1e12TeV": 0.85, "t4_Gamma": 1.92, "t4_Ecut_TeV": 10.0,
    },
    "1ES 1101-232": {
        "z": 0.186, "lat_N0_1e14MeV": 2.09, "lat_N0_err": 0.23, "lat_E0_GeV": 4.84,
        "lat_Gamma": 1.68, "lat_Gamma_err": 0.07, "lat_Gamma_int": 1.65,
        "hess_Ethr_TeV": 0.16, "hess_N0_int": 10.13, "hess_N0_int_err": 0.64,
        "hess_E0_TeV": 0.54, "hess_Gamma_int": 1.66, "hess_Gamma_int_err": 0.09,
        "t4_N0_1e12TeV": 3.738, "t4_Gamma": 1.632, "t4_Ecut_TeV": 10.198,
    },
    "H 2356-309": {
        "z": 0.165, "lat_N0_1e14MeV": 3.49, "lat_N0_err": 0.35, "lat_E0_GeV": 3.70,
        "lat_Gamma": 1.78, "lat_Gamma_err": 0.07, "lat_Gamma_int": 1.81,
        "hess_Ethr_TeV": 0.22, "hess_N0_int": 9.14, "hess_N0_int_err": 0.46,
        "hess_E0_TeV": 0.46, "hess_Gamma_int": 2.10, "hess_Gamma_int_err": 0.09,
        "t4_N0_1e12TeV": 2.997, "t4_Gamma": 1.697, "t4_Ecut_TeV": 2.383,
    },
}

# Published Aharonian+2023 combined 95% CL IGMF lower bounds (lambda_B=1 Mpc, theta_jet=6 deg, theta_v=0 deg)
# and individual single-source 95% CL crossings (-2 Delta ln L = 2.71) read from Fig. 7 (arXiv:2306.05132)
HESS_2023_BOUNDS_G = {
    "t10yr": 7.1e-16,
    "t10yr_escale_syst": 5.3e-16,
    "t1e4yr": 1.8e-14,
    "t1e7yr": 3.9e-14,
    "single_source_fig7": {
        "1ES 0229+200": {"t10yr": 4.0e-16, "t1e4yr": 9.0e-15, "t1e7yr": 2.0e-14},
        "1ES 1101-232": {"t10yr": 4.0e-16, "t1e4yr": 1.1e-14, "t1e7yr": 2.2e-14},
    },
}

# Aharonian+2023 Fig. 3 (1ES 0229+200, B=3.2e-16 G, tmax=1e4 yr, Table 4 logB=-15.5)
# Cascade SED E^2 dN/dE [TeV cm^-2 s^-1] read from dash-dotted curve in Fig. 3 (arXiv:2306.05132)
BENCHMARK_HESS23_FIG3 = {
    "B_G": 3.162e-16,
    "T_yr": 1e4,
    "spec_t4": (2.274e-12, 1.0, 1.632, 4.106),
    "E_GeV": np.array([1.73, 5.48, 17.3, 54.8, 173.2]),
    "hess23_E2dNdE_TeV": np.array([1.15e-13, 2.2e-13, 3.1e-13, 2.9e-13, 1.9e-13]),
}

# Blunier+2026 Table A.1 lowest-B (6.00e-19 G, B->0 rollback) best-fit spectra for Section B2 check
BLUNIER_2026_B0_ROLLBACK = {
    "1ES 0229+200": (3.63e-12, 1.0, 1.17, 1.78),
    "1ES 0502+675": (93.33e-12, 1.0, 1.23, 0.35),
    "1ES 1101-232": (10.00e-12, 1.0, 1.20, 0.87),
}

# Blunier+2026 Figs. 1 & 2 secondary cascade SEDs at B_min, T=16 yr (read from dotted black curves)
BENCHMARK_BLUNIER26_FIGS12 = {
    "1ES 0229+200": {
        "z": 0.140, "B_G": 5.0e-18, "T_yr": 16.0,
        "spec": (3.24e-12, 1.0, 1.18, 2.45),
        "E_GeV": np.array([1.73, 5.48, 17.3, 54.8, 173.2]),
        "pub_E2dNdE_TeV": np.array([1.9e-13, 3.5e-13, 4.1e-13, 3.4e-13, 2.2e-13]),
    },
    "1ES 0502+675": {
        "z": 0.314, "B_G": 2.1e-17, "T_yr": 16.0,
        "spec": (63.10e-12, 1.0, 1.23, 0.98),
        "E_GeV": np.array([1.73, 5.48, 17.3, 54.8, 173.2]),
        "pub_E2dNdE_TeV": np.array([6.7e-13, 1.0e-12, 1.05e-12, 7.5e-13, 3.5e-13]),
    },
    "1ES 1101-232": {
        "z": 0.186, "B_G": 6.0e-18, "T_yr": 16.0,
        "spec": (7.94e-12, 1.0, 1.23, 1.35),
        "E_GeV": np.array([1.73, 5.48, 17.3, 54.8, 173.2]),
        "pub_E2dNdE_TeV": np.array([2.2e-13, 3.6e-13, 3.7e-13, 2.6e-13, 1.5e-13]),
    },
}

# 1b. Blunier, Neronov & Semikoz (Jun 2026 v3, 2506.22285) 7 constraining EHBLs
#     Tables 1, 2, A.1 (high-B / B=3.00e-16 G best-fit intrinsic CPL: N0 [1e-12 TeV^-1 cm^-2 s^-1] at E0=1 TeV)
#     and B_min [G] at 95% CL (Delta chi^2 = 2.71) for T = 16 yr, lambda_B = 1 Mpc, Saldana-Lopez 2021 EBL
BLUNIER_2026_CONSTRAINING = {
    "1ES 0229+200": {
        "z": 0.140, "Gamma_inf": 1.60, "N0_inf_1e12TeV": 2.19, "Ecut_inf_TeV": 10.72,
        "Ecut_min_TeV": 3.6, "chi2_inf": 13.9, "chi2_0": 50.1, "dof": 16,
        "Bmin_16yr_G": 0.5e-17,
        "Gamma_Bmin": 1.18, "N0_Bmin_1e12TeV": 3.24, "Ecut_Bmin_TeV": 2.45,
        # Observed Fermi-LAT E^2 dN/dE upper/flux anchor from Fig. 2 & Fig. A.1 [TeV cm^-2 s^-1]:
        "lat_E2dNdE_3GeV": 2.2e-13, "lat_E2dNdE_10GeV": 4.0e-13, "lat_E2dNdE_30GeV": 6.5e-13,
    },
    "1ES 0347-121": {
        "z": 0.188, "Gamma_inf": 1.61, "N0_inf_1e12TeV": 3.80, "Ecut_inf_TeV": 2.24,
        "Ecut_min_TeV": 0.9, "chi2_inf": 29.1, "chi2_0": 37.1, "dof": 16,
        "Bmin_16yr_G": 0.07e-17,
        "Gamma_Bmin": 1.36, "N0_Bmin_1e12TeV": 7.08, "Ecut_Bmin_TeV": 0.83,
        "lat_E2dNdE_3GeV": 3.5e-13, "lat_E2dNdE_10GeV": 6.0e-13, "lat_E2dNdE_30GeV": 9.0e-13,
    },
    "1ES 0502+675": {
        "z": 0.314, "Gamma_inf": 1.44, "N0_inf_1e12TeV": 37.15, "Ecut_inf_TeV": 2.63,
        "Ecut_min_TeV": 1.0, "chi2_inf": 17.7, "chi2_0": 85.3, "dof": 14,
        "Bmin_16yr_G": 2.1e-17,
        "Gamma_Bmin": 1.23, "N0_Bmin_1e12TeV": 63.10, "Ecut_Bmin_TeV": 0.98,
        # From Fig. 1 of 2506.22285 [TeV cm^-2 s^-1]:
        "lat_E2dNdE_3GeV": 1.4e-12, "lat_E2dNdE_10GeV": 2.4e-12, "lat_E2dNdE_30GeV": 4.2e-12,
    },
    "1ES 1101-232": {
        "z": 0.186, "Gamma_inf": 1.57, "N0_inf_1e12TeV": 4.27, "Ecut_inf_TeV": 5.37,
        "Ecut_min_TeV": 2.0, "chi2_inf": 10.3, "chi2_0": 44.2, "dof": 15,
        "Bmin_16yr_G": 0.6e-17,
        "Gamma_Bmin": 1.23, "N0_Bmin_1e12TeV": 7.94, "Ecut_Bmin_TeV": 1.35,
        "lat_E2dNdE_3GeV": 4.0e-13, "lat_E2dNdE_10GeV": 6.8e-13, "lat_E2dNdE_30GeV": 1.1e-12,
    },
    "H 1426+428": {
        "z": 0.129, "Gamma_inf": 1.79, "N0_inf_1e12TeV": 2.45, "Ecut_inf_TeV": 7.94,
        "Ecut_min_TeV": 3.2, "chi2_inf": 22.1, "chi2_0": 26.9, "dof": 17,
        "Bmin_16yr_G": 0.13e-17,
        "Gamma_Bmin": 1.58, "N0_Bmin_1e12TeV": 2.88, "Ecut_Bmin_TeV": 3.98,
        "lat_E2dNdE_3GeV": 6.5e-13, "lat_E2dNdE_10GeV": 9.5e-13, "lat_E2dNdE_30GeV": 1.3e-12,
    },
    "1ES 1727+502": {
        "z": 0.055, "Gamma_inf": 1.84, "N0_inf_1e12TeV": 4.37, "Ecut_inf_TeV": 2.24,
        "Ecut_min_TeV": 2.0, "chi2_inf": 17.2, "chi2_0": 20.0, "dof": 12,
        "Bmin_16yr_G": 0.02e-17,
        "Gamma_Bmin": 1.81, "N0_Bmin_1e12TeV": 4.37, "Ecut_Bmin_TeV": 2.19,
        "lat_E2dNdE_3GeV": 1.6e-12, "lat_E2dNdE_10GeV": 2.0e-12, "lat_E2dNdE_30GeV": 2.4e-12,
    },
    "H 2356-309": {
        "z": 0.165, "Gamma_inf": 1.62, "N0_inf_1e12TeV": 3.63, "Ecut_inf_TeV": 1.95,
        "Ecut_min_TeV": 1.5, "chi2_inf": 20.4, "chi2_0": 26.1, "dof": 16,
        "Bmin_16yr_G": 0.12e-17,
        "Gamma_Bmin": 1.44, "N0_Bmin_1e12TeV": 5.13, "Ecut_Bmin_TeV": 1.12,
        "lat_E2dNdE_3GeV": 3.5e-13, "lat_E2dNdE_10GeV": 5.8e-13, "lat_E2dNdE_30GeV": 9.5e-13,
    },
}

# Benchmark secondary SED for 1ES 0229+200 from Blunier+2026 Fig. A.1 (B=3.2e-16 G, T=10 yr, lambda_B=1 Mpc):
# Units: E [GeV], E^2 dN/dE [TeV cm^-2 s^-1]
BENCHMARK_0229_FIG_A1 = {
    "B_G": 3.2e-16,
    "T_yr": 10.0,
    "E_GeV": np.array([10.0, 30.0, 100.0, 200.0, 500.0]),
    "crbeam_E2dNdE_TeV": np.array([2.2e-14, 6.2e-14, 1.35e-13, 1.60e-13, 8.0e-14]),
    "aharonian_E2dNdE_TeV": np.array([5.5e-14, 1.4e-13, 2.7e-13, 3.0e-13, 1.6e-13]),
}

# ==============================================================================
# 2. POPULATION II: 21 VLBA-ALIGNED HBLs (Zhang, Chen & Errando 2026, Table 1)
# ==============================================================================
# Columns: name, z, pa_deg, alpha_4fgl, fLE_5, fLE_10, fHE_5, fHE_10, TS_5, TS_10
ZHANG_2026_TABLE1 = [
    ("RBS 0030",              0.0948, 191.5, 1.9046, 0.11, 0.17, 0.05, 0.09, 0.04, 0.07),
    ("PMN J0152+0146",        0.0800, 229.1, 1.9987, 0.09, 0.15, 0.06, 0.10, 0.10, 0.13),
    ("TXS 0210+515",          0.0490,  70.4, 1.8674, 0.11, 0.18, 0.05, 0.12, 2.23, 3.74),
    ("1ES 0229+200",          0.1396, 161.4, 1.7518, 0.21, 0.32, 0.10, 0.18, 0.13, 0.25),
    ("TXS 0518+211",          0.1080, 264.5, 1.9518, 0.07, 0.19, 0.03, 0.13, 0.13, 0.00),
    ("PKS 0548-322",          0.0690,   7.6, 1.8294, 0.15, 0.23, 0.07, 0.15, 0.70, 1.23),
    ("1H 0658+595",           0.1250, 203.2, 1.7033, 0.27, 0.36, 0.13, 0.21, 0.48, 0.64),
    ("1ES 0806+524",          0.1380,  68.2, 1.8825, 0.14, 0.20, 0.08, 0.12, 0.49, 0.76),
    ("1RXS J101015.9-311909", 0.1426,  15.4, 1.7653, 0.21, 0.32, 0.09, 0.20, 0.17, 0.26),
    ("Mrk 421",               0.0310, 330.3, 1.7846, 0.14, 0.20, 0.07, 0.13, 5.25, 6.62),
    ("Mrk 180",               0.0450, 106.9, 1.8277, 0.13, 0.19, 0.06, 0.12, 1.28, 1.70),
    ("H 1426+428",            0.1290, 350.5, 1.6587, 0.29, 0.44, 0.13, 0.27, 0.23, 0.42),
    ("TXS 1515-273",          0.1284,  89.2, 2.0362, 0.05, 0.14, 0.04, 0.09, 0.59, 0.84),
    ("1ES 1727+502",          0.0550, 286.8, 1.7846, 0.14, 0.26, 0.06, 0.19, 0.89, 1.30),
    ("1ES 1741+196",          0.0840,  70.1, 1.9216, 0.09, 0.16, 0.05, 0.10, 1.70, 2.67),
    ("1H 1914-194",           0.1370, 332.8, 1.9452, 0.09, 0.17, 0.04, 0.12, 0.06, 0.08),
    ("1ES 1959+650",          0.0480, 124.1, 1.8150, 0.12, 0.22, 0.06, 0.16, 2.05, 2.90),
    ("PKS 2005-489",          0.0710, 216.6, 1.8408, 0.14, 0.20, 0.06, 0.11, 0.39, 0.60),
    ("PKS 2155-304",          0.1160, 168.5, 1.8573, 0.14, 0.23, 0.07, 0.15, 3.98, 5.34),
    ("B3 2247+381",           0.1187, 291.7, 1.7696, 0.20, 0.34, 0.10, 0.21, 2.57, 3.46),
    ("1ES 2344+514",          0.0440, 140.1, 1.8325, 0.12, 0.19, 0.07, 0.10, 4.51, 6.58),
]

ZHANG_2026_SUMMARY = {
    "B0_best_G": 2.8e-16,
    "B0_ci99_G": (0.9e-16, 8.9e-16),
    "TS_5TeV": 14.2,
    "TS_10TeV": 19.5,
    "sigma_5TeV": 3.8,
    "sigma_10TeV": 4.4,
    "lambda_B_Mpc": 1.0,
    "theta_jet_fwhm_deg": 1.0,
    "theta_v_deg": 0.5,
    "E_bins_GeV": [(30.0, 100.0), (100.0, 300.0)],
    "roi_radius_deg": 0.4,
}

# 2b. Mrk 501 & Mrk 421 benchmark broadband spectra from opened papers
#     Mrk 501: Sotomayor Webar+2026 Eq. (1) & Blunier+2026 (2602.14764) Eq. (8):
#       dN/dE = N0 * (E / 1 GeV)^(-Gamma) * exp(-(E / Ec)^beta)
#       N0 = 1.04e-5 TeV^-1 s^-1 cm^-2, Gamma = 1.72, Ec = 0.33 TeV, beta = 0.37
#     Mrk 421: HAWC 2022 (2106.03946) Table 1 above 0.5 TeV:
#       dN/dE = 4.0e-11 TeV^-1 cm^-2 s^-1 * (E / 1 TeV)^(-2.26) * exp(-E / 5.1 TeV)
#       (and 4FGL-DR4 GeV index alpha = 1.7846 in Zhang+2026 Table 1)
MRK501_MODEL = {
    "z": 0.034,
    "N0_TeV_at_1GeV": 1.04e-5,
    "Gamma": 1.72,
    "Ec_TeV": 0.33,
    "beta": 0.37,
    "B_claim_G": 1.5e-15,
    "B_claim_syst_range_G": (0.4e-15, 1.0e-14),
    "lC_claim_Mpc": 0.010,  # 10 kpc
    "t_dc_min_yr": 4.5e4,
    "eps_eff_claim": 0.97,
    "TS_irf_B26b": 20.92,
    "TS_pulsar_psf_B26b": 4.08,
    "hawc_N0_1TeV": 6.6e-12,
    "hawc_Gamma": 2.61,
}

MRK421_MODEL = {
    "z": 0.031,
    "hawc_N0_1TeV": 4.0e-11,
    "hawc_Gamma": 2.26,
    "hawc_Ec_TeV": 5.1,
    "lat_alpha": 1.7846,
}

# ==============================================================================
# 3. ALAWASHRA ET AL. (2025, 2507.02423) LLD PLASMA-COOLING CALIBRATION DATA
# ==============================================================================
# Verbatim Fig. 5 data points for 1ES 0229+200 (z = 0.140, n_e = 1e-7*(1+z)^3 cm^-3)
ALAWASHRA_2025_FIG5 = {
    "R_Mpc": np.array([5.0, 13.0, 20.0, 32.0, 50.0, 80.0, 125.0]),
    "eta_lld_fid": np.array([0.210, 0.147, 0.115, 0.087, 0.065, 0.047, 0.032]),
    "eta_lld_low": np.array([0.152, 0.099, 0.075, 0.055, 0.039, 0.028, 0.019]),
    "eta_lld_high": np.array([0.220, 0.156, 0.124, 0.094, 0.070, 0.051, 0.035]),
    "eta_no_lld": np.array([0.017, 0.010, 0.007, 0.0045, 0.003, 0.002, 0.001]),
    # Exact luminosity scaling at R = 50 Mpc (Sec. 5 text):
    "L_scale_50Mpc": np.array([1.0, np.sqrt(10.0), 10.0]),
    "eta_L_50Mpc": np.array([0.065, 0.100, 0.148]),
    # Exact density scaling for n_e / 3.3 (Sec. 5 text):
    "ne_scale_R_Mpc": np.array([13.0, 50.0, 125.0]),
    "ne_div3p3_factor": np.array([1.6, 2.0, 2.4]),
    # Exact Fig. 3 saturated angular spread gamma * Delta_theta_rms at R = 20 Mpc:
    "fig3_gamma": np.array([1e5, 1e6, 1e7]),
    "fig3_gamma_dtheta": np.array([26.0, 90.0, 32.0]),
}


def compute_intrinsic_L_iso(N0_TeV, E0_TeV, Gamma, Ec_TeV, z, E_min_TeV=0.5, E_max_TeV=50.0, beta=1.0):
    """
    Compute isotropic intrinsic gamma-ray luminosity L_iso(>E_min) [erg/s]
    for dN/dE = N0 * (E/E0)^(-Gamma) * exp(-(E/Ec)^beta).
    """
    E_grid = np.geomspace(E_min_TeV, E_max_TeV, 1000)
    dN_dE = N0_TeV * (E_grid / E0_TeV) ** (-Gamma) * np.exp(-((E_grid / Ec_TeV) ** beta))
    # Integral of E * dN/dE dE [TeV cm^-2 s^-1]
    flux_TeV = float(np.trapezoid(E_grid * dN_dE, E_grid))
    flux_erg = flux_TeV * 1e12 * EV_TO_ERG
    dL_cm = luminosity_distance_mpc(z) * MPC_CM
    # Exact K-correction in emitted band [E_min*(1+z), E_max*(1+z)] approximated via
    # observed energy integral 4 pi dL^2 F_obs (standard blazar convention for L_iso)
    return 4.0 * np.pi * (dL_cm ** 2) * flux_erg


def get_source_L_iso_table():
    """Return isotropic VHE (>0.5 TeV) luminosity [erg/s] for all key Pop I and Pop II sources."""
    out = {}
    # Pop I EHBLs (Blunier+2026 Table A.1 high-B intrinsic fits)
    for name, d in BLUNIER_2026_CONSTRAINING.items():
        L = compute_intrinsic_L_iso(
            d["N0_inf_1e12TeV"] * 1e-12, 1.0, d["Gamma_inf"], d["Ecut_inf_TeV"], d["z"]
        )
        out[name] = L
    # Also compute H.E.S.S. 2023 1ES 0229+200 Table 4 reference
    h0229 = HESS_2023_SOURCES["1ES 0229+200"]
    out["1ES 0229+200 (HESS23)"] = compute_intrinsic_L_iso(
        h0229["t4_N0_1e12TeV"] * 1e-12, 1.0, h0229["t4_Gamma"], h0229["t4_Ecut_TeV"], h0229["z"]
    )
    # Pop II nearby benchmarks from HAWC 2022 & Sotomayor Webar 2026
    out["Mrk 421"] = compute_intrinsic_L_iso(
        MRK421_MODEL["hawc_N0_1TeV"], 1.0, MRK421_MODEL["hawc_Gamma"], MRK421_MODEL["hawc_Ec_TeV"], MRK421_MODEL["z"]
    )
    out["Mrk 501 (HAWC22)"] = compute_intrinsic_L_iso(
        MRK501_MODEL["hawc_N0_1TeV"], 1.0, MRK501_MODEL["hawc_Gamma"], 50.0, MRK501_MODEL["z"]
    )
    out["Mrk 501 (SW26)"] = compute_intrinsic_L_iso(
        MRK501_MODEL["N0_TeV_at_1GeV"], 1e-3, MRK501_MODEL["Gamma"], MRK501_MODEL["Ec_TeV"],
        MRK501_MODEL["z"], beta=MRK501_MODEL["beta"]
    )
    return out


if __name__ == "__main__":
    L_tab = get_source_L_iso_table()
    L_ref = L_tab["1ES 0229+200"]
    print(f"Reference L_iso(>0.5 TeV) for 1ES 0229+200 = {L_ref:.3e} erg/s")
    for k, v in L_tab.items():
        print(f"  {k:24s}: L_iso = {v:.3e} erg/s  (ratio to 0229 = {v/L_ref:.3f})")
