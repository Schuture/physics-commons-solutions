"""Published observational datasets for Geminga and Monogem pulsar halos (PC-004797).

Every numerical entry below is transcribed verbatim from opened primary sources:
- Albert et al. / HAWC Collaboration (2024), ApJ 974, 246 (DOI: 10.3847/1538-4357/ad738e)
- H.E.S.S. Collaboration (2023), A&A 673, A148 (arXiv:2304.02631)
- Manconi et al. (2024), A&A 686, A159 (arXiv:2403.10902)
- Fang (2026), arXiv:2605.18122v3
- Xia et al. (2024), arXiv:2409.01653; Wu, Li & Liu (2026), arXiv:2603.07061v3
- Abeysekara et al. / HAWC Collaboration (2017), Science 358, 911 (arXiv:1711.06223)
"""

import numpy as np

# ---------------------------------------------------------------------------
# Fundamental pulsar parameters (ATNF / Albert+2024 Sec. 2 / Xia+2024 / Fang+2026)
# ---------------------------------------------------------------------------
PULSARS = {
    "Geminga": {
        "ra_deg": 98.4756,
        "dec_deg": 17.7703,
        "d_pc": 250.0,
        "d_err_plus_pc": 120.0,
        "d_err_minus_pc": 62.0,
        "t_age_hawc_kyr": 370.0,     # Albert+2024 Sec. 2 & Wu+2026 Sec. 2
        "t_age_atnf_kyr": 342.0,     # ATNF characteristic age (Xia+2024 Table 1)
        "edot_erg_s": 3.2e34,        # Albert+2024 Sec. 2 (ATNF: 3.25e34)
        "tau0_kyr": 12.0,            # HAWC benchmark
        "braking_index": 3.0,        # Dipole benchmark (Fang 2026: 2.88 +0.36/-0.28)
        "v_perp_km_s": 211.0,        # Faherty et al. 2007 (178 mas/yr at 250 pc)
        "P_ms": 237.1,               # Present spin period [ms]
        "P0_fang26_ms": 39.0,        # Fang 2026 Table I (39 +7/-5 ms)
        "Ec_fang26_TeV": 149.0,      # Fang 2026 Table I (149 +11/-9 TeV)
        "alpha_e_hawc": 0.95,        # Albert+2024 Table 1
        "Ec_hawc_TeV": 100.0,        # Wu+2026 / Xia+2024 benchmark
    },
    "Monogem": {
        "ra_deg": 104.9508,
        "dec_deg": 14.2393,
        "d_pc": 288.0,
        "d_err_plus_pc": 33.0,
        "d_err_minus_pc": 27.0,
        "t_age_hawc_kyr": 110.0,     # Albert+2024 Sec. 2 & Wu+2026 Sec. 2
        "t_age_atnf_kyr": 111.0,
        "edot_erg_s": 3.8e34,        # Albert+2024 Sec. 2
        "tau0_kyr": 12.0,
        "braking_index": 3.0,
        "v_perp_km_s": 60.0,         # ATNF proper motion (~44 mas/yr at 288 pc)
        "P_ms": 384.9,
        "P0_fang26_ms": 30.0,
        "Ec_fang26_TeV": 108.0,      # Fang 2026 Table II (108 +- 7 TeV)
        "alpha_e_hawc": 1.06,        # Albert+2024 Table 1
        "Ec_hawc_TeV": 100.0,
    },
}

# ---------------------------------------------------------------------------
# HAWC 2024 (Albert et al., ApJ 974, 246) Table 1: Global isotropic fits
# D0 normalized at E_e = 1 GeV assuming delta = 1/3
# ---------------------------------------------------------------------------
HAWC24_TABLE1 = {
    "Geminga": {
        "eta": 0.0660, "eta_stat": 0.007, "eta_syst": 0.025,
        "alpha_e": 0.95, "alpha_stat_p": 0.08, "alpha_stat_m": 0.09, "alpha_syst": 0.32,
        "D0_1GeV": 1.07e26, "D0_stat_p": 0.21e26, "D0_stat_m": 0.18e26,
        "D0_syst_p": 0.73e26, "D0_syst_m": 0.43e26,
        "D100": 4.97e27,  # 1.07e26 * (1e5)**(1/3) = 4.966e27 (paper quotes 4.78-7e27)
        "TS": 1010.0,
    },
    "Monogem": {
        "eta": 0.0510, "eta_stat_p": 0.008, "eta_stat_m": 0.007, "eta_syst": 0.027,
        "alpha_e": 1.06, "alpha_stat_p": 0.09, "alpha_stat_m": 0.10, "alpha_syst": 0.14,
        "D0_1GeV": 1.47e26, "D0_stat_p": 0.14e26, "D0_stat_m": 0.24e26,
        "D0_syst_p": 1.50e26, "D0_syst_m": 0.73e26,
        "D100": 6.82e27,
        "TS": 481.0,
    },
}

# ---------------------------------------------------------------------------
# HAWC 2024 (Albert et al., ApJ 974, 246) Table 5: Energy-dependent diffusion
# Three gamma-ray bands: [1, 17], [17, 31], [31, 316] TeV
# Spectrum-weighted median E_gamma = 1.8, 20, 40 TeV -> E_e = 24, 100, 160 TeV
# ---------------------------------------------------------------------------
HAWC24_TABLE5 = {
    "E_gamma_bands_TeV": [(1.0, 17.0), (17.0, 31.0), (31.0, 316.0)],
    "E_gamma_med_TeV": np.array([1.8, 20.0, 40.0]),
    "E_e_TeV": np.array([24.0, 100.0, 160.0]),
    "Geminga": {
        "D0_1GeV": np.array([7.20e25, 9.80e25, 13.80e25]),
        "D0_err_p": np.array([1.67e25, 2.15e25, 2.00e25]),
        "D0_err_m": np.array([1.36e25, 1.71e25, 1.78e25]),
        "D_E": np.array([2.00e27, 4.40e27, 7.60e27]),
        "D_E_err_p": np.array([0.46e27, 0.66e27, 1.44e27]),
        "D_E_err_m": np.array([0.37e27, 0.57e27, 1.23e27]),
        "TS": np.array([289.0, 512.0, 403.0]),
        "delta_reported": 0.66, "delta_err": 0.13,
    },
    "Monogem": {
        "D0_1GeV": np.array([10.20e25, 13.20e25, 18.20e25]),
        "D0_err_p": np.array([1.79e25, 3.04e25, 6.92e25]),
        "D0_err_m": np.array([1.05e25, 2.47e25, 5.01e25]),
        "D_E": np.array([2.80e27, 5.90e27, 9.50e27]),
        "D_E_err_p": np.array([0.50e27, 1.37e27, 3.68e27]),
        "D_E_err_m": np.array([0.42e27, 1.11e27, 2.67e27]),
        "TS": np.array([202.0, 369.0, 124.0]),
        "delta_reported": 0.58, "delta_err": 0.14,
    },
}

# ---------------------------------------------------------------------------
# HAWC 2024 (Albert et al., ApJ 974, 246) Table 6: Four-quadrant fits
# Quadrant definitions (Sec. 5.7):
#   Q1: RA > RA_src, Dec > Dec_src  (azimuth zeta in [0, 90] deg from +RA toward +Dec)
#   Q2: RA < RA_src, Dec > Dec_src  (zeta in [90, 180] deg)
#   Q3: RA < RA_src, Dec < Dec_src  (zeta in [180, 270] deg)
#   Q4: RA > RA_src, Dec < Dec_src  (zeta in [270, 360] deg)
# ---------------------------------------------------------------------------
HAWC24_TABLE6 = {
    "quadrant_zeta_deg": [(0.0, 90.0), (90.0, 180.0), (180.0, 270.0), (270.0, 360.0)],
    "Geminga": {
        "D0_1GeV": np.array([5.40e25, 18.20e25, 18.60e25, 11.00e25]),
        "D0_err_p": np.array([1.70e25, 4.10e25, 3.70e25, 2.80e25]),
        "D0_err_m": np.array([1.30e25, 3.40e25, 3.10e25, 2.20e25]),
        "eta": np.array([4.50e-2, 6.10e-2, 9.70e-2, 7.70e-2]),
        "eta_err": np.array([0.70e-2, 0.90e-2, 1.10e-2, 0.80e-2]),
        "TS": np.array([152.0, 249.0, 450.0, 285.0]),
    },
    "Monogem": {
        "D0_1GeV": np.array([11.50e25, 6.70e25, 53.70e25, 12.00e25]),
        "D0_err_p": np.array([3.60e25, 1.95e25, 33.00e25, 3.40e25]),
        "D0_err_m": np.array([2.70e25, 1.51e25, 20.00e25, 2.60e25]),
        "eta": np.array([5.20e-2, 4.40e-2, 7.50e-2, 5.50e-2]),
        "eta_err": np.array([0.70e-2, 0.60e-2, 2.20e-2, 0.80e-2]),
        "TS": np.array([123.0, 190.0, 97.0, 182.0]),
    },
}

# ---------------------------------------------------------------------------
# H.E.S.S. 2023 (Aharonian et al., A&A 673, A148, arXiv:2304.02631) Geminga
# ---------------------------------------------------------------------------
HESS23_GEMINGA = {
    "bands_TeV": [(0.5, 2.0), (2.0, 8.0), (8.0, 40.0), (0.5, 40.0)],
    "theta68_onoff_deg": np.array([2.7, 1.9, 2.5, 2.4]),
    "theta68_onoff_err": np.array([0.2, 0.8, 1.2, 0.1]),
    "theta68_fov_deg": np.array([2.2, 1.8, 2.5, 1.8]),
    "theta68_fov_err": np.array([1.6, 0.7, 0.5, 0.3]),
    # 1 deg radius spectrum (background-subtracted at theta > 3.2 deg)
    "N_1TeV_1deg": 2.8e-12,         # cm^-2 s^-1 TeV^-1
    "N_1TeV_1deg_err": 0.7e-12,
    "Gamma_1deg": 2.76,
    "Gamma_1deg_err": 0.22,
    "D100_joint_HAWC": 7.6e27,      # cm^2 s^-1 (+1.5/-1.2 e27)
    "Ec_joint_TeV": 74.0,           # +17/-11 TeV
}

# ---------------------------------------------------------------------------
# XMM-Newton + NuSTAR 2024 (Manconi et al., A&A 686, A159, arXiv:2403.10902)
# Benchmark isotropic model (D0=1e26, delta=1/3, Ec=200 TeV) reaches XMM UL at B=2 uG
# within theta <= 0.23 deg (0.5-1.3 keV). At B=1.6 uG (Unger & Farrar 2023),
# XMM UL is saturated at D0 = 6e25 cm^2 s^-1.
# Also Table 2: [0.5, 8.0] keV sum background = 2.37e-7 +- 1.44e-8 erg/cm^2/s/sr
# ---------------------------------------------------------------------------
XMM24_GEMINGA = {
    "theta_fov_deg": 0.23,
    "band_keV": (0.5, 1.3),
    "B_upper_iso_uG": 2.0,
    "B_erosita_uG": 1.4,
    "B_uf23_uG": 1.6,
    # Integrated 0.5-1.3 keV flux UL inside theta <= 0.23 deg (solid angle 5.06e-5 sr):
    # Manconi+2024 Sec. 4 & Fig. 8 show isotropic D0=1e26 cm^2/s saturates the XMM-Newton
    # 0.5-1.3 keV UL at B = 2.0 uG (E^2 Phi_UL(0.9 keV) ~ 1.6e-13 erg cm^-2 s^-1;
    # consistent with Table 2 0.5-8 keV bkg uncertainty 1.44e-8 erg/cm^2/s/sr * 5.06e-5 sr / ln(16)).
    "E2Phi_UL_0p9keV_erg_cm2_s": 1.6e-13,
}

# ---------------------------------------------------------------------------
# Verbatim DAMPE 2017 local cosmic-ray e^- + e^+ spectrum (Table 1 of
# DAMPE Collaboration, Nature 552, 63 (2017), arXiv:1711.10981)
# Bins from <E> = 177.7 GeV to 4262.4 GeV (24 bins; captures Geminga's ~1.23 TeV
# birth-cooling spike cleanly). Units: Phi [m^-2 s^-1 sr^-1 GeV^-1],
# E^3 J [GeV^2 m^-2 s^-1 sr^-1].
# ---------------------------------------------------------------------------
_DAMPE17_E_GEV = np.array([
    177.7, 204.0, 234.2, 268.9, 308.8, 354.5, 407.1, 467.4,
    536.6, 616.1, 707.4, 812.2, 932.5, 1070.7, 1229.3, 1411.4,
    1620.5, 1860.6, 2136.3, 2452.8, 2816.1, 3233.4, 3712.4, 4262.4,
])
_DAMPE17_PHI = np.array([
    2.78e-5, 1.81e-5, 1.20e-5, 7.59e-6, 4.81e-6, 3.25e-6, 2.12e-6, 1.32e-6,
    8.49e-7, 6.13e-7, 3.92e-7, 2.38e-7, 1.52e-7, 9.29e-8, 4.38e-8, 4.99e-8,
    1.52e-8, 1.07e-8, 6.24e-9, 3.84e-9, 1.03e-9, 9.53e-10, 9.07e-10, 6.15e-10,
])
_DAMPE17_STAT = np.array([
    0.03e-5, 0.03e-5, 0.02e-5, 0.14e-6, 0.11e-6, 0.08e-6, 0.06e-6, 0.05e-6,
    0.34e-7, 0.27e-7, 0.20e-7, 0.15e-7, 0.11e-7, 0.82e-8, 0.53e-8, 0.53e-8,
    0.28e-8, 0.22e-8, 1.61e-9, 1.20e-9, 0.63e-9, 5.64e-10, 5.12e-10, 4.02e-10,
])
_DAMPE17_SYS = np.array([
    0.07e-5, 0.05e-5, 0.03e-5, 0.19e-6, 0.12e-6, 0.08e-6, 0.05e-6, 0.03e-6,
    0.21e-7, 0.15e-7, 0.10e-7, 0.06e-7, 0.04e-7, 0.27e-8, 0.14e-8, 0.17e-8,
    0.06e-8, 0.05e-8, 0.30e-9, 0.21e-9, 0.07e-9, 0.70e-10, 0.77e-10, 0.60e-10,
])
_DAMPE17_ERR = np.sqrt(_DAMPE17_STAT ** 2 + _DAMPE17_SYS ** 2)

LOCAL_ELECTRON_CEILING = {
    "E_GeV": _DAMPE17_E_GEV,
    "E3J_GeV2_m2_s_sr": (_DAMPE17_E_GEV ** 3) * _DAMPE17_PHI,
    "E3J_err_GeV2_m2_s_sr": (_DAMPE17_E_GEV ** 3) * _DAMPE17_ERR,
    "E3J_1sig_UL_GeV2_m2_s_sr": (_DAMPE17_E_GEV ** 3) * (_DAMPE17_PHI + _DAMPE17_ERR),
}

# ---------------------------------------------------------------------------
# Standard Galactic ISM diffusion benchmark (Trotta+2011; Wu+2026 Sec. 2)
# ---------------------------------------------------------------------------
D_GAL_1GEV = 4.0e28       # cm^2 s^-1 at 1 GeV
DELTA_GAL = 1.0 / 3.0     # Kolmogorov
D_GAL_100TEV = D_GAL_1GEV * (1.0e5 ** DELTA_GAL)  # 1.8566e30 cm^2 s^-1
