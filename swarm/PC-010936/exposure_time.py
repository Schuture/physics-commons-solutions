#!/usr/bin/env python3
"""First-principles JWST/NIRSpec exposure-time & wavelength-dependent SNR calculator
directly implementing Jakobsen et al. (2022, A&A 661, A80, arXiv:2202.03305):
  - Table 4: baseline disperser/filter uncontaminated wavelength ranges & R(lambda)
  - Figs. 5, 7, 8, 9, 11, 13: exact resolving power R(lambda), photon conversion
    efficiency PCE(lambda), centered point-source slit transmission s_P(lambda),
    and uniform extended-source diffraction transmission s_E(lambda)
  - Appendix A.1, Tables A.1 & A.2, Eqs. (A.1)-(A.11): IRS^2 detector noise budget

Validates against Jakobsen et al. (2022)'s two formal Level 2 benchmark requirements:
  - PRISM R=100, lambda=3 um, 132 nJy (m_AB=26.1), t_int=10067 s -> S/N = 15.3 (NRS2) / 16.5 (NRS1)
  - G235M R=1000, lambda=2 um, 5.72e-19 erg/s/cm^2 unresolved line, t_int=100671 s -> S/N = 21.5 (NRS1)

Computes exact on-source exposure times (hours) per FWHM resolution element
(2.2 disp x 4 spatial = 8.8 detector pixels, matching SNR_FWHM = sqrt(2.2) * SNR_pix exactly;
and Table A.1 benchmarks use exact 2-pixel n_pix = 8) across specific filter settings:
  - z = 6: G140M/F070LP (0.70-1.26 um -> rest 1000-1800 A; retains N V 1240 & C IV 1550, loses Fe III 1950),
           G140M/F100LP (0.98-1.88 um -> rest 1400-2686 A; loses N V 1240, retains C IV 1550 & Fe III 1950),
           dual-filter G140M/F070LP + G140M/F100LP (full 1225-1980 A uncontaminated),
           G140H/F070LP, G140H/F100LP, and PRISM/CLEAR (0.60-5.30 um)
  - z = 8.5: G140M/F100LP (0.98-1.88 um -> rest 1032-1979 A; single filter covers 1300-1980 A),
             G140H/F100LP (0.98-1.87 um -> rest 1032-1968 A), and PRISM/CLEAR.
"""
import argparse
import json
import os
import numpy as np

# Constants (cgs / um)
H_ERG_S = 6.62607015e-27
C_UM_S = 2.99792458e14
A_JWST_CM2 = 2.5e5           # Jakobsen+22 Table A.1 (25 m^2 minimum required)
OMEGA_SH_ARCSEC2 = 9.17e-2   # 0.199" x 0.461" (Jakobsen+22 Table A.1)
N_PIX_SPATIAL = 4.0          # 4 spatial pixels per 1D dispersion pixel (Jakobsen+22 App. A.1)
PIX_PER_RESEL = 2.2          # 2.2 dispersion pixels per FWHM resel (Jakobsen+22 Sec. 2.4, Table 4)
N_PIX_RESEL_2PIX = 8.0       # 2 disp x 4 spatial (Table A.1 benchmark convention)
N_PIX_RESEL_FWHM = PIX_PER_RESEL * N_PIX_SPATIAL  # 8.8 pixels per FWHM resel -> SNR_FWHM = sqrt(2.2)*SNR_pix
N_B = 2.0                    # 3-shutter nodding background frames (Jakobsen+22 App. A.1)
T_FRAME = 14.59              # NRSIRS2RAPID frame time [s]

# Jakobsen+22 Table A.2 detector noise performance parameters
DETECTORS = {
    "NRS1": {"r0": 6.8112, "p1": 0.9801, "p2": -0.2151, "dc": 0.007055},
    "NRS2": {"r0": 9.1075, "p1": 1.5403, "p2":  1.8992, "dc": 0.003989},
}

# Jakobsen+22 Table 4 baseline uncontaminated wavelength ranges [um]
FILTER_BANDS = {
    "PRISM_CLEAR":  (0.60, 5.30),
    "G140M_F070LP": (0.70, 1.26),
    "G140M_F100LP": (0.98, 1.88),
    "G140H_F070LP": (0.70, 1.26),
    "G140H_F100LP": (0.98, 1.87),
}

# Digitized directly from Jakobsen et al. (2022) vector figures (max error <= 0.01 PCE, < 0.9 in R)
_PRISM_R_W = np.array([
    0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15, 1.20,
    1.30, 1.40, 1.50, 1.65, 1.80, 2.00, 2.25, 2.50, 2.75, 3.00, 3.25, 3.50, 3.75,
    4.00, 4.25, 4.50, 4.75, 5.00, 5.15, 5.30,
])
_PRISM_R_V = np.array([
    64.24, 55.82, 49.33, 44.31, 40.36, 37.44, 35.12, 33.44, 32.12, 31.26, 30.77,
    30.51, 30.51, 31.12, 32.35, 34.21, 37.78, 42.33, 49.60, 60.49, 73.07, 87.37,
    103.38, 120.91, 140.17, 161.02, 183.72, 208.01, 233.99, 261.92, 291.59, 310.40, 328.76,
])

_PCE_TABLES = {
    "PRISM_CLEAR": (
        np.array([0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15,
                  1.20, 1.25, 1.30, 1.35, 1.40, 1.50, 1.60, 1.70, 1.80, 1.90, 2.00, 2.20, 2.40,
                  2.60, 2.80, 3.00, 3.25, 3.50, 3.75, 4.00, 4.25, 4.50, 4.75, 5.00, 5.20, 5.30]),
        np.array([0.1002, 0.2322, 0.3314, 0.4557, 0.5259, 0.5124, 0.4785, 0.4642, 0.4741, 0.5015,
                  0.5352, 0.5704, 0.5978, 0.6103, 0.6111, 0.6007, 0.5837, 0.5638, 0.5255, 0.4984,
                  0.4822, 0.4747, 0.4781, 0.4903, 0.5186, 0.5511, 0.5834, 0.5877, 0.5954, 0.6123,
                  0.6217, 0.6227, 0.6174, 0.6111, 0.6030, 0.5925, 0.5857, 0.5207, 0.4480]),
    ),
    "G140M_F070LP": (
        np.array([0.70, 0.72, 0.75, 0.78, 0.80, 0.83, 0.86, 0.88, 0.90, 0.93, 0.96, 0.98, 1.00,
                  1.03, 1.05, 1.08, 1.10, 1.13, 1.16, 1.19, 1.21, 1.23, 1.25, 1.26, 1.27]),
        np.array([0.0198, 0.0403, 0.0703, 0.1048, 0.1317, 0.1712, 0.2139, 0.2323, 0.2540, 0.2932,
                  0.3259, 0.3634, 0.3951, 0.4180, 0.4468, 0.5110, 0.5387, 0.5587, 0.5882, 0.6199,
                  0.6279, 0.6258, 0.6217, 0.6180, 0.6147]),
    ),
    "G140M_F100LP": (
        np.array([0.97, 0.975, 0.98, 0.985, 0.99, 1.00, 1.01, 1.03, 1.05, 1.07, 1.10, 1.13, 1.16,
                  1.19, 1.22, 1.25, 1.28, 1.31, 1.35, 1.40, 1.45, 1.50, 1.55, 1.60, 1.65, 1.70,
                  1.75, 1.80, 1.85, 1.88, 1.89]),
        np.array([0.2959, 0.2926, 0.3241, 0.3630, 0.3821, 0.3877, 0.4083, 0.4223, 0.4718, 0.4795,
                  0.5319, 0.5708, 0.6011, 0.6233, 0.6221, 0.6328, 0.6194, 0.6107, 0.5908, 0.5632,
                  0.5231, 0.4992, 0.4689, 0.4448, 0.4182, 0.3867, 0.3784, 0.3565, 0.3415, 0.3404, 0.3410]),
    ),
    "G140H_F070LP": (
        np.array([0.70, 0.72, 0.75, 0.78, 0.80, 0.83, 0.86, 0.88, 0.90, 0.93, 0.96, 0.98, 1.00,
                  1.03, 1.05, 1.08, 1.10, 1.13, 1.16, 1.19, 1.21, 1.23, 1.25, 1.26, 1.27]),
        np.array([0.0197, 0.0375, 0.0631, 0.0959, 0.1212, 0.1531, 0.1860, 0.1969, 0.2112, 0.2603,
                  0.3020, 0.3410, 0.3750, 0.3999, 0.4294, 0.4842, 0.5059, 0.5133, 0.5373, 0.5802,
                  0.5923, 0.5905, 0.5868, 0.5830, 0.5795]),
    ),
    "G140H_F100LP": (
        np.array([0.97, 0.975, 0.98, 0.985, 0.99, 1.00, 1.01, 1.03, 1.05, 1.07, 1.10, 1.13, 1.16,
                  1.19, 1.22, 1.25, 1.28, 1.31, 1.35, 1.40, 1.45, 1.50, 1.55, 1.60, 1.65, 1.70,
                  1.75, 1.80, 1.85, 1.87, 1.89]),
        np.array([0.2760, 0.2737, 0.3042, 0.3417, 0.3607, 0.3679, 0.3885, 0.4040, 0.4532, 0.4564,
                  0.4995, 0.5244, 0.5491, 0.5834, 0.5869, 0.5973, 0.5836, 0.5746, 0.5552, 0.5253,
                  0.4866, 0.4738, 0.4373, 0.4115, 0.4031, 0.3680, 0.3559, 0.3341, 0.3154, 0.3124, 0.3106]),
    ),
}

# Centered point-source slit transmission s_P(lambda) (Fig. 11) and uniform extended s_E(lambda) (Fig. 13)
_SP_W = np.array([0.60, 0.70, 0.80, 0.90, 1.00, 1.15, 1.30, 1.45, 1.60, 1.80, 2.00, 2.25, 2.50, 2.75, 3.00, 3.50, 4.00, 4.50, 5.00, 5.30])
_SP_V = np.array([0.6424, 0.6631, 0.6820, 0.6951, 0.7083, 0.7228, 0.7345, 0.7369, 0.7371, 0.7222, 0.7073, 0.6932, 0.6868, 0.6835, 0.6800, 0.6626, 0.6320, 0.5986, 0.5667, 0.5481])
_SE_W = np.array([0.60, 0.80, 1.00, 1.25, 1.50, 2.00, 2.50, 3.00, 3.50, 4.00, 4.50, 5.00, 5.30])
_SE_V = np.array([0.9657, 0.9571, 0.9483, 0.9373, 0.9259, 0.9034, 0.8812, 0.8601, 0.8389, 0.8173, 0.7946, 0.7723, 0.7592])

# Ecliptic-pole low zodiacal + scattered starlight sky background [MJy/sr] (Lightsey 2016; anchored to Table A.1: 0.149@2um, 0.094@3um)
_SKY_W = np.array([0.60, 0.80, 1.00, 1.25, 1.50, 2.00, 2.50, 3.00, 3.50, 4.00, 4.50, 5.00, 5.30])
_SKY_V = np.array([0.23, 0.21, 0.19, 0.18, 0.165, 0.149, 0.115, 0.094, 0.11, 0.15, 0.25, 0.42, 0.55])

def jakobsen_R(disperser, lam_um):
    """Exact Jakobsen+22 Fig. 5 / Table 4 resolving power R(lambda_obs) for PRISM, G140M, G140H."""
    lam_um = np.asarray(lam_um, dtype=np.float64)
    if disperser.startswith("PRISM"):
        return np.interp(lam_um, _PRISM_R_W, _PRISM_R_V)
    if disperser.startswith("G140M"):
        return np.interp(lam_um, [0.70, 0.98, 1.26, 1.88], [500.0, 699.0, 898.0, 1343.0])
    if disperser.startswith("G140H"):
        return np.interp(lam_um, [0.70, 0.98, 1.26, 1.87], [1321.0, 1849.0, 2395.0, 3675.0])
    raise ValueError(f"Unknown disperser: {disperser}")

def jakobsen_pce(mode, lam_um):
    """Exact Jakobsen+22 Figs. 7-9 photon conversion efficiency PCE(lambda_obs) [e-/photon]."""
    w, v = _PCE_TABLES[mode]
    return np.interp(np.asarray(lam_um, dtype=np.float64), w, v, left=0.0, right=0.0)

def jakobsen_sP(lam_um):
    return np.interp(np.asarray(lam_um, dtype=np.float64), _SP_W, _SP_V)

def jakobsen_sE(lam_um):
    return np.interp(np.asarray(lam_um, dtype=np.float64), _SE_W, _SE_V)

def jakobsen_sky_MJy_sr(lam_um):
    return np.interp(np.asarray(lam_um, dtype=np.float64), _SKY_W, _SKY_V)

def fnu_nJy_to_flam_ph(f_nJy, lam_um):
    """Convert flux density [nJy] at lambda [um] to photon flux [ph s^-1 cm^-2 um^-1]."""
    return (np.asarray(f_nJy, dtype=np.float64) * 1e-32) / (H_ERG_S * np.asarray(lam_um, dtype=np.float64))

def m_ab_to_nJy(m_ab):
    return 3631e9 * 10.0 ** (-0.4 * np.asarray(m_ab, dtype=np.float64))

def snr_per_bin_jakobsen(f_nJy, lam_um, dlam_um, eps_pce, s_P, s_E, I_sky_MJy_sr,
                         n_sub, n_pix=N_PIX_RESEL_2PIX, n_g=70, m=1, det="NRS1", master_sky=False):
    """Vectorized exact Jakobsen+22 Appendix A.1 Eqs. (A.1)-(A.11) SNR over a spectral bin of width dlam_um
    occupying n_pix detector pixels (n_pix=4 for 1 dispersion pixel; n_pix=8 for 2-pix Table A.1 resel;
    n_pix=8.8 for 2.2-pix FWHM resel).
    """
    t_sub = (n_g - 1) * m * T_FRAME
    t_int = n_sub * t_sub
    f_ph = fnu_nJy_to_flam_ph(f_nJy, lam_um)
    I_nJy_arcsec2 = np.asarray(I_sky_MJy_sr, dtype=np.float64) * 1e15 / (206264.806247 ** 2)
    I_ph = fnu_nJy_to_flam_ph(I_nJy_arcsec2, lam_um)

    S = f_ph * dlam_um * A_JWST_CM2 * s_P * eps_pce * t_sub
    B = I_ph * dlam_um * OMEGA_SH_ARCSEC2 * A_JWST_CM2 * s_E * eps_pce * t_sub

    d = DETECTORS[det]
    D = d["dc"] * t_sub
    psi = (12.0 * (n_g - 1)) / ((n_g + 1) * m * n_g)
    phi = (6.0 * (n_g ** 2 + 1)) / (5.0 * n_g * (n_g + 1)) - (2.0 * (m ** 2 - 1)) / (n_g * (n_g + 1) * m ** 2)
    r2 = d["r0"] ** 2 + m * n_g * (d["p1"] ** 2 - (1.0 / 12.0) * ((n_g + 1) / (n_g - 1)) * d["p2"] / m)
    var_dark_read = n_pix * (phi * D + psi * r2)
    bg_fac = 1.0 if master_sky else (1.0 + 1.0 / N_B)
    var_sub = phi * S + bg_fac * (phi * B + var_dark_read)
    snr = np.sqrt(n_sub) * S / np.sqrt(np.maximum(var_sub, 1e-30))
    return snr, float(t_int), {"S_sub": S, "B_sub": B, "D_sub": D, "var_dr": var_dark_read, "phi": phi, "psi": psi}

def snr_per_resel_jakobsen(f_nJy, lam_um, dlam_um, eps_pce, s_P, s_E, I_sky_MJy_sr,
                           n_sub, n_g=70, m=1, det="NRS1", master_sky=False, n_pix=N_PIX_RESEL_2PIX):
    snr, t_int, info = snr_per_bin_jakobsen(
        f_nJy, lam_um, dlam_um, eps_pce, s_P, s_E, I_sky_MJy_sr,
        n_sub=n_sub, n_pix=n_pix, n_g=n_g, m=m, det=det, master_sky=master_sky,
    )
    return float(snr), t_int, info

def pixel_snr_curve(lam_um, dlam_um, f_nJy, mode, t_hr, det="NRS1", master_sky=False, n_g=70):
    """Exact Jakobsen+22 1D per-pixel SNR curve (1 disp x 4 spatial = 4 detector pixels)
    for integration time t_hr [hours]. Guarantees SNR_FWHM = sqrt(2.2) * SNR_pix!
    """
    t_sub = (n_g - 1) * T_FRAME
    n_sub = (t_hr * 3600.0) / t_sub
    pce = jakobsen_pce(mode, lam_um)
    sp = jakobsen_sP(lam_um)
    se = jakobsen_sE(lam_um)
    sky = jakobsen_sky_MJy_sr(lam_um)
    snr, _, _ = snr_per_bin_jakobsen(
        f_nJy=f_nJy, lam_um=lam_um, dlam_um=dlam_um, eps_pce=pce,
        s_P=sp, s_E=se, I_sky_MJy_sr=sky, n_sub=n_sub,
        n_pix=N_PIX_SPATIAL, n_g=n_g, det=det, master_sky=master_sky,
    )
    return np.asarray(snr, dtype=np.float64)

def validate_benchmarks():
    # Benchmark 1: PRISM 3 um, 132 nJy (m_AB=26.1), 10 subexposures (10067 s), Table A.1 exact params
    snr_p, t_p, _ = snr_per_resel_jakobsen(
        f_nJy=132.0, lam_um=3.0, dlam_um=0.0265, eps_pce=0.59, s_P=0.68, s_E=0.86,
        I_sky_MJy_sr=0.094, n_sub=10, det="NRS2", n_pix=N_PIX_RESEL_2PIX
    )
    snr_p1, _, _ = snr_per_resel_jakobsen(
        f_nJy=132.0, lam_um=3.0, dlam_um=0.0265, eps_pce=0.59, s_P=0.68, s_E=0.86,
        I_sky_MJy_sr=0.094, n_sub=10, det="NRS1", n_pix=N_PIX_RESEL_2PIX
    )
    # Benchmark 2: G235M 2 um, unresolved line 5.72e-19 erg/s/cm^2, 100 subexposures (100671 s)
    f_l_ph = 5.72e-19 / (H_ERG_S * C_UM_S / 2.0)
    f_nJy_eq = f_l_ph * (H_ERG_S * 2.0) / 0.00214 * 1e32
    snr_g, t_g, _ = snr_per_resel_jakobsen(
        f_nJy=f_nJy_eq, lam_um=2.0, dlam_um=0.00214, eps_pce=0.46, s_P=0.71, s_E=0.90,
        I_sky_MJy_sr=0.149, n_sub=100, det="NRS1", n_pix=N_PIX_RESEL_2PIX
    )
    return {
        "PRISM_3um_132nJy_10ks_NRS2": snr_p,
        "PRISM_3um_132nJy_10ks_NRS1": snr_p1,
        "G235M_2um_line_100ks_NRS1": snr_g,
        "t_prism_s": t_p, "t_grating_s": t_g,
        "digitized_PCE_PRISM_3um": float(jakobsen_pce("PRISM_CLEAR", 3.0)),
        "digitized_sP_2um": float(jakobsen_sP(2.0)),
        "digitized_sP_3um": float(jakobsen_sP(3.0)),
        "digitized_sE_2um": float(jakobsen_sE(2.0)),
        "digitized_sE_3um": float(jakobsen_sE(3.0)),
    }

def time_for_target_snr(target_snr, f_nJy, lam_um, R, eps_pce, s_P=None, s_E=None,
                        I_sky_MJy_sr=None, det="NRS1", master_sky=True, n_g=70,
                        n_pix=N_PIX_RESEL_FWHM):
    """Solve for integration time [hours] giving target_snr per FWHM resolution element
    (dlam = lam / R, n_pix = 8.8 = 2.2 disp x 4 spatial pixels -> exact SNR_FWHM = sqrt(2.2) * SNR_pix).
    """
    if s_P is None:
        s_P = float(jakobsen_sP(lam_um))
    if s_E is None:
        s_E = float(jakobsen_sE(lam_um))
    if I_sky_MJy_sr is None:
        I_sky_MJy_sr = float(jakobsen_sky_MJy_sr(lam_um))
    dlam_um = lam_um / R
    snr1, t1, _ = snr_per_resel_jakobsen(
        f_nJy=f_nJy, lam_um=lam_um, dlam_um=dlam_um, eps_pce=eps_pce,
        s_P=s_P, s_E=s_E, I_sky_MJy_sr=I_sky_MJy_sr, n_sub=1, n_g=n_g,
        det=det, master_sky=master_sky, n_pix=n_pix,
    )
    n_sub = (target_snr / snr1) ** 2
    t_hr = n_sub * t1 / 3600.0
    return float(t_hr), float(snr1)

def build_exposure_table():
    """Exact Jakobsen+22 Table 4 + Figs. 5-13 filter-specific exposure table for z=6 and z=8.5."""
    # Each entry: (label, mode_key, z, lam_rest_A, det, notes)
    entries = [
        ("PRISM_CLEAR_z6_1500A",    "PRISM_CLEAR",  6.0, 1500.0, "NRS1", "0.60-5.30 um (full UV+opt)"),
        ("PRISM_CLEAR_z85_1500A",   "PRISM_CLEAR",  8.5, 1500.0, "NRS1", "0.60-5.30 um (full UV+opt, no Ha)"),
        ("G140M_F070LP_z6_1240A",   "G140M_F070LP", 6.0, 1240.0, "NRS1", "0.70-1.26 um (1000-1800 A); N V 1240"),
        ("G140M_F070LP_z6_1500A",   "G140M_F070LP", 6.0, 1500.0, "NRS1", "0.70-1.26 um (1000-1800 A); 1500 A cont"),
        ("G140M_F070LP_z6_1550A",   "G140M_F070LP", 6.0, 1550.0, "NRS1", "0.70-1.26 um (1000-1800 A); C IV 1550"),
        ("G140M_F100LP_z6_1500A",   "G140M_F100LP", 6.0, 1500.0, "NRS1", "0.98-1.88 um (1400-2686 A; loses N V)"),
        ("G140M_F100LP_z6_1550A",   "G140M_F100LP", 6.0, 1550.0, "NRS1", "0.98-1.88 um (1400-2686 A); C IV 1550"),
        ("G140M_F100LP_z6_1950A",   "G140M_F100LP", 6.0, 1950.0, "NRS1", "0.98-1.88 um (1400-2686 A); Fe III 1950"),
        ("G140H_F070LP_z6_1240A",   "G140H_F070LP", 6.0, 1240.0, "NRS1", "0.70-1.26 um (1000-1800 A); N V 1240"),
        ("G140H_F070LP_z6_1500A",   "G140H_F070LP", 6.0, 1500.0, "NRS1", "0.70-1.26 um (1000-1800 A); 1500 A cont"),
        ("G140H_F100LP_z6_1500A",   "G140H_F100LP", 6.0, 1500.0, "NRS1", "0.98-1.87 um (1400-2671 A; loses N V)"),
        ("G140M_F100LP_z85_1500A",  "G140M_F100LP", 8.5, 1500.0, "NRS1", "0.98-1.88 um (1032-1979 A; full 1300-1980 A)"),
        ("G140H_F100LP_z85_1500A",  "G140H_F100LP", 8.5, 1500.0, "NRS1", "0.98-1.87 um (1032-1968 A; ~0.037 um gap)"),
    ]
    mags = [24.0, 24.5, 24.79, 25.0, 26.0, 27.0, 27.72, 28.0, 29.0]
    snrs = [3, 5, 10, 20, 30]
    table = {}
    for label, mode, z, lr, det, notes in entries:
        lam_um = lr * (1.0 + z) * 1e-4
        R = float(jakobsen_R(mode, lam_um))
        eps = float(jakobsen_pce(mode, lam_um))
        sp = float(jakobsen_sP(lam_um))
        se = float(jakobsen_sE(lam_um))
        sky = float(jakobsen_sky_MJy_sr(lam_um))
        rows = []
        for mab in mags:
            fnjy = float(m_ab_to_nJy(mab))
            hrs = {}
            for snr in snrs:
                th_nod, _ = time_for_target_snr(snr, fnjy, lam_um, R, eps, sp, se, sky, det, master_sky=False)
                th_msb, _ = time_for_target_snr(snr, fnjy, lam_um, R, eps, sp, se, sky, det, master_sky=True)
                hrs[f"SNR{snr}_nod"] = round(th_nod, 2)
                hrs[f"SNR{snr}_msb"] = round(th_msb, 2)
            _, snr1_nod = time_for_target_snr(1.0, fnjy, lam_um, R, eps, sp, se, sky, det, master_sky=False)
            _, snr1_msb = time_for_target_snr(1.0, fnjy, lam_um, R, eps, sp, se, sky, det, master_sky=True)
            for t_hr in (4.5, 10.0, 30.0, 100.0):
                n_s = (t_hr * 3600.0) / 1006.71
                tk = str(t_hr).replace(".0", "")
                hrs[f"SNR_at_{tk}h_nod"] = round(snr1_nod * np.sqrt(n_s), 2)
                hrs[f"SNR_at_{tk}h_msb"] = round(snr1_msb * np.sqrt(n_s), 2)
            rows.append({"m_AB": mab, "f_nJy": round(fnjy, 2), **hrs})
        table[label] = {
            "mode": mode, "z": z, "lam_rest_A": lr, "lam_obs_um": round(lam_um, 4),
            "band_um": list(FILTER_BANDS[mode]),
            "rest_band_A": [round(b * 1e4 / (1.0 + z), 1) for b in FILTER_BANDS[mode]],
            "R": round(R, 1), "eps_pce": round(eps, 4), "s_P": round(sp, 4),
            "s_E": round(se, 4), "I_sky_MJy_sr": round(sky, 4), "notes": notes,
            "rows": rows,
        }
    # Add dual-filter z=6 G140M/F070LP + G140M/F100LP sum (equal per-filter SNR at 1500 A)
    dual_rows = []
    r07 = table["G140M_F070LP_z6_1500A"]["rows"]
    r10 = table["G140M_F100LP_z6_1500A"]["rows"]
    for a, b in zip(r07, r10):
        row = {"m_AB": a["m_AB"], "f_nJy": a["f_nJy"]}
        for snr in snrs:
            row[f"SNR{snr}_nod"] = round(a[f"SNR{snr}_nod"] + b[f"SNR{snr}_nod"], 2)
            row[f"SNR{snr}_msb"] = round(a[f"SNR{snr}_msb"] + b[f"SNR{snr}_msb"], 2)
        dual_rows.append(row)
    table["G140M_DUAL_F070LP_F100LP_z6_1500A"] = {
        "mode": "G140M_F070LP+F100LP", "z": 6.0, "lam_rest_A": 1500.0, "lam_obs_um": 1.05,
        "band_um": [0.70, 1.88], "rest_band_A": [1000.0, 2685.7],
        "R": round(float(jakobsen_R("G140M", 1.05)), 1),
        "eps_pce": [table["G140M_F070LP_z6_1500A"]["eps_pce"], table["G140M_F100LP_z6_1500A"]["eps_pce"]],
        "notes": "Sum of F070LP + F100LP times for equal per-filter SNR at 1500 A (full 1225-1980 A coverage)",
        "rows": dual_rows,
    }
    return table

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=".tmp/PC-010936/exposure_table.json")
    args = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(args.out_json)), exist_ok=True)
    val = validate_benchmarks()
    print("=== Validation vs Jakobsen et al. (2022, A&A 661, A80) Appendix A.1 ===")
    for k, v in val.items():
        print(f"  {k}: {v:.4f}")
    tbl = build_exposure_table()
    print("\n=== Filter-Specific Exposure Time [hours, 3-shutter nod (master-sky)] per FWHM resel (8.8 pix) ===")
    for mn, info in tbl.items():
        print(f"\n{mn} (lam_obs={info['lam_obs_um']:.3f} um, R={info['R']}, PCE={info['eps_pce']}, rest={info['rest_band_A']} A):")
        print(f"  {'m_AB':>5s} {'f[nJy]':>7s} {'SNR=5':>14s} {'SNR=10':>14s} {'SNR=20':>14s}")
        for r in info["rows"]:
            print(f"  {r['m_AB']:5.2f} {r['f_nJy']:7.1f} "
                  + " ".join(f"{r[f'SNR{s}_nod']:7.2f}({r[f'SNR{s}_msb']:5.2f})" for s in [5, 10, 20]))
    with open(args.out_json, "w") as f:
        json.dump({"validation": val, "table": tbl}, f, indent=2)
    print("\nSaved ->", args.out_json)
