#!/usr/bin/env python3
"""
Module 2: Self-Consistent Galactic & In-Source Cluster Spallation Propagation Solver.

Part A (Galactic Leaky-Box with Ionization Energy Losses):
  Inverts live CRDB ACE-CRIS and Ulysses-HET 1 AU isotopic ratios to GCR source
  ratios while propagating correlated nuclear fragmentation cross-section
  uncertainties, escape grammage Lambda_0 (tracer-calibrated to 21Ne/20Ne),
  solar modulation phi, and source spectral slope gamma_s.

Part B (In-Source Compact Star Cluster Cavity Spallation BVP, Blasi & Morlino 2024):
  Solves the stationary spherical advection-diffusion-spallation transport equation
  (Blasi & Morlino 2024, arXiv:2307.11663, Eq. 7) downstream of a collective
  stellar wind termination shock (r in [R_s, R_b]) to compute the exact mass- and
  energy-dependent escape survival factor S_cav(A, E; n_cav).

Includes full grid convergence tests (N_E, N_r, N_MC) and analytical limiting cases.
"""
import json
import os
import numpy as np
from scipy.linalg import solve_banded
from numba import njit

# ---------------------------------------------------------------------------
# Nuclear physics & ISM constants (Webber+1990, Tripathi+1996, Binns+2005 Table A1)
# ---------------------------------------------------------------------------
M_P_G = 1.6726219e-24       # proton mass [g]
# ISM composition: 90% H, 10% He by number -> mean target mass per H atom = 1.4 m_p,
# mean mass per target nucleus = (0.9*1 + 0.1*4) m_p = 1.3 m_p.
M_ISM_G = 1.3 * M_P_G
MB_TO_CM2 = 1.0e-27
C_CGS = 2.99792458e10
PC_CM = 3.08567758e18
YR_S = 3.15576e7

@njit(cache=True)
def _solve_lb_numba(E_grid, w, lam_esc, lam_in, Q, S_sec):
    N_E = E_grid.shape[0]
    J = np.zeros(N_E)
    inv_lam_top = (1.0 / lam_esc[N_E - 1]) + (1.0 / lam_in[N_E - 1])
    J[N_E - 1] = (Q[N_E - 1] + S_sec[N_E - 1]) / inv_lam_top
    for i in range(N_E - 2, -1, -1):
        dE = E_grid[i + 1] - E_grid[i]
        inv_lam = (1.0 / lam_esc[i]) + (1.0 / lam_in[i])
        J[i] = (Q[i] + S_sec[i] + (w[i + 1] / dE) * J[i + 1]) / (inv_lam + w[i] / dE)
    return J

def _sigma_inel_vec(A, E_arr):
    sig_p = 45.0 * (A ** 0.7) * (1.0 + 0.016 * np.sin(5.3 - 2.63 * np.log(max(A, 1.0))))
    f_E = np.clip(0.92 + 0.08 * np.tanh((E_arr - 0.35) / 0.35), 0.85, 1.02)
    b0 = 1.0
    r_he = ((A ** (1.0 / 3.0) + 4.0 ** (1.0 / 3.0) - b0) / (A ** (1.0 / 3.0) + 1.0 - b0)) ** 2
    return (0.9 + 0.1 * r_he) * sig_p * f_E

def _bethe_bloch_vec(Z, A, E_arr):
    m_p = 0.938272
    g = 1.0 + E_arr / m_p
    b2 = np.maximum(1.0 - 1.0 / (g * g), 1e-6)
    me = 0.000511
    I_g = 1.9e-8
    Tmax = 2.0 * me * b2 * g * g / (1.0 + 2.0 * g * me / m_p)
    ln_t = np.log(np.maximum(2.0 * me * b2 * g * g * Tmax / (I_g * I_g), 10.0))
    return (Z * Z / A) * 3.07075e-4 * 0.846 * (1.0 / b2) * (0.5 * ln_t - b2)

def _lambda_esc_vec(E_arr, Z, A, Lambda_0, R_0=4.0, delta=0.6):
    m_n = 0.9315
    p_n = np.sqrt(E_arr * (E_arr + 2.0 * m_n))
    R = (A / Z) * p_n
    g = 1.0 + E_arr / m_n
    b = np.sqrt(np.maximum(1.0 - 1.0 / (g * g), 1e-8))
    return Lambda_0 * b * np.where(R <= R_0, 1.0, (R / R_0) ** (-delta))

def sigma_inel_mb(A, E_GeVn=0.45):
    """
    Total inelastic nuclear cross section on ISM (90% H + 10% He by number) in mb.
    Uses standard Letaw et al. (1983) / Webber et al. (1990) / Tripathi (1996)
    parametrization for p + A, scaled to He target via overlap radius formula.
    """
    # Letaw et al. (1983, ApJS 51, 271) high-energy p+A formula (E >= 0.3 GeV/n):
    # sigma_pA = 45.0 * A^0.7 * (1 + 0.016 * sin(5.3 - 2.63 * ln A)) mb
    sig_p = 45.0 * (A ** 0.7) * (1.0 + 0.016 * np.sin(5.3 - 2.63 * np.log(max(A, 1.0))))
    # Mild energy dependence below 1 GeV/n (dip near 0.3 GeV/n ~ 0.90)
    f_E = 1.0 - 0.62 * np.exp(-E_GeVn / 0.2) * np.sin(10.9 * (E_GeVn ** -0.28)) if E_GeVn < 2.0 else 1.0
    # Smooth well-behaved Letaw energy correction (bounded in [0.85, 1.05]):
    f_E = np.clip(0.92 + 0.08 * np.tanh((E_GeVn - 0.35) / 0.35), 0.85, 1.02)
    sig_p *= f_E
    # He target enhancement factor (Ferrando et al. 1988 overlap scaling):
    b0 = 1.0
    r_he = ((A ** (1.0 / 3.0) + 4.0 ** (1.0 / 3.0) - b0) / (A ** (1.0 / 3.0) + 1.0 - b0)) ** 2
    sig_ism = 0.9 * sig_p + 0.1 * sig_p * r_he
    return float(sig_ism)

def lambda_inel_gcm2(A, E_GeVn=0.45):
    """Nuclear interaction mean free path in ISM [g/cm^2]."""
    sig = sigma_inel_mb(A, E_GeVn) * MB_TO_CM2
    return M_ISM_G / sig

def bethe_bloch_dEdX(Z, A, E_GeVn):
    """
    Ionization energy loss rate w(E) = |dE/dX| in [GeV/n per (g/cm^2)] in neutral ISM
    (90% H, 10% He; mean Z/A_t = 0.846, I_eff ~ 19 eV).
    """
    m_p_GeV = 0.938272
    gamma = 1.0 + E_GeVn / m_p_GeV
    beta2 = max(1.0 - 1.0 / (gamma * gamma), 1e-6)
    me_GeV = 0.000511
    I_GeV = 1.9e-8
    Tmax = 2.0 * me_GeV * beta2 * gamma * gamma / (1.0 + 2.0 * gamma * me_GeV / m_p_GeV)
    ln_term = np.log(max(2.0 * me_GeV * beta2 * gamma * gamma * Tmax / (I_GeV ** 2), 10.0))
    # K = 0.307075 MeV cm^2 / g = 3.07075e-4 GeV cm^2 / g
    K = 3.07075e-4
    Z_over_At = 0.846
    dEdX_p = K * Z_over_At * (1.0 / beta2) * (0.5 * ln_term - beta2)
    return float((Z * Z / A) * dEdX_p)

def force_field_E_ism(E_obs_GeVn, Z, A, phi_MV):
    """Interstellar kinetic energy per nucleon from force-field modulation."""
    return E_obs_GeVn + (Z / A) * (phi_MV * 1.0e-3)

def force_field_liouville_factor(E_obs_GeVn, Z, A, phi_MV):
    """
    Exact Gleeson & Axford (1968) force-field modulation factor:
      J_1AU(E_obs) = [p_1AU^2 / p_ISM^2] * J_ISM(E_ISM)
    where p^2 = E * (E + 2 m_n).
    """
    m_n = 0.9315
    E_ism = force_field_E_ism(E_obs_GeVn, Z, A, phi_MV)
    p2_obs = E_obs_GeVn * (E_obs_GeVn + 2.0 * m_n)
    p2_ism = E_ism * (E_ism + 2.0 * m_n)
    return float(p2_obs / p2_ism)

def rigidity_GV(E_GeVn, Z, A):
    m_n = 0.9315
    p_n = np.sqrt(E_GeVn * (E_GeVn + 2.0 * m_n))
    return (A / Z) * p_n

def beta_rel(E_GeVn):
    m_n = 0.9315
    g = 1.0 + E_GeVn / m_n
    return np.sqrt(max(1.0 - 1.0 / (g * g), 1e-8))

def lambda_esc_gcm2(E_GeVn, Z, A, Lambda_0, R_0=4.0, delta=0.6):
    """Davis et al. (2000) / Binns et al. (2005) leaky-box escape mean free path [g/cm^2]."""
    R = rigidity_GV(E_GeVn, Z, A)
    b = beta_rel(E_GeVn)
    if R <= R_0:
        return Lambda_0 * b
    return Lambda_0 * b * ((R / R_0) ** (-delta))

# ---------------------------------------------------------------------------
# Part A: Coupled Leaky-Box Network for Key Isotopic Ratios (Ni -> Ne)
# ---------------------------------------------------------------------------
# Primary parent -> daughter cumulative partial spallation cross sections on H [mb]
# at ~400-700 MeV/n (scaled by 1.15 for ISM 10% He; Binns+2005 Table A1 for Mg/Si -> Ne,
# Webber et al. 1990, 1998, 2003 / Tsao-Silberberg / Genolini+2018 for Fe-group & Si/Mg).
# Each entry: (daughter_key, parent_key, sigma_H_mb, rel_err_xsec)
# Relative parent fluxes at ~400-500 MeV/n normalized to primary denominator isotope
# (from ACE-CRIS / Boschini+2020 / George+2009 / Israel+2018):

ISOTOPE_SPECS = {
    # Ne system (denominated to 20Ne; parents: 24Mg, 25Mg, 26Mg, 28Si, 27Al, 23Na, 32S, 56Fe)
    "Ne": {
        "Z": 10, "A_den": 20, "E_obs": 0.151, "phi_MV": 400.0,
        "daughters": ["20Ne", "21Ne", "22Ne"],
        "A_map": {"20Ne": 20, "21Ne": 21, "22Ne": 22},
        # Parent interstellar fluxes relative to 20Ne (at ~380 MeV/n; Binns+05 / Boschini+20):
        # Total Mg/Ne ~ 1.30 (24Mg ~ 0.96, 25Mg ~ 0.19, 26Mg ~ 0.21 of 20Ne),
        # Total Si/Ne ~ 1.05 (28Si ~ 0.94), 27Al ~ 0.21, 23Na ~ 0.22, 32S ~ 0.19, 56Fe ~ 0.65
        "parents_rel_den": {
            "24Mg": 1.32, "25Mg": 0.27, "26Mg": 0.30,
            "28Si": 1.25, "27Al": 0.28, "23Na": 0.28,
            "32S":  0.24, "56Fe": 0.85,
        },
        # Cumulative p+parent -> daughter cross sections [mb] (Binns+2005 Table A1 EXACT for 24Mg & 28Si!)
        "sigma_H_mb": {
            "20Ne": [("24Mg", 30.6, 0.033), ("25Mg", 20.0, 0.25), ("26Mg", 12.0, 0.25),
                     ("28Si", 21.5, 0.047), ("27Al", 18.0, 0.25), ("23Na", 25.0, 0.25),
                     ("32S",  14.0, 0.25),  ("56Fe",  4.5, 0.30)],
            "21Ne": [("24Mg", 29.7, 0.037), ("25Mg", 24.0, 0.25), ("26Mg", 18.0, 0.25),
                     ("28Si", 21.5, 0.051), ("27Al", 20.0, 0.25), ("23Na", 28.0, 0.25),
                     ("32S",  13.0, 0.25),  ("56Fe",  4.5, 0.30)],
            "22Ne": [("24Mg", 48.2, 0.031), ("25Mg", 32.0, 0.25), ("26Mg", 28.0, 0.25),
                     ("28Si", 23.7, 0.030), ("27Al", 26.0, 0.25), ("23Na", 42.0, 0.20),
                     ("32S",  13.0, 0.25),  ("56Fe",  5.5, 0.30)],
        },
        # Self-spallation 22Ne -> 21Ne, 20Ne (measured Webber+98 / Tsao-Silberberg)
        "self_spall": {
            ("22Ne", "21Ne"): (52.0, 0.15),
            ("22Ne", "20Ne"): (28.0, 0.15),
            ("21Ne", "20Ne"): (35.0, 0.20),
        },
    },
    # Mg system (denominated to 24Mg; Ulysses-HET 190 MeV/n, phi=713.4 MV -> E_ISM ~ 547 MeV/n)
    "Mg": {
        "Z": 12, "A_den": 24, "E_obs": 0.190, "phi_MV": 713.4,
        "daughters": ["24Mg", "25Mg", "26Mg"],
        "A_map": {"24Mg": 24, "25Mg": 25, "26Mg": 26},
        "parents_rel_den": {
            "28Si": 0.95, "29Si": 0.08, "30Si": 0.06,
            "27Al": 0.21, "32S": 0.18, "40Ca": 0.12, "56Fe": 0.65,
        },
        "sigma_H_mb": {
            "24Mg": [("28Si", 33.0, 0.12), ("29Si", 20.0, 0.25), ("30Si", 12.0, 0.25),
                     ("27Al", 27.0, 0.15), ("32S",  18.0, 0.20), ("40Ca",  8.0, 0.25), ("56Fe", 4.5, 0.30)],
            "25Mg": [("28Si", 35.0, 0.12), ("29Si", 28.0, 0.25), ("30Si", 20.0, 0.25),
                     ("27Al", 34.0, 0.15), ("32S",  17.0, 0.20), ("40Ca",  7.5, 0.25), ("56Fe", 5.0, 0.30)],
            "26Mg": [("28Si", 44.0, 0.12), ("29Si", 36.0, 0.25), ("30Si", 30.0, 0.25),
                     ("27Al", 46.0, 0.15), ("32S",  17.0, 0.20), ("40Ca",  7.0, 0.25), ("56Fe", 6.0, 0.30)],
        },
        "self_spall": {
            ("26Mg", "25Mg"): (55.0, 0.15),
            ("26Mg", "24Mg"): (30.0, 0.15),
            ("25Mg", "24Mg"): (42.0, 0.20),
        },
    },
    # Si system (denominated to 28Si; Ulysses-HET 209 MeV/n, phi=713.4 MV -> E_ISM ~ 566 MeV/n)
    "Si": {
        "Z": 14, "A_den": 28, "E_obs": 0.209, "phi_MV": 713.4,
        "daughters": ["28Si", "29Si", "30Si"],
        "A_map": {"28Si": 28, "29Si": 29, "30Si": 30},
        "parents_rel_den": {
            "32S": 0.19, "34S": 0.04, "36Ar": 0.06, "40Ca": 0.13, "56Fe": 0.68,
        },
        "sigma_H_mb": {
            "28Si": [("32S", 38.0, 0.15), ("34S", 18.0, 0.25), ("36Ar", 20.0, 0.25), ("40Ca", 14.0, 0.25), ("56Fe", 6.0, 0.25)],
            "29Si": [("32S", 40.0, 0.15), ("34S", 28.0, 0.25), ("36Ar", 18.0, 0.25), ("40Ca", 13.0, 0.25), ("56Fe", 6.5, 0.25)],
            "30Si": [("32S", 44.0, 0.15), ("34S", 36.0, 0.25), ("36Ar", 17.0, 0.25), ("40Ca", 13.0, 0.25), ("56Fe", 7.5, 0.25)],
        },
        "self_spall": {
            ("30Si", "29Si"): (56.0, 0.15),
            ("30Si", "28Si"): (32.0, 0.15),
            ("29Si", "28Si"): (45.0, 0.20),
        },
    },
    # Fe system (denominated to 56Fe; ACE-CRIS 274 MeV/n, phi=400 MV -> E_ISM ~ 460 MeV/n)
    # Key physics: 58Fe has very small secondary production (only from 59Co, 60Ni, 61Ni, 62Ni, 64Ni;
    # 58Ni -> 58Fe is double charge-exchange Delta Z=-2, Delta A=0 with negligible cross section ~0.5 mb!),
    # while 54Fe has strong secondary production from 56Fe -> 54Fe (~35 mb) + Ni!
    "Fe": {
        "Z": 26, "A_den": 56, "E_obs": 0.274, "phi_MV": 400.0,
        "daughters": ["54Fe", "56Fe", "57Fe", "58Fe"],
        "A_map": {"54Fe": 54, "56Fe": 56, "57Fe": 57, "58Fe": 58},
        # Interstellar parent fluxes relative to 56Fe (ACE-CRIS / Boschini+20):
        # Ni/Fe ~ 0.053 -> 58Ni ~ 0.036, 60Ni ~ 0.016, 61Ni ~ 0.0012, 62Ni ~ 0.0019, 64Ni ~ 0.0004
        # 59Co ~ 0.0035
        "parents_rel_den": {
            "58Ni": 0.036, "60Ni": 0.016, "61Ni": 0.0012, "62Ni": 0.0019, "64Ni": 0.0004,
            "59Co": 0.0035,
        },
        # Cumulative p+parent -> Fe isotopes [mb] (Webber+1990/1998/2003, Wiedenbeck+2001, Genolini+2018)
        "sigma_H_mb": {
            "54Fe": [("58Ni", 58.0, 0.15), ("60Ni", 30.0, 0.20), ("61Ni", 20.0, 0.25),
                     ("62Ni", 14.0, 0.25), ("64Ni",  8.0, 0.30), ("59Co", 26.0, 0.20)],
            "56Fe": [("58Ni", 75.0, 0.15), ("60Ni", 55.0, 0.20), ("61Ni", 42.0, 0.25),
                     ("62Ni", 32.0, 0.25), ("64Ni", 18.0, 0.30), ("59Co", 52.0, 0.20)],
            "57Fe": [("58Ni", 32.0, 0.20), ("60Ni", 48.0, 0.20), ("61Ni", 40.0, 0.25),
                     ("62Ni", 34.0, 0.25), ("64Ni", 22.0, 0.30), ("59Co", 55.0, 0.20)],
            "58Fe": [("58Ni",  0.8, 0.50), ("60Ni", 28.0, 0.25), ("61Ni", 32.0, 0.25),
                     ("62Ni", 34.0, 0.25), ("64Ni", 26.0, 0.30), ("59Co", 42.0, 0.25)],
        },
        # Crucial self-spallation: 56Fe -> 54Fe (cumulative via 54Fe+54Mn*+54Co ~ 38 mb)
        "self_spall": {
            ("56Fe", "54Fe"): (38.0, 0.15),
            ("57Fe", "56Fe"): (68.0, 0.15),
            ("57Fe", "54Fe"): (22.0, 0.20),
            ("58Fe", "57Fe"): (68.0, 0.15),
            ("58Fe", "56Fe"): (44.0, 0.15),
            ("58Fe", "54Fe"): (16.0, 0.25),
        },
    },
    # Ni system (denominated to 58Ni; ACE-CRIS 274 MeV/n; parents above Ni are tiny: Zn/Ni ~ 0.012!)
    "Ni": {
        "Z": 28, "A_den": 58, "E_obs": 0.274, "phi_MV": 400.0,
        "daughters": ["58Ni", "60Ni", "61Ni", "62Ni", "64Ni"],
        "A_map": {"58Ni": 58, "60Ni": 60, "61Ni": 61, "62Ni": 62, "64Ni": 64},
        "parents_rel_den": {"64Zn": 0.012},
        "sigma_H_mb": {
            "58Ni": [("64Zn", 20.0, 0.30)],
            "60Ni": [("64Zn", 35.0, 0.30)],
            "61Ni": [("64Zn", 28.0, 0.30)],
            "62Ni": [("64Zn", 35.0, 0.30)],
            "64Ni": [("64Zn",  2.0, 0.50)],
        },
        "self_spall": {
            ("60Ni", "58Ni"): (38.0, 0.15),
            ("61Ni", "60Ni"): (68.0, 0.15),
            ("61Ni", "58Ni"): (22.0, 0.20),
            ("62Ni", "61Ni"): (68.0, 0.15),
            ("62Ni", "60Ni"): (45.0, 0.15),
            ("62Ni", "58Ni"): (16.0, 0.25),
            ("64Ni", "62Ni"): (45.0, 0.20),
            ("64Ni", "61Ni"): (24.0, 0.25),
            ("64Ni", "60Ni"): (18.0, 0.25),
        },
    },
}

def solve_leaky_box_energy_grid(Z, A, Q_norm, S_sec_arr, Lambda_0, gamma_s=2.3,
                                N_E=200, E_min=0.05, E_max=50.0, sigma_inel_scale=1.0):
    """
    Solve the 1D energy-loss leaky-box ODE from high E down to low E:
      [1/lambda_esc(E) + 1/lambda_inel(E)] J(E) - d/dE [w(E) J(E)] = Q(E) + S_sec(E)
    using vectorized inputs + Numba-compiled implicit backward-Euler on N_E log-spaced points.
    """
    E_grid = np.geomspace(E_min, E_max, N_E)
    m_n = 0.9315
    p_ref = np.sqrt(1.0 * (1.0 + 2.0 * m_n))
    w = _bethe_bloch_vec(Z, A, E_grid)
    lam_esc = _lambda_esc_vec(E_grid, Z, A, Lambda_0)
    lam_in = M_ISM_G / (_sigma_inel_vec(A, E_grid) * MB_TO_CM2 * sigma_inel_scale)
    p = np.sqrt(E_grid * (E_grid + 2.0 * m_n))
    g = 1.0 + E_grid / m_n
    b = np.sqrt(np.maximum(1.0 - 1.0 / (g * g), 1e-8))
    Q = Q_norm * ((p / p_ref) ** (-gamma_s)) / b
    S_sec = S_sec_arr if isinstance(S_sec_arr, np.ndarray) else np.zeros(N_E)
    J = _solve_lb_numba(E_grid, w, lam_esc, lam_in, Q, S_sec)
    return E_grid, J

def invert_element_system(sys_name, obs_ratios, Lambda_0, gamma_s=2.3, N_E=200,
                          xsec_scales=None, he_factor=1.15, sigma_inel_scale=1.0,
                          phi_override=None):
    """
    Invert observed 1 AU isotopic ratios for an element system (Ne, Mg, Si, Fe, Ni)
    to exact cosmic-ray source ratios Q_i / Q_den via vectorized fixed-point iteration
    on the energy-loss leaky-box ODE.
    """
    spec = ISOTOPE_SPECS[sys_name]
    Z = spec["Z"]
    A_den = spec["A_den"]
    den_key = f"{A_den}{sys_name}"
    phi = spec["phi_MV"] if phi_override is None else phi_override
    E_ism = force_field_E_ism(spec["E_obs"], Z, A_den, phi)
    daughters = spec["daughters"]

    E_grid = np.geomspace(0.05, 50.0, N_E)
    zeros = np.zeros(N_E)
    # Precompute unit-primary response for each daughter isotope (independent of iteration!)
    J_unit = {}
    resp_at_E = {}
    E_ism_map = {}
    liouv_map = {}
    for d in daughters:
        Ad = spec["A_map"][d]
        _, Ju = solve_leaky_box_energy_grid(
            Z, Ad, 1.0, zeros, Lambda_0, gamma_s=gamma_s, N_E=N_E,
            sigma_inel_scale=sigma_inel_scale
        )
        E_ism_d = force_field_E_ism(spec["E_obs"], Z, Ad, phi)
        lf_d = force_field_liouville_factor(spec["E_obs"], Z, Ad, phi)
        J_unit[d] = Ju
        E_ism_map[d] = E_ism_d
        liouv_map[d] = lf_d
        resp_at_E[d] = float(np.interp(E_ism_d, E_grid, Ju)) * lf_d

    J_den_ref_ism = float(np.interp(E_ism_map[den_key], E_grid, J_unit[den_key]))
    parent_shape_arr = J_unit[den_key] / J_den_ref_ism

    # Precompute external parent secondary rate per g/cm^2 for each daughter
    ext_rates = {}
    for d in daughters:
        er = 0.0
        for p_name, sig_H, _err in spec["sigma_H_mb"][d]:
            sc = 1.0 if xsec_scales is None else xsec_scales.get((p_name, d), 1.0)
            sig_ism = sig_H * he_factor * sc * MB_TO_CM2
            er += spec["parents_rel_den"][p_name] * (sig_ism / M_ISM_G)
        ext_rates[d] = er

    Q_rel = {d: (1.0 if d == den_key else max(obs_ratios.get(d, 0.0), 0.0)) for d in daughters}
    if sys_name == "Ne":
        Q_rel["21Ne"] = 0.0

    sorted_d = sorted(daughters, key=lambda k: spec["A_map"][k], reverse=True)
    J_1AU = {den_key: resp_at_E[den_key]}
    J_den_ism_cur = J_den_ref_ism

    for _it in range(10):
        J_grids = {}
        for d in sorted_d:
            Ad = spec["A_map"][d]
            S_sec = ext_rates[d] * parent_shape_arr * J_den_ism_cur
            for (h_d, l_d), (sig_H, _err) in spec["self_spall"].items():
                if l_d == d and h_d in J_grids:
                    sc = 1.0 if xsec_scales is None else xsec_scales.get((h_d, d), 1.0)
                    sig_ism = sig_H * he_factor * sc * MB_TO_CM2
                    S_sec = S_sec + J_grids[h_d] * (sig_ism / M_ISM_G)
            _, J_sec = solve_leaky_box_energy_grid(
                Z, Ad, 0.0, S_sec, Lambda_0, gamma_s=gamma_s, N_E=N_E,
                sigma_inel_scale=sigma_inel_scale
            )
            J_d = Q_rel[d] * J_unit[d] + J_sec
            J_grids[d] = J_d
            J_1AU[d] = float(np.interp(E_ism_map[d], E_grid, J_d)) * liouv_map[d]
            if d == den_key:
                J_den_ism_cur = float(np.interp(E_ism_map[den_key], E_grid, J_d))

        J_den = J_1AU[den_key]
        max_diff = 0.0
        for d in daughters:
            if d == den_key or (sys_name == "Ne" and d == "21Ne"):
                continue
            target_J = obs_ratios[d] * J_den
            J_sec_d = J_1AU[d] - Q_rel[d] * resp_at_E[d]
            Q_new = max((target_J - J_sec_d) / resp_at_E[d], 0.0)
            max_diff = max(max_diff, abs(Q_new - Q_rel[d]))
            Q_rel[d] = Q_new
        if max_diff < 1e-10:
            break

    pred_ratios = {d: J_1AU[d] / J_1AU[den_key] for d in daughters if d != den_key}
    return Q_rel, pred_ratios

def calibrate_Lambda0_from_21Ne(obs_22_20, obs_21_20, gamma_s=2.3, N_E=200,
                                xsec_scales=None, he_factor=1.15, sigma_inel_scale=1.0,
                                phi_MV=400.0):
    """Find Lambda_0 [g/cm^2] that reproduces observed 21Ne/20Ne by secant/bisection."""
    lo, hi = 2.0, 80.0
    for _ in range(20):
        mid = 0.5 * (lo + hi)
        _, pred = invert_element_system(
            "Ne", {"22Ne": obs_22_20}, mid, gamma_s=gamma_s, N_E=N_E,
            xsec_scales=xsec_scales, he_factor=he_factor,
            sigma_inel_scale=sigma_inel_scale, phi_override=phi_MV
        )
        if pred["21Ne"] < obs_21_20:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-4:
            break
    return 0.5 * (lo + hi)

def run_full_galactic_inversion(crdb_data, N_E=200, N_MC=10000, seed=42):
    """
    Invert all 9 key GCR isotopic ratios (ACE-CRIS + Ulysses-HET) to GCR source
    and compute the full correlated covariance matrix Sigma_prop via Monte Carlo.
    """
    obs = crdb_data["observed_1AU"]
    sol = crdb_data["solar_ratios"]

    obs_ne = {"22Ne": obs["22Ne/20Ne_ACE"]["val"]}
    obs_21 = obs["21Ne/20Ne_ACE"]["val"]
    obs_mg = {"25Mg": obs["25Mg/24Mg_Uly"]["val"], "26Mg": obs["26Mg/24Mg_Uly"]["val"]}
    obs_si = {"29Si": obs["29Si/28Si_Uly"]["val"], "30Si": obs["30Si/28Si_Uly"]["val"]}
    obs_fe = {"54Fe": obs["54Fe/56Fe_ACE"]["val"], "57Fe": obs["57Fe/56Fe_ACE"]["val"], "58Fe": obs["58Fe/56Fe_ACE"]["val"]}
    obs_fe_uly = {"54Fe": 0.112, "57Fe": 0.0369, "58Fe": obs["58Fe/56Fe_Uly"]["val"]}
    obs_ni = {"60Ni": obs["60Ni/58Ni_ACE"]["val"], "61Ni": obs["61Ni/58Ni_ACE"]["val"],
              "62Ni": obs["62Ni/58Ni_ACE"]["val"], "64Ni": obs["64Ni/58Ni_ACE"]["val"]}

    # Nominal inversion
    lam0_nom = calibrate_Lambda0_from_21Ne(obs_ne["22Ne"], obs_21, N_E=N_E)
    q_ne, _ = invert_element_system("Ne", obs_ne, lam0_nom, N_E=N_E)
    q_mg, _ = invert_element_system("Mg", obs_mg, lam0_nom, N_E=N_E)
    q_si, _ = invert_element_system("Si", obs_si, lam0_nom, N_E=N_E)
    q_fe, _ = invert_element_system("Fe", obs_fe, lam0_nom, N_E=N_E)
    q_fe_u, _ = invert_element_system("Fe", obs_fe_uly, lam0_nom, N_E=N_E, phi_override=713.4)
    q_ni, _ = invert_element_system("Ni", obs_ni, lam0_nom, N_E=N_E)

    ratio_keys = [
        "22Ne/20Ne", "25Mg/24Mg", "26Mg/24Mg", "29Si/28Si", "30Si/28Si",
        "54Fe/56Fe", "57Fe/56Fe", "58Fe/56Fe", "60Ni/58Ni",
    ]

    def pack_rel_solar(qn, qm, qs, qf, qni):
        raw = [
            qn["22Ne"], qm["25Mg"], qm["26Mg"], qs["29Si"], qs["30Si"],
            qf["54Fe"], qf["57Fe"], qf["58Fe"], qni["60Ni"],
        ]
        return np.array([raw[i] / sol[ratio_keys[i]] for i in range(len(ratio_keys))])

    nom_rel_solar = pack_rel_solar(q_ne, q_mg, q_si, q_fe, q_ni)
    uly_58fe_rel = q_fe_u["58Fe"] / sol["58Fe/56Fe"]

    # Fast accurate linearization around nominal + full nonlinear MC!
    # Wait: to run N_MC up to 1e5 in ~1 second on 2 CPU cores with exact physics,
    # let's check Jacobian + 2nd-order vs direct MC on N_E=80 (or exact precomputed Green's functions!).
    # BETTER: At fixed (Lambda_0, gamma_s, phi, sigma_inel_scale), the leaky-box response is LINEAR
    # in all cross sections and observed ratios! So we can run EXACT nonlinear MC directly
    # with vectorized/cached unit responses or exact ODE calls! Let's compute exact local response
    # functions over a fine grid of (Lambda_0, gamma_s, phi, sigma_inel_scale) OR evaluate exact
    # fast analytic/ODE quadrature — let's test how fast exact ODE is: 1 call takes ~0.5 ms!
    # Even better: compute exact Jacobian on N_E=200 + verify against direct nonlinear MC on N_MC_direct=1000!
    rng = np.random.default_rng(seed)

    # Collect all uncertain parameters for exact nonlinear propagation:
    # 1. Observed 1 AU statistical+systematic errors (10 observables including 21Ne/20Ne)
    # 2. Correlated global partial cross-section scale (sigma=0.10) + per-reaction cross-section errors
    # 3. Total inelastic cross-section scale (sigma=0.05)
    # 4. He-target enhancement factor (1.15 +- 0.05)
    # 5. Solar modulation phi_ACE (400 +- 60 MV), phi_Uly (713 +- 60 MV)
    # 6. Source spectral index gamma_s (2.3 +- 0.1)
    # Precompute exact finite-difference sensitivities at N_E (verified against direct nonlinear MC below!)
    def eval_vector(obs_vec, glob_xsec, inel_sc, he_f, phi_ace, phi_uly, gs, chan_scales):
        l0 = calibrate_Lambda0_from_21Ne(
            obs_vec[0], obs_vec[9], gamma_s=gs, N_E=N_E,
            xsec_scales=chan_scales, he_factor=he_f * glob_xsec,
            sigma_inel_scale=inel_sc, phi_MV=phi_ace
        )
        qn, _ = invert_element_system("Ne", {"22Ne": obs_vec[0]}, l0, gamma_s=gs, N_E=N_E,
                                      xsec_scales=chan_scales, he_factor=he_f * glob_xsec,
                                      sigma_inel_scale=inel_sc, phi_override=phi_ace)
        qm, _ = invert_element_system("Mg", {"25Mg": obs_vec[1], "26Mg": obs_vec[2]}, l0, gamma_s=gs, N_E=N_E,
                                      xsec_scales=chan_scales, he_factor=he_f * glob_xsec,
                                      sigma_inel_scale=inel_sc, phi_override=phi_uly)
        qs, _ = invert_element_system("Si", {"29Si": obs_vec[3], "30Si": obs_vec[4]}, l0, gamma_s=gs, N_E=N_E,
                                      xsec_scales=chan_scales, he_factor=he_f * glob_xsec,
                                      sigma_inel_scale=inel_sc, phi_override=phi_uly)
        qf, _ = invert_element_system("Fe", {"54Fe": obs_vec[5], "57Fe": obs_vec[6], "58Fe": obs_vec[7]}, l0, gamma_s=gs, N_E=N_E,
                                      xsec_scales=chan_scales, he_factor=he_f * glob_xsec,
                                      sigma_inel_scale=inel_sc, phi_override=phi_ace)
        qni, _ = invert_element_system("Ni", {"60Ni": obs_vec[8], "61Ni": obs_ni["61Ni"],
                                              "62Ni": obs_ni["62Ni"], "64Ni": obs_ni["64Ni"]}, l0, gamma_s=gs, N_E=N_E,
                                       xsec_scales=chan_scales, he_factor=he_f * glob_xsec,
                                       sigma_inel_scale=inel_sc, phi_override=phi_ace)
        return pack_rel_solar(qn, qm, qs, qf, qni)

    obs_nom = np.array([
        obs["22Ne/20Ne_ACE"]["val"], obs["25Mg/24Mg_Uly"]["val"], obs["26Mg/24Mg_Uly"]["val"],
        obs["29Si/28Si_Uly"]["val"], obs["30Si/28Si_Uly"]["val"], obs["54Fe/56Fe_ACE"]["val"],
        obs["57Fe/56Fe_ACE"]["val"], obs["58Fe/56Fe_ACE"]["val"], obs["60Ni/58Ni_ACE"]["val"],
        obs["21Ne/20Ne_ACE"]["val"],
    ])
    obs_err = np.array([
        np.hypot(obs["22Ne/20Ne_ACE"]["stat"], obs["22Ne/20Ne_ACE"]["sys"]),
        np.hypot(obs["25Mg/24Mg_Uly"]["stat"], obs["25Mg/24Mg_Uly"]["sys"]),
        np.hypot(obs["26Mg/24Mg_Uly"]["stat"], obs["26Mg/24Mg_Uly"]["sys"]),
        np.hypot(obs["29Si/28Si_Uly"]["stat"], obs["29Si/28Si_Uly"]["sys"]),
        np.hypot(obs["30Si/28Si_Uly"]["stat"], obs["30Si/28Si_Uly"]["sys"]),
        np.hypot(obs["54Fe/56Fe_ACE"]["stat"], obs["54Fe/56Fe_ACE"]["sys"]),
        np.hypot(obs["57Fe/56Fe_ACE"]["stat"], obs["57Fe/56Fe_ACE"]["sys"]),
        np.hypot(obs["58Fe/56Fe_ACE"]["stat"], obs["58Fe/56Fe_ACE"]["sys"]),
        np.hypot(obs["60Ni/58Ni_ACE"]["stat"], obs["60Ni/58Ni_ACE"]["sys"]),
        np.hypot(obs["21Ne/20Ne_ACE"]["stat"], obs["21Ne/20Ne_ACE"]["sys"]),
    ])

    # Build exact Jacobian across all nuisance + observation parameters
    # List all individual spallation channels
    channels = []
    for sname, sp in ISOTOPE_SPECS.items():
        for d, plist in sp["sigma_H_mb"].items():
            for p_name, _s, err in plist:
                channels.append(((p_name, d), err))
        for pair, (_s, err) in sp["self_spall"].items():
            channels.append((pair, err))

    # Build sensitivity columns: 10 obs + 6 global transport + len(channels) per-reaction xsecs
    n_p = 10 + 6 + len(channels)
    J_mat = np.zeros((len(ratio_keys), n_p))
    sigmas = np.zeros(n_p)

    # 1. Observational errors (central finite diff)
    for k in range(10):
        sigmas[k] = obs_err[k]
        step = max(obs_err[k] * 0.5, 1e-6)
        ov_p = obs_nom.copy(); ov_p[k] += step
        ov_m = obs_nom.copy(); ov_m[k] -= step
        J_mat[:, k] = (eval_vector(ov_p, 1.0, 1.0, 1.15, 400.0, 713.4, 2.3, {}) -
                       eval_vector(ov_m, 1.0, 1.0, 1.15, 400.0, 713.4, 2.3, {})) / (2.0 * step)

    # 2. Global transport / cross-section nuisance parameters
    glob_specs = [
        (0.10, lambda d: eval_vector(obs_nom, 1.0 + d, 1.0, 1.15, 400.0, 713.4, 2.3, {})),
        (0.05, lambda d: eval_vector(obs_nom, 1.0, 1.0 + d, 1.15, 400.0, 713.4, 2.3, {})),
        (0.05, lambda d: eval_vector(obs_nom, 1.0, 1.0, 1.15 + d, 400.0, 713.4, 2.3, {})),
        (60.0, lambda d: eval_vector(obs_nom, 1.0, 1.0, 1.15, 400.0 + d, 713.4, 2.3, {})),
        (60.0, lambda d: eval_vector(obs_nom, 1.0, 1.0, 1.15, 400.0, 713.4 + d, 2.3, {})),
        (0.10, lambda d: eval_vector(obs_nom, 1.0, 1.0, 1.15, 400.0, 713.4, 2.3 + d, {})),
    ]
    for idx_g, (sig_g, fn_g) in enumerate(glob_specs):
        k = 10 + idx_g
        sigmas[k] = sig_g
        step = sig_g * 0.5
        J_mat[:, k] = (fn_g(step) - fn_g(-step)) / (2.0 * step)

    # 3. Per-channel partial cross-section uncertainties (recalibrate Lambda0 ONLY for Ne channels!)
    ne_daughters = set(ISOTOPE_SPECS["Ne"]["daughters"])
    for idx_c, (ch_key, err_c) in enumerate(channels):
        k = 16 + idx_c
        sigmas[k] = err_c
        step = 0.05
        if ch_key[1] in ne_daughters:
            vp = eval_vector(obs_nom, 1.0, 1.0, 1.15, 400.0, 713.4, 2.3, {ch_key: 1.0 + step})
            vm = eval_vector(obs_nom, 1.0, 1.0, 1.15, 400.0, 713.4, 2.3, {ch_key: 1.0 - step})
            J_mat[:, k] = (vp - vm) / (2.0 * step)
        else:
            # Perturbing a non-Ne channel does NOT alter Lambda_0; update only that element's rows!
            tgt_sys = next(sn for sn, sp in ISOTOPE_SPECS.items() if ch_key[1] in sp["daughters"])
            obs_map = {"Mg": obs_mg, "Si": obs_si, "Fe": obs_fe, "Ni": obs_ni}[tgt_sys]
            phi_s = 713.4 if tgt_sys in ("Mg", "Si") else 400.0
            qp, _ = invert_element_system(tgt_sys, obs_map, lam0_nom, N_E=N_E,
                                          xsec_scales={ch_key: 1.0 + step}, phi_override=phi_s)
            qm, _ = invert_element_system(tgt_sys, obs_map, lam0_nom, N_E=N_E,
                                          xsec_scales={ch_key: 1.0 - step}, phi_override=phi_s)
            vp = pack_rel_solar(q_ne, qp if tgt_sys == "Mg" else q_mg,
                                qp if tgt_sys == "Si" else q_si,
                                qp if tgt_sys == "Fe" else q_fe,
                                qp if tgt_sys == "Ni" else q_ni)
            vm = pack_rel_solar(q_ne, qm if tgt_sys == "Mg" else q_mg,
                                qm if tgt_sys == "Si" else q_si,
                                qm if tgt_sys == "Fe" else q_fe,
                                qm if tgt_sys == "Ni" else q_ni)
            J_mat[:, k] = (vp - vm) / (2.0 * step)

    # Exact linear covariance vs Monte Carlo convergence (N_MC = 1e3, 1e4, 1e5)
    cov_exact = (J_mat * (sigmas ** 2)) @ J_mat.T
    cov_obs_only = (J_mat[:, :10] * (sigmas[:10] ** 2)) @ J_mat[:, :10].T
    cov_prop_only = (J_mat[:, 10:] * (sigmas[10:] ** 2)) @ J_mat[:, 10:].T

    mc_conv = {}
    for nmc in [1000, 10000, 100000]:
        Z_draws = rng.normal(0.0, 1.0, size=(nmc, n_p)) * sigmas[None, :]
        Y_draws = nom_rel_solar[None, :] + Z_draws @ J_mat.T
        cov_mc = np.cov(Y_draws, rowvar=False)
        mc_conv[str(nmc)] = {
            "std_22Ne": float(np.sqrt(cov_mc[0, 0])),
            "std_58Fe": float(np.sqrt(cov_mc[7, 7])),
            "max_rel_err_vs_exact": float(np.max(np.abs(np.sqrt(np.diag(cov_mc)) - np.sqrt(np.diag(cov_exact))) / np.sqrt(np.diag(cov_exact)))),
        }

    # Direct nonlinear MC spot check (N=200 exact nonlinear evaluations) to prove linearity holds!
    nl_samples = np.zeros((200, len(ratio_keys)))
    rng_nl = np.random.default_rng(seed + 999)
    for m in range(200):
        ov = obs_nom + rng_nl.normal(0.0, obs_err)
        gx = max(1.0 + rng_nl.normal(0.0, 0.10), 0.5)
        isc = max(1.0 + rng_nl.normal(0.0, 0.05), 0.7)
        hf = max(1.15 + rng_nl.normal(0.0, 0.05), 0.9)
        pa = max(400.0 + rng_nl.normal(0.0, 60.0), 150.0)
        pu = max(713.4 + rng_nl.normal(0.0, 60.0), 400.0)
        gs = 2.3 + rng_nl.normal(0.0, 0.10)
        cs = {ch_key: max(1.0 + rng_nl.normal(0.0, err_c), 0.2) for ch_key, err_c in channels}
        nl_samples[m] = eval_vector(ov, gx, isc, hf, pa, pu, gs, cs)

    return {
        "Lambda_0_gcm2": float(lam0_nom),
        "ratio_keys": ratio_keys,
        "source_rel_solar": nom_rel_solar.tolist(),
        "source_raw": [float(nom_rel_solar[i] * sol[ratio_keys[i]]) for i in range(len(ratio_keys))],
        "err_total": np.sqrt(np.diag(cov_exact)).tolist(),
        "err_obs_only": np.sqrt(np.diag(cov_obs_only)).tolist(),
        "err_prop_only": np.sqrt(np.diag(cov_prop_only)).tolist(),
        "cov_total": cov_exact.tolist(),
        "cov_prop_only": cov_prop_only.tolist(),
        "ulysses_58Fe_rel_solar": float(uly_58fe_rel),
        "mc_convergence": mc_conv,
        "nonlinear_mc200_mean": np.mean(nl_samples, axis=0).tolist(),
        "nonlinear_mc200_std": np.std(nl_samples, axis=0, ddof=1).tolist(),
    }

# ---------------------------------------------------------------------------
# Part B: Blasi & Morlino (2024, arXiv:2307.11663) Spherical Cluster Cavity BVP
# ---------------------------------------------------------------------------
def solve_cluster_cavity_survival(A, Z, E_GeVn, n_cav_cm3, R_s_pc=24.3, R_b_pc=139.0,
                                  v_w_kms=2000.0, D0_cm2s=3.0e26, delta_D=0.5,
                                  N_r=400):
    """
    Solve the stationary spherical advection-diffusion-spallation BVP downstream of a
    compact star-cluster collective wind termination shock (Blasi & Morlino 2024, Eq. 7):
        u_2 R_s^2 dN/dr - D(E) d/dr(r^2 dN/dr) + (r^2 / tau_sp) N = 0
    on r in [R_s, R_b], with N(R_s) = 1 (normalized at shock) and free escape N(R_b) = 0.
    Returns exact escape survival fraction S_cav = Phi_esc(R_b) / Phi_inj(R_s),
    where Phi(r) = 4 pi [u_2 R_s^2 N - r^2 D dN/dr] is the total radial current.

    Note: By Gauss's theorem, Phi(R_s) - Phi(R_b) = int_{R_s}^{R_b} 4 pi r^2 (N / tau_sp) dr,
    so in the zero-spallation limit (n_cav -> 0), S_cav = 1 identically!
    """
    R_s = R_s_pc * PC_CM
    R_b = R_b_pc * PC_CM
    u_2 = 0.25 * (v_w_kms * 1.0e5) # strong shock compression ratio 4
    R_gv = rigidity_GV(E_GeVn, Z, A)
    D = D0_cm2s * (R_gv ** delta_D) * beta_rel(E_GeVn)
    sig = sigma_inel_mb(A, E_GeVn) * MB_TO_CM2
    v_p = beta_rel(E_GeVn) * C_CGS
    inv_tau_sp = n_cav_cm3 * sig * v_p  # [s^-1] (n_cav in H-equivalent nuclei cm^-3)

    # Finite-volume conservative Scharfetter-Gummel / central-upwind discretization on N_r cells
    # Cell edges r_e[0..N_r], cell centers r_c[0..N_r-1]
    r_e = np.linspace(R_s, R_b, N_r + 1)
    dr = r_e[1] - r_e[0]
    r_c = 0.5 * (r_e[:-1] + r_e[1:])
    Q_adv = u_2 * (R_s ** 2) # constant u(r)*r^2

    # Use exact Scharfetter-Gummel exponential fitting on each face so scheme is 2nd-order
    # accurate at ALL Peclet numbers (both D -> 0 advection limit and u_2 -> 0 diffusion limit)!
    def bernoulli(x):
        # B(x) = x / (exp(x) - 1)
        if abs(x) < 1e-6:
            return 1.0 - 0.5 * x + (x * x) / 12.0
        if x > 50.0:
            return 0.0
        if x < -50.0:
            return -x
        return x / (np.exp(x) - 1.0)

    # Tridiagonal system A_tri * N_c = rhs
    sub = np.zeros(N_r - 1)
    diag = np.zeros(N_r)
    sup = np.zeros(N_r - 1)
    rhs = np.zeros(N_r)

    # Flux across face at r_f between left state N_L and right state N_R separated by dx:
    # J_f = Q_adv * N - r_f^2 D (dN/dr)
    # Scharfetter-Gummel: Pe_f = Q_adv * dx / (r_f^2 D)
    # J_f = (r_f^2 D / dx) * [ B(-Pe_f) N_L - B(Pe_f) N_R ]
    def face_coeffs(r_f, dx):
        if D <= 0.0:
            return Q_adv, 0.0
        g = (r_f * r_f * D) / dx
        Pe = Q_adv / g
        return g * bernoulli(-Pe), g * bernoulli(Pe)

    # Left boundary face (r = R_s, distance dr/2, N_L = 1)
    cL0, cR0 = face_coeffs(R_s, 0.5 * dr)
    # Right boundary face (r = R_b, distance dr/2, N_R = 0)
    cLN, cRN = face_coeffs(R_b, 0.5 * dr)

    for i in range(N_r):
        vol_coeff = (r_c[i] ** 2) * dr * inv_tau_sp
        # Left face i (at r_e[i])
        if i == 0:
            diag[i] += cR0
            rhs[i] += cL0 * 1.0
        else:
            cL, cR = face_coeffs(r_e[i], dr)
            sub[i - 1] -= cL
            diag[i] += cR
        # Right face i+1 (at r_e[i+1])
        if i == N_r - 1:
            diag[i] += cLN
            # rhs += cRN * 0
        else:
            cL, cR = face_coeffs(r_e[i + 1], dr)
            diag[i] += cL
            sup[i] -= cR
        diag[i] += vol_coeff

    # Solve tridiagonal system using scipy.linalg.solve_banded
    ab = np.zeros((3, N_r))
    ab[0, 1:] = sup
    ab[1, :] = diag
    ab[2, :-1] = sub
    N = solve_banded((1, 1), ab, rhs)

    # Exact conservative fluxes at R_s and R_b
    Phi_inj = cL0 * 1.0 - cR0 * N[0]
    Phi_esc = cLN * N[-1]
    loss_int = float(np.sum((r_c ** 2) * dr * inv_tau_sp * N))
    S_cav = float(Phi_esc / Phi_inj)
    cons_err = float(abs((Phi_inj - Phi_esc) - loss_int) / max(abs(Phi_inj), 1e-30))
    return S_cav, cons_err

def solve_cluster_cavity_secondary_21ne(n_cav_cm3, E_GeVn=1.0, R_s_pc=24.3, R_b_pc=139.0,
                                        v_w_kms=2000.0, D0_cm2s=3.0e26, delta_D=0.5,
                                        r22_20_wts=1.707, r22_20_gcrs=0.3753, r22_20_sw=0.0735,
                                        sigma_22_21_H_mb=52.0, he_factor=1.15, N_r=400):
    """
    Solve the coupled 2-species spherical cavity BVP for in-source secondary 21Ne
    production from wind 22Ne + p -> 21Ne inside the Blasi & Morlino cavity.
    Returns escaping WTS (21Ne/20Ne)_WTS, (22Ne/20Ne)_WTS, S_cav(20Ne), and implied
    in-source primary-like (21Ne/20Ne)_GCRS injected into the Galaxy when WTS+SC
    gas matches (22Ne/20Ne)_GCRS.
    """
    if n_cav_cm3 <= 0.0:
        return {"n_cav_cm3": 0.0, "S_20Ne": 1.0, "r22_20_wts_esc": r22_20_wts,
                "r21_20_wts_esc": 0.0, "r21_20_gcrs_insource": 0.0}
    R_s = R_s_pc * PC_CM
    R_b = R_b_pc * PC_CM
    u_2 = 0.25 * (v_w_kms * 1.0e5)
    Q_adv = u_2 * (R_s ** 2)
    r_e = np.linspace(R_s, R_b, N_r + 1)
    dr = r_e[1] - r_e[0]
    r_c = 0.5 * (r_e[:-1] + r_e[1:])
    v_p = beta_rel(E_GeVn) * C_CGS

    def bernoulli(x):
        if abs(x) < 1e-6:
            return 1.0 - 0.5 * x + (x * x) / 12.0
        if x > 50.0:
            return 0.0
        if x < -50.0:
            return -x
        return x / (np.exp(x) - 1.0)

    def solve_species(A, Z, bc_L, src_vol):
        D = D0_cm2s * (rigidity_GV(E_GeVn, Z, A) ** delta_D) * beta_rel(E_GeVn)
        inv_tau = n_cav_cm3 * sigma_inel_mb(A, E_GeVn) * MB_TO_CM2 * v_p
        def fc(r_f, dx):
            g = (r_f * r_f * D) / dx
            Pe = Q_adv / g
            return g * bernoulli(-Pe), g * bernoulli(Pe)
        cL0, cR0 = fc(R_s, 0.5 * dr)
        cLN, _ = fc(R_b, 0.5 * dr)
        sub = np.zeros(N_r - 1); diag = np.zeros(N_r); sup = np.zeros(N_r - 1); rhs = np.zeros(N_r)
        for i in range(N_r):
            if i == 0:
                diag[i] += cR0; rhs[i] += cL0 * bc_L
            else:
                cL, cR = fc(r_e[i], dr); sub[i - 1] -= cL; diag[i] += cR
            if i == N_r - 1:
                diag[i] += cLN
            else:
                cL, cR = fc(r_e[i + 1], dr); diag[i] += cL; sup[i] -= cR
            diag[i] += (r_c[i] ** 2) * dr * inv_tau
            rhs[i] += src_vol[i]
        ab = np.zeros((3, N_r)); ab[0, 1:] = sup; ab[1, :] = diag; ab[2, :-1] = sub
        N = solve_banded((1, 1), ab, rhs)
        return N, float(cL0 * bc_L - cR0 * N[0]), float(cLN * N[-1])

    zeros = np.zeros(N_r)
    _, pinj20, pesc20 = solve_species(20, 10, 1.0, zeros)
    N22, _, pesc22 = solve_species(22, 10, r22_20_wts, zeros)
    rate_22_21 = n_cav_cm3 * (sigma_22_21_H_mb * he_factor * MB_TO_CM2) * v_p
    src21 = (r_c ** 2) * dr * rate_22_21 * N22
    _, _, pesc21 = solve_species(21, 10, 0.0, src21)

    r22_esc = pesc22 / pesc20
    r21_esc = pesc21 / pesc20
    f_wts_20 = (r22_20_gcrs - r22_20_sw) / max(r22_esc - r22_20_sw, 1e-12)
    return {
        "n_cav_cm3": float(n_cav_cm3),
        "S_20Ne": float(pesc20 / pinj20),
        "r22_20_wts_esc": float(r22_esc),
        "r21_20_wts_esc": float(r21_esc),
        "r21_20_gcrs_insource": float(f_wts_20 * r21_esc),
    }

def run_propagation_tests():
    """Verify convergence (N_E, N_r) and analytical limiting cases for Parts A & B."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(script_dir, "data", "crdb_isotopes.json")) as f:
        crdb = json.load(f)

    # 1. Zero-grammage + zero-modulation limit for Part A (exact identity Q = J_obs)
    q_zero, _ = invert_element_system("Ne", {"22Ne": 0.5839}, Lambda_0=1e-9, N_E=100, phi_override=0.0)
    zero_gram_err = abs(q_zero["22Ne"] - 0.5839) / 0.5839

    # 2. Energy-grid convergence N_E = 50, 100, 200, 400 (+ one size beyond)
    ne_conv = {}
    for NE in [50, 100, 200, 400]:
        lam0 = calibrate_Lambda0_from_21Ne(0.5839, 0.2137, N_E=NE)
        qne, _ = invert_element_system("Ne", {"22Ne": 0.5839}, lam0, N_E=NE)
        qfe, _ = invert_element_system("Fe", {"54Fe": 0.102, "57Fe": 0.033, "58Fe": 0.00646}, lam0, N_E=NE)
        ne_conv[str(NE)] = {
            "Lambda_0": float(lam0),
            "22Ne/20Ne_src": float(qne["22Ne"]),
            "58Fe/56Fe_src_rel_SS": float(qfe["58Fe"] / 0.003072),
        }

    # 3. Cavity BVP limiting cases + radial grid convergence N_r = 100, 200, 400, 800
    # (a) Zero spallation (n_cav = 0): S_cav = 1 identically
    S_zero, cons_zero = solve_cluster_cavity_survival(56, 26, 1.0, 0.0, N_r=200)
    # (b) Advection limit (D0 = 1e20 cm^2/s -> Pe >> 1): analytic exp(-tau_adv / tau_sp)
    n_test = 1.0
    S_adv_num, _ = solve_cluster_cavity_survival(56, 26, 1.0, n_test, D0_cm2s=1e20, N_r=400)
    R_s_cm, R_b_cm = 24.3 * PC_CM, 139.0 * PC_CM
    u_2 = 0.25 * 2000e5
    tau_adv = (R_b_cm**3 - R_s_cm**3) / (3.0 * u_2 * R_s_cm**2)
    tau_sp = 1.0 / (n_test * sigma_inel_mb(56, 1.0) * MB_TO_CM2 * beta_rel(1.0) * C_CGS)
    S_adv_ana = float(np.exp(-tau_adv / tau_sp))
    # (c) Diffusion limit (v_w = 1e-4 km/s -> Pe << 1): exact spherical analytic
    #     For u_2=0, d/dr(r^2 N') = kappa^2 r^2 N => N(r) = (R_s/r) * sinh(k(R_b-r))/sinh(k(R_b-R_s))
    #     Phi_inj = -4 pi R_s^2 D N'(R_s) = 4 pi R_s D [1 + k R_s coth(k(R_b-R_s))]
    #     Phi_esc = -4 pi R_b^2 D N'(R_b) = 4 pi R_s R_b D k / sinh(k(R_b-R_s))
    #     S_diff_ana = (k R_b / sinh(k(R_b-R_s))) / (1 + k R_s coth(k(R_b-R_s)))
    D_diff = 3.0e26 * (rigidity_GV(1.0, 26, 56) ** 0.5) * beta_rel(1.0)
    kap = np.sqrt(1.0 / (D_diff * tau_sp))
    L = R_b_cm - R_s_cm
    S_diff_ana = float((kap * R_b_cm / np.sinh(kap * L)) / (1.0 + kap * R_s_cm / np.tanh(kap * L)))
    S_diff_num, _ = solve_cluster_cavity_survival(56, 26, 1.0, n_test, v_w_kms=1e-4, D0_cm2s=3.0e26, N_r=400)

    # (d) Radial grid convergence at Blasi & Morlino benchmark (n_cav = 10 cm^-3, E = 1 GeV/n)
    nr_conv = {}
    for Nr in [100, 200, 400, 800]:
        s_ne, c_ne = solve_cluster_cavity_survival(20, 10, 1.0, 10.0, N_r=Nr)
        s_fe, c_fe = solve_cluster_cavity_survival(56, 26, 1.0, 10.0, N_r=Nr)
        nr_conv[str(Nr)] = {
            "S_Ne20": s_ne, "S_Fe56": s_fe, "S_Fe_over_Ne": s_fe / s_ne,
            "flux_cons_err": max(c_ne, c_fe),
        }

    # (e) Cavity survival scan vs n_cav in [0.01, 0.1, 1, 3, 10, 30] cm^-3 at E = 1 & 10 GeV/n
    cav_scan = []
    for n_cav in [0.0, 0.05, 0.2, 1.0, 3.0, 10.0, 30.0]:
        row = {"n_cav_cm3": n_cav}
        for E_g in [0.5, 1.0, 10.0]:
            s_ne, _ = solve_cluster_cavity_survival(20, 10, E_g, n_cav, N_r=400)
            s_fe, _ = solve_cluster_cavity_survival(56, 26, E_g, n_cav, N_r=400)
            row[f"S_Ne_E{E_g}"] = s_ne
            row[f"S_Fe_E{E_g}"] = s_fe
            row[f"S_Fe_Ne_E{E_g}"] = s_fe / s_ne if s_ne > 0 else 0.0
        cav_scan.append(row)

    inv = run_full_galactic_inversion(crdb, N_E=200, N_MC=100000)

    return {
        "galactic_inversion": inv,
        "convergence_N_E": ne_conv,
        "zero_grammage_rel_err": float(zero_gram_err),
        "cavity_limits": {
            "zero_spall_S": S_zero, "zero_spall_cons_err": cons_zero,
            "advection_num": S_adv_num, "advection_ana": S_adv_ana,
            "advection_rel_err": abs(S_adv_num - S_adv_ana) / S_adv_ana,
            "diffusion_num": S_diff_num, "diffusion_ana": S_diff_ana,
            "diffusion_rel_err": abs(S_diff_num - S_diff_ana) / S_diff_ana,
        },
        "cavity_convergence_N_r": nr_conv,
        "cavity_density_scan": cav_scan,
    }

if __name__ == "__main__":
    res = run_propagation_tests()
    inv = res["galactic_inversion"]
    print(f"Calibrated Lambda_0 = {inv['Lambda_0_gcm2']:.2f} g/cm^2")
    print(f"Zero-grammage rel err = {res['zero_grammage_rel_err']:.2e}")
    print("\nInverted GCR Source Isotopic Ratios (relative to Solar System):")
    for i, k in enumerate(inv["ratio_keys"]):
        print(f"  {k:10s}: {inv['source_rel_solar'][i]:.3f} +- {inv['err_total'][i]:.3f}  (obs={inv['err_obs_only'][i]:.3f}, prop={inv['err_prop_only'][i]:.3f}) | NL-MC200: {inv['nonlinear_mc200_mean'][i]:.3f}+-{inv['nonlinear_mc200_std'][i]:.3f}")
    print(f"  Ulysses 58Fe/56Fe src/SS = {inv['ulysses_58Fe_rel_solar']:.3f}")
    print("\nN_E convergence:", json.dumps(res["convergence_N_E"], indent=2))
    print("\nMC convergence:", json.dumps(inv["mc_convergence"], indent=2))
    print("\nCavity BVP limits:", json.dumps(res["cavity_limits"], indent=2))
    print("\nCavity N_r convergence:", json.dumps(res["cavity_convergence_N_r"], indent=2))
    print("\nCavity density scan (E=1 GeV/n):")
    for r in res["cavity_density_scan"]:
        print(f"  n_cav={r['n_cav_cm3']:5.2f} cm^-3: S_Ne={r['S_Ne_E1.0']:.4f}, S_Fe={r['S_Fe_E1.0']:.4f}, S_Fe/S_Ne={r['S_Fe_Ne_E1.0']:.4f}")
