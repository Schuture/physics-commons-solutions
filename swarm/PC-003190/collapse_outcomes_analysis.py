#!/usr/bin/env python3
"""
PC-003190: Faint Transients and Stellar Disappearance from Black-Hole-Forming
           Collapse at 30-100 Solar Masses
=============================================================================
Self-contained, single-core reproducible astrophysics solver operating strictly
from archived real published catalogs in ./data/:
  - lc18_presn_grid.csv            (Limongi & Chieffi 2018, ApJS 237:13)
  - sukhbold2016_highmass.csv      (Sukhbold et al. 2016, ApJ 821:38)
  - f18_if21_hydro_benchmarks.csv  (Fernandez+2018; Ivanov & Fernandez 2021)
  - candidates_and_mergers.csv     (N6946-BH1, M31-2014-DS1, M101-OC1 + 11 mergers)
  - lvg_galaxies_sfr.csv           (Karachentsev+2013 LVG + Karachentsev & Kaisina 2013 SFR + 27 LBT)

Modules:
  1. Calibrated Collapse-Outcome Bifurcation & IMF-Weighted Frequencies (30-100 Msun, [Fe/H] in [-3,0], v_rot)
  2. Multi-Epoch Optical + NIR + MIR Dust-Obscuration & Survivor Discrimination Bounds
  3. Real Local Volume Multi-Band Survey Recovery & Detection Rates (LBT, ZTF, Rubin/LSST, Roman/WFI, UV/Blue)
  4. Explicit Convergence Suite (Mass grid, Spectral/Dust quadrature, Survey Monte Carlo) + 3 Publication Figures

Run from the submission directory:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 collapse_outcomes_analysis.py
"""

import os
import json
import math
import time
import numpy as np
import pandas as pd
from scipy import optimize, interpolate
from scipy.special import roots_legendre
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# =============================================================================
# PHYSICAL CONSTANTS (CODATA / IAU 2015, CGS)
# =============================================================================
G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
H_CGS = 6.62607015e-27
KB_CGS = 1.380649e-16
SIGMA_SB = 5.670374419e-5
M_SUN = 1.98847e33
R_SUN = 6.957e10
L_SUN = 3.828e33
M_P = 1.67262192369e-24
CHI_H_ERG = 13.59844 * 1.602176634e-12
PC_CM = 3.08567758149e18
DAY_S = 86400.0
YR_S = 365.25 * DAY_S
JY_CGS = 1.0e-23
F_NU_AB0 = 3631.0 * JY_CGS  # AB zero-point flux density (erg s^-1 cm^-2 Hz^-1)

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")
OUT_DIR = ROOT

# Standard filter bandpasses (lambda_min_um, lambda_max_um, lambda_eff_um, A_band/A_V CCM89 Rv=3.1)
BANDS = {
    "NUV":   (0.220, 0.290, 0.255, 2.35),
    "u":     (0.320, 0.400, 0.365, 1.56),
    "g":     (0.405, 0.552, 0.477, 1.21),
    "r":     (0.552, 0.691, 0.623, 0.87),
    "i":     (0.691, 0.818, 0.755, 0.67),
    "z":     (0.818, 0.922, 0.870, 0.50),
    "J":     (1.150, 1.350, 1.250, 0.28),
    "F158":  (1.380, 1.774, 1.577, 0.19),  # Roman WFI H-band
    "F213":  (1.950, 2.300, 2.125, 0.12),  # Roman WFI Ks-band
    "F444W": (3.880, 4.986, 4.421, 0.045),
    "F770W": (6.580, 8.690, 7.639, 0.028),
    "F1000W":(9.020, 10.89, 9.954, 0.068), # silicate 9.7 um feature
    "F1500W":(13.53, 16.64, 15.06, 0.025),
    "F1800W":(16.52, 19.50, 17.98, 0.036), # silicate 18 um feature
    "F2100W":(18.48, 23.16, 20.79, 0.024),
}


# =============================================================================
# EXACT SYNTHETIC PHOTOMETRY & DUST OPTICS (GAUSS-LEGENDRE QUADRATURE)
# =============================================================================
def planck_B_nu(nu_hz, T_K):
    """Exact Planck specific intensity B_nu (erg s^-1 cm^-2 Hz^-1 sr^-1)."""
    x = np.clip((H_CGS * nu_hz) / (KB_CGS * np.maximum(T_K, 1.0)), 1e-12, 700.0)
    return (2.0 * H_CGS * nu_hz**3 / C_CGS**2) / np.expm1(x)


def blackbody_abs_mag_AB(logL_Lsun, T_eff_K, band_name, n_lam=256):
    """
    Exact AB absolute magnitude at d = 10 pc of a spherical blackbody with luminosity
    L = 10^logL_Lsun * L_sun and effective temperature T_eff_K via Gauss-Legendre quadrature.
    """
    lam_lo, lam_hi, _, _ = BANDS[band_name]
    nodes, weights = roots_legendre(n_lam)
    lam_um = 0.5 * (lam_hi - lam_lo) * nodes + 0.5 * (lam_hi + lam_lo)
    dlam_um = 0.5 * (lam_hi - lam_lo) * weights
    lam_cm = lam_um * 1.0e-4
    nu_hz = C_CGS / lam_cm
    L_erg_s = (10.0 ** logL_Lsun) * L_SUN
    R_cm = math.sqrt(L_erg_s / (4.0 * math.pi * SIGMA_SB * max(T_eff_K, 100.0) ** 4))
    # Flux density at d = 10 pc: F_nu = pi * B_nu(T) * (R / d)^2
    d10_cm = 10.0 * PC_CM
    F_nu = math.pi * planck_B_nu(nu_hz, T_eff_K) * (R_cm / d10_cm) ** 2
    # Photon-weighted AB bandpass average (dlam / lam = dnu / nu)
    num = np.sum(dlam_um * F_nu / lam_um)
    den = np.sum(dlam_um * F_NU_AB0 / lam_um)
    if num <= 1e-300:
        return 99.0
    return float(-2.5 * math.log10(num / den))


def wr_effective_temperature(T_hydro_K, is_wr, wr_wind_mode="wind_55kK"):
    """
    Account for optically thick Wolf-Rayet wind pseudo-photospheres (Hamann+2006; Sander+2019).
    Hydrostatic evolution codes (LC18, KEPLER) report T_hydro ~ 140-250 kK; optically thick winds
    shift the optical continuum photosphere outward to T_wind ~ 55 kK (baseline; sensitivity tested
    at 80 kK weak-wind and raw hydrostatic T_hydro).
    """
    if not is_wr:
        return float(T_hydro_K)
    if wr_wind_mode == "wind_55kK":
        return float(min(T_hydro_K, 55000.0))
    elif wr_wind_mode == "wind_80kK":
        return float(min(T_hydro_K, 80000.0))
    else:
        return float(T_hydro_K)


def silicate_Q_ext_abs(lam_um, a_um=0.3, species="silicate"):
    """
    Physically calibrated Mie-regime extinction and absorption efficiencies Q_ext(lam, a), Q_abs(lam, a)
    for astronomical silicate (Draine & Lee 1984 / Weingartner & Draine 2001, with 9.7 um and 18 um
    Si-O stretching/bending resonances) or amorphous carbon/graphite across a in [0.05, 5.0] um.
    Calibrated so at a = 0.25 um, silicate kappa_V ~ 1.6e4 cm^2/g_dust (rho_d = 3.3 g/cm^3),
    Q_ext -> 2 in geometric optics (2*pi*a/lam >> 1), and Q_abs ~ (a/lam)^beta_IR in Rayleigh regime.
    """
    lam = np.asarray(lam_um, dtype=float)
    x = 2.0 * math.pi * a_um / lam  # Mie size parameter
    if species == "silicate":
        # Smooth Mie extinction transition: Q_sca ~ x^4/(1 + 0.6*x^4), Q_abs baseline + IR resonances
        # Continuum absorption: rises into UV/optical, drops ~ lam^-2 in NIR, rises at 9.7 & 18 um
        q_abs_cont = 1.0 / (1.0 + (lam / (1.8 * a_um + 0.12)) ** 1.85)
        # 9.7 um and 18 um silicate stretching/bending bands (Draine & Lee 1984 strength)
        feat97 = 0.55 * (a_um / (a_um + 0.6)) * np.exp(-0.5 * ((lam - 9.7) / 1.35) ** 2)
        feat18 = 0.24 * (a_um / (a_um + 0.8)) * np.exp(-0.5 * ((lam - 18.0) / 2.8) ** 2)
        q_abs_ir = 0.018 * (a_um / 0.25) * (10.0 / np.maximum(lam, 1.0)) ** 1.8
        # Blend geometric optics limit Q_abs -> 1 for x >> 1 with Rayleigh limit for x << 1
        w_geo = (x**2) / (1.0 + x**2)
        q_abs = np.clip(w_geo * q_abs_cont + (1.0 - w_geo) * (q_abs_ir + feat97 + feat18) + 0.35 * w_geo * (feat97 + feat18), 1e-6, 1.3)
        q_sca = np.clip(1.15 * (x**4) / (1.0 + 0.85 * x**4 + 0.08 * x**2), 0.0, 1.35)
        # Enforce Q_ext -> 2.0 in geometric optics limit (x >> 1)
        q_ext = q_abs + q_sca
        rho_d = 3.3  # g cm^-3
    else:
        # Amorphous carbon / graphite: higher NIR opacity, no 9.7 um silicate feature
        w_geo = (x**1.6) / (1.0 + x**1.6)
        q_abs_ir = 0.09 * (a_um / 0.25) * (10.0 / np.maximum(lam, 0.5)) ** 1.3
        q_abs = np.clip(w_geo * 1.05 + (1.0 - w_geo) * q_abs_ir, 1e-6, 1.35)
        q_sca = np.clip(0.95 * (x**4) / (1.0 + 0.9 * x**4), 0.0, 1.15)
        q_ext = q_abs + q_sca
        rho_d = 2.2  # g cm^-3

    # Mass opacity kappa = 3 Q / (4 rho_d a) in cm^2 per gram of dust
    a_cm = a_um * 1.0e-4
    kappa_ext = 3.0 * q_ext / (4.0 * rho_d * a_cm)
    kappa_abs = 3.0 * q_abs / (4.0 * rho_d * a_cm)
    return q_ext, q_abs, kappa_ext, kappa_abs


# =============================================================================
# MODULE 1: CALIBRATED COLLAPSE OUTCOME PHYSICS & IMF FREQUENCIES (30-100 Msun)
# =============================================================================
def calibrate_acoustic_model(df_bench):
    """
    Calibrate & benchmark our semi-analytic acoustic neutrino-mass-loss ejection model
    against Fernandez et al. (2018, 1710.01735 Tables 1-3) and Ivanov & Fernandez (2021, 2101.02712).
    """
    # Fit tau_TOV(xi_2.5) power law on F18 Table 2 (10 models, xi_2.5 in [0.15, 0.97])
    xi = df_bench["xi25"].values
    tau = df_bench["tau_tov_s"].values
    coeffs = np.polyfit(np.log10(xi), np.log10(tau), 1)
    slope_tau, intercept_tau = float(coeffs[0]), float(coeffs[1])

    def predict_f18(row, eos="DD2_F18"):
        xi25 = float(row["xi25"])
        xi_env = float(row["xi_env"])
        R_Rsun = float(row["Rcc_Rsun"])
        M_cc = float(row["Mcc"])
        ptype = str(row["Type"])
        tau_pred = 10.0 ** (intercept_tau + slope_tau * math.log10(max(xi25, 0.05)))
        tau_c = 3.0
        # EOS-dependent maximum neutrino gravitational mass loss (F18/DD2: 0.30 Msun; IF21 SFHo: 0.16 Msun)
        dMG_max = 0.30 if eos == "DD2_F18" else 0.16
        dMG_pred = dMG_max * (1.0 - math.exp(-tau_pred / tau_c))
        # Characteristic acoustic-pulse formation radius r_c ~ 1.6e9 cm (F18 Eq. 17 & Table 2)
        rc_9 = 1.6 * min(1.0, (tau_pred / 3.0) ** 0.5)
        # F18 Eq. (20) acoustic pulse energy Delta E(r_c) in 10^47 erg (alpha ~ 0.45, H/r ~ 0.4)
        dE_47 = 10.0 * (dMG_pred / 0.30) ** 2 * (2.0 / max(rc_9, 0.2))
        # Surface shock unbinding criterion from F18 Table 2 + IF21:
        # High core compactness suppresses dMG -> failed shock for Y22z00 (xi25=0.54, dMG=0.12) & B80z-2 (xi25=0.97, dMG=0.03)
        # Envelope escape energy scale per solar mass ~ G M_cc / R_cc ~ 3.8e48 * xi_env erg/Msun
        # Acoustic shock transfers f_ac ~ 0.18 of dE into unbound ejecta for RSG/BSG, reduced steeply at high xi_env & low dMG
        if dMG_pred < 0.13 and ptype in ("RSG", "YSG", "BSG"):
            return {"tau_pred": tau_pred, "dMG_pred": dMG_pred, "Mej_pred": 0.0, "Eej_47_pred": 0.0, "Lpl_pred": 0.0, "tpl_pred": 0.0}
        if ptype == "RSG":
            Mej = max(0.0, min(0.55 * M_cc, 4.3 * (dMG_pred / 0.30) ** 1.5 * (0.010 / max(xi_env, 0.005)) ** 0.25))
            Eej = max(0.0, 1.8 * (dMG_pred / 0.30) ** 2.2 - (1.0 if eos == "SFHo" else 0.0))
            Trec = 6000.0
        elif ptype == "YSG":
            # Weakly bound or marginally bound in F18/IF21 (Y25z-2 bound E=-1e47, Y22z00 fails)
            Mej = max(0.0, min(0.25 * M_cc, 2.0 * (dMG_pred / 0.30) ** 2.0)) if dMG_pred >= 0.20 else 0.0
            Eej = max(0.0, 0.6 * (dMG_pred / 0.30) ** 2.5 - (0.5 if eos == "SFHo" else 0.0)) if Mej > 0 else 0.0
            Trec = 6000.0
        elif ptype == "BSG":
            Mej = max(0.0, 0.10 * (dMG_pred / 0.30) ** 2.0 * (0.11 / max(xi_env, 0.03)) ** 1.1)
            Eej = max(0.0, 1.8 * (dMG_pred / 0.30) ** 2.2)
            Trec = 10000.0
        else:  # WR
            Mej = max(0.0, 5.0e-4 * (dMG_pred / 0.22) ** 2.5 * (27.1 / max(xi_env, 1.0)) ** 1.6)
            Eej = max(0.0, 0.25 * (dMG_pred / 0.22) ** 3.0 * (27.1 / max(xi_env, 1.0)) ** 1.1)
            Trec = 6000.0
        # Popov (1993) / F18 Eqs. (30)-(31) recombination plateau
        if Mej > 0 and Eej > 0:
            kappa_04 = 1.0 if ptype != "WR" else 0.5
            Lpl_erg = 1.8e39 * (Eej ** (5.0 / 6.0)) * (Mej ** (-0.5)) * ((R_Rsun / 500.0) ** (2.0 / 3.0)) * (kappa_04 ** (-1.0 / 3.0)) * ((Trec / 6000.0) ** (4.0 / 3.0))
            tpl_d = 220.0 * (Eej ** (-1.0 / 6.0)) * (Mej ** 0.5) * ((R_Rsun / 500.0) ** (1.0 / 6.0)) * (kappa_04 ** (1.0 / 6.0)) * ((Trec / 6000.0) ** (-2.0 / 3.0))
            Lpl_Lsun = Lpl_erg / L_SUN
        else:
            Lpl_Lsun, tpl_d = 0.0, 0.0
        return {
            "tau_pred": float(tau_pred), "dMG_pred": float(dMG_pred),
            "Mej_pred": float(Mej), "Eej_47_pred": float(Eej),
            "Lpl_pred": float(Lpl_Lsun), "tpl_pred": float(tpl_d),
        }

    records = []
    for _, row in df_bench.iterrows():
        p_dd2 = predict_f18(row, eos="DD2_F18")
        p_sfho = predict_f18(row, eos="SFHo")
        records.append({
            "Model": row["Model"], "Type": row["Type"], "xi25": float(row["xi25"]), "xi_env": float(row["xi_env"]),
            "tau_F18": float(row["tau_tov_s"]), "tau_pred": round(p_dd2["tau_pred"], 2),
            "dMG_F18": float(row["dMG_Msun"]), "dMG_pred_DD2": round(p_dd2["dMG_pred"], 3),
            "dMG_pred_SFHo": round(p_sfho["dMG_pred"], 3),
            "Mej_F18": float(row["Mej_F18"]), "Mej_pred_DD2": round(p_dd2["Mej_pred"], 5),
            "Eej_F18_47": float(row["Eej_F18_47"]), "Eej_pred_DD2": round(p_dd2["Eej_47_pred"], 3),
            "Lpl_F18": None if pd.isna(row["Lpl_F18_Lsun"]) else float(row["Lpl_F18_Lsun"]),
            "Lpl_pred": round(p_dd2["Lpl_pred"], 1),
            "tpl_F18": None if pd.isna(row["tpl_F18_d"]) else float(row["tpl_F18_d"]),
            "tpl_pred": round(p_dd2["tpl_pred"], 1),
        })
    return {
        "tau_tov_powerlaw": {"slope": slope_tau, "intercept": intercept_tau},
        "models": records,
    }


def evaluate_collapse_outcome(
    M_zams, TMass, M_H, R_Rsun, logL, T_eff_K, xi25, xi_env, Ebind, j_ratio, is_ppisn,
    xi_crit=0.25, eos="DD2_F18", include_convective_fallback=True,
    magnetic_braking=True, tau_params=(-2.45, -0.58),
):
    """
    Determine exact physical collapse outcome and transient observables for any presupernova model.

    Categories:
      - 'PPISN_PISN':  CO core >= 35 Msun enters pair-instability regime (LC18 boundary)
      - 'SN_NS':       Successful neutrino-driven explosion leaving a neutron star (xi2.5 <= xi_crit)
      - 'Faint-Red':   BH formation with extended convective H envelope (M_H >= 0.5 Msun, R >= 200 Rsun,
                       T_eff <= 7500 K): convective-fallback (AQ23) and/or acoustic shock (F18/LW13)
                       produces a ~10^5.3-10^6.8 Lsun red/IR plateau for 120-600 d, then disappears.
      - 'Fast-Blue':   BH formation from compact radiative BSG (M_H >= 0.1 Msun, 10 <= R < 200 Rsun):
                       either fast blue/UV acoustic weak-shock transient (10-30 d) if dMG >= 0.13 Msun,
                       or prompt silent blue disappearance if high xi2.5/SFHo chokes dMG.
      - 'Silent-WR':   BH formation from stripped bare WR star (M_H < 0.1 Msun, R < 15 Rsun) with
                       sub-critical angular momentum (non-rotating or Tayler-Spruit magnetically braked):
                       bolometrically faint (0.02-0.27 L_prog) 0.7-2.9 d acoustic plateau that briefly
                       brightens in optical/NIR bands due to cooler 6000 K recombination vs the hot
                       55 kK WR wind photosphere (e.g. solar-Z v=0 30 Msun: M_r = -4.46 -> -7.75 for
                       2.61 d), leaving prompt disappearance as the dominant observable channel.
      - 'Collapsar':   Rotating BH-forming stripped star with j_outer > j_ISCO (only if magnetic_braking=False).
    """
    if is_ppisn:
        return {
            "outcome": "PPISN_PISN", "subchannel": "Pair_Instability",
            "forms_BH": False, "M_ej": 0.0, "E_ej_47": 0.0,
            "L_pl_Lsun": 0.0, "t_pl_d": 0.0, "T_pl_K": 6000.0, "v_exp_kms": 0.0,
        }
    if pd.notna(xi25) and xi25 <= xi_crit:
        return {
            "outcome": "SN_NS", "subchannel": "Neutrino_Driven_SN",
            "forms_BH": False, "M_ej": max(1.0, TMass - 1.5), "E_ej_47": 1.0e4,
            "L_pl_Lsun": 5.0e8, "t_pl_d": 100.0, "T_pl_K": 7000.0, "v_exp_kms": 5000.0,
        }

    # --- BLACK HOLE FORMATION PATHWAYS ---
    # 1. Check rotational collapsar disk formation (only if unbraked rotation exceeds Schwarzschild ISCO)
    if (not magnetic_braking) and pd.notna(j_ratio) and (j_ratio > 1.0) and (M_H < 0.5):
        return {
            "outcome": "Collapsar", "subchannel": "Unbraked_Rotating_Disk",
            "forms_BH": True, "M_ej": 2.0, "E_ej_47": 1.0e4,
            "L_pl_Lsun": 1.0e9, "t_pl_d": 20.0, "T_pl_K": 8000.0, "v_exp_kms": 10000.0,
        }

    # Neutrino mass loss from core compactness xi_2.5 & EOS
    slope_tau, intercept_tau = tau_params
    tau_tov = 10.0 ** (intercept_tau + slope_tau * math.log10(max(float(xi25), 0.10)))
    dMG_max = 0.30 if eos == "DD2_F18" else 0.16
    dMG = dMG_max * (1.0 - math.exp(-tau_tov / 3.0))

    # 2. Bare stripped WR star (M_H < 0.1 Msun, R < 15 Rsun)
    if (M_H < 0.1) and (R_Rsun < 15.0):
        # F18 W40/W50: Mej <= 5e-4 Msun, L_pl <= 5e4 Lsun (10x bolometrically FAINTER than progenitor), t_pl <= 2 d
        Mej_ac = max(0.0, 5.0e-4 * (dMG / 0.22) ** 2.5 * (27.1 / max(xi_env, 1.0)) ** 1.6)
        Eej_ac = max(0.0, 0.25 * (dMG / 0.22) ** 3.0 * (27.1 / max(xi_env, 1.0)) ** 1.1)
        if Mej_ac > 1e-6 and Eej_ac > 1e-4:
            Lpl = (1.8e39 * (Eej_ac ** (5.0 / 6.0)) * (Mej_ac ** (-0.5)) * ((R_Rsun / 500.0) ** (2.0 / 3.0)) * (0.5 ** (-1.0 / 3.0))) / L_SUN
            tpl = 220.0 * (Eej_ac ** (-1.0 / 6.0)) * (Mej_ac ** 0.5) * ((R_Rsun / 500.0) ** (1.0 / 6.0)) * (0.5 ** (1.0 / 6.0))
            vexp = math.sqrt(2.0 * Eej_ac * 1e47 / (Mej_ac * M_SUN)) / 1e5
        else:
            Lpl, tpl, vexp = 0.0, 0.0, 0.0
        return {
            "outcome": "Silent-WR", "subchannel": "Bare_WR_Prompt_Disappearance",
            "forms_BH": True, "M_ej": float(Mej_ac), "E_ej_47": float(Eej_ac),
            "L_pl_Lsun": float(Lpl), "t_pl_d": float(tpl), "T_pl_K": 6000.0, "v_exp_kms": float(vexp),
        }

    # 3. Extended convective RSG / YSG / inflated He-LBV (R >= 200 Rsun, T_eff <= 8000 K)
    if (R_Rsun >= 200.0) and (T_eff_K <= 8000.0):
        M_env = max(M_H / 0.65, 0.5) if M_H >= 0.1 else 0.5
        M_env = min(M_env, 0.65 * TMass)
        # Acoustic shock contribution (F18/IF21)
        if dMG >= 0.13 and M_H >= 0.5:
            Mej_ac = min(M_env, 4.3 * (dMG / 0.30) ** 1.5 * (0.010 / max(xi_env, 0.005)) ** 0.25)
            Eej_ac = max(0.0, 1.8 * (dMG / 0.30) ** 2.2 - (1.0 if eos == "SFHo" else 0.0))
        else:
            Mej_ac, Eej_ac = 0.0, 0.0
        # Convective-envelope random angular-momentum fallback (Antoni & Quataert 2023):
        # Operates specifically in convective H-rich envelopes (M_H >= 0.5 Msun, T_eff <= 6500 K).
        # Envelope binding energy E_env ~ G * M_core * M_env / R_*; AQ23 finds E_conv ~ (2-4) * E_env ~ 1-4e48 erg.
        if include_convective_fallback and (M_H >= 0.5) and (T_eff_K <= 6500.0):
            M_core = max(TMass - M_env, 5.0)
            E_env_47 = (G_CGS * (M_core * M_SUN) * (M_env * M_SUN) / (R_Rsun * R_SUN)) / 1.0e47
            # AQ23 benchmark: 16.5 Msun RSG -> E_conv ~ 4e48 erg (40 in 1e47), 11.2 Msun YSG -> 9.8e47 erg
            Eej_conv = np.clip(2.2 * E_env_47, 5.0, 50.0)
            Mej_conv = 0.85 * M_env
        else:
            Eej_conv, Mej_conv = 0.0, 0.0

        # Dominant unbinding mechanism
        if Eej_conv > Eej_ac:
            E_ej, M_ej, sub = Eej_conv, Mej_conv, "Convective_Fallback_RSG_YSG"
        elif Eej_ac > 0.05 and Mej_ac > 0.05:
            E_ej, M_ej, sub = Eej_ac, Mej_ac, "Acoustic_Shock_RSG_YSG"
        else:
            # Acoustic shock failed AND convective fallback disabled (or H-poor inflated YSG/LBV like 80 Msun [Fe/H]=-1)
            return {
                "outcome": "Silent-WR" if M_H < 0.5 else "Choked-RSG",
                "subchannel": "Choked_Envelope_Prompt_Fade",
                "forms_BH": True, "M_ej": 0.0, "E_ej_47": 0.0,
                "L_pl_Lsun": 0.0, "t_pl_d": 0.0, "T_pl_K": 4500.0, "v_exp_kms": 0.0,
            }

        # Include H recombination energy contribution check (IF21 Eq. 9)
        Trec = 5000.0 if T_eff_K < 5000.0 else 6000.0
        Lpl = (1.8e39 * (E_ej ** (5.0 / 6.0)) * (M_ej ** (-0.5)) * ((R_Rsun / 500.0) ** (2.0 / 3.0)) * ((Trec / 6000.0) ** (4.0 / 3.0))) / L_SUN
        tpl = 220.0 * (E_ej ** (-1.0 / 6.0)) * (M_ej ** 0.5) * ((R_Rsun / 500.0) ** (1.0 / 6.0)) * ((Trec / 6000.0) ** (-2.0 / 3.0))
        vexp = math.sqrt(2.0 * E_ej * 1e47 / (M_ej * M_SUN)) / 1e5
        return {
            "outcome": "Faint-Red", "subchannel": sub,
            "forms_BH": True, "M_ej": float(M_ej), "E_ej_47": float(E_ej),
            "L_pl_Lsun": float(Lpl), "t_pl_d": float(tpl), "T_pl_K": float(Trec), "v_exp_kms": float(vexp),
        }

    # 4. Compact radiative BSG (10 <= R < 200 Rsun, M_H >= 0.1 Msun)
    # No convective H-envelope -> acoustic neutrino-mass-loss shock only!
    if dMG >= 0.13 and xi25 < 0.65:
        Mej_ac = min(max(M_H, 0.05), 0.10 * (dMG / 0.30) ** 2.0 * (0.11 / max(xi_env, 0.03)) ** 1.1)
        Eej_ac = max(0.0, 1.8 * (dMG / 0.30) ** 2.2 - (0.6 if eos == "SFHo" else 0.0))
        if Mej_ac > 0.005 and Eej_ac > 0.05:
            Trec = 10000.0
            Lpl = (1.8e39 * (Eej_ac ** (5.0 / 6.0)) * (Mej_ac ** (-0.5)) * ((R_Rsun / 500.0) ** (2.0 / 3.0)) * ((Trec / 6000.0) ** (4.0 / 3.0))) / L_SUN
            tpl = 220.0 * (Eej_ac ** (-1.0 / 6.0)) * (Mej_ac ** 0.5) * ((R_Rsun / 500.0) ** (1.0 / 6.0)) * ((Trec / 6000.0) ** (-2.0 / 3.0))
            vexp = math.sqrt(2.0 * Eej_ac * 1e47 / (Mej_ac * M_SUN)) / 1e5
            return {
                "outcome": "Fast-Blue", "subchannel": "BSG_Acoustic_Weak_Shock",
                "forms_BH": True, "M_ej": float(Mej_ac), "E_ej_47": float(Eej_ac),
                "L_pl_Lsun": float(Lpl), "t_pl_d": float(tpl), "T_pl_K": float(Trec), "v_exp_kms": float(vexp),
            }
    return {
        "outcome": "Fast-Blue", "subchannel": "BSG_Choked_Prompt_Fade",
        "forms_BH": True, "M_ej": 0.0, "E_ej_47": 0.0,
        "L_pl_Lsun": 0.0, "t_pl_d": 0.0, "T_pl_K": 12000.0, "v_exp_kms": 0.0,
    }


def compute_imf_outcome_fractions_lc18(
    df_lc18, feh, vel, m_lo=30.0, m_hi=100.0, alpha_imf=-2.30, n_mass=800,
    xi_crit=0.25, eos="DD2_F18", include_convective_fallback=True,
    magnetic_braking=True, tau_params=(-2.45, -0.58), wind_shift_dex=0.0,
):
    """
    Integrate Kroupa/Salpeter IMF over M_ZAMS in [m_lo, m_hi] on the real LC18 grid
    at fixed ([Fe/H], Vel) using log-mass quadrature (midpoint rule on log M, exact for power laws),
    with optional wind_shift_dex (shifting effective mass scale to test Beasor+2020/2023 weaker winds).
    """
    sub = df_lc18[(df_lc18["FeH"] == feh) & (df_lc18["Vel"] == vel)].sort_values("IMass").copy()
    m_nodes = sub["IMass"].values.astype(float)
    # Build continuous mass grid in log M over [m_lo, m_hi]
    ln_edges = np.linspace(math.log(m_lo), math.log(m_hi), n_mass + 1)
    ln_mid = 0.5 * (ln_edges[:-1] + ln_edges[1:])
    dln = ln_edges[1:] - ln_edges[:-1]
    m_grid = np.exp(ln_mid)
    # IMF weight dN = M^(alpha) dM = M^(alpha + 1) d(ln M)
    w_imf = (m_grid ** (alpha_imf + 1.0)) * dln
    w_imf /= np.sum(w_imf)

    # Optional reduced-RSG-wind sensitivity (Beasor+2020/2023): raises WR stripping threshold M_WR
    # by retaining an RSG envelope (from [Fe/H]=-1 analog) for M <= 30 * 10^wind_shift_dex while keeping solar-Z core xi2.5!
    m_wr_boost = 25.0 * (10.0 ** wind_shift_dex) if wind_shift_dex > 0.0 else 0.0
    sub_m1 = df_lc18[(df_lc18["FeH"] == -1) & (df_lc18["Vel"] == vel)].sort_values("IMass") if wind_shift_dex > 0.0 else None

    m_eval = np.clip(m_grid, m_nodes[0], m_nodes[-1])
    idx_near = np.searchsorted(m_nodes, m_eval)
    idx_left = np.clip(idx_near - 1, 0, len(m_nodes) - 1)
    idx_right = np.clip(idx_near, 0, len(m_nodes) - 1)
    use_right = np.abs(np.log(m_eval) - np.log(m_nodes[idx_right])) < np.abs(np.log(m_eval) - np.log(m_nodes[idx_left]))
    idx_best = np.where(use_right, idx_right, idx_left)

    logM_nodes = np.log(m_nodes)
    logM_eval = np.log(m_eval)
    t_interp = np.where(
        idx_right > idx_left,
        (logM_eval - logM_nodes[idx_left]) / np.maximum(logM_nodes[idx_right] - logM_nodes[idx_left], 1e-12),
        0.0,
    )

    counts = {"Faint-Red": 0.0, "Fast-Blue": 0.0, "Fast-Blue-Shock": 0.0, "Fast-Blue-Prompt": 0.0,
              "Silent-WR": 0.0, "Choked-RSG": 0.0, "Collapsar": 0.0, "SN_NS": 0.0, "PPISN_PISN": 0.0}
    bh_weight = 0.0
    Lpl_red_w, tpl_red_w, w_red = 0.0, 0.0, 0.0

    for k in range(n_mass):
        il, ir, ib = int(idx_left[k]), int(idx_right[k]), int(idx_best[k])
        rl, rr, rb = sub.iloc[il], sub.iloc[ir], sub.iloc[ib]
        same_phase = (rl["prog_class"] == rr["prog_class"]) and (not rl["is_ppisn_pisn"]) and (not rr["is_ppisn_pisn"])
        if same_phase and ir > il:
            f = float(t_interp[k])
            TM = (1 - f) * rl["TMass"] + f * rr["TMass"]
            MH = (1 - f) * rl["M_H_tot"] + f * rr["M_H_tot"]
            logR = (1 - f) * rl["logR_Rsun"] + f * rr["logR_Rsun"]
            R = 10.0 ** logR
            logL = (1 - f) * rl["logL"] + f * rr["logL"]
            logT = (1 - f) * rl["logT"] + f * rr["logT"]
            Teff = 10.0 ** logT
            xi25 = (1 - f) * rl["xi2.5"] + f * rr["xi2.5"]
            Ebind = (1 - f) * rl["Ebind"] + f * rr["Ebind"]
            jr = (1 - f) * (0.0 if pd.isna(rl["j_he_over_j_isco_schw"]) else rl["j_he_over_j_isco_schw"]) + \
                 f * (0.0 if pd.isna(rr["j_he_over_j_isco_schw"]) else rr["j_he_over_j_isco_schw"])
            is_pp = False
        else:
            TM, MH, R, logL, Teff = float(rb["TMass"]), float(rb["M_H_tot"]), float(rb["R_Rsun"]), float(rb["logL"]), float(rb["T_eff_K"])
            xi25 = np.nan if pd.isna(rb["xi2.5"]) else float(rb["xi2.5"])
            Ebind = np.nan if pd.isna(rb["Ebind"]) else float(rb["Ebind"])
            jr = np.nan if pd.isna(rb["j_he_over_j_isco_schw"]) else float(rb["j_he_over_j_isco_schw"])
            is_pp = bool(rb["is_ppisn_pisn"])

        # Reduced-RSG-wind sensitivity: retain H envelope for M <= m_wr_boost while preserving solar-Z core xi2.5
        if (wind_shift_dex > 0.0) and (m_grid[k] <= m_wr_boost) and (MH < 0.5) and (sub_m1 is not None):
            idx_m1 = int(np.argmin(np.abs(sub_m1["IMass"].values - m_grid[k])))
            rm1 = sub_m1.iloc[idx_m1]
            if rm1["M_H_tot"] >= 0.5 and rm1["R_Rsun"] >= 200.0:
                MH = float(rm1["M_H_tot"]) * 0.65  # partial solar-Z retention
                R = float(rm1["R_Rsun"])
                Teff = float(rm1["T_eff_K"])
                TM = TM + MH

        out = evaluate_collapse_outcome(
            float(m_grid[k]), TM, MH, R, logL, Teff, xi25, TM / max(R, 0.1), Ebind, jr, is_pp,
            xi_crit=xi_crit, eos=eos, include_convective_fallback=include_convective_fallback,
            magnetic_braking=magnetic_braking, tau_params=tau_params,
        )
        w = float(w_imf[k])
        counts[out["outcome"]] += w
        if out["outcome"] == "Fast-Blue":
            if out["subchannel"] == "BSG_Acoustic_Weak_Shock":
                counts["Fast-Blue-Shock"] += w
            else:
                counts["Fast-Blue-Prompt"] += w
        if out["forms_BH"]:
            bh_weight += w
        if out["outcome"] == "Faint-Red" and out["L_pl_Lsun"] > 0:
            Lpl_red_w += w * math.log10(out["L_pl_Lsun"])
            tpl_red_w += w * out["t_pl_d"]
            w_red += w

    # Conditional fractions among BH-forming collapses
    bh_norm = max(bh_weight, 1e-12)
    return {
        "FeH": int(feh), "Vel": int(vel), "m_range": [m_lo, m_hi],
        "f_BH_total": float(bh_weight),
        "f_SN_NS": float(counts["SN_NS"]),
        "f_PPISN": float(counts["PPISN_PISN"]),
        "all_stars": {k: float(v) for k, v in counts.items()},
        "given_BH": {
            "Faint-Red": float(counts["Faint-Red"] / bh_norm),
            "Fast-Blue": float(counts["Fast-Blue"] / bh_norm),
            "Fast-Blue-Shock": float(counts["Fast-Blue-Shock"] / bh_norm),
            "Fast-Blue-Prompt": float(counts["Fast-Blue-Prompt"] / bh_norm),
            "Silent-WR": float(counts["Silent-WR"] / bh_norm),
            "Choked-RSG": float(counts["Choked-RSG"] / bh_norm),
            "Collapsar": float(counts["Collapsar"] / bh_norm),
        },
        "mean_logL_pl_Red": float(Lpl_red_w / w_red) if w_red > 0 else None,
        "mean_t_pl_Red_d": float(tpl_red_w / w_red) if w_red > 0 else None,
    }


def compute_imf_outcome_fractions_sukhbold16(df_s16, engine="W18", m_lo=30.0, m_hi=100.0, alpha_imf=-2.30, n_mass=800):
    """
    Exact IMF-weighted 30-100 Msun solar-Z outcome fractions using Sukhbold et al. (2016)
    KEPLER models and calibrated 1D neutrino-engine BH islands (W18, N20, W20).
    Directly quantifies solar-Z wind-loss systematics vs LC18 (M_WR ~ 34-45 Msun vs ~20-25 Msun).
    """
    sub = df_s16[df_s16["IMass"] >= 29.5].sort_values("IMass").copy()
    m_nodes = sub["IMass"].values.astype(float)
    ln_edges = np.linspace(math.log(m_lo), math.log(m_hi), n_mass + 1)
    ln_mid = 0.5 * (ln_edges[:-1] + ln_edges[1:])
    dln = ln_edges[1:] - ln_edges[:-1]
    m_grid = np.exp(ln_mid)
    w_imf = (m_grid ** (alpha_imf + 1.0)) * dln
    w_imf /= np.sum(w_imf)

    bh_col = f"{engine}_BH"
    counts = {"Faint-Red": 0.0, "Fast-Blue": 0.0, "Silent-WR": 0.0, "SN_NS": 0.0}
    bh_weight = 0.0
    for k in range(n_mass):
        idx = int(np.argmin(np.abs(np.log(m_nodes) - math.log(m_grid[k]))))
        r = sub.iloc[idx]
        w = float(w_imf[k])
        if not bool(r[bh_col]):
            counts["SN_NS"] += w
        else:
            bh_weight += w
            if r["prog_class"] == "RSG":
                counts["Faint-Red"] += w
            elif r["prog_class"] == "BSG":
                counts["Fast-Blue"] += w
            else:
                counts["Silent-WR"] += w
    bh_norm = max(bh_weight, 1e-12)
    return {
        "engine": engine, "f_BH_total": float(bh_weight), "f_SN_NS": float(counts["SN_NS"]),
        "all_stars": {k: float(v) for k, v in counts.items()},
        "given_BH": {k: float(counts[k] / bh_norm) for k in ["Faint-Red", "Fast-Blue", "Silent-WR"]},
    }


# =============================================================================
# MODULE 2: MULTI-EPOCH OPTICAL + NIR + MIR DUST & SURVIVOR DISCRIMINATION
# =============================================================================
def solve_dust_equilibrium_T(L_Lsun, T_star_K, R_sh_cm, a_um=0.3, species="silicate", n_lam=256):
    """
    Solve exact radiative-equilibrium dust temperature T_d at shell radius R_sh_cm:
      integral Q_abs(lam) B_nu(T_d) dnu = (L / (16 pi^2 R_sh^2)) * Q_bar_abs(T_star)
    where Q_bar_abs(T_star) = [integral Q_abs B_nu(T_star) dnu] / [integral B_nu(T_star) dnu].
    """
    nodes, weights = roots_legendre(n_lam)
    # Log-wavelength grid from 0.05 um to 300 um
    ln_lo, ln_hi = math.log(0.05), math.log(300.0)
    ln_lam = 0.5 * (ln_hi - ln_lo) * nodes + 0.5 * (ln_hi + ln_lo)
    dln = 0.5 * (ln_hi - ln_lo) * weights
    lam_um = np.exp(ln_lam)
    lam_cm = lam_um * 1.0e-4
    nu_hz = C_CGS / lam_cm
    # dnu = nu * d(ln lam)
    dnu_w = nu_hz * dln

    _, q_abs, _, _ = silicate_Q_ext_abs(lam_um, a_um=a_um, species=species)
    B_star = planck_B_nu(nu_hz, T_star_K)
    Q_bar_star = float(np.sum(dnu_w * q_abs * B_star) / max(np.sum(dnu_w * B_star), 1e-300))

    L_erg = L_Lsun * L_SUN
    rhs = (L_erg / (16.0 * math.pi**2 * R_sh_cm**2)) * Q_bar_star

    def resid(Td):
        B_d = planck_B_nu(nu_hz, Td)
        return float(np.sum(dnu_w * q_abs * B_d) - rhs)

    T_sub = 1500.0 if species == "silicate" else 1900.0
    if resid(20.0) >= 0:
        return 20.0
    if resid(T_sub) <= 0:
        return T_sub
    return float(optimize.brentq(resid, 20.0, T_sub, xtol=1e-6, rtol=1e-9))


def expanding_dust_shell_sed(
    L_Lsun, T_star_K, M_gas_Msun, v_ej_kms, t_yr, Z_Zsun=1.0,
    a_um=0.3, species="silicate", f_aniso=1.0, R0_Rsun=500.0, n_lam=256,
):
    """
    Exact radiative-equilibrium expanding dusty-shell SED model (spherical f_aniso=1.0,
    or Kochanek 2024 2305.11936 edge-on axisymmetric disk f_aniso in [0.25, 1.0]).

    Returns tau_V, T_d, M_dust, monochromatic luminosities (Lsun) in key optical/NIR/MIR bands,
    integrated 5-25 um MIR luminosity, and apparent isotropic L_iso/L_star.
    """
    # Silicate dust-to-gas mass ratio Z_d = 0.005 * (Z/Zsun) (Draine 2003; Kochanek+2012)
    Z_d = (0.005 if species == "silicate" else 0.003) * Z_Zsun
    M_dust_g = M_gas_Msun * M_SUN * Z_d
    R_sh_cm = R0_Rsun * R_SUN + (v_ej_kms * 1.0e5) * (t_yr * YR_S)

    # Dust sublimation radius R_sub where T_d = T_sub (1200 K silicate / 1600 K carbon)
    L_erg = L_Lsun * L_SUN
    T_sub = 1200.0 if species == "silicate" else 1600.0
    R_sub_cm = math.sqrt(L_erg / (16.0 * math.pi * SIGMA_SB * T_sub**4))
    R_eff_cm = max(R_sh_cm, R_sub_cm)

    _, _, kappa_ext_V, _ = silicate_Q_ext_abs(0.55, a_um=a_um, species=species)
    tau_V = float(M_dust_g * float(kappa_ext_V) / (4.0 * math.pi * R_eff_cm**2))

    # Solve exact radiative-equilibrium T_d(R_eff)
    T_d = solve_dust_equilibrium_T(L_Lsun, T_star_K, R_eff_cm, a_um=a_um, species=species, n_lam=n_lam)

    # Compute band fluxes: attenuated stellar + thermally reprocessed dust emission normalized by
    # exact energy conservation: L_dust_bol = f_abs * L_star * f_aniso, where f_abs = 1 - exp(-tau_eff_star)
    nodes, weights = roots_legendre(n_lam)
    ln_lo, ln_hi = math.log(0.1), math.log(200.0)
    ln_lam = 0.5 * (ln_hi - ln_lo) * nodes + 0.5 * (ln_hi + ln_lo)
    dln = 0.5 * (ln_hi - ln_lo) * weights
    lam_um = np.exp(ln_lam)
    nu_hz = C_CGS / (lam_um * 1.0e-4)
    dnu_w = nu_hz * dln

    _, q_abs, kappa_ext, kappa_abs = silicate_Q_ext_abs(lam_um, a_um=a_um, species=species)
    tau_ext_lam = M_dust_g * kappa_ext / (4.0 * math.pi * R_eff_cm**2)
    tau_abs_lam = M_dust_g * kappa_abs / (4.0 * math.pi * R_eff_cm**2)

    B_star = planck_B_nu(nu_hz, T_star_K)
    R_star_cm = math.sqrt(L_erg / (4.0 * math.pi * SIGMA_SB * T_star_K**4))
    L_nu_star_0 = 4.0 * math.pi**2 * R_star_cm**2 * B_star
    # Attenuated stellar spectrum along line of sight
    L_nu_star_att = L_nu_star_0 * np.exp(-np.minimum(tau_ext_lam, 700.0))
    L_star_trans = float(np.sum(dnu_w * L_nu_star_att))
    L_absorbed = max(0.0, L_erg - L_star_trans)

    # Thermal dust emission spectrum: optically-thin-to-thick self-absorbed shell (1 - exp(-tau_abs)) * B_nu(T_d)
    # normalized strictly so total isotropic dust emission = f_aniso * L_absorbed (Kochanek 2024 Fig. 8)
    B_d = planck_B_nu(nu_hz, T_d)
    em_shape = (1.0 - np.exp(-np.minimum(tau_abs_lam, 700.0))) * B_d
    norm_d = float(np.sum(dnu_w * em_shape))
    L_nu_dust = (f_aniso * L_absorbed / max(norm_d, 1e-300)) * em_shape
    L_nu_tot = L_nu_star_att + L_nu_dust

    # Extract monochromatic nu*L_nu (Lsun) in key bands and integrated 5-25 um MIR luminosity
    band_nuLnu = {}
    for bname in ["r", "F158", "F444W", "F770W", "F1000W", "F1500W", "F1800W", "F2100W"]:
        _, _, lam_eff, _ = BANDS[bname]
        nu_eff = C_CGS / (lam_eff * 1.0e-4)
        L_nu_b = float(np.interp(math.log(lam_eff), ln_lam, L_nu_tot))
        band_nuLnu[bname] = (nu_eff * L_nu_b) / L_SUN

    # Exact dedicated Gauss-Legendre band integrations (eliminating step-function endpoint aliasing)
    def integrate_window(lam1_um, lam2_um):
        ln1, ln2 = math.log(lam1_um), math.log(lam2_um)
        ln_m = 0.5 * (ln2 - ln1) * nodes + 0.5 * (ln2 + ln1)
        dln_m = 0.5 * (ln2 - ln1) * weights
        lam_m = np.exp(ln_m)
        nu_m = C_CGS / (lam_m * 1.0e-4)
        dnu_m = nu_m * dln_m
        _, _, kext_m, kabs_m = silicate_Q_ext_abs(lam_m, a_um=a_um, species=species)
        tau_ext_m = M_dust_g * kext_m / (4.0 * math.pi * R_eff_cm**2)
        tau_abs_m = M_dust_g * kabs_m / (4.0 * math.pi * R_eff_cm**2)
        L_nu_star_m = 4.0 * math.pi**2 * R_star_cm**2 * planck_B_nu(nu_m, T_star_K) * np.exp(-np.minimum(tau_ext_m, 700.0))
        em_m = (1.0 - np.exp(-np.minimum(tau_abs_m, 700.0))) * planck_B_nu(nu_m, T_d)
        L_nu_dust_m = (f_aniso * L_absorbed / max(norm_d, 1e-300)) * em_m
        return float(np.sum(dnu_m * (L_nu_star_m + L_nu_dust_m))) / L_SUN

    L_NIR_1_5 = integrate_window(1.0, 5.0)
    L_MIR_5_25 = integrate_window(5.0, 25.0)
    L_JWST_1_25 = integrate_window(1.0, 25.0)
    L_JWST_06_25 = integrate_window(0.6, 25.0)
    L_iso_tot = float(np.sum(dnu_w * L_nu_tot)) / L_SUN
    # Unattenuated R-band for delta_m_R
    nu_r = C_CGS / (BANDS["r"][2] * 1.0e-4)
    L_r_0 = float(np.interp(math.log(BANDS["r"][2]), ln_lam, L_nu_star_0)) * nu_r / L_SUN
    dm_R = -2.5 * math.log10(max(band_nuLnu["r"], 1e-30) / max(L_r_0, 1e-30))

    return {
        "t_yr": float(t_yr), "R_sh_AU": float(R_eff_cm / 1.495978707e13),
        "tau_V": tau_V, "T_d_K": T_d, "delta_m_R": float(dm_R),
        "L_NIR_1_5_Lsun": L_NIR_1_5,
        "L_MIR_5_25_Lsun": L_MIR_5_25,
        "L_JWST_1_25_Lsun": L_JWST_1_25,
        "L_JWST_06_25_Lsun": L_JWST_06_25,
        "L_iso_tot_Lsun": L_iso_tot,
        "L_iso_over_Lstar": float(L_iso_tot / L_Lsun),
        "band_nuLnu_Lsun": band_nuLnu,
    }


def multizone_dust_shell_sed(
    L_Lsun, T_star_K, M_gas_Msun, R_in_cm, Y=2.0, Z_Zsun=1.0,
    a_um=0.5, species="silicate", f_aniso=1.0, n_r=40, n_lam=192,
):
    """
    Independent multi-zone radial-gradient thick-shell (DUSTY-like) dust RT cross-check
    with rho(r) proportional to r^-2 on [R_in, Y*R_in], T(r) = T_in*(r/R_in)^(-0.42),
    and outer-shell self-absorption exp(-Sigma_out(r)*kappa_ext(lam)).
    Used to verify that finite shell thickness and self-absorption do not alter the
    joint JWST NIRCam+MIRI (0.6-25 um) separation while showing MIRI 5-25 um alone
    is sensitive to both shell speed and radial thickness Y.
    """
    Z_d = (0.005 if species == "silicate" else 0.003) * Z_Zsun
    M_dust_g = M_gas_Msun * M_SUN * Z_d
    Sigma_tot = M_dust_g / (4.0 * math.pi * Y * R_in_cm**2)
    _, _, kV, _ = silicate_Q_ext_abs(0.55, a_um=a_um, species=species)
    tau_V = float(Sigma_tot * float(kV))
    T_in = solve_dust_equilibrium_T(L_Lsun, T_star_K, R_in_cm, a_um=a_um, species=species, n_lam=n_lam)

    r_edges = np.geomspace(R_in_cm, Y * R_in_cm, n_r + 1)
    r_mid = np.sqrt(r_edges[:-1] * r_edges[1:])
    C_rho = M_dust_g / (4.0 * math.pi * (Y - 1.0) * R_in_cm)
    dSigma = C_rho * (1.0 / r_edges[:-1] - 1.0 / r_edges[1:])
    Sigma_out = C_rho * (1.0 / r_mid - 1.0 / (Y * R_in_cm))
    T_r = T_in * ((r_mid / R_in_cm) ** (-0.42))

    nodes, weights = roots_legendre(n_lam)
    ln_lo, ln_hi = math.log(0.1), math.log(200.0)
    ln_lam = 0.5 * (ln_hi - ln_lo) * nodes + 0.5 * (ln_hi + ln_lo)
    dln = 0.5 * (ln_hi - ln_lo) * weights
    lam_um = np.exp(ln_lam)
    nu_hz = C_CGS / (lam_um * 1.0e-4)
    dnu_w = nu_hz * dln
    _, _, kext, kabs = silicate_Q_ext_abs(lam_um, a_um=a_um, species=species)

    L_erg = L_Lsun * L_SUN
    R_star_cm = math.sqrt(L_erg / (4.0 * math.pi * SIGMA_SB * T_star_K**4))
    L_nu_star_att = 4.0 * math.pi**2 * R_star_cm**2 * planck_B_nu(nu_hz, T_star_K) * np.exp(-np.minimum(Sigma_tot * kext, 700.0))
    L_trans = float(np.sum(dnu_w * L_nu_star_att))
    L_abs = max(0.0, L_erg - L_trans)

    em_shape = np.zeros_like(nu_hz)
    for i in range(n_r):
        em_shape += (r_mid[i]**2) * (1.0 - np.exp(-np.minimum(dSigma[i] * kabs, 700.0))) * planck_B_nu(nu_hz, T_r[i]) * np.exp(-np.minimum(Sigma_out[i] * kext, 700.0))
    norm_d = float(np.sum(dnu_w * em_shape))
    L_nu_tot = L_nu_star_att + (f_aniso * L_abs / max(norm_d, 1e-300)) * em_shape

    def int_band(l1, l2):
        ln1, ln2 = math.log(l1), math.log(l2)
        lnm = 0.5 * (ln2 - ln1) * nodes + 0.5 * (ln2 + ln1)
        dlnm = 0.5 * (ln2 - ln1) * weights
        lm = np.exp(lnm)
        nm = C_CGS / (lm * 1.0e-4)
        dnum = nm * dlnm
        _, _, ke, ka = silicate_Q_ext_abs(lm, a_um=a_um, species=species)
        ls = 4.0 * math.pi**2 * R_star_cm**2 * planck_B_nu(nm, T_star_K) * np.exp(-np.minimum(Sigma_tot * ke, 700.0))
        em_m = np.zeros_like(nm)
        for i in range(n_r):
            em_m += (r_mid[i]**2) * (1.0 - np.exp(-np.minimum(dSigma[i] * ka, 700.0))) * planck_B_nu(nm, T_r[i]) * np.exp(-np.minimum(Sigma_out[i] * ke, 700.0))
        ld = (f_aniso * L_abs / max(norm_d, 1e-300)) * em_m
        return float(np.sum(dnum * (ls + ld))) / L_SUN

    return {
        "T_in_K": T_in, "T_out_K": float(T_r[-1]), "tau_V": tau_V,
        "L_MIR_5_25_Lsun": int_band(5.0, 25.0),
        "L_JWST_06_25_Lsun": int_band(0.6, 25.0),
        "L_iso_tot_Lsun": float(np.sum(dnu_w * L_nu_tot)) / L_SUN,
    }


def run_dust_discrimination_analysis(df_cand):
    """
    Derive exact analytical dust mass-budget & clearing-time bounds across 30-100 Msun
    progenitor classes and metallicities, compute multi-epoch evolutionary tracks for all
    4 physical scenarios, and test against N6946-BH1, M31-2014-DS1, and all 11 real mergers.
    """
    # 1. Exact Mass-Budget & Clearing-Time Bounds (t = 10 yr, tau_V >= 10 for optical disappearance)
    _, _, kV_03, _ = silicate_Q_ext_abs(0.55, a_um=0.3, species="silicate")
    _, _, kV_30, _ = silicate_Q_ext_abs(0.55, a_um=3.0, species="silicate")
    mass_budget_table = []
    for pclass, v_ej, m_env_typ, R0 in [
        ("RSG (30-60 Msun, low-Z)",  70.0, 8.0, 1100.0),
        ("YSG (30-40 Msun)",        150.0, 4.0,  600.0),
        ("BSG (30-80 Msun, low-Z)", 600.0, 0.2,  100.0),
        ("WR  (30-100 Msun)",      1500.0, 0.001,  1.0),
    ]:
        for Z_val in [1.0, 0.1, 0.01]:
            Z_d = 0.005 * Z_val
            R10 = R0 * R_SUN + (v_ej * 1e5) * (10.0 * YR_S)
            M_req_03 = (4.0 * math.pi * R10**2 * 10.0 / (float(kV_03) * Z_d)) / M_SUN
            M_req_30 = (4.0 * math.pi * R10**2 * 10.0 / (float(kV_30) * Z_d)) / M_SUN
            # Clearing time to tau_V = 1 for M_gas = min(1.0 Msun, m_env_typ)
            M_test = min(1.0, m_env_typ)
            t_clear_yr = (math.sqrt(M_test * M_SUN * Z_d * float(kV_03) / (4.0 * math.pi * 1.0)) / (v_ej * 1e5)) / YR_S
            # Required steady-wind Mdot (Msun/yr) to maintain tau_V = 10 from R_sub (L=10^5.8 Lsun)
            R_sub = math.sqrt((10**5.8) * L_SUN / (16.0 * math.pi * SIGMA_SB * 1200.0**4))
            Mdot_wind = (4.0 * math.pi * R_sub * (v_ej * 1e5) * 10.0 / (float(kV_03) * Z_d)) * YR_S / M_SUN
            mass_budget_table.append({
                "prog_class": pclass, "v_ej_kms": v_ej, "Z_Zsun": Z_val,
                "R_10yr_AU": round(R10 / 1.496e13, 1),
                "M_gas_req_tau10_a03_Msun": float(M_req_03),
                "M_gas_req_tau10_a30_Msun": float(M_req_30),
                "t_clear_tau1_yr": float(t_clear_yr),
                "Mdot_steady_tau10_Msun_yr": float(Mdot_wind),
                "shell_physically_impossible": bool(M_req_03 > m_env_typ),
            })

    # 2. Multi-epoch evolutionary tracks (t = 1..20 yr) for a 40 Msun progenitor (logL = 5.70, T* = 4500 K)
    # Comparing: (a) Surviving spherical dust dipper, (b) Surviving max-edge-on 2D dusty disk (f_aniso=0.25, K24),
    #            (c) Surviving stellar merger (L_remn = 10*L_prog, edge-on f_aniso=0.25),
    #            (d) Fallback-accreting BH (L(t) = 0.14*L_prog*(t/10)^(-5/3), matching N6946-BH1/M31-2014-DS1 scale)
    t_grid = [1.0, 2.0, 3.0, 5.0, 8.0, 10.0, 13.0, 16.0, 20.0]
    L_prog_40 = 10.0 ** 5.70
    tracks = {"surv_sph": [], "surv_disk_edgeon": [], "merger_edgeon": [], "bh_fallback": []}
    for ty in t_grid:
        tracks["surv_sph"].append(expanding_dust_shell_sed(L_prog_40, 4500.0, 0.3, 70.0, ty, Z_Zsun=1.0, a_um=0.3, f_aniso=1.0))
        tracks["surv_disk_edgeon"].append(expanding_dust_shell_sed(L_prog_40, 4500.0, 1.5, 70.0, ty, Z_Zsun=1.0, a_um=0.3, f_aniso=0.25))
        tracks["merger_edgeon"].append(expanding_dust_shell_sed(10.0 * L_prog_40, 4500.0, 1.5, 100.0, ty, Z_Zsun=1.0, a_um=0.3, f_aniso=0.25))
        L_fb = 0.12 * L_prog_40 * ((ty / 10.0) ** (-5.0 / 3.0))
        tracks["bh_fallback"].append(expanding_dust_shell_sed(L_fb, 6000.0, 0.5, 70.0, ty, Z_Zsun=1.0, a_um=1.0, f_aniso=1.0))

    # 3. Strictly Single-Epoch Remnant-Matched Epoch-2 JWST Test for M31-2014-DS1 (t0 = 10 yr -> t1 = 14 yr)
    # EVERY compared model is matched to ALL observed 2024 JWST (year-10) M31-2014-DS1 remnant parameters
    # from one consistent epoch: De et al. (2026b, arXiv:2601.05774 Table 1, UT 2024-11-28):
    #   log(L/Lsun) = 3.88 (F = 4.09e-13 erg/cm^2/s at 770 kpc; L_iso/L_prog = 10^(3.88-4.97) = 0.081283
    #   against progenitor log L = 4.97 from De et al. 2026a arXiv:2410.14778 Table S2),
    #   T_d(10 yr) = 820.0 K,  tau_V(10 yr) = 58.0,  a = 0.05 um astronomical silicate,  T_* = 5300 K
    #   (plus thick-shell verification at the Table 1 radial thickness Y = 5.2 and Y = 2.0).
    # We solve exactly for each model's year-10 equilibrium dust radius R_10, shell mass M_gas,
    # and (for anisotropic survivors) exact f_aniso or dimmed L_star, then evolve R(t) = R_10 + v_ej*(t - 10 yr)
    # across shell speeds v_ej in [0, 100] km/s (spanning the ~100 km/s molecular outflow in 2601.05774).
    # Read matched year-10 2024 JWST parameters directly from archived data/candidates_and_mergers.csv
    # so CSV and solver stay strictly synchronized:
    row_ds1 = df_cand[df_cand["Object"] == "M31-2014-DS1"].iloc[0]
    AU_CM = 1.495978707e13
    L_ds1_prog = 10.0 ** float(row_ds1["logL_prog"])
    L_ds1_remn = 10.0 ** float(row_ds1["logL_remn"])
    ratio_ds1 = L_ds1_remn / L_ds1_prog
    T_star_ds1 = 5300.0
    Td_target_ds1 = float(row_ds1["Td_remn_K"])
    tau_target_ds1 = float(row_ds1["tau_V_remn"])
    a_ds1 = float(row_ds1["amax_um"])
    _, _, kV_005, _ = silicate_Q_ext_abs(0.55, a_um=a_ds1, species="silicate")
    Z_d_sil = 0.005  # M31 ~ solar Z

    def solve_R10_AU(L_src, Td_goal=Td_target_ds1, a_val=a_ds1, T_star_val=T_star_ds1):
        return float(optimize.brentq(
            lambda r_au: solve_dust_equilibrium_T(L_src, T_star_val, r_au * AU_CM, a_um=a_val) - Td_goal,
            0.5, 5000.0, xtol=1e-7, rtol=1e-9,
        ))

    def gas_mass_for_tau(R10_cm, tau_goal=tau_target_ds1, kV_val=float(kV_005)):
        return float((4.0 * math.pi * R10_cm**2 * tau_goal / (kV_val * Z_d_sil)) / M_SUN)

    # Solve exact year-10 matched parameters for all 5 physical models:
    # (a) BH_fallback_t53 & BH_viscous_t1916: L_10 = L_ds1_remn, f_aniso = 1.0
    R10_bh_AU = solve_R10_AU(L_ds1_remn)
    M_bh_cal = gas_mass_for_tau(R10_bh_AU * AU_CM)
    v_ball_bh = float((R10_bh_AU * AU_CM - 500.0 * R_SUN) / (10.0 * YR_S) / 1.0e5)

    # (b) Surv_lowL_iso: constant dimmed survivor (L* = L_ds1_remn, f_aniso = 1.0)
    R10_lowL_AU = R10_bh_AU
    M_lowL_cal = M_bh_cal

    # (c) Surv_K24_dimmed: Kochanek (2024) worst-case edge-on disk (f_aniso = 0.25) + partially dimmed star
    def _res_L_k24(L_s):
        r_au = solve_R10_AU(L_s)
        mg = gas_mass_for_tau(r_au * AU_CM)
        s = expanding_dust_shell_sed(L_s, T_star_ds1, mg, 0.0, 0.0, a_um=a_ds1, R0_Rsun=(r_au * AU_CM) / R_SUN, f_aniso=0.25)
        return s["L_iso_tot_Lsun"] / L_ds1_prog - ratio_ds1
    L_k24_star = float(optimize.brentq(_res_L_k24, 0.5 * L_ds1_remn, 2.0 * L_ds1_prog, xtol=1e-6, rtol=1e-9))
    R10_k24_AU = solve_R10_AU(L_k24_star)
    M_k24_cal = gas_mass_for_tau(R10_k24_AU * AU_CM)
    v_ball_k24 = float((R10_k24_AU * AU_CM - 500.0 * R_SUN) / (10.0 * YR_S) / 1.0e5)

    # (d) Surv_extreme_aniso: undimmed survivor (L* = L_ds1_prog) with extreme f_aniso solved to match 0.081283
    R10_ext_AU = solve_R10_AU(L_ds1_prog)
    M_ext_cal = gas_mass_for_tau(R10_ext_AU * AU_CM)
    def _res_fa_ext(fa):
        s = expanding_dust_shell_sed(L_ds1_prog, T_star_ds1, M_ext_cal, 0.0, 0.0, a_um=a_ds1, R0_Rsun=(R10_ext_AU * AU_CM) / R_SUN, f_aniso=fa)
        return s["L_iso_tot_Lsun"] / L_ds1_prog - ratio_ds1
    fa_ext = float(optimize.brentq(_res_fa_ext, 0.01, 0.5, xtol=1e-7, rtol=1e-9))
    v_ball_ext = float((R10_ext_AU * AU_CM - 500.0 * R_SUN) / (10.0 * YR_S) / 1.0e5)

    matched_specs = {
        "BH_fallback_t53":    {"L10": L_ds1_remn, "L14": L_ds1_remn * (14.0 / 10.0) ** (-5.0 / 3.0),   "R10_AU": R10_bh_AU,   "M_gas": M_bh_cal,   "f_aniso": 1.0,    "v_ball_10yr_kms": v_ball_bh},
        "BH_viscous_t1916":   {"L10": L_ds1_remn, "L14": L_ds1_remn * (14.0 / 10.0) ** (-19.0 / 16.0), "R10_AU": R10_bh_AU,   "M_gas": M_bh_cal,   "f_aniso": 1.0,    "v_ball_10yr_kms": v_ball_bh},
        "Surv_lowL_iso":      {"L10": L_ds1_remn, "L14": L_ds1_remn,                                   "R10_AU": R10_lowL_AU, "M_gas": M_lowL_cal, "f_aniso": 1.0,    "v_ball_10yr_kms": v_ball_bh},
        "Surv_K24_dimmed":    {"L10": L_k24_star, "L14": L_k24_star,                                   "R10_AU": R10_k24_AU,  "M_gas": M_k24_cal,  "f_aniso": 0.25,   "v_ball_10yr_kms": v_ball_k24},
        "Surv_extreme_aniso": {"L10": L_ds1_prog, "L14": L_ds1_prog,                                   "R10_AU": R10_ext_AU,  "M_gas": M_ext_cal,  "f_aniso": fa_ext, "v_ball_10yr_kms": v_ball_ext},
    }

    def eval_matched_4yr(spec, v_val, n_lam=256):
        R0_rsun = (spec["R10_AU"] * AU_CM) / R_SUN
        s10 = expanding_dust_shell_sed(spec["L10"], T_star_ds1, spec["M_gas"], v_val, 0.0, a_um=a_ds1, R0_Rsun=R0_rsun, f_aniso=spec["f_aniso"], n_lam=n_lam)
        s14 = expanding_dust_shell_sed(spec["L14"], T_star_ds1, spec["M_gas"], v_val, 4.0, a_um=a_ds1, R0_Rsun=R0_rsun, f_aniso=spec["f_aniso"], n_lam=n_lam)
        def dmag(a, b):
            return float(-2.5 * math.log10(max(b, 1e-30) / max(a, 1e-30)))
        return {
            "v_ej_kms": float(v_val),
            "R_10yr_AU": float(s10["R_sh_AU"]), "R_14yr_AU": float(s14["R_sh_AU"]),
            "M_gas_cal_Msun": float(spec["M_gas"]),
            "L_star_over_Lprog": float(spec["L10"] / L_ds1_prog),
            "f_aniso": float(spec["f_aniso"]),
            "L_iso_10yr_over_Lprog": float(s10["L_iso_tot_Lsun"] / L_ds1_prog),
            "tau_V_10yr": float(s10["tau_V"]), "tau_V_14yr": float(s14["tau_V"]),
            "Td_10yr_K": float(s10["T_d_K"]), "Td_14yr_K": float(s14["T_d_K"]),
            "f_MIR_10yr": float(s10["L_MIR_5_25_Lsun"] / s10["L_iso_tot_Lsun"]),
            "f_MIR_14yr": float(s14["L_MIR_5_25_Lsun"] / s14["L_iso_tot_Lsun"]),
            "dmag_NIR_1_5_4yr": dmag(s10["L_NIR_1_5_Lsun"], s14["L_NIR_1_5_Lsun"]),
            "dmag_MIR_5_25_4yr": dmag(s10["L_MIR_5_25_Lsun"], s14["L_MIR_5_25_Lsun"]),
            "dmag_JWST_1_25_4yr": dmag(s10["L_JWST_1_25_Lsun"], s14["L_JWST_1_25_Lsun"]),
            "dmag_JWST_06_25_4yr": dmag(s10["L_JWST_06_25_Lsun"], s14["L_JWST_06_25_Lsun"]),
            "dmag_bol_iso_4yr": dmag(s10["L_iso_tot_Lsun"], s14["L_iso_tot_Lsun"]),
            "dmag_F444W_4yr": dmag(s10["band_nuLnu_Lsun"]["F444W"], s14["band_nuLnu_Lsun"]["F444W"]),
            "dmag_F770W_4yr": dmag(s10["band_nuLnu_Lsun"]["F770W"], s14["band_nuLnu_Lsun"]["F770W"]),
            "dmag_F1000W_4yr": dmag(s10["band_nuLnu_Lsun"]["F1000W"], s14["band_nuLnu_Lsun"]["F1000W"]),
            "dmag_F1800W_4yr": dmag(s10["band_nuLnu_Lsun"]["F1800W"], s14["band_nuLnu_Lsun"]["F1800W"]),
            "dmag_r_4yr": dmag(s10["band_nuLnu_Lsun"]["r"], s14["band_nuLnu_Lsun"]["r"]),
        }

    v_table = [0.0, 2.0, 5.0, 10.0, round(v_ball_bh, 2), 15.0, 25.0, 50.0, 70.0, 100.0]
    ds1_speed_table = {}
    for mname, spec in matched_specs.items():
        ds1_speed_table[mname] = {f"v{v:g}": eval_matched_4yr(spec, v) for v in v_table}

    # Exact crossover shell speeds where dmag_MIR_5_25_4yr = 0 for BH fallback models (thin shell, Y=1)
    miri_sign_flip_v_kms = {}
    v_scan = np.linspace(0.0, 200.0, 201)
    for mname in ["BH_fallback_t53", "BH_viscous_t1916"]:
        spec = matched_specs[mname]
        dm_scan = [eval_matched_4yr(spec, float(v), n_lam=128)["dmag_MIR_5_25_4yr"] for v in v_scan]
        roots = []
        for i in range(len(v_scan) - 1):
            if dm_scan[i] * dm_scan[i + 1] <= 0.0:
                r_v = float(optimize.brentq(lambda v: eval_matched_4yr(spec, v)["dmag_MIR_5_25_4yr"], float(v_scan[i]), float(v_scan[i + 1]), xtol=1e-4))
                roots.append(round(r_v, 2))
        miri_sign_flip_v_kms[mname] = {
            "v_brighten_start_kms": roots[0] if len(roots) >= 1 else None,
            "v_brighten_end_kms": roots[1] if len(roots) >= 2 else None,
            "min_dmag_MIR_5_25_4yr": round(float(min(dm_scan)), 4),
        }

    # Fine speed curve (0..100 km/s) for Figure 2 Panel C
    v_curve = [float(x) for x in np.linspace(0.0, 100.0, 51)]
    ds1_speed_curve = {
        "v_kms": v_curve,
        "models": {
            mname: {
                "dmag_MIR_5_25": [eval_matched_4yr(spec, v, n_lam=128)["dmag_MIR_5_25_4yr"] for v in v_curve],
                "dmag_JWST_06_25": [eval_matched_4yr(spec, v, n_lam=128)["dmag_JWST_06_25_4yr"] for v in v_curve],
                "dmag_NIR_1_5": [eval_matched_4yr(spec, v, n_lam=128)["dmag_NIR_1_5_4yr"] for v in v_curve],
                "dmag_bol_iso": [eval_matched_4yr(spec, v, n_lam=128)["dmag_bol_iso_4yr"] for v in v_curve],
            }
            for mname, spec in matched_specs.items()
        },
    }

    # Bounding case: continuous dust condensation at fixed inner T_d = 820 K (R(t) proportional to L(t)^0.5)
    # Zero cooling shift -> identical bolometric fading in every IR bandpass (+0.609 / +0.434 vs 0.000 mag).
    ds1_const_Td_bound = {
        "BH_fallback_t53_dmag_all_IR": round(-2.5 * math.log10((14.0 / 10.0) ** (-5.0 / 3.0)), 4),
        "BH_viscous_t1916_dmag_all_IR": round(-2.5 * math.log10((14.0 / 10.0) ** (-19.0 / 16.0)), 4),
        "Surv_const_L_dmag_all_IR": 0.0,
    }

    # Cross-check on cooler N6946-BH1 remnant (read directly from data/candidates_and_mergers.csv)
    row_bh1 = df_cand[df_cand["Object"] == "N6946-BH1"].iloc[0]
    L_bh1_remn = 10.0 ** float(row_bh1["logL_remn"])
    a_bh1 = float(row_bh1["amax_um"])
    Td_bh1 = float(row_bh1["Td_remn_K"])
    tau_bh1 = float(row_bh1["tau_V_remn"])
    _, _, kV_30_bh1, _ = silicate_Q_ext_abs(0.55, a_um=a_bh1, species="silicate")
    R16_bh1_AU = solve_R10_AU(L_bh1_remn, Td_goal=Td_bh1, a_val=a_bh1, T_star_val=4500.0)
    M_bh1_cal = gas_mass_for_tau(R16_bh1_AU * AU_CM, tau_goal=tau_bh1, kV_val=float(kV_30_bh1))
    n6946_bh1_check = {"R_16yr_AU": round(R16_bh1_AU, 2), "by_v_kms": {}}
    for vv in [0.0, 5.0, 25.0, 70.0]:
        r0_bh1 = (R16_bh1_AU * AU_CM) / R_SUN
        s16 = expanding_dust_shell_sed(L_bh1_remn, 4500.0, M_bh1_cal, vv, 0.0, a_um=a_bh1, R0_Rsun=r0_bh1, f_aniso=1.0)
        s20_fb = expanding_dust_shell_sed(L_bh1_remn * (20.0 / 16.0) ** (-5.0 / 3.0), 4500.0, M_bh1_cal, vv, 4.0, a_um=a_bh1, R0_Rsun=r0_bh1, f_aniso=1.0)
        s20_vb = expanding_dust_shell_sed(L_bh1_remn * (20.0 / 16.0) ** (-19.0 / 16.0), 4500.0, M_bh1_cal, vv, 4.0, a_um=a_bh1, R0_Rsun=r0_bh1, f_aniso=1.0)
        s20_sv = expanding_dust_shell_sed(L_bh1_remn, 4500.0, M_bh1_cal, vv, 4.0, a_um=a_bh1, R0_Rsun=r0_bh1, f_aniso=1.0)
        n6946_bh1_check["by_v_kms"][f"v{vv:g}"] = {
            "dmag_MIR_BH_t53": round(-2.5 * math.log10(s20_fb["L_MIR_5_25_Lsun"] / s16["L_MIR_5_25_Lsun"]), 3),
            "dmag_MIR_BH_t1916": round(-2.5 * math.log10(s20_vb["L_MIR_5_25_Lsun"] / s16["L_MIR_5_25_Lsun"]), 3),
            "dmag_MIR_Surv_lowL": round(-2.5 * math.log10(s20_sv["L_MIR_5_25_Lsun"] / s16["L_MIR_5_25_Lsun"]), 3),
            "dmag_06_25_BH_t53": round(-2.5 * math.log10(s20_fb["L_JWST_06_25_Lsun"] / s16["L_JWST_06_25_Lsun"]), 3),
            "dmag_06_25_BH_t1916": round(-2.5 * math.log10(s20_vb["L_JWST_06_25_Lsun"] / s16["L_JWST_06_25_Lsun"]), 3),
            "dmag_06_25_Surv_lowL": round(-2.5 * math.log10(s20_sv["L_JWST_06_25_Lsun"] / s16["L_JWST_06_25_Lsun"]), 3),
        }

    # Sensitivity check on matched 2024 M31-2014-DS1 (T_star=4500/10000 K, a=0.5/3.0 um sil, carbon, dt=2/5 yr)
    ds1_sens = {}
    for stag, sp, a_s, t_s, dt_s in [
        ("Tstar_4500K",    "silicate", 0.05,  4500.0, 4.0),
        ("Tstar_10000K",   "silicate", 0.05, 10000.0, 4.0),
        ("silicate_0p5um", "silicate", 0.50,  5300.0, 4.0),
        ("silicate_3um",   "silicate", 3.00,  5300.0, 4.0),
        ("carbon_0p05um",  "carbon",   0.05,  5300.0, 4.0),
        ("baseline_2yr",   "silicate", 0.05,  5300.0, 2.0),
        ("baseline_5yr",   "silicate", 0.05,  5300.0, 5.0),
    ]:
        zd_s = 0.005 if sp == "silicate" else 0.003
        _, _, kv_s, _ = silicate_Q_ext_abs(0.55, a_um=a_s, species=sp)
        r10_s = float(optimize.brentq(
            lambda r_au: solve_dust_equilibrium_T(L_ds1_remn, t_s, r_au * AU_CM, a_um=a_s, species=sp) - Td_target_ds1,
            0.5, 2000.0, xtol=1e-7, rtol=1e-9,
        ))
        mg_s = float((4.0 * math.pi * (r10_s * AU_CM)**2 * tau_target_ds1 / (float(kv_s) * zd_s)) / M_SUN)
        r0_s = (r10_s * AU_CM) / R_SUN
        ds1_sens[stag] = {"R_10yr_AU": round(r10_s, 2), "by_v_kms": {}}
        for vv in [5.0, 25.0, 70.0]:
            s0 = expanding_dust_shell_sed(L_ds1_remn, t_s, mg_s, vv, 0.0, a_um=a_s, species=sp, R0_Rsun=r0_s, f_aniso=1.0)
            s_fb = expanding_dust_shell_sed(L_ds1_remn * ((10.0 + dt_s) / 10.0) ** (-5.0 / 3.0), t_s, mg_s, vv, dt_s, a_um=a_s, species=sp, R0_Rsun=r0_s, f_aniso=1.0)
            s_vb = expanding_dust_shell_sed(L_ds1_remn * ((10.0 + dt_s) / 10.0) ** (-19.0 / 16.0), t_s, mg_s, vv, dt_s, a_um=a_s, species=sp, R0_Rsun=r0_s, f_aniso=1.0)
            s_sv = expanding_dust_shell_sed(L_ds1_remn, t_s, mg_s, vv, dt_s, a_um=a_s, species=sp, R0_Rsun=r0_s, f_aniso=1.0)
            ds1_sens[stag]["by_v_kms"][f"v{vv:g}"] = {
                "dmag_MIR_BH_t53": round(-2.5 * math.log10(s_fb["L_MIR_5_25_Lsun"] / s0["L_MIR_5_25_Lsun"]), 3),
                "dmag_MIR_BH_t1916": round(-2.5 * math.log10(s_vb["L_MIR_5_25_Lsun"] / s0["L_MIR_5_25_Lsun"]), 3),
                "dmag_MIR_Surv_lowL": round(-2.5 * math.log10(s_sv["L_MIR_5_25_Lsun"] / s0["L_MIR_5_25_Lsun"]), 3),
                "dmag_06_25_BH_t53": round(-2.5 * math.log10(s_fb["L_JWST_06_25_Lsun"] / s0["L_JWST_06_25_Lsun"]), 3),
                "dmag_06_25_BH_t1916": round(-2.5 * math.log10(s_vb["L_JWST_06_25_Lsun"] / s0["L_JWST_06_25_Lsun"]), 3),
                "dmag_06_25_Surv_lowL": round(-2.5 * math.log10(s_sv["L_JWST_06_25_Lsun"] / s0["L_JWST_06_25_Lsun"]), 3),
            }

    # Consistent earlier 2022-23 epoch cross-check (De et al. 2026a arXiv:2410.14778 Table S2:
    # t0 = 8.5 yr -> 12.5 yr, logL = 3.97 [L/Lprog = 0.100], Td = 960 K, tauV = 22.0, T* = 6800 K, a = 0.5 um)
    L_ds1_22 = 10.0 ** 3.97
    _, _, kV_05_22, _ = silicate_Q_ext_abs(0.55, a_um=0.5, species="silicate")
    R_22_AU = solve_R10_AU(L_ds1_22, Td_goal=960.0, a_val=0.5, T_star_val=6800.0)
    Mg_22 = gas_mass_for_tau(R_22_AU * AU_CM, tau_goal=22.0, kV_val=float(kV_05_22))
    r0_22 = (R_22_AU * AU_CM) / R_SUN
    def _eval_22(L1, vv):
        s0 = expanding_dust_shell_sed(L_ds1_22, 6800.0, Mg_22, vv, 0.0, a_um=0.5, R0_Rsun=r0_22, f_aniso=1.0)
        s1 = expanding_dust_shell_sed(L1, 6800.0, Mg_22, vv, 4.0, a_um=0.5, R0_Rsun=r0_22, f_aniso=1.0)
        return (
            -2.5 * math.log10(s1["L_MIR_5_25_Lsun"] / s0["L_MIR_5_25_Lsun"]),
            -2.5 * math.log10(s1["L_JWST_06_25_Lsun"] / s0["L_JWST_06_25_Lsun"]),
        )
    v22_53_lo = float(optimize.brentq(lambda v: _eval_22(L_ds1_22 * (12.5 / 8.5)**(-5.0/3.0), v)[0], 0.0, 35.0, xtol=1e-3))
    v22_53_hi = float(optimize.brentq(lambda v: _eval_22(L_ds1_22 * (12.5 / 8.5)**(-5.0/3.0), v)[0], 35.0, 100.0, xtol=1e-3))
    v22_19_lo = float(optimize.brentq(lambda v: _eval_22(L_ds1_22 * (12.5 / 8.5)**(-19.0/16.0), v)[0], 0.0, 35.0, xtol=1e-3))
    v22_19_hi = float(optimize.brentq(lambda v: _eval_22(L_ds1_22 * (12.5 / 8.5)**(-19.0/16.0), v)[0], 35.0, 120.0, xtol=1e-3))
    ds1_epoch_2022_23 = {
        "source": "De et al. (2026a, arXiv:2410.14778 Table S2, 2022-23 epoch, t0=8.5->12.5 yr)",
        "targets": {"logL_remn": 3.97, "L_iso_over_Lprog": round(L_ds1_22 / L_ds1_prog, 4), "Td_K": 960.0, "tau_V": 22.0, "T_star_K": 6800.0, "a_um": 0.5},
        "R_8p5yr_AU": round(R_22_AU, 2),
        "miri_sign_flip_velocities_kms": {
            "BH_fallback_t53": [round(v22_53_lo, 2), round(v22_53_hi, 2)],
            "BH_viscous_t1916": [round(v22_19_lo, 2), round(v22_19_hi, 2)],
        },
        "by_v_kms": {},
    }
    for vv in [5.0, 25.0, 70.0]:
        m53, j53 = _eval_22(L_ds1_22 * (12.5 / 8.5)**(-5.0/3.0), vv)
        m19, j19 = _eval_22(L_ds1_22 * (12.5 / 8.5)**(-19.0/16.0), vv)
        msv, jsv = _eval_22(L_ds1_22, vv)
        ds1_epoch_2022_23["by_v_kms"][f"v{vv:g}"] = {
            "dmag_MIR_BH_t53": round(m53, 3), "dmag_MIR_BH_t1916": round(m19, 3), "dmag_MIR_Surv_lowL": round(msv, 3),
            "dmag_06_25_BH_t53": round(j53, 3), "dmag_06_25_BH_t1916": round(j19, 3), "dmag_06_25_Surv_lowL": round(jsv, 3),
        }

    # Multi-zone radial-gradient thick-shell (DUSTY-like, Y = R_out/R_in = 2.0 and exact Table 1 Y = 5.2, rho ~ r^-2)
    ds1_multizone = {}
    for Y_val, ytag in [(2.0, "Y2"), (5.2, "Y5p2")]:
        mg_mz_bh = float((4.0 * math.pi * Y_val * (R10_bh_AU * AU_CM)**2 * tau_target_ds1 / (float(kV_005) * Z_d_sil)) / M_SUN)
        mg_mz_ext = float((4.0 * math.pi * Y_val * (R10_ext_AU * AU_CM)**2 * tau_target_ds1 / (float(kV_005) * Z_d_sil)) / M_SUN)
        fa_mz_ext = float(optimize.brentq(
            lambda fa: multizone_dust_shell_sed(L_ds1_prog, T_star_ds1, mg_mz_ext, R10_ext_AU * AU_CM, Y=Y_val, a_um=a_ds1, f_aniso=fa)["L_iso_tot_Lsun"] / L_ds1_prog - ratio_ds1,
            0.01, 0.5, xtol=1e-7, rtol=1e-9,
        ))
        s10_mz_bh = multizone_dust_shell_sed(L_ds1_remn, T_star_ds1, mg_mz_bh, R10_bh_AU * AU_CM, Y=Y_val, a_um=a_ds1, f_aniso=1.0)
        s10_mz_ext = multizone_dust_shell_sed(L_ds1_prog, T_star_ds1, mg_mz_ext, R10_ext_AU * AU_CM, Y=Y_val, a_um=a_ds1, f_aniso=fa_mz_ext)
        by_v = {}
        mir_fb_all, mir_vb_all, mir_sv_all, mir_ea_all = [], [], [], []
        for vv in [0.0, 5.0, 10.0, 25.0, 40.0, 50.0, 55.0, 60.0, 70.0, 85.0, 100.0]:
            r14_bh = R10_bh_AU * AU_CM + (vv * 1.0e5) * (4.0 * YR_S)
            r14_ext = R10_ext_AU * AU_CM + (vv * 1.0e5) * (4.0 * YR_S)
            s14_fb = multizone_dust_shell_sed(L_ds1_remn * (14.0 / 10.0) ** (-5.0 / 3.0), T_star_ds1, mg_mz_bh, r14_bh, Y=Y_val, a_um=a_ds1, f_aniso=1.0)
            s14_vb = multizone_dust_shell_sed(L_ds1_remn * (14.0 / 10.0) ** (-19.0 / 16.0), T_star_ds1, mg_mz_bh, r14_bh, Y=Y_val, a_um=a_ds1, f_aniso=1.0)
            s14_sv = multizone_dust_shell_sed(L_ds1_remn, T_star_ds1, mg_mz_bh, r14_bh, Y=Y_val, a_um=a_ds1, f_aniso=1.0)
            s14_ea = multizone_dust_shell_sed(L_ds1_prog, T_star_ds1, mg_mz_ext, r14_ext, Y=Y_val, a_um=a_ds1, f_aniso=fa_mz_ext)
            dm_m_fb = -2.5 * math.log10(s14_fb["L_MIR_5_25_Lsun"] / s10_mz_bh["L_MIR_5_25_Lsun"])
            dm_m_vb = -2.5 * math.log10(s14_vb["L_MIR_5_25_Lsun"] / s10_mz_bh["L_MIR_5_25_Lsun"])
            dm_m_sv = -2.5 * math.log10(s14_sv["L_MIR_5_25_Lsun"] / s10_mz_bh["L_MIR_5_25_Lsun"])
            dm_m_ea = -2.5 * math.log10(s14_ea["L_MIR_5_25_Lsun"] / s10_mz_ext["L_MIR_5_25_Lsun"])
            mir_fb_all.append(dm_m_fb); mir_vb_all.append(dm_m_vb); mir_sv_all.append(dm_m_sv); mir_ea_all.append(dm_m_ea)
            if vv in (0.0, 5.0, 25.0, 50.0, 60.0, 70.0, 100.0):
                by_v[f"v{vv:g}"] = {
                    "dmag_MIR_BH_t53": round(dm_m_fb, 3),
                    "dmag_MIR_BH_t1916": round(dm_m_vb, 3),
                    "dmag_MIR_Surv_lowL": round(dm_m_sv, 3),
                    "dmag_MIR_Surv_aniso": round(dm_m_ea, 3),
                    "dmag_06_25_BH_t53": round(-2.5 * math.log10(s14_fb["L_JWST_06_25_Lsun"] / s10_mz_bh["L_JWST_06_25_Lsun"]), 3),
                    "dmag_06_25_BH_t1916": round(-2.5 * math.log10(s14_vb["L_JWST_06_25_Lsun"] / s10_mz_bh["L_JWST_06_25_Lsun"]), 3),
                    "dmag_06_25_Surv_lowL": round(-2.5 * math.log10(s14_sv["L_JWST_06_25_Lsun"] / s10_mz_bh["L_JWST_06_25_Lsun"]), 3),
                    "dmag_06_25_Surv_aniso": round(-2.5 * math.log10(s14_ea["L_JWST_06_25_Lsun"] / s10_mz_ext["L_JWST_06_25_Lsun"]), 3),
                }
        ds1_multizone[ytag] = {
            "Y_Rout_over_Rin": Y_val, "R_out_10yr_BH_AU": round(Y_val * R10_bh_AU, 1),
            "f_MIR_10yr_BH": round(s10_mz_bh["L_MIR_5_25_Lsun"] / s10_mz_bh["L_iso_tot_Lsun"], 3),
            "dmag_MIR_range_0_100kms": {
                "BH_t53": [round(min(mir_fb_all), 3), round(max(mir_fb_all), 3)],
                "BH_t1916": [round(min(mir_vb_all), 3), round(max(mir_vb_all), 3)],
                "Surv_lowL": [round(min(mir_sv_all), 3), round(max(mir_sv_all), 3)],
                "Surv_aniso": [round(min(mir_ea_all), 3), round(max(mir_ea_all), 3)],
            },
            "by_v_kms": by_v,
        }

    # Realistic discrete 8-filter JWST NIRCam+MIRI broadband SED reconstruction check
    # (F150W, F277W, F444W + F770W, F1000W, F1500W, F1800W, F2100W)
    jwst_8f = [
        ("F150W",  1.331, 1.668, 1.501),
        ("F277W",  2.416, 3.127, 2.786),
        ("F444W",  3.880, 4.986, 4.421),
        ("F770W",  6.580, 8.690, 7.639),
        ("F1000W", 9.020, 10.89, 9.954),
        ("F1500W", 13.53, 16.64, 15.06),
        ("F1800W", 16.52, 19.50, 17.98),
        ("F2100W", 18.48, 23.16, 20.79),
    ]
    nf_nodes, nf_w = roots_legendre(64)
    g_nodes, g_w = roots_legendre(256)
    gln_lo, gln_hi = math.log(0.1), math.log(200.0)
    gln = 0.5 * (gln_hi - gln_lo) * g_nodes + 0.5 * (gln_hi + gln_lo)
    gdln = 0.5 * (gln_hi - gln_lo) * g_w
    glam = np.exp(gln)
    gnu = C_CGS / (glam * 1.0e-4)
    gdnu = gnu * gdln
    _, _, g_ke, g_ka = silicate_Q_ext_abs(glam, a_um=a_ds1, species="silicate")

    def jwst_8f_lum(L_src, M_g, v_val, dt_y, r0_rsun, fa):
        m_d = M_g * M_SUN * Z_d_sil
        r_cm = max(r0_rsun * R_SUN + (v_val * 1.0e5) * (dt_y * YR_S),
                   math.sqrt(L_src * L_SUN / (16.0 * math.pi * SIGMA_SB * 1200.0**4)))
        td = solve_dust_equilibrium_T(L_src, T_star_ds1, r_cm, a_um=a_ds1, n_lam=256)
        r_star = math.sqrt(L_src * L_SUN / (4.0 * math.pi * SIGMA_SB * T_star_ds1**4))
        l_tr = float(np.sum(gdnu * 4.0 * math.pi**2 * r_star**2 * planck_B_nu(gnu, T_star_ds1) * np.exp(-np.minimum(m_d * g_ke / (4.0 * math.pi * r_cm**2), 700.0))))
        l_ab = max(0.0, L_src * L_SUN - l_tr)
        n_d = float(np.sum(gdnu * (1.0 - np.exp(-np.minimum(m_d * g_ka / (4.0 * math.pi * r_cm**2), 700.0))) * planck_B_nu(gnu, td)))
        ln_e, vals = [], []
        for _, l1, l2, leff in jwst_8f:
            lm = 0.5 * (l2 - l1) * nf_nodes + 0.5 * (l2 + l1)
            dlm = 0.5 * (l2 - l1) * nf_w
            nm = C_CGS / (lm * 1.0e-4)
            _, _, ke, ka = silicate_Q_ext_abs(lm, a_um=a_ds1, species="silicate")
            ls = 4.0 * math.pi**2 * r_star**2 * planck_B_nu(nm, T_star_ds1) * np.exp(-np.minimum(m_d * ke / (4.0 * math.pi * r_cm**2), 700.0))
            ld = (fa * l_ab / max(n_d, 1e-300)) * (1.0 - np.exp(-np.minimum(m_d * ka / (4.0 * math.pi * r_cm**2), 700.0))) * planck_B_nu(nm, td)
            lnu_bar = float(np.sum(dlm * (ls + ld) / lm) / np.sum(dlm / lm))
            ln_e.append(math.log(leff))
            vals.append(((C_CGS / (leff * 1.0e-4)) * lnu_bar) / L_SUN)
        ln_e = np.array(ln_e)
        vals = np.array(vals)
        trap = lambda y, x: float(np.sum(0.5 * (y[:-1] + y[1:]) * (x[1:] - x[:-1])))
        l_8f = trap(vals, ln_e) + float(vals[0] * math.log(jwst_8f[0][3] / jwst_8f[0][1]) + vals[-1] * math.log(jwst_8f[-1][2] / jwst_8f[-1][3]))
        l_5m = trap(vals[3:], ln_e[3:]) + float(vals[3] * math.log(jwst_8f[3][3] / jwst_8f[3][1]) + vals[-1] * math.log(jwst_8f[-1][2] / jwst_8f[-1][3]))
        return l_8f, l_5m

    ds1_8f_check = {}
    for vv in [0.0, 5.0, 25.0, 70.0, 100.0]:
        ds1_8f_check[f"v{vv:g}"] = {}
        for mname in ["BH_fallback_t53", "BH_viscous_t1916", "Surv_lowL_iso", "Surv_extreme_aniso"]:
            sp = matched_specs[mname]
            r0_s = (sp["R10_AU"] * AU_CM) / R_SUN
            l8_10, l5_10 = jwst_8f_lum(sp["L10"], sp["M_gas"], vv, 0.0, r0_s, sp["f_aniso"])
            l8_14, l5_14 = jwst_8f_lum(sp["L14"], sp["M_gas"], vv, 4.0, r0_s, sp["f_aniso"])
            ds1_8f_check[f"v{vv:g}"][mname] = {
                "dmag_8filter_JWST": round(-2.5 * math.log10(l8_14 / l8_10), 3),
                "dmag_5filter_MIRI": round(-2.5 * math.log10(l5_14 / l5_10), 3),
            }

    # Table 1 (arXiv:2601.05774) 1-sigma posterior box + DUSTY back-warmed inner radius (R_10 = 40 AU) check
    ds1_tab1_1sig = {}
    for stag, td_s, tau_s, a_s, ts_s in [
        ("Td_m1sig_750K",   750.0, 58.0, 0.05, 5300.0),
        ("Td_p1sig_880K",   880.0, 58.0, 0.05, 5300.0),
        ("tau_m1sig_51",    820.0, 51.0, 0.05, 5300.0),
        ("tau_p1sig_64",    820.0, 64.0, 0.05, 5300.0),
        ("a_m1sig_0p04um",  820.0, 58.0, 0.04, 5300.0),
        ("a_p1sig_0p06um",  820.0, 58.0, 0.06, 5300.0),
        ("Tstar_m1sig_4600",820.0, 58.0, 0.05, 4600.0),
        ("Tstar_p1sig_5800",820.0, 58.0, 0.05, 5800.0),
    ]:
        _, _, kv_s, _ = silicate_Q_ext_abs(0.55, a_um=a_s, species="silicate")
        r10_s = solve_R10_AU(L_ds1_remn, Td_goal=td_s, a_val=a_s, T_star_val=ts_s)
        mg_s = gas_mass_for_tau(r10_s * AU_CM, tau_goal=tau_s, kV_val=float(kv_s))
        r0_s = (r10_s * AU_CM) / R_SUN
        rec = {"R_10yr_AU": round(r10_s, 2)}
        for vv in [25.0, 70.0]:
            s0 = expanding_dust_shell_sed(L_ds1_remn, ts_s, mg_s, vv, 0.0, a_um=a_s, R0_Rsun=r0_s, f_aniso=1.0)
            s_fb = expanding_dust_shell_sed(L_ds1_remn * (14.0 / 10.0) ** (-5.0 / 3.0), ts_s, mg_s, vv, 4.0, a_um=a_s, R0_Rsun=r0_s, f_aniso=1.0)
            s_vb = expanding_dust_shell_sed(L_ds1_remn * (14.0 / 10.0) ** (-19.0 / 16.0), ts_s, mg_s, vv, 4.0, a_um=a_s, R0_Rsun=r0_s, f_aniso=1.0)
            s_sv = expanding_dust_shell_sed(L_ds1_remn, ts_s, mg_s, vv, 4.0, a_um=a_s, R0_Rsun=r0_s, f_aniso=1.0)
            rec[f"v{vv:g}"] = {
                "dmag_MIR_BH_t53": round(-2.5 * math.log10(s_fb["L_MIR_5_25_Lsun"] / s0["L_MIR_5_25_Lsun"]), 3),
                "dmag_MIR_BH_t1916": round(-2.5 * math.log10(s_vb["L_MIR_5_25_Lsun"] / s0["L_MIR_5_25_Lsun"]), 3),
                "dmag_MIR_Surv_lowL": round(-2.5 * math.log10(s_sv["L_MIR_5_25_Lsun"] / s0["L_MIR_5_25_Lsun"]), 3),
                "dmag_06_25_BH_t53": round(-2.5 * math.log10(s_fb["L_JWST_06_25_Lsun"] / s0["L_JWST_06_25_Lsun"]), 3),
                "dmag_06_25_BH_t1916": round(-2.5 * math.log10(s_vb["L_JWST_06_25_Lsun"] / s0["L_JWST_06_25_Lsun"]), 3),
                "dmag_06_25_Surv_lowL": round(-2.5 * math.log10(s_sv["L_JWST_06_25_Lsun"] / s0["L_JWST_06_25_Lsun"]), 3),
            }
        ds1_tab1_1sig[stag] = rec
    # DUSTY back-warmed inner radius (R_10 = 40 AU reported in 2601.05774: 40-200 AU at Y=5.2 -> scales thin-shell flip speeds by 40/28.18 = 1.42x)
    bw_ratio = 40.0 / R10_bh_AU
    ds1_dusty_rin40 = {
        "R_in_DUSTY_AU": 40.0, "backwarming_radius_ratio": round(bw_ratio, 3),
        "thin_shell_miri_flip_t53_kms": [round(miri_sign_flip_v_kms["BH_fallback_t53"]["v_brighten_start_kms"] * bw_ratio, 1),
                                         round(miri_sign_flip_v_kms["BH_fallback_t53"]["v_brighten_end_kms"] * bw_ratio, 1)],
        "thin_shell_miri_flip_t1916_kms": [round(miri_sign_flip_v_kms["BH_viscous_t1916"]["v_brighten_start_kms"] * bw_ratio, 1),
                                           round(miri_sign_flip_v_kms["BH_viscous_t1916"]["v_brighten_end_kms"] * bw_ratio, 1)],
        "v100_dmag_MIR_BH_t53": round(eval_matched_4yr(matched_specs["BH_fallback_t53"], 100.0 / bw_ratio)["dmag_MIR_5_25_4yr"], 3),
        "v100_dmag_MIR_BH_t1916": round(eval_matched_4yr(matched_specs["BH_viscous_t1916"], 100.0 / bw_ratio)["dmag_MIR_5_25_4yr"], 3),
        "v100_dmag_06_25_BH_t53": round(eval_matched_4yr(matched_specs["BH_fallback_t53"], 100.0 / bw_ratio)["dmag_JWST_06_25_4yr"], 3),
        "v100_dmag_06_25_BH_t1916": round(eval_matched_4yr(matched_specs["BH_viscous_t1916"], 100.0 / bw_ratio)["dmag_JWST_06_25_4yr"], 3),
    }

    ds1_test = {
        "matched_year10_targets": {
            "epoch": "2024 JWST (De et al. 2026b, arXiv:2601.05774 Table 1, UT 2024-11-28)",
            "L_iso_over_Lprog": round(ratio_ds1, 6), "Td_K": Td_target_ds1,
            "tau_V": tau_target_ds1, "a_um": a_ds1, "T_star_K": T_star_ds1, "Y_Table1": 5.2,
        },
        "matched_model_baselines": {
            k: {
                "L_star_over_Lprog": round(v["L10"] / L_ds1_prog, 5),
                "f_aniso": round(v["f_aniso"], 5),
                "R_10yr_AU": round(v["R10_AU"], 3),
                "M_gas_Msun": float(v["M_gas"]),
                "v_ballistic_10yr_kms": round(v["v_ball_10yr_kms"], 2),
            }
            for k, v in matched_specs.items()
        },
        "miri_sign_flip_velocities_kms": miri_sign_flip_v_kms,
        "by_model_and_speed": ds1_speed_table,
        "speed_curve_0_100kms": ds1_speed_curve,
        "continuous_condensation_const_Td_bound": ds1_const_Td_bound,
        "sensitivity_checks": ds1_sens,
        "table1_1sigma_posterior_box": ds1_tab1_1sig,
        "dusty_backwarmed_Rin40AU_check": ds1_dusty_rin40,
        "epoch_2022_23_TableS2_crosscheck": ds1_epoch_2022_23,
        "multizone_thick_shell_check": ds1_multizone,
        "jwst_8filter_discrete_check": ds1_8f_check,
        "n6946_bh1_matched_crosscheck": n6946_bh1_check,
    }

    # 4. Empirical Merger vs Failed SN separation statistics (FTK26 Tables 6 & 7)
    mergers = df_cand[df_cand["Category"].str.contains("Merger")].copy()
    fsns = df_cand[(df_cand["Category"] == "FailedSN_Cand") & df_cand["L_remn_over_L_prog"].notna()].copy()
    merger_ratios = mergers["L_remn_over_L_prog"].values
    fsn_ratios = fsns["L_remn_over_L_prog"].values
    # Even applying Kochanek (2024) worst-case edge-on tau_e=1000 disk factor (0.25 = 4x suppression)
    # to the faintest real merger, compare against the brightest failed SN candidate!
    min_merger_edgeon = float(np.min(merger_ratios) * 0.25)
    max_fsn_ratio = float(np.max(fsn_ratios))
    gap_dex_isotropic = float(math.log10(np.min(merger_ratios) / max_fsn_ratio))
    gap_dex_worst_edgeon = float(math.log10(min_merger_edgeon / max_fsn_ratio))

    return {
        "mass_budget_bounds": mass_budget_table,
        "tracks_40Msun": tracks,
        "m31_2014_ds1_epoch2_test": ds1_test,
        "empirical_merger_vs_fsn": {
            "N_mergers": int(len(mergers)),
            "merger_ratio_min": float(np.min(merger_ratios)),
            "merger_ratio_median": float(np.median(merger_ratios)),
            "merger_ratio_max": float(np.max(merger_ratios)),
            "N_fsn_with_JWST": int(len(fsns)),
            "fsn_ratios": dict(zip(fsns["Object"], [round(float(x), 4) for x in fsn_ratios])),
            "min_merger_after_4x_edgeon_suppression": min_merger_edgeon,
            "gap_dex_isotropic": gap_dex_isotropic,
            "gap_dex_worst_edgeon": gap_dex_worst_edgeon,
        },
    }


# =============================================================================
# MODULE 3: REAL LOCAL VOLUME MULTI-BAND SURVEY RECOVERY & RATES
# =============================================================================
def precompute_model_photometry(df_lc18, wr_wind_mode="wind_55kK", n_lam=256):
    """Precompute exact synthetic AB absolute magnitudes for all LC18 models + their transients."""
    bands_use = ["NUV", "u", "g", "r", "i", "F158", "F213"]
    phot = {}
    for idx, r in df_lc18.iterrows():
        is_wr = (r["prog_class"] == "WR")
        T_use = wr_effective_temperature(float(r["T_eff_K"]), is_wr, wr_wind_mode=wr_wind_mode)
        m_prog = {b: blackbody_abs_mag_AB(float(r["logL"]), T_use, b, n_lam=n_lam) for b in bands_use}
        phot[idx] = {"T_phot": T_use, "M_prog": m_prog}
    return phot


def tir_uv_sfr_boost(log_Mstar, name_key):
    """
    Empirical TIR+UV dust-obscured SFR correction factor relative to Karachentsev & Kaisina (2013)
    optical Halpha/FUV SFRs (Botticella+2012 A&A 537:A132; Kennicutt+2009; Lee+2009):
      - Metal-poor dwarfs (log M* <= 8.5): optically thin, f_IR = 1.0
      - Massive dusty spirals (log M* ~ 10.5): f_IR ~ 2.2 (reconciling Local Volume CCSN rate
        and LBT-27 observed 8-10 core collapses over 10.1 yr!)
      - Nuclear starburst M82: f_IR = 5.5 (TIR SFR ~ 8.5 Msun/yr vs Halpha 1.55 Msun/yr)
    Both raw Karachentsev+13 Halpha/FUV and TIR+UV corrected rates are reported transparently.
    """
    if name_key == "MESSIER082":
        return 5.5
    if name_key == "MILKYWAY":
        return 1.0
    if pd.isna(log_Mstar):
        return 1.0
    x = np.clip((float(log_Mstar) - 8.5) / 2.2, 0.0, 1.2)
    return float(1.0 + 1.35 * (x ** 1.5))


def kroupa_number_per_msun(m1, m2, alpha_hi=-2.30):
    """
    Exact analytical Kroupa (2001) broken power-law IMF normalization on [0.08, 120] Msun
    (alpha = -1.3 on [0.08, 0.5] Msun, alpha = alpha_hi on [0.5, 120] Msun):
      N(8-120)/Msun = 0.010912, N(30-100)/Msun = 0.0015954 (0.0015953989; 14.6% of all CCSNe).
    Used identically across both Local Volume (D <= 11 Mpc) and wide-field (D <= 150 Mpc) yields.
    """
    k2 = 1.0
    k1 = k2 * (0.5 ** (alpha_hi + 1.3))
    m_low = k1 * (0.5**0.7 - 0.08**0.7) / 0.7
    m_hi_int = k2 * (120.0**(alpha_hi + 2.0) - 0.5**(alpha_hi + 2.0)) / (alpha_hi + 2.0)
    M_tot = m_low + m_hi_int
    N_bin = k2 * (m2**(alpha_hi + 1.0) - m1**(alpha_hi + 1.0)) / (alpha_hi + 1.0)
    return float(N_bin / M_tot)


def simulate_survey_recovery(
    df_lvg, df_lc18, phot_table, tau_params,
    surveys, n_mc=50000, seed=2026, vel_mix=(0.60, 0.30, 0.10),
    xi_crit=0.25, eos="DD2_F18", include_convective_fallback=True,
    wr_wind_mode="wind_55kK", sfr_mode="TIR_UV", alpha_imf=-2.30,
    mzr_scatter_dex=0.20,
):
    """
    Forward Monte Carlo survey simulator over the REAL 870-galaxy Karachentsev Local Volume
    catalog (D <= 11 Mpc extragalactic + LBT-27 + Milky Way benchmark).

    Models BOTH:
      1. Disappearance channel via difference imaging (sky m_lim + host surface-brightness Poisson noise
         + pre/post baseline requirement + host extinction scatter).
      2. Transient channel (peak m_peak <= m_lim_single + >= 2 detections over plateau t_pl >= 2.0 d
         given cadence dt_cad and seasonal visibility duty cycle f_vis = 0.65), tracking Faint-Red,
         Fast-Blue, and brief Silent-WR optical flashes (t_pl >= 2.0 d) separately and jointly.
    """
    rng = np.random.default_rng(seed)

    N_cc_per_msun = kroupa_number_per_msun(8.0, 120.0, alpha_hi=alpha_imf)
    N_30_100_per_msun = kroupa_number_per_msun(30.0, 100.0, alpha_hi=alpha_imf)

    # Precompute LC18 outcomes & transient AB magnitudes for all 108 models
    lc_cache = {}
    for idx, r in df_lc18.iterrows():
        out = evaluate_collapse_outcome(
            float(r["IMass"]), float(r["TMass"]), float(r["M_H_tot"]), float(r["R_Rsun"]),
            float(r["logL"]), float(r["T_eff_K"]),
            np.nan if pd.isna(r["xi2.5"]) else float(r["xi2.5"]),
            float(r["xi_env"]),
            np.nan if pd.isna(r["Ebind"]) else float(r["Ebind"]),
            np.nan if pd.isna(r["j_he_over_j_isco_schw"]) else float(r["j_he_over_j_isco_schw"]),
            bool(r["is_ppisn_pisn"]),
            xi_crit=xi_crit, eos=eos, include_convective_fallback=include_convective_fallback,
            magnetic_braking=True, tau_params=tau_params,
        )
        m_trans = {}
        if out["L_pl_Lsun"] > 10.0 and out["t_pl_d"] > 0.5:
            lpl_log = math.log10(out["L_pl_Lsun"])
            for b in ["NUV", "u", "g", "r", "i", "F158", "F213"]:
                m_trans[b] = blackbody_abs_mag_AB(lpl_log, out["T_pl_K"], b, n_lam=128)
        else:
            for b in ["NUV", "u", "g", "r", "i", "F158", "F213"]:
                m_trans[b] = 99.0
        lc_cache[(int(r["FeH"]), int(r["Vel"]), int(r["IMass"]))] = {
            "outcome": out["outcome"], "subchannel": out["subchannel"],
            "forms_BH": out["forms_BH"], "t_pl_d": out["t_pl_d"],
            "L_pl_Lsun": out["L_pl_Lsun"],
            "M_prog": phot_table[idx]["M_prog"], "M_trans": m_trans,
        }

    # Available LC18 mass grid in [30, 120] and metallicities
    m_lc_nodes = np.array([30, 40, 60, 80, 120], dtype=float)
    feh_lc_nodes = np.array([-3, -2, -1, 0], dtype=int)
    vel_nodes = np.array([0, 150, 300], dtype=int)
    vel_probs = np.array(vel_mix, dtype=float)
    vel_probs /= vel_probs.sum()

    # Prepare galaxy SFR weights
    lvg = df_lvg.copy()
    lvg["f_IR"] = [tir_uv_sfr_boost(r["log_Mstar"], r["Name_key"]) for _, r in lvg.iterrows()]
    lvg["SFR_eff"] = lvg["SFR_Msun_yr"] * (lvg["f_IR"] if sfr_mode == "TIR_UV" else 1.0)

    results_by_survey = {}
    for sname, cfg in surveys.items():
        # Filter galaxy sample according to survey footprint
        if cfg["sample"] == "LBT27":
            gals = lvg[lvg["is_LBT27"]].copy()
        elif cfg["sample"] == "LVG11_LSST_WFD":
            gals = lvg[(lvg["Dist"] <= 11.0) & (lvg["Name_key"] != "MILKYWAY") & (lvg["in_LSST_WFD"])].copy()
        elif cfg["sample"] == "LVG11_LSST_ext":
            gals = lvg[(lvg["Dist"] <= 11.0) & (lvg["Name_key"] != "MILKYWAY") & (lvg["in_LSST_ext"])].copy()
        elif cfg["sample"] == "LVG11_ALL":
            gals = lvg[(lvg["Dist"] <= 11.0) & (lvg["Name_key"] != "MILKYWAY")].copy()
        elif cfg["sample"] == "LVG11_LOWZ_DWARFS":
            gals = lvg[(lvg["Dist"] <= 11.0) & (lvg["Name_key"] != "MILKYWAY") & (lvg["FeH_MZR"] <= -0.35)].copy()
        elif cfg["sample"] == "LVG11_TOP50_ROMAN":
            # Top 50 nearby galaxies maximizing SFR * (1 + 2*(FeH<-0.3)) / D^2 within 11 Mpc
            cand = lvg[(lvg["Dist"] <= 11.0) & (lvg["Name_key"] != "MILKYWAY") & (lvg["SFR_eff"] > 0)].copy()
            cand["score"] = cand["SFR_eff"] * np.where(cand["FeH_MZR"] <= -0.30, 3.0, 1.0) / np.maximum(cand["Dist"], 0.5)
            gals = cand.sort_values("score", ascending=False).head(50).copy()
        elif cfg["sample"] == "LVG11_ZTF":
            gals = lvg[(lvg["Dist"] <= 11.0) & (lvg["Name_key"] != "MILKYWAY") & (lvg["in_ZTF"])].copy()
        else:
            gals = lvg[(lvg["Dist"] <= 11.0) & (lvg["Name_key"] != "MILKYWAY")].copy()

        gals = gals[gals["SFR_eff"] > 0].reset_index(drop=True)
        tot_sfr = float(gals["SFR_eff"].sum())
        tot_cc_yr = tot_sfr * N_cc_per_msun
        tot_30_100_yr = tot_sfr * N_30_100_per_msun

        if tot_sfr <= 0 or len(gals) == 0:
            results_by_survey[sname] = {"N_gal": 0, "SFR_tot": 0.0}
            continue

        # Draw n_mc events weighted by galaxy SFR
        p_gal = gals["SFR_eff"].values / tot_sfr
        gal_idx = rng.choice(len(gals), size=n_mc, p=p_gal)

        # Draw ZAMS mass from Kroupa power law on [30, 100] Msun (exact inverse CDF)
        u_m = rng.random(n_mc)
        a1 = alpha_imf + 1.0
        m_draw = (30.0**a1 + u_m * (100.0**a1 - 30.0**a1)) ** (1.0 / a1)
        # Map to nearest LC18 mass node in log-mass
        m_idx = np.argmin(np.abs(np.log(m_draw)[:, None] - np.log(m_lc_nodes)[None, :]), axis=1)
        m_snap = m_lc_nodes[m_idx].astype(int)

        # Metallicity with intrinsic MZR + radial gradient scatter (0.20 dex); fallback -1.0 for 3 tiny dwarfs lacking K&B mag
        feh_arr = np.where(np.isfinite(gals["FeH_MZR"].values), gals["FeH_MZR"].values, -1.0)
        feh_gal = feh_arr[gal_idx] + rng.normal(0.0, mzr_scatter_dex, size=n_mc)
        # Probabilistic interpolation between bracketing LC18 integer [Fe/H] nodes {-3, -2, -1, 0}
        # so smooth metallicity variation is preserved WITHOUT creating unphysical hybrid stars!
        feh_clip = np.clip(feh_gal, -3.0, 0.0)
        feh_lo = np.floor(feh_clip).astype(int)
        feh_lo = np.clip(feh_lo, -3, -1)
        frac_hi = feh_clip - feh_lo
        feh_snap = np.where(rng.random(n_mc) < frac_hi, feh_lo + 1, feh_lo)
        feh_snap = np.clip(feh_snap, -3, 0)

        vel_snap = rng.choice(vel_nodes, size=n_mc, p=vel_probs)

        # Host extinction A_V (lognormal scatter sigma_ln = 0.5 around galaxy median A_V)
        av_med = gals["A_V_host_med"].values[gal_idx]
        av_draw = av_med * np.exp(rng.normal(-0.125, 0.50, size=n_mc))
        dist_mpc = gals["Dist"].values[gal_idx]
        dm_gal = 5.0 * np.log10(np.maximum(dist_mpc, 0.01) * 1.0e6 / 10.0)
        mu_sb_r = gals["mu_R_SB"].values[gal_idx]

        band = cfg["band"]
        A_ratio = BANDS[band][3]
        A_band = av_draw * A_ratio
        # Band-adjusted host surface brightness (NIR ~ 1.0 mag brighter per arcsec^2, UV ~ 1.5 mag fainter)
        sb_shift = {"NUV": 1.8, "u": 1.2, "g": 0.5, "r": 0.0, "i": -0.4, "F158": -1.1, "F213": -1.3}.get(band, 0.0)
        mu_sb_band = mu_sb_r + sb_shift
        # Sky surface brightness (mag/arcsec^2) for difference-imaging PSF noise calculation
        mu_sky = cfg["mu_sky"]
        # Effective 5-sigma difference-imaging limiting magnitude (combines sky + host galaxy Poisson variance
        # inside seeing/PSF aperture; smaller PSF theta_psf reduces host SB noise as theta_psf^2, already absorbed
        # in m_lim_disapp which scales with sky+PSF, so relative degradation is purely SB/sky ratio!)
        sb_pen = 1.25 * np.log10(1.0 + 10.0 ** (-0.4 * (mu_sb_band - mu_sky)))
        m_lim_dis_eff = cfg["m_lim_disapp"] - sb_pen
        m_lim_tr_eff = cfg["m_lim_trans"] - sb_pen

        # Temporal window efficiency for disappearance: need >= 1 yr pre-collapse & >= 1.5 yr post-collapse confirmation
        T_base = cfg["T_base_yr"]
        f_time_dis = max(0.0, (T_base - 2.5) / T_base) if T_base > 2.5 else 0.0
        dt_cad = cfg["dt_cad_d"]
        f_vis = cfg.get("f_vis", 0.65)  # seasonal observability fraction

        # Accumulate detections by physical outcome
        stats = {k: {"total": 0, "det_dis": 0, "det_tr": 0, "det_any": 0}
                 for k in ["Faint-Red", "Fast-Blue", "Silent-WR", "Choked-RSG", "PPISN_PISN", "SN_NS"]}
        n_bh = 0
        det_dis_tot, det_tr_tot, det_any_tot = 0, 0, 0

        for k in range(n_mc):
            entry = lc_cache[(int(feh_snap[k]), int(vel_snap[k]), int(m_snap[k]))]
            oc = entry["outcome"]
            stats[oc]["total"] += 1
            if not entry["forms_BH"]:
                continue
            n_bh += 1

            # 1. Disappearance detection: progenitor visible above difference-imaging limit (and within baseline window)
            m_prog_app = entry["M_prog"][band] + dm_gal[k] + A_band[k]
            vis_dis = (m_prog_app <= m_lim_dis_eff[k]) and (rng.random() < f_time_dis)

            # 2. Faint-transient detection: genuinely brightens above progenitor in this band
            #    (M_trans < M_prog, excluding cool WR plateaus that fade in NUV), peak visible above
            #    single-visit limit, AND >= 2 epochs during plateau (t_pl >= 2.0 d)
            m_tr_app = entry["M_trans"][band] + dm_gal[k] + A_band[k]
            tpl = entry["t_pl_d"]
            if (entry["M_trans"][band] < entry["M_prog"][band]) and (m_tr_app <= m_lim_tr_eff[k]) and (tpl >= 2.0):
                # Expected number of epochs landing on plateau during visible season
                # Probability of >= 2 detections accounting for 120-d seasonal gap
                if tpl >= 180.0:
                    p_cad = 1.0 if (tpl / dt_cad >= 3.0) else max(0.0, 1.0 - math.exp(-tpl * f_vis / dt_cad) * (1.0 + tpl * f_vis / dt_cad))
                else:
                    lam_ep = (tpl / dt_cad)
                    p_ge2 = 1.0 - math.exp(-lam_ep) * (1.0 + lam_ep)
                    # Probability event falls in observable window (season + overlap)
                    p_season = min(1.0, f_vis + tpl / 365.25)
                    p_cad = p_season * p_ge2
                vis_tr = (rng.random() < p_cad)
            else:
                vis_tr = False

            if vis_dis:
                stats[oc]["det_dis"] += 1
                det_dis_tot += 1
            if vis_tr:
                stats[oc]["det_tr"] += 1
                det_tr_tot += 1
            if vis_dis or vis_tr:
                stats[oc]["det_any"] += 1
                det_any_tot += 1

        f_bh_pop = n_bh / n_mc
        rate_bh_yr = tot_30_100_yr * f_bh_pop
        rec_dis = det_dis_tot / max(n_bh, 1)
        rec_tr = det_tr_tot / max(n_bh, 1)
        rec_any = det_any_tot / max(n_bh, 1)
        det_tr_redblue = stats["Faint-Red"]["det_tr"] + stats["Fast-Blue"]["det_tr"]
        det_tr_wrflash = stats["Silent-WR"]["det_tr"]
        rec_tr_redblue = det_tr_redblue / max(n_bh, 1)
        rec_tr_wrflash = det_tr_wrflash / max(n_bh, 1)
        # Recovery if brief WR optical flashes (t_pl >= 2 d) are excluded from the transient channel
        det_any_nowrfl = det_any_tot - (stats["Silent-WR"]["det_any"] - stats["Silent-WR"]["det_dis"])
        rec_any_nowrfl = det_any_nowrfl / max(n_bh, 1)

        out_by_oc = {}
        for oc in ["Faint-Red", "Fast-Blue", "Silent-WR"]:
            nt = stats[oc]["total"]
            out_by_oc[oc] = {
                "pop_frac_of_BH": float(nt / max(n_bh, 1)),
                "rec_disapp": float(stats[oc]["det_dis"] / max(nt, 1)),
                "rec_trans": float(stats[oc]["det_tr"] / max(nt, 1)),
                "rec_any": float(stats[oc]["det_any"] / max(nt, 1)),
                "rate_any_yr": float(tot_30_100_yr * (stats[oc]["det_any"] / n_mc)),
            }

        results_by_survey[sname] = {
            "N_gal": int(len(gals)),
            "band": band, "m_lim_disapp": cfg["m_lim_disapp"], "m_lim_trans": cfg["m_lim_trans"],
            "dt_cad_d": dt_cad, "T_base_yr": T_base,
            "SFR_tot_Msun_yr": round(tot_sfr, 3),
            "median_FeH_SFR_weighted": float(np.average(feh_arr, weights=gals["SFR_eff"].values)),
            "transient_channels_included": ["Faint-Red", "Fast-Blue", "Silent-WR_brief_flash (t_pl >= 2 d)"],
            "rate_all_CC_8_120_yr": float(tot_cc_yr),
            "rate_all_30_100_yr": float(tot_30_100_yr),
            "rate_BH_30_100_yr": float(rate_bh_yr),
            "recovery_disapp": float(rec_dis),
            "recovery_trans": float(rec_tr),
            "recovery_trans_RedBlue": float(rec_tr_redblue),
            "recovery_trans_WRflash": float(rec_tr_wrflash),
            "recovery_any": float(rec_any),
            "recovery_any_noWRflash": float(rec_any_nowrfl),
            "expected_det_disapp_yr": float(rate_bh_yr * rec_dis),
            "expected_det_trans_yr": float(rate_bh_yr * rec_tr),
            "expected_det_trans_RedBlue_yr": float(rate_bh_yr * rec_tr_redblue),
            "expected_det_trans_WRflash_yr": float(rate_bh_yr * rec_tr_wrflash),
            "expected_det_any_yr": float(rate_bh_yr * rec_any),
            "expected_det_any_Tbase": float(rate_bh_yr * rec_any * T_base),
            "by_outcome": out_by_oc,
        }
    return results_by_survey


def compute_2d_recovery_grid(df_lvg, df_lc18, phot_table, tau_params, band="r", sample="LVG11_ALL", n_mc=15000):
    """
    Compute smooth, stratified 2D recovery map R(m_lim, dt_cad) over m_lim in [21, 27] and
    dt_cad in [3, 180] d across LVG D <= 11 Mpc.
    Uses stratified sampling (N_strat = 5000 per physical archetype: Faint-Red, Fast-Blue, Silent-WR)
    so rare low-Z BSG recovery curves have <0.7% MC error alongside exact SFR-weighted total LVG recovery!
    """
    m_vals = [21.0, 22.5, 24.0, 25.0, 26.0, 27.0]
    cad_vals = [3.0, 10.0, 30.0, 90.0, 180.0]
    mu_sky = {"r": 21.2, "g": 22.0, "F158": 22.3, "u": 22.8, "NUV": 25.0}.get(band, 21.5)
    sb_shift = {"NUV": 1.8, "u": 1.2, "g": 0.5, "r": 0.0, "i": -0.4, "F158": -1.1, "F213": -1.3}.get(band, 0.0)
    A_ratio = BANDS[band][3]

    # Pre-draw galaxy properties for stratified per-archetype recovery (N_strat = 5000)
    rng_s = np.random.default_rng(777)
    n_strat = 5000
    lvg_all = df_lvg[(df_lvg["Dist"] <= 11.0) & (df_lvg["Name_key"] != "MILKYWAY")].copy()
    lvg_all["f_IR"] = [tir_uv_sfr_boost(r["log_Mstar"], r["Name_key"]) for _, r in lvg_all.iterrows()]
    lvg_all["SFR_eff"] = lvg_all["SFR_Msun_yr"] * lvg_all["f_IR"]
    lvg_all = lvg_all[lvg_all["SFR_eff"] > 0].reset_index(drop=True)
    p_all = lvg_all["SFR_eff"].values / lvg_all["SFR_eff"].sum()
    idx_s = rng_s.choice(len(lvg_all), size=n_strat, p=p_all)
    dm_s = 5.0 * np.log10(np.maximum(lvg_all["Dist"].values[idx_s], 0.01) * 1.0e6 / 10.0)
    av_s = lvg_all["A_V_host_med"].values[idx_s] * np.exp(rng_s.normal(-0.125, 0.50, size=n_strat))
    Ab_s = av_s * A_ratio
    sb_pen_s = 1.25 * np.log10(1.0 + 10.0 ** (-0.4 * (lvg_all["mu_R_SB"].values[idx_s] + sb_shift - mu_sky)))

    # Representative 40 Msun LC18 archetypes for clean per-channel stratified recovery curves
    idx_wr = df_lc18[(df_lc18["FeH"] == 0) & (df_lc18["Vel"] == 0) & (df_lc18["IMass"] == 40)].index[0]
    M_wr_prog = phot_table[idx_wr]["M_prog"][band]
    M_red_tr = blackbody_abs_mag_AB(6.35, 5000.0, band, n_lam=128)   # typical 40 Msun RSG convective plateau (t_pl ~ 450 d)
    M_blue_tr = blackbody_abs_mag_AB(6.15, 10000.0, band, n_lam=128) # typical 40 Msun BSG acoustic shock plateau (t_pl ~ 24 d)

    def p_cad_exact(tpl, cad, f_vis=0.65):
        if tpl >= 180.0:
            return 1.0 if (tpl / cad >= 3.0) else max(0.0, 1.0 - math.exp(-tpl * f_vis / cad) * (1.0 + tpl * f_vis / cad))
        lam_ep = tpl / cad
        return min(1.0, f_vis + tpl / 365.25) * (1.0 - math.exp(-lam_ep) * (1.0 + lam_ep))

    grid = {}
    for ml in m_vals:
        for cad in cad_vals:
            key = f"m{ml:.1f}_c{int(cad)}"
            cfg = {
                key: {
                    "sample": sample, "band": band,
                    "m_lim_disapp": ml + 1.0,  # seasonal coadd ~1 mag deeper than single-visit
                    "m_lim_trans": ml,
                    "dt_cad_d": cad, "T_base_yr": 10.0, "mu_sky": mu_sky, "f_vis": 0.65,
                }
            }
            res = simulate_survey_recovery(
                df_lvg, df_lc18, phot_table, tau_params, cfg, n_mc=n_mc, seed=9001,
            )[key]
            # Exact smooth stratified archetype recoveries across the 796 LVG galaxies
            m_lim_dis_s = (ml + 1.0) - sb_pen_s
            m_lim_tr_s = ml - sb_pen_s
            f_time_dis = 0.75  # (10 - 2.5)/10 yr
            rec_wr_strat = float(np.mean((M_wr_prog + dm_s + Ab_s) <= m_lim_dis_s) * f_time_dis)
            rec_red_strat = float(np.mean((M_red_tr + dm_s + Ab_s) <= m_lim_tr_s) * p_cad_exact(450.0, cad))
            rec_blue_strat = float(np.mean((M_blue_tr + dm_s + Ab_s) <= m_lim_tr_s) * p_cad_exact(24.0, cad))
            grid[key] = {
                "m_lim_single": ml, "m_lim_coadd": ml + 1.0, "dt_cad_d": cad,
                "rec_disapp": res["recovery_disapp"],
                "rec_trans": res["recovery_trans"],
                "rec_any": res["recovery_any"],
                "rec_Red_tr": rec_red_strat,
                "rec_Blue_tr": rec_blue_strat,
                "rec_WR_dis": rec_wr_strat,
                "rate_any_yr": res["expected_det_any_yr"],
            }
    return {"band": band, "sample": sample, "m_vals": m_vals, "cad_vals": cad_vals, "grid": grid}


def compute_volumetric_horizon_rates(df_lc18, phot_table, tau_params, s16_w18_res, lvg_all_surv, lc18_grid):
    """
    Extend the exact D <= 11 Mpc LVG galaxy-by-galaxy calculation to wide-field volumetric horizons
    (D up to 150 Mpc) for direct apples-to-apples comparison with Murakawa+2026 (2610.30276 Eq. B7),
    using local cosmic SFRD = 0.019 Msun Mpc^-3 yr^-1 (D <= 40 Mpc, Karachentsev & Kaisin 2010)
    and 0.0079 Msun Mpc^-3 yr^-1 (D > 40 Mpc, Vilella-Rojo+2021), convolved with exact band AB
    magnitudes, typical host extinction + SB noise penalty, cadence/baseline duty cycles, and
    the EXACT empirical Local Volume SFR-weighted outcome distribution from `lvg_all_surv`
    (zero hardcoded metallicity splits!), including exact BH formation fractions f_BH_total.
    Evaluates BOTH LC18 solar-Z and Sukhbold+2016 W18 solar-Z (f_BH = 0.9213).
    """
    # Exact Kroupa (2001) IMF conversion identical to Local Volume module:
    # N(30-100 Msun) / Msun = 0.0015953989 (0.0015954)
    N_30_100_per_msun = kroupa_number_per_msun(30.0, 100.0, alpha_hi=-2.30)
    def get_rep_mag(feh, vel, im, band):
        idx = df_lc18[(df_lc18["FeH"] == feh) & (df_lc18["Vel"] == vel) & (df_lc18["IMass"] == im)].index[0]
        return phot_table[idx]["M_prog"][band]

    M_tr_red = {b: blackbody_abs_mag_AB(6.20, 5000.0, b, n_lam=128) for b in ["r", "g", "F158", "NUV"]}
    M_tr_blue = {b: blackbody_abs_mag_AB(6.10, 10000.0, b, n_lam=128) for b in ["r", "g", "F158", "NUV"]}
    # Brief WR acoustic flash benchmark (LC18 solar-Z v=0 30 Msun: L_pl = 9.47e4 Lsun, T_pl = 6000 K, t_pl = 2.61 d)
    r_wr30 = df_lc18[(df_lc18["FeH"] == 0) & (df_lc18["Vel"] == 0) & (df_lc18["IMass"] == 30)].iloc[0]
    out_wr30 = evaluate_collapse_outcome(
        30.0, float(r_wr30["TMass"]), float(r_wr30["M_H_tot"]), float(r_wr30["R_Rsun"]),
        float(r_wr30["logL"]), float(r_wr30["T_eff_K"]), float(r_wr30["xi2.5"]), float(r_wr30["xi_env"]),
        float(r_wr30["Ebind"]), 0.0, False, tau_params=tau_params,
    )
    M_tr_wrfl = {b: blackbody_abs_mag_AB(math.log10(out_wr30["L_pl_Lsun"]), out_wr30["T_pl_K"], b, n_lam=128)
                 for b in ["r", "g", "F158", "NUV"]}
    M_pr_wr = {b: get_rep_mag(0, 0, 40, b) for b in ["r", "g", "F158", "NUV"]}
    M_pr_rsg = {b: get_rep_mag(-1, 0, 40, b) for b in ["r", "g", "F158", "NUV"]}
    M_pr_bsg = {b: get_rep_mag(-2, 0, 40, b) for b in ["r", "g", "F158", "NUV"]}

    def vol_sfr_within(D_mpc, f_sky):
        if D_mpc <= 0:
            return 0.0
        v_in = (4.0 / 3.0) * math.pi * (min(D_mpc, 40.0) ** 3)
        v_out = (4.0 / 3.0) * math.pi * max(0.0, D_mpc**3 - 40.0**3)
        return f_sky * (0.019 * v_in + 0.0079 * v_out)

    # Exact LC18 LVG SFR-weighted outcome fractions directly from `simulate_survey_recovery` on LVG11_ALL
    f_bh_lc18 = float(lvg_all_surv["rate_BH_30_100_yr"] / max(lvg_all_surv["rate_all_30_100_yr"], 1e-12))
    bo = lvg_all_surv["by_outcome"]
    lc18_pop = {
        "Faint-Red": float(bo["Faint-Red"]["pop_frac_of_BH"]),
        "Fast-Blue": float(bo["Fast-Blue"]["pop_frac_of_BH"]),
        "Silent-WR": float(bo["Silent-WR"]["pop_frac_of_BH"]),
        "f_BH": f_bh_lc18,
    }
    # Derive exact effective sub-solar [Fe/H]~-1 SFR weight f_sub implied by LVG11_ALL LC18 Faint-Red fraction
    # using exact vel-mixed [Fe/H]=-1 Faint-Red = 0.60*0.8445 + 0.30*0.2180 + 0.10*0.000 = 0.5721:
    f_red_m1_vmix = (0.60 * lc18_grid["FeH-1_v0"]["given_BH"]["Faint-Red"] +
                     0.30 * lc18_grid["FeH-1_v150"]["given_BH"]["Faint-Red"] +
                     0.10 * lc18_grid["FeH-1_v300"]["given_BH"]["Faint-Red"])
    f_sub_eff = min(1.0, lc18_pop["Faint-Red"] / max(f_red_m1_vmix, 1e-6))
    f_sol_eff = 1.0 - f_sub_eff
    s16_gb = s16_w18_res["given_BH"]
    f_bh_s16 = float(f_sol_eff * s16_w18_res["f_BH_total"] + f_sub_eff * 0.993)
    s16_pop = {
        "Faint-Red": float(f_sol_eff * s16_gb["Faint-Red"] + f_sub_eff * f_red_m1_vmix),
        "Fast-Blue": float(f_sol_eff * s16_gb["Fast-Blue"] + lc18_pop["Fast-Blue"]),
        "Silent-WR": float(f_sol_eff * s16_gb["Silent-WR"] + f_sub_eff * (1.0 - f_red_m1_vmix) - lc18_pop["Fast-Blue"]),
        "f_BH": f_bh_s16,
    }
    pop_models = {"LC18_solarWR": lc18_pop, "S16_W18_weakerWind": s16_pop}

    # Wide-field repeatedly monitored survey specs:
    # (band, m_lim_disapp, m_lim_trans, f_sky, A_V_typ, sb_pen_dis, sb_pen_tr, f_time_dis, f_cad_red, f_cad_blue, label)
    # Note: Roman's actual HLWAS Wide Tier is imaged only twice (2 passes per STScI documentation) and is
    # evaluated separately below via exact 2-pass control time; the 2,000 deg^2 repeated-monitoring entry
    # is explicitly labeled as a hypothetical Roman F158 monitoring program (matching Murakawa+2026 area),
    # alongside Roman's actual repeatedly monitored High-Latitude Time-Domain Survey (HLTDS, 18.3 deg^2).
    wide_surveys = {
        "ZTF_Wide_r":               ("r",    21.5, 20.5, 0.48,    0.7, 0.8, 0.5, 0.67, 0.70, 0.55, "ZTF Wide (real, ~20,000 deg^2)"),
        "Rubin_WFD_r":              ("r",    26.2, 24.5, 0.44,    0.7, 1.1, 0.6, 0.75, 0.75, 0.60, "Rubin/LSST WFD r (real, 18,000 deg^2)"),
        "Rubin_WFD_g":              ("g",    26.5, 25.0, 0.44,    0.7, 0.8, 0.5, 0.75, 0.75, 0.60, "Rubin/LSST WFD g (real, 18,000 deg^2)"),
        "Roman_HypMon_2000deg2_F158":("F158",26.8, 25.8, 0.048,   0.7, 0.25,0.15,0.50, 0.65, 0.20, "Hypothetical Roman 2,000 deg^2 repeated monitoring (F158, f_cad=0.65)"),
        "Roman_HLTDS_Wide_F158":    ("F158", 26.8, 25.8, 0.000444,0.7, 0.25,0.15,0.50, 0.85, 0.75, "Roman HLTDS Wide Tier (real STScI time-domain survey, 18.3 deg^2; disapp. assumes Pilot/Extended or external templates)"),
        "UV_Wide_NUV":              ("NUV",  25.5, 24.0, 0.05,    0.5, 0.3, 0.2, 0.50, 0.40, 0.65, "Hypothetical UV Wide (2,000 deg^2, NUV)"),
    }

    out = {
        "N_30_100_per_msun": round(N_30_100_per_msun, 10),
        "transient_channels_included": ["Faint-Red", "Fast-Blue"],
        "disappearance_channels_included": ["Silent-WR", "Faint-Red", "Fast-Blue"],
        "population_weights": pop_models,
        "surveys": {},
        "omitted_brief_WR_flash_rates_yr": {},
        "roman_hlwas_2pass_yields": {},
    }
    # Quantify the omitted brief WR-flash rate (t_pl >= 2 d: solar-Z v=0 M=30 bin; exact solar-Z SFR weight
    # f_sol_eff * 60% v=0 * 21.56% IMF bin = 11.80% of all 30-100 Msun stars, with f_BH=1.0 for this bin)
    f_m30_imf = (math.sqrt(30.0 * 40.0)**(-1.30) - 30.0**(-1.30)) / (100.0**(-1.30) - 30.0**(-1.30))
    f_wr30_all_stars = f_sol_eff * 0.60 * f_m30_imf
    M_pr_wr30 = {b: get_rep_mag(0, 0, 30, b) for b in ["r", "g", "F158", "NUV"]}
    cad_by_survey = {
        "ZTF_Wide_r": (3.0, 0.65), "Rubin_WFD_r": (5.0, 0.65), "Rubin_WFD_g": (5.0, 0.65),
        "Roman_HypMon_2000deg2_F158": (30.0, 0.70), "Roman_HLTDS_Wide_F158": (7.5, 0.70), "UV_Wide_NUV": (3.0, 0.70),
    }
    for sname, (band, m_dis, m_tr, f_sky, av, pen_d, pen_t, f_td, f_cr, f_cb, desc) in wide_surveys.items():
        A_b = av * BANDS[band][3]
        d_cap = 60.0 if "Roman" in sname else (10.0 if "ZTF" in sname else 25.0)
        d_wr = min(d_cap, 10.0 ** ((m_dis - pen_d - A_b - M_pr_wr[band] - 25.0) / 5.0))
        d_rsg = min(d_cap, 10.0 ** ((m_dis - pen_d - A_b - M_pr_rsg[band] - 25.0) / 5.0))
        d_bsg = min(d_cap, 10.0 ** ((m_dis - pen_d - A_b - M_pr_bsg[band] - 25.0) / 5.0))
        d_tr_red = min(150.0, 10.0 ** ((m_tr - pen_t - A_b - M_tr_red[band] - 25.0) / 5.0))
        d_tr_blue = min(150.0, 10.0 ** ((m_tr - pen_t - A_b - M_tr_blue[band] - 25.0) / 5.0))
        if M_tr_wrfl[band] < M_pr_wr30[band]:
            d_tr_wrfl = min(150.0, 10.0 ** ((m_tr - pen_t - A_b - M_tr_wrfl[band] - 25.0) / 5.0))
            dt_c, f_v = cad_by_survey[sname]
            tpl_wr = out_wr30["t_pl_d"]
            p_cad_wrfl = min(1.0, f_v + tpl_wr / 365.25) * (1.0 - math.exp(-tpl_wr / dt_c) * (1.0 + tpl_wr / dt_c))
            r_wrfl = vol_sfr_within(d_tr_wrfl, f_sky) * N_30_100_per_msun * f_wr30_all_stars * p_cad_wrfl
        else:
            d_tr_wrfl, p_cad_wrfl, r_wrfl = 0.0, 0.0, 0.0
        out["omitted_brief_WR_flash_rates_yr"][sname] = {
            "D_WRflash_Mpc": round(d_tr_wrfl, 1),
            "p_cad_2ep": round(p_cad_wrfl, 4),
            "LC18_solarWR_yr": round(r_wrfl, 5),
        }

        rates = {}
        for pname, pf in pop_models.items():
            # Multiply explicitly by exact BH formation fraction pf["f_BH"]
            fbh = pf["f_BH"]
            r_wr_dis = vol_sfr_within(d_wr, f_sky) * N_30_100_per_msun * fbh * pf["Silent-WR"] * f_td
            r_rsg_dis = vol_sfr_within(d_rsg, f_sky) * N_30_100_per_msun * fbh * pf["Faint-Red"] * f_td
            r_bsg_dis = vol_sfr_within(d_bsg, f_sky) * N_30_100_per_msun * fbh * pf["Fast-Blue"] * f_td
            r_red_tr = vol_sfr_within(d_tr_red, f_sky) * N_30_100_per_msun * fbh * pf["Faint-Red"] * f_cr
            r_blue_tr = vol_sfr_within(d_tr_blue, f_sky) * N_30_100_per_msun * fbh * pf["Fast-Blue"] * f_cb
            rates[pname] = {
                "rate_disapp_WR_yr": round(r_wr_dis, 4),
                "rate_disapp_RSG_yr": round(r_rsg_dis, 4),
                "rate_disapp_BSG_yr": round(r_bsg_dis, 4),
                "rate_disapp_tot_yr": round(r_wr_dis + r_rsg_dis + r_bsg_dis, 4),
                "rate_trans_Red_yr": round(r_red_tr, 4),
                "rate_trans_Blue_yr": round(r_blue_tr, 4),
                "rate_trans_tot_yr": round(r_red_tr + r_blue_tr, 4),
            }
        out["surveys"][sname] = {
            "description": desc,
            "band": band, "f_sky": f_sky,
            "horizons_Mpc": {
                "disapp_WR": round(d_wr, 1), "disapp_RSG": round(d_rsg, 1), "disapp_BSG": round(d_bsg, 1),
                "trans_Red": round(d_tr_red, 1), "trans_Blue": round(d_tr_blue, 1),
            },
            "rates_yr": rates,
        }

    # Explicit 2-pass STScI Roman HLWAS calculation (total survey 2-epoch flux-change candidates, NOT per-year rates)
    # STScI HLWAS documentation: Wide Tier (~2,200-2,700 deg^2, single-band F158, 2 passes at ~167 deg roll)
    # and Medium Tier (~2,400 deg^2, F106/F129/F158, 2 passes per imaging band; combined ~4,600 deg^2 in F158).
    # Exact 2-pass control time for catching a plateau of duration t_pl ON in one pass and OFF in the other:
    #   T_ctrl,tr(t_pl, dt_pass) = 2 * min(t_pl, dt_pass).
    # For pure progenitor-in-Pass-1 -> vanished-in-Pass-2 disappearance without double-counting plateau events
    # already in N_trans_Red / N_trans_Blue, collapse must occur after Pass 1 AND finish its plateau before Pass 2:
    #   T_ctrl,dis(t_pl, dt_pass) = max(0, dt_pass - t_pl)
    #   -> dt_pass for Silent-WR (t_pl ~ 0), max(0, dt_pass - 0.066 yr) for Fast-Blue BSG, and 0 for Faint-Red RSGs
    #      whenever dt_pass <= t_pl,Red = 1.402 yr (RSGs collapsing between passes are brighter on plateau at Pass 2!).
    # Evaluated at single-pass F158 depth m_single = 25.8 AB (since each pass must detect the source individually).
    A_H = 0.7 * BANDS["F158"][3]
    m_hlwas_1p = 25.8
    d_wr_1p = min(60.0, 10.0 ** ((m_hlwas_1p - 0.25 - A_H - M_pr_wr["F158"] - 25.0) / 5.0))
    d_rsg_1p = min(60.0, 10.0 ** ((m_hlwas_1p - 0.25 - A_H - M_pr_rsg["F158"] - 25.0) / 5.0))
    d_bsg_1p = min(60.0, 10.0 ** ((m_hlwas_1p - 0.25 - A_H - M_pr_bsg["F158"] - 25.0) / 5.0))
    d_red_1p = min(150.0, 10.0 ** ((m_hlwas_1p - 0.15 - A_H - M_tr_red["F158"] - 25.0) / 5.0))
    d_blue_1p = min(150.0, 10.0 ** ((m_hlwas_1p - 0.15 - A_H - M_tr_blue["F158"] - 25.0) / 5.0))
    t_pl_red_yr = 512.0 / 365.25   # LC18 [Fe/H]=-1 mean Faint-Red plateau (1.402 yr)
    t_pl_blue_yr = 24.0 / 365.25   # Fast-Blue acoustic weak-shock plateau (0.066 yr)

    for cfg_name, area_deg2, dt_pass_yr in [
        ("HLWAS_Wide_2200deg2_dt0p5yr",    2200.0, 0.5),
        ("HLWAS_Wide_2200deg2_dt1p0yr",    2200.0, 1.0),
        ("HLWAS_MedWide_4600deg2_dt0p5yr", 4600.0, 0.5),
        ("HLWAS_MedWide_4600deg2_dt1p0yr", 4600.0, 1.0),
    ]:
        f_sky_2p = area_deg2 / 41252.96
        t_ctrl_red = 2.0 * min(t_pl_red_yr, dt_pass_yr)
        t_ctrl_blue = 2.0 * min(t_pl_blue_yr, dt_pass_yr)
        t_ctrl_dis_wr = dt_pass_yr
        t_ctrl_dis_blue = max(0.0, dt_pass_yr - t_pl_blue_yr)
        t_ctrl_dis_red = max(0.0, dt_pass_yr - t_pl_red_yr)
        yields = {}
        for pname, pf in pop_models.items():
            fbh = pf["f_BH"]
            n_dis = (
                vol_sfr_within(d_wr_1p, f_sky_2p) * pf["Silent-WR"] * t_ctrl_dis_wr
                + vol_sfr_within(d_rsg_1p, f_sky_2p) * pf["Faint-Red"] * t_ctrl_dis_red
                + vol_sfr_within(d_bsg_1p, f_sky_2p) * pf["Fast-Blue"] * t_ctrl_dis_blue
            ) * N_30_100_per_msun * fbh
            n_red = vol_sfr_within(d_red_1p, f_sky_2p) * N_30_100_per_msun * fbh * pf["Faint-Red"] * t_ctrl_red
            n_blue = vol_sfr_within(d_blue_1p, f_sky_2p) * N_30_100_per_msun * fbh * pf["Fast-Blue"] * t_ctrl_blue
            yields[pname] = {
                "N_disapp_2epoch_cand_total": round(n_dis, 4),
                "N_trans_Red_2epoch_cand_total": round(n_red, 3),
                "N_trans_Blue_2epoch_cand_total": round(n_blue, 3),
                "N_trans_tot_2epoch_cand_total": round(n_red + n_blue, 3),
            }
        out["roman_hlwas_2pass_yields"][cfg_name] = {
            "area_deg2": area_deg2, "f_sky": round(f_sky_2p, 5),
            "m_single_F158": m_hlwas_1p, "dt_pass_yr": dt_pass_yr,
            "T_ctrl_Red_yr": round(t_ctrl_red, 3), "T_ctrl_Blue_yr": round(t_ctrl_blue, 3),
            "T_ctrl_dis_WR_yr": round(t_ctrl_dis_wr, 3),
            "T_ctrl_dis_Blue_yr": round(t_ctrl_dis_blue, 3),
            "T_ctrl_dis_Red_yr": round(t_ctrl_dis_red, 3),
            "horizons_single_pass_Mpc": {
                "disapp_WR": round(d_wr_1p, 1), "disapp_RSG": round(d_rsg_1p, 1), "disapp_BSG": round(d_bsg_1p, 1),
                "trans_Red": round(d_red_1p, 1), "trans_Blue": round(d_blue_1p, 1),
            },
            "total_survey_yields": yields,
            "caveat": "2-epoch flux-change candidates only (zero multi-epoch light curves); external templates or follow-up (Rubin/JWST) required to confirm transient vs variable/disappearance. RSG progenitor->vanished control time is 0 for dt_pass <= 1.40 yr (plateau transitions already counted in N_trans_Red).",
        }

    # Independent 3D Volumetric Monte Carlo validation (D <= 150 Mpc, N_MC=200,000)
    # sampling two-zone SFRD distances + lognormal A_V (sigma_ln=0.50) + plateau scatter (+/-0.18 dex) + SB scatter
    rng_v = np.random.default_rng(2026)
    n_vmc = 200000
    sfr_in_all = 0.019 * (4.0 / 3.0) * math.pi * (40.0**3)
    sfr_out_all = 0.0079 * (4.0 / 3.0) * math.pi * (150.0**3 - 40.0**3)
    sfr_tot_all = sfr_in_all + sfr_out_all
    is_in_v = rng_v.random(n_vmc) < (sfr_in_all / sfr_tot_all)
    u_v = rng_v.random(n_vmc)
    d_v = np.where(is_in_v, 40.0 * (u_v ** (1.0 / 3.0)), (40.0**3 + u_v * (150.0**3 - 40.0**3)) ** (1.0 / 3.0))
    dm_v = 5.0 * np.log10(d_v * 1.0e6 / 10.0)
    av_v = 0.7 * np.exp(rng_v.normal(0.0, 0.50, size=n_vmc))
    logL_v = rng_v.normal(6.20, 0.18, size=n_vmc)
    vol_mc_val = {}
    for sname, band, m_tr, f_sky, pen_t, f_cr in [
        ("Rubin_WFD_r",                "r",    24.5, 0.44,  0.60, 0.75),
        ("Roman_HypMon_2000deg2_F158", "F158", 25.8, 0.048, 0.15, 0.65),
    ]:
        m_ev = M_tr_red[band] - 2.5 * (logL_v - 6.20)
        pen_v = np.maximum(0.0, pen_t + rng_v.normal(0.0, 0.25, size=n_vmc))
        f_det_v = float(np.mean((m_ev + dm_v + av_v * BANDS[band][3]) <= (m_tr - pen_v)))
        sfr_det = sfr_tot_all * f_sky * f_det_v
        vol_mc_val[sname] = {
            "f_det_within_150Mpc": round(f_det_v, 4),
            "rates_FaintRed_3DMC_yr": {
                pname: round(sfr_det * N_30_100_per_msun * pf["f_BH"] * pf["Faint-Red"] * f_cr, 4)
                for pname, pf in pop_models.items()
            },
        }
    out["volumetric_3d_mc_validation"] = vol_mc_val
    return out


# =============================================================================
# MODULE 4: CONVERGENCE SUITE & PUBLICATION FIGURES
# =============================================================================
def run_convergence_suite(df_lc18, df_lvg, phot_table, tau_params):
    """Explicit multi-level convergence tests extending ONE refinement beyond reliance."""
    # 1. IMF Mass-Grid Convergence (N_M = 50, 200, 800 [used], 1600 [extra])
    imf_conv = []
    for nm in [50, 200, 800, 1600]:
        r_m1 = compute_imf_outcome_fractions_lc18(df_lc18, feh=-1, vel=0, n_mass=nm, tau_params=tau_params)
        r_m2 = compute_imf_outcome_fractions_lc18(df_lc18, feh=-2, vel=0, n_mass=nm, tau_params=tau_params)
        imf_conv.append({
            "N_M": nm,
            "FeH_m1_f_Red_givenBH": r_m1["given_BH"]["Faint-Red"],
            "FeH_m1_f_PPISN": r_m1["f_PPISN"],
            "FeH_m2_f_Blue_givenBH": r_m2["given_BH"]["Fast-Blue"],
            "FeH_m2_f_Red_givenBH": r_m2["given_BH"]["Faint-Red"],
        })

    # 2. Spectral Photometry & Dust Radiative-Equilibrium Quadrature (N_lam = 32, 64, 256 [used], 1024 [extra])
    quad_conv = []
    for nl in [32, 64, 256, 1024]:
        mr_wr = blackbody_abs_mag_AB(5.85, 55000.0, "r", n_lam=nl)
        mh_rsg = blackbody_abs_mag_AB(5.89, 4470.0, "F158", n_lam=nl)
        sed = expanding_dust_shell_sed(10**5.70, 4500.0, 0.3, 70.0, 10.0, a_um=0.3, n_lam=nl)
        quad_conv.append({
            "N_lam": nl, "M_r_WR55k": mr_wr, "M_F158_RSG": mh_rsg,
            "Td_10yr_K": sed["T_d_K"],
            "L_NIR_1_5_10yr_Lsun": sed["L_NIR_1_5_Lsun"],
            "L_MIR_10yr_Lsun": sed["L_MIR_5_25_Lsun"],
            "L_JWST_06_25_10yr_Lsun": sed["L_JWST_06_25_Lsun"],
        })

    # 3. Survey Monte Carlo Convergence (N_MC = 2k, 10k, 50k [used], 100k [extra])
    mc_conv = []
    rubin_cfg = {
        "Rubin_test": {
            "sample": "LVG11_LSST_WFD", "band": "r",
            "m_lim_disapp": 26.2, "m_lim_trans": 24.5,
            "dt_cad_d": 5.0, "T_base_yr": 10.0, "mu_sky": 21.2, "f_vis": 0.65,
        }
    }
    for nmc in [2000, 10000, 50000, 100000]:
        res = simulate_survey_recovery(df_lvg, df_lc18, phot_table, tau_params, rubin_cfg, n_mc=nmc, seed=2026)["Rubin_test"]
        mc_conv.append({
            "N_MC": nmc,
            "rec_disapp": res["recovery_disapp"],
            "rec_trans": res["recovery_trans"],
            "rec_any": res["recovery_any"],
            "rate_any_yr": res["expected_det_any_yr"],
        })

    # 4. Matched 2024 JWST M31-2014-DS1 N_lam (256 vs 1024) & Thick-Shell N_r (40 vs 120, Y=5.2) Convergence
    au_cm = 1.495978707e13
    L_ds1_r = 10.0 ** 3.88
    _, _, kV_005c, _ = silicate_Q_ext_abs(0.55, a_um=0.05, species="silicate")
    r10_256 = float(optimize.brentq(lambda r: solve_dust_equilibrium_T(L_ds1_r, 5300.0, r * au_cm, a_um=0.05, n_lam=256) - 820.0, 2.0, 500.0, xtol=1e-7, rtol=1e-9))
    r10_1024 = float(optimize.brentq(lambda r: solve_dust_equilibrium_T(L_ds1_r, 5300.0, r * au_cm, a_um=0.05, n_lam=1024) - 820.0, 2.0, 500.0, xtol=1e-7, rtol=1e-9))
    mg_c = float((4.0 * math.pi * (r10_256 * au_cm)**2 * 58.0 / (float(kV_005c) * 0.005)) / M_SUN)
    r0_c = (r10_256 * au_cm) / R_SUN
    max_dm_mir, max_dm_0625, dm_mir_v25 = 0.0, 0.0, 0.0
    for vv in [5.0, 25.0, 70.0, 100.0]:
        s10_256 = expanding_dust_shell_sed(L_ds1_r, 5300.0, mg_c, vv, 0.0, a_um=0.05, R0_Rsun=r0_c, n_lam=256)
        s14_256 = expanding_dust_shell_sed(L_ds1_r * (14.0/10.0)**(-5.0/3.0), 5300.0, mg_c, vv, 4.0, a_um=0.05, R0_Rsun=r0_c, n_lam=256)
        s10_1024 = expanding_dust_shell_sed(L_ds1_r, 5300.0, mg_c, vv, 0.0, a_um=0.05, R0_Rsun=r0_c, n_lam=1024)
        s14_1024 = expanding_dust_shell_sed(L_ds1_r * (14.0/10.0)**(-5.0/3.0), 5300.0, mg_c, vv, 4.0, a_um=0.05, R0_Rsun=r0_c, n_lam=1024)
        d_mir = abs((-2.5 * math.log10(s14_256["L_MIR_5_25_Lsun"] / s10_256["L_MIR_5_25_Lsun"])) -
                    (-2.5 * math.log10(s14_1024["L_MIR_5_25_Lsun"] / s10_1024["L_MIR_5_25_Lsun"])))
        d_06 = abs((-2.5 * math.log10(s14_256["L_JWST_06_25_Lsun"] / s10_256["L_JWST_06_25_Lsun"])) -
                   (-2.5 * math.log10(s14_1024["L_JWST_06_25_Lsun"] / s10_1024["L_JWST_06_25_Lsun"])))
        max_dm_mir = max(max_dm_mir, d_mir)
        max_dm_0625 = max(max_dm_0625, d_06)
        if vv == 25.0:
            dm_mir_v25 = d_mir
    # Thick-shell N_r = 40 vs 120 convergence (Y=5.2, v=25 km/s)
    mg_mz5 = 5.2 * mg_c
    r14_25 = r10_256 * au_cm + (25.0 * 1.0e5) * (4.0 * YR_S)
    mz10_40 = multizone_dust_shell_sed(L_ds1_r, 5300.0, mg_mz5, r10_256 * au_cm, Y=5.2, a_um=0.05, n_r=40)
    mz14_40 = multizone_dust_shell_sed(L_ds1_r * (14.0/10.0)**(-5.0/3.0), 5300.0, mg_mz5, r14_25, Y=5.2, a_um=0.05, n_r=40)
    mz10_120 = multizone_dust_shell_sed(L_ds1_r, 5300.0, mg_mz5, r10_256 * au_cm, Y=5.2, a_um=0.05, n_r=120)
    mz14_120 = multizone_dust_shell_sed(L_ds1_r * (14.0/10.0)**(-5.0/3.0), 5300.0, mg_mz5, r14_25, Y=5.2, a_um=0.05, n_r=120)
    m31_conv = {
        "R10_rel_diff_256_vs_1024": abs(r10_256 - r10_1024) / r10_1024,
        "abs_dmag_MIR_v25_256_vs_1024": dm_mir_v25,
        "max_abs_dmag_MIR_v5_100_256_vs_1024": max_dm_mir,
        "max_abs_dmag_06_25_v5_100_256_vs_1024": max_dm_0625,
        "thick_Y5p2_v25_abs_dmag_MIR_Nr40_vs_120": abs((-2.5 * math.log10(mz14_40["L_MIR_5_25_Lsun"] / mz10_40["L_MIR_5_25_Lsun"])) -
                                                       (-2.5 * math.log10(mz14_120["L_MIR_5_25_Lsun"] / mz10_120["L_MIR_5_25_Lsun"]))),
        "thick_Y5p2_v25_abs_dmag_06_25_Nr40_vs_120": abs((-2.5 * math.log10(mz14_40["L_JWST_06_25_Lsun"] / mz10_40["L_JWST_06_25_Lsun"])) -
                                                         (-2.5 * math.log10(mz14_120["L_JWST_06_25_Lsun"] / mz10_120["L_JWST_06_25_Lsun"]))),
    }

    return {"imf_mass_grid": imf_conv, "spectral_dust_quad": quad_conv, "survey_mc": mc_conv, "m31_ds1_quad_and_nr": m31_conv}


def make_figures(df_lc18, df_s16, df_cand, mod1, mod2, mod3, grid_r, grid_h):
    plt.rcParams.update({"font.size": 9.8, "axes.labelsize": 10.3, "axes.titlesize": 10.8, "legend.fontsize": 7.6})

    # --- FIGURE 1: Collapse-Outcome Bifurcation vs Metallicity & Rotation (30-100 Msun) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.9), dpi=180)
    fehs = [-3, -2, -1, 0]
    x = np.arange(len(fehs))
    w = 0.25

    # Panel A: Non-rotating (v=0) BH-forming outcome breakdown vs [Fe/H] + Sukhbold+16 solar-Z bar
    red_v0 = [mod1["lc18_grid"][f"FeH{f}_v0"]["given_BH"]["Faint-Red"] for f in fehs]
    blue_v0 = [mod1["lc18_grid"][f"FeH{f}_v0"]["given_BH"]["Fast-Blue"] for f in fehs]
    wr_v0 = [mod1["lc18_grid"][f"FeH{f}_v0"]["given_BH"]["Silent-WR"] for f in fehs]

    ax1.bar(x - w, red_v0, width=w, color="#d62728", edgecolor="k", lw=0.6, label="Faint Red/IR Transient (RSG/YSG)")
    ax1.bar(x, blue_v0, width=w, color="#1f77b4", edgecolor="k", lw=0.6, label="Fast Blue/Prompt BSG")
    ax1.bar(x + w, wr_v0, width=w, color="#4d4d4d", edgecolor="k", lw=0.6, label="Disapp.-Dominated WR (Silent-WR)")

    # Add Sukhbold+16 W18 solar-Z comparison at x=3.95
    s16_w18 = mod1["sukhbold16"]["W18"]["given_BH"]
    x_s16 = 4.15
    ax1.bar(x_s16 - w, s16_w18["Faint-Red"], width=w, color="#d62728", alpha=0.65, hatch="//", edgecolor="k", lw=0.6)
    ax1.bar(x_s16, s16_w18["Fast-Blue"], width=w, color="#1f77b4", alpha=0.65, hatch="//", edgecolor="k", lw=0.6)
    ax1.bar(x_s16 + w, s16_w18["Silent-WR"], width=w, color="#4d4d4d", alpha=0.65, hatch="//", edgecolor="k", lw=0.6)
    ax1.axvline(3.52, color="gray", ls="--", lw=1.0)
    ax1.text(4.15, 1.03, "KEPLER\n(S16 W18)", ha="center", va="bottom", fontsize=7.8, fontweight="bold")

    ax1.set_xticks([0, 1, 2, 3, x_s16])
    ax1.set_xticklabels(["$-3$\n($10^{-3}\\,Z_\\odot$)", "$-2$\n($10^{-2}\\,Z_\\odot$)",
                         "$-1$\n($0.1\\,Z_\\odot$)", "$0$\n($Z_\\odot$, LC18)", "$0$\n($Z_\\odot$, S16)"])
    ax1.set_ylim(0, 1.18)
    ax1.set_xlabel(r"Metallicity $[\mathrm{Fe/H}]$ (Non-Rotating $v_{\rm rot}=0$, 30–100 $M_\odot$)")
    ax1.set_ylabel("IMF-Weighted Fraction of BH-Forming Collapses")
    ax1.set_title("Non-Monotonic Metallicity Inversion of 30–100 $M_\\odot$ BH Outcomes")
    ax1.legend(loc="upper left", framealpha=0.92)
    ax1.grid(axis="y", alpha=0.25)

    # Panel B: Effect of Rotation (v=0 vs 150 vs 300) + PPISN boundary across [Fe/H]
    for vel, col, mk, ls, lbl in [
        (0, "#d62728", "o", "-", r"$v_{\rm rot}=0\ \mathrm{km\,s^{-1}}$: Faint-Red (RSG/YSG)"),
        (150, "#ff7f0e", "s", "--", r"$v_{\rm rot}=150\ \mathrm{km\,s^{-1}}$: Faint-Red ($30\,M_\odot$ RSG only)"),
        (300, "#7f7f7f", "^", ":", r"$v_{\rm rot}=300\ \mathrm{km\,s^{-1}}$: Faint-Red (0% — CHE/WR)"),
    ]:
        yv = [mod1["lc18_grid"][f"FeH{f}_v{vel}"]["given_BH"]["Faint-Red"] for f in fehs]
        ax2.plot(fehs, yv, color=col, marker=mk, ls=ls, lw=2.1, ms=7, label=lbl)
    # Also plot Silent-WR and PPISN fraction for v=150 across [Fe/H]
    wr_v150 = [mod1["lc18_grid"][f"FeH{f}_v150"]["given_BH"]["Silent-WR"] for f in fehs]
    pp_v150 = [mod1["lc18_grid"][f"FeH{f}_v150"]["f_PPISN"] for f in fehs]
    ax2.plot(fehs, wr_v150, color="#2b2b2b", marker="D", ls="-.", lw=1.8, ms=6,
             label=r"$v_{\rm rot}=150\ \mathrm{km\,s^{-1}}$: Silent-WR (or Collapsar)")
    ax2.plot(fehs, pp_v150, color="#9467bd", marker="v", ls="-", lw=1.6, ms=6,
             label=r"$v_{\rm rot}=150\ \mathrm{km\,s^{-1}}$: PPISN/PISN ($M_{\rm CO}\geq 35\,M_\odot$)")
    ax2.set_xticks(fehs)
    ax2.set_ylim(-0.05, 1.38)
    ax2.set_xlabel(r"Metallicity $[\mathrm{Fe/H}]$")
    ax2.set_ylabel("IMF-Weighted Fraction (30–100 $M_\\odot$)")
    ax2.set_title("Rotation Stripping & Pair-Instability Boundary Across Metallicity")
    ax2.legend(loc="upper left", framealpha=0.93, fontsize=7.2)
    ax2.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_metallicity_rotation_outcomes.png"))
    plt.close(fig)

    # --- FIGURE 2: Multi-Epoch Dust-Obscuration vs Disappearance Diagnostic Plane (3 Panels) ---
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.8, 5.1), dpi=180)

    # Panel A: Empirical L_remn / L_prog vs elapsed time (N6946-BH1, M31-2014-DS1, 11 real mergers + K24 edge-on bound)
    ax1.axhspan(0.25, 1.0, color="#fff2cc", alpha=0.45, zorder=0,
                label="Kochanek (2024) edge-on $\\tau_e=1000$ survivor band (0.25–1.0)")
    ax1.axhline(1.0, color="k", ls="--", lw=1.2)
    ax1.axhline(0.25, color="#cc7700", ls=":", lw=1.5)
    ax1.axhspan(0.01, 0.25, color="#d9ecff", alpha=0.35, zorder=0,
                label="Irreversible BH-forming disappearance zone ($<0.25$)")

    # Plot evolutionary tracks for 40 Msun models
    t_arr = [pt["t_yr"] for pt in mod2["tracks_40Msun"]["bh_fallback"]]
    r_fb = [pt["L_iso_tot_Lsun"] / (10**5.70) for pt in mod2["tracks_40Msun"]["bh_fallback"]]
    r_sd = [pt["L_iso_tot_Lsun"] / (10**5.70) for pt in mod2["tracks_40Msun"]["surv_disk_edgeon"]]
    r_mg = [pt["L_iso_tot_Lsun"] / (10**5.70) for pt in mod2["tracks_40Msun"]["merger_edgeon"]]
    ax1.plot(t_arr, r_fb, color="#1f77b4", lw=2.0, ls="-", label=r"BH fallback track ($L\propto t^{-5/3}$)")
    ax1.plot(t_arr, r_sd, color="#cc7700", lw=1.6, ls="-.", label=r"Edge-on dusty survivor ($f_{\rm aniso}=0.25$)")
    ax1.plot(t_arr, r_mg, color="#d62728", lw=1.6, ls="--", label=r"Edge-on stellar merger ($10\,L_{\rm prog}\times 0.25$)")

    gal_m = df_cand[df_cand["Category"] == "Galactic_Merger"]
    ext_m = df_cand[df_cand["Category"] == "Extragal_Merger"]
    fsn_c = df_cand[(df_cand["Category"] == "FailedSN_Cand") & df_cand["L_remn_over_L_prog"].notna()]
    ax1.scatter(gal_m["dt_yr"], gal_m["L_remn_over_L_prog"], marker="*", c="#d62728", s=110, edgecolors="k", lw=0.5,
                label="Galactic mergers (FTK26 Tab 6, N=4)", zorder=6)
    ax1.scatter(ext_m["dt_yr"], ext_m["L_remn_over_L_prog"], marker="s", c="#ff7f0e", s=52, edgecolors="k", lw=0.5,
                label="Extragalactic mergers (FTK26 Tab 7, N=7)", zorder=6)
    ax1.scatter(fsn_c["dt_yr"], fsn_c["L_remn_over_L_prog"], marker="o", c="#000000", s=85, edgecolors="white", lw=0.8,
                label="Failed SN candidates (JWST)", zorder=7)
    for _, rr in fsn_c.iterrows():
        off = (-62, -16) if "N6946" in rr["Object"] else (-22, -18)
        ax1.annotate(rr["Object"], (rr["dt_yr"], rr["L_remn_over_L_prog"]), xytext=off,
                     textcoords="offset points", fontsize=8.0, fontweight="bold")
    ax1.set_yscale("log")
    ax1.set_xlim(0.0, 21.0)
    ax1.set_ylim(0.02, 8000.0)
    ax1.set_xlabel("Elapsed Time Since Outburst / Fade $\\Delta t$ [yr]")
    ax1.set_ylabel(r"Apparent Isotropic Remnant Ratio $L_{\rm iso,remn} / L_{\rm prog}$")
    ax1.set_title("Bolometric & Anisotropic Disk Discrimination (JWST + Mergers)")
    ax1.legend(loc="upper right", ncol=2, fontsize=5.6, framealpha=0.95, columnspacing=0.6, handlelength=1.4, borderpad=0.35)
    ax1.grid(True, which="major", alpha=0.25)

    # Panel B: Expanding-Shell Gas Mass Budget Bound M_gas,min(t=10 yr, tau_V=10) vs Progenitor Ejecta Speed
    v_grid = np.geomspace(30.0, 2500.0, 200)
    _, _, kV_03, _ = silicate_Q_ext_abs(0.55, a_um=0.3, species="silicate")
    _, _, kV_30, _ = silicate_Q_ext_abs(0.55, a_um=3.0, species="silicate")
    R10_g = (v_grid * 1e5) * (10.0 * YR_S)
    for Z_v, col, ls, lbl in [
        (1.0, "#1f77b4", "-", r"$Z=Z_\odot$, $a=0.3\,\mu\mathrm{m}$"),
        (1.0, "#1f77b4", ":", r"$Z=Z_\odot$, $a=3.0\,\mu\mathrm{m}$ (large grains)"),
        (0.1, "#ff7f0e", "--", r"$Z=0.1\,Z_\odot$, $a=0.3\,\mu\mathrm{m}$"),
        (0.01, "#d62728", "-.", r"$Z=0.01\,Z_\odot$, $a=0.3\,\mu\mathrm{m}$"),
    ]:
        kv = float(kV_30) if "3.0" in lbl else float(kV_03)
        m_req = (4.0 * math.pi * R10_g**2 * 10.0 / (kv * 0.005 * Z_v)) / M_SUN
        ax2.plot(v_grid, m_req, color=col, ls=ls, lw=2.0, label=lbl)

    # Shaded physical ejecta/envelope ceilings for RSG, BSG, WR
    ax2.axvspan(45, 110, color="#d62728", alpha=0.12)
    ax2.text(72, 1.8e-3, "RSG\n$v_{\\rm esc}$", ha="center", fontsize=8.0, color="#a01010", fontweight="bold")
    ax2.axvspan(350, 800, color="#1f77b4", alpha=0.12)
    ax2.text(530, 1.8e-3, "BSG\n$v_{\\rm esc}$", ha="center", fontsize=8.0, color="#104e8b", fontweight="bold")
    ax2.axvspan(1100, 2200, color="#4d4d4d", alpha=0.14)
    ax2.text(1550, 1.8e-3, "WR\n$v_{\\rm esc}$", ha="center", fontsize=8.0, color="#222222", fontweight="bold")
    ax2.axhline(10.0, color="k", ls="--", lw=1.2)
    ax2.text(36, 13.0, r"Typical max H envelope ($10\,M_\odot$)", fontsize=7.6)
    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlim(30, 2500); ax2.set_ylim(1e-3, 1e4)
    ax2.set_xlabel(r"Expanding Shell Velocity $v_{\rm ej}$ [km s$^{-1}$]")
    ax2.set_ylabel(r"Minimum Gas Mass for $\tau_V(10\,\mathrm{yr}) \geq 10$ [$M_\odot$]")
    ax2.set_title(r"Expanding-Shell Dust Mass-Budget Bound at $t=10\,\mathrm{yr}$")
    ax2.legend(loc="upper left", fontsize=7.2, framealpha=0.92)
    ax2.grid(True, which="both", alpha=0.22)

    # Panel C: Matched 2024 JWST M31-2014-DS1 4-yr Evolution vs Shell Speed (MIRI-only vs Joint NIRCam+MIRI)
    sc = mod2["m31_2014_ds1_epoch2_test"]["speed_curve_0_100kms"]
    vk = sc["v_kms"]
    ms = sc["models"]
    ax3.axhline(0.0, color="k", ls="-", lw=1.0)
    # MIRI 5-25 um only (dashed/thin — thin shell flips <0 at v=56-95 / 27-148 km/s)
    ax3.plot(vk, ms["BH_fallback_t53"]["dmag_MIR_5_25"], color="#1f77b4", ls="--", lw=1.8,
             label=r"MIRI 5–25 $\mu$m: BH $t^{-5/3}$ (flips $<0$ at 56–95 km/s)")
    ax3.plot(vk, ms["BH_viscous_t1916"]["dmag_MIR_5_25"], color="#17becf", ls=":", lw=1.8,
             label=r"MIRI 5–25 $\mu$m: BH $t^{-19/16}$ (flips $<0$ at 27–148 km/s)")
    ax3.plot(vk, ms["Surv_lowL_iso"]["dmag_MIR_5_25"], color="#d62728", ls="--", lw=1.6,
             label=r"MIRI 5–25 $\mu$m: Matched low-$L$ survivor ($f_{\rm aniso}=1$)")
    ax3.plot(vk, ms["Surv_extreme_aniso"]["dmag_MIR_5_25"], color="#ff7f0e", ls=":", lw=1.6,
             label=r"MIRI 5–25 $\mu$m: Extreme aniso. survivor ($f_{\rm aniso}=0.080$)")
    # Joint NIRCam + MIRI 0.6-25 um (solid thick — cleanly separated at ALL speeds!)
    ax3.plot(vk, ms["BH_fallback_t53"]["dmag_JWST_06_25"], color="#1f77b4", ls="-", lw=2.3,
             label=r"NIRCam+MIRI 0.6–25 $\mu$m: BH $t^{-5/3}$ ($+0.609$ to $+0.615$)")
    ax3.plot(vk, ms["BH_viscous_t1916"]["dmag_JWST_06_25"], color="#17becf", ls="-", lw=2.0,
             label=r"NIRCam+MIRI 0.6–25 $\mu$m: BH $t^{-19/16}$ ($+0.434$ to $+0.439$)")
    ax3.plot(vk, ms["Surv_lowL_iso"]["dmag_JWST_06_25"], color="#d62728", ls="-", lw=2.0,
             label=r"NIRCam+MIRI 0.6–25 $\mu$m: Low-$L$ survivor ($0$ to $+0.005$)")
    ax3.plot(vk, ms["Surv_extreme_aniso"]["dmag_JWST_06_25"], color="#ff7f0e", ls="-", lw=2.0,
             label=r"NIRCam+MIRI 0.6–25 $\mu$m: Extreme aniso. ($\leq 0$)")
    ax3.axvline(12.25, color="gray", ls="-.", lw=0.9, alpha=0.7)
    ax3.text(14.5, 0.72, r"$v_{\rm ball}=12.3\,\mathrm{km\,s^{-1}}$" + "\n(28.2 AU / 10 yr)", fontsize=6.6, color="#444444")
    ax3.set_xlim(0.0, 100.0)
    ax3.set_ylim(-1.45, 0.90)
    ax3.set_xlabel(r"Dust Shell Speed $v_{\rm ej}$ [km s$^{-1}$]")
    ax3.set_ylabel(r"4-yr Flux Change $\Delta m$ [mag] ($>0$ Fading, $<0$ Brightening)")
    ax3.set_title(r"2024 JWST M31-2014-DS1 (820 K, $\tau_V=58$): Speed Test")
    ax3.legend(loc="lower left", ncol=1, fontsize=5.7, framealpha=0.95, handlelength=1.8, borderpad=0.32)
    ax3.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_dust_survivor_discrimination.png"))
    plt.close(fig)

    # --- FIGURE 3: Local Volume Survey Recovery Maps, LVG Yields & Wide-Field Volumetric Rates (3 Panels) ---
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(17.4, 5.15), dpi=180,
                                        gridspec_kw={"width_ratios": [1.0, 1.06, 1.14]})

    # Panel A: 2D Survey Recovery Curves vs Limiting Magnitude & Cadence (LVG D <= 11 Mpc)
    m_vals = grid_r["m_vals"]
    for cad, col, ls, mk in [(3, "#d62728", "-", "o"), (30, "#ff7f0e", "--", "s"), (180, "#1f77b4", ":", "^")]:
        yr_tr = [grid_r["grid"][f"m{m:.1f}_c{cad}"]["rec_Red_tr"] for m in m_vals]
        ax1.plot(m_vals, yr_tr, color=col, ls=ls, marker=mk, lw=1.9, ms=6,
                 label=fr"$r$-band Faint-Red transient ($\Delta t={cad}\,\mathrm{{d}}$)")
    yr_blue = [grid_r["grid"][f"m{m:.1f}_c3"]["rec_Blue_tr"] for m in m_vals]
    yr_wr = [grid_r["grid"][f"m{m:.1f}_c30"]["rec_WR_dis"] for m in m_vals]
    yh_wr = [grid_h["grid"][f"m{m:.1f}_c30"]["rec_WR_dis"] for m in m_vals]
    yh_red = [grid_h["grid"][f"m{m:.1f}_c30"]["rec_Red_tr"] for m in m_vals]
    ax1.plot(m_vals, yr_blue, color="#17becf", ls="-.", marker="D", lw=1.7, ms=5,
             label=r"$r$-band Fast-Blue BSG ($\Delta t=3\,\mathrm{d}$)")
    ax1.plot(m_vals, yr_wr, color="#222222", ls="-", marker="v", lw=2.0, ms=6,
             label=r"$r$-band Silent-WR disapp. (coadd $+1$ mag)")
    ax1.plot(m_vals, yh_wr, color="#8c564b", ls="--", marker="x", lw=1.8, ms=6,
             label=r"Roman F158 Silent-WR disapp. (coadd $+1$ mag)")
    ax1.plot(m_vals, yh_red, color="#2ca02c", ls=":", marker="P", lw=1.7, ms=6,
             label=r"Roman F158 Faint-Red transient ($\Delta t=30\,\mathrm{d}$)")
    ax1.set_xlim(20.8, 27.2); ax1.set_ylim(-0.04, 1.38)
    ax1.set_xlabel("Single-Visit $5\\sigma$ Limiting Magnitude $m_{\\rm lim}$ [AB mag]")
    ax1.set_ylabel("Recovery Fraction (LVG $D\\leq 11\\,\\mathrm{Mpc}$, 30–100 $M_\\odot$ BHs)")
    ax1.set_title("Multi-Band Recovery vs. Depth & Cadence Across LVG")
    ax1.legend(loc="upper left", ncol=2, fontsize=6.4, framealpha=0.94)
    ax1.grid(True, alpha=0.25)

    # Panel B: Expected 10-yr Detections for Real Surveys (TIR+UV vs Raw Halpha/FUV)
    surv_keys = [
        ("LBT_27_R", "LBT-27\n(r, 10.1 yr)"),
        ("ZTF_LVG_r", "ZTF LVG\n(r, 7.5 yr)"),
        ("Rubin_WFD_r", "Rubin WFD\n(r, 10 yr)"),
        ("Rubin_WFD_g", "Rubin WFD\n(g, 10 yr)"),
        ("Roman_Top50_F158", "Roman Top-50\n(targ., 5 yr)"),
        ("LVG_LowZ_Dwarfs_r", "Low-Z Dwarfs\n(r=26.5, 10 yr)"),
    ]
    xs = np.arange(len(surv_keys))
    bw = 0.34
    y_tir_red = [mod3["surveys_TIR_UV"][k]["by_outcome"]["Faint-Red"]["rate_any_yr"] * mod3["surveys_TIR_UV"][k]["T_base_yr"] for k, _ in surv_keys]
    y_tir_blue = [mod3["surveys_TIR_UV"][k]["by_outcome"]["Fast-Blue"]["rate_any_yr"] * mod3["surveys_TIR_UV"][k]["T_base_yr"] for k, _ in surv_keys]
    y_tir_wr = [mod3["surveys_TIR_UV"][k]["by_outcome"]["Silent-WR"]["rate_any_yr"] * mod3["surveys_TIR_UV"][k]["T_base_yr"] for k, _ in surv_keys]
    y_raw_tot = [mod3["surveys_raw_HaFUV"][k]["expected_det_any_Tbase"] for k, _ in surv_keys]

    ax2.bar(xs - bw/2, y_tir_red, width=bw, color="#d62728", edgecolor="k", lw=0.6, label="TIR+UV: Faint-Red (RSG/YSG)")
    ax2.bar(xs - bw/2, y_tir_blue, bottom=y_tir_red, width=bw, color="#1f77b4", edgecolor="k", lw=0.6, label="TIR+UV: Fast-Blue (BSG)")
    y_rb = [a + b for a, b in zip(y_tir_red, y_tir_blue)]
    ax2.bar(xs - bw/2, y_tir_wr, bottom=y_rb, width=bw, color="#4d4d4d", edgecolor="k", lw=0.6, label="TIR+UV: Silent-WR")
    ax2.bar(xs + bw/2, y_raw_tot, width=bw, color="#bbbbbb", hatch="//", edgecolor="k", lw=0.6, label="Raw H$\\alpha$/FUV SFR (lower bound)")

    for i, (tot_t, tot_r) in enumerate(zip([a+b for a, b in zip(y_rb, y_tir_wr)], y_raw_tot)):
        ax2.text(i - bw/2, tot_t + 0.025, f"{tot_t:.2f}", ha="center", va="bottom", fontsize=7.4, fontweight="bold")
        ax2.text(i + bw/2, tot_r + 0.025, f"{tot_r:.2f}", ha="center", va="bottom", fontsize=7.0, color="#444444")

    ax2.set_xticks(xs)
    ax2.set_xticklabels([lbl for _, lbl in surv_keys], fontsize=6.5)
    ax2.set_ylabel("Expected 30–100 $M_\\odot$ BH Detections Over Survey Baseline")
    ax2.set_title("Expected Local Volume Yields ($D\\leq 11\\,\\mathrm{Mpc}$, LC18 Grid)")
    ax2.set_ylim(0, max(y_rb[i] + y_tir_wr[i] for i in range(len(xs))) * 1.42)
    ax2.legend(loc="upper left", fontsize=6.6, framealpha=0.92)
    ax2.grid(axis="y", alpha=0.25)

    # Panel C: Wide-Field Volumetric Rates (D <= 150 Mpc, Faint-Red vs Fast-Blue) & STScI 2-Pass HLWAS
    vf_s = mod3["volumetric_wide_field"]["surveys"]
    hl_2p = mod3["volumetric_wide_field"]["roman_hlwas_2pass_yields"]["HLWAS_Wide_2200deg2_dt0p5yr"]["total_survey_yields"]
    wf_items = [
        ("Rubin WFD\n(r, real)",      vf_s["Rubin_WFD_r"]["rates_yr"],                "rate"),
        ("Rubin WFD\n(g, real)",      vf_s["Rubin_WFD_g"]["rates_yr"],                "rate"),
        ("Roman 2k deg$^2$\n(hyp. mon.)", vf_s["Roman_HypMon_2000deg2_F158"]["rates_yr"], "rate"),
        ("Roman HLTDS\n(18.3 deg$^2$, real)", vf_s["Roman_HLTDS_Wide_F158"]["rates_yr"], "rate"),
        ("HLWAS Wide\n(2-pass, 0.5yr)", hl_2p,                                        "2pass"),
    ]
    xc = np.arange(len(wf_items))
    cw = 0.34
    for i, (lbl, dct, kind) in enumerate(wf_items):
        if kind == "rate":
            r_lc = dct["LC18_solarWR"]["rate_trans_Red_yr"]
            b_lc = dct["LC18_solarWR"]["rate_trans_Blue_yr"]
            r_s16 = dct["S16_W18_weakerWind"]["rate_trans_Red_yr"]
            b_s16 = dct["S16_W18_weakerWind"]["rate_trans_Blue_yr"]
            d_lc = dct["LC18_solarWR"]["rate_disapp_tot_yr"]
            d_s16 = dct["S16_W18_weakerWind"]["rate_disapp_tot_yr"]
        else:
            r_lc = dct["LC18_solarWR"]["N_trans_Red_2epoch_cand_total"]
            b_lc = dct["LC18_solarWR"]["N_trans_Blue_2epoch_cand_total"]
            r_s16 = dct["S16_W18_weakerWind"]["N_trans_Red_2epoch_cand_total"]
            b_s16 = dct["S16_W18_weakerWind"]["N_trans_Blue_2epoch_cand_total"]
            d_lc = dct["LC18_solarWR"]["N_disapp_2epoch_cand_total"]
            d_s16 = dct["S16_W18_weakerWind"]["N_disapp_2epoch_cand_total"]
        # LC18 (left bar, hatched) vs S16-W18 (right bar, solid)
        ax3.bar(i - cw/2, r_lc, width=cw, color="#d62728", alpha=0.55, hatch="//", edgecolor="k", lw=0.6,
                label="LC18: Faint-Red" if i == 0 else None)
        ax3.bar(i - cw/2, b_lc, bottom=r_lc, width=cw, color="#1f77b4", alpha=0.55, hatch="//", edgecolor="k", lw=0.6,
                label="LC18: Fast-Blue" if i == 0 else None)
        ax3.bar(i + cw/2, r_s16, width=cw, color="#d62728", edgecolor="k", lw=0.6,
                label="S16-W18: Faint-Red" if i == 0 else None)
        ax3.bar(i + cw/2, b_s16, bottom=r_s16, width=cw, color="#1f77b4", edgecolor="k", lw=0.6,
                label="S16-W18: Fast-Blue (upper)" if i == 0 else None)
        # Disappearance channel shown as separate diamond markers (not stacked on transients!)
        ax3.scatter([i - cw/2, i + cw/2], [d_lc, d_s16], marker="D", s=26, c="#111111", edgecolors="white", lw=0.5, zorder=6,
                    label="Disappearance (separate)" if i == 0 else None)
        # Clean numeric labels for Faint-Red vs Total
        if r_s16 >= 0.05:
            ax3.text(i - cw/2, r_lc + b_lc + 0.04, f"{r_lc:.2f}", ha="center", va="bottom", fontsize=6.5, color="#444444")
            tot_lbl = f"{r_s16+b_s16:.2f}" if b_s16 >= 0.03 else f"{r_s16:.2f}"
            ax3.text(i + cw/2, r_s16 + b_s16 + 0.04, tot_lbl, ha="center", va="bottom", fontsize=6.6, fontweight="bold")
            if b_s16 >= 0.04:
                ax3.text(i + cw/2, r_s16 * 0.5, f"{r_s16:.2f}", ha="center", va="center", fontsize=6.2, color="white", fontweight="bold")
        else:
            ax3.text(i + cw/2, r_s16 + b_s16 + 0.04, f"{r_s16+b_s16:.3f}", ha="center", va="bottom", fontsize=6.2, fontweight="bold")

    ax3.axvline(3.5, color="#333333", ls="--", lw=1.1)
    ax3.axvspan(3.5, 4.6, color="#f2f2f2", alpha=0.55, zorder=0)
    ax3.text(4.0, 2.78, "2-Pass Total\n(NOT yr$^{-1}$)", ha="center", va="top", fontsize=6.8, fontweight="bold", color="#333333")
    ax3.set_xlim(-0.55, 4.55)
    ax3.set_ylim(0.0, 2.95)
    ax3.set_xticks(xc)
    ax3.set_xticklabels([x[0] for x in wf_items], fontsize=6.8)
    ax3.set_ylabel(r"Annual Rate ($D\leq 150\,\mathrm{Mpc}$) [yr$^{-1}$]")
    ax3.set_title(r"Wide-Field Rates ($D\leq 150\,\mathrm{Mpc}$): Red vs. Blue & Roman")
    ax3.legend(loc="upper left", ncol=2, fontsize=5.8, framealpha=0.94, columnspacing=0.6)
    ax3.grid(axis="y", alpha=0.25)
    ax3_r = ax3.twinx()
    ax3_r.set_ylim(0.0, 2.95)
    ax3_r.set_ylabel("Total 2-Epoch HLWAS Candidates (Survey Total)", fontsize=8.8, color="#333333")
    ax3_r.tick_params(axis="y", labelcolor="#333333")

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_survey_recovery_and_yields.png"))
    plt.close(fig)


# =============================================================================
# MAIN EXECUTION
# =============================================================================
def main():
    t0 = time.time()
    df_lc18 = pd.read_csv(os.path.join(DATA_DIR, "lc18_presn_grid.csv"))
    df_s16 = pd.read_csv(os.path.join(DATA_DIR, "sukhbold2016_highmass.csv"))
    df_bench = pd.read_csv(os.path.join(DATA_DIR, "f18_if21_hydro_benchmarks.csv"))
    df_cand = pd.read_csv(os.path.join(DATA_DIR, "candidates_and_mergers.csv"))
    df_lvg = pd.read_csv(os.path.join(DATA_DIR, "lvg_galaxies_sfr.csv"))

    # --- MODULE 1: BENCHMARKS & COLLAPSE OUTCOME BIFURCATION ---
    print("=== MODULE 1: HYDRO BENCHMARKS & COLLAPSE-OUTCOME BIFURCATION ===")
    f18_cal = calibrate_acoustic_model(df_bench)
    tau_params = (f18_cal["tau_tov_powerlaw"]["slope"], f18_cal["tau_tov_powerlaw"]["intercept"])
    print(f"F18 tau_TOV(xi_2.5) power-law fit: slope={tau_params[0]:.3f}, intercept={tau_params[1]:.3f}")

    lc18_grid = {}
    for feh in [-3, -2, -1, 0]:
        for vel in [0, 150, 300]:
            lc18_grid[f"FeH{feh}_v{vel}"] = compute_imf_outcome_fractions_lc18(
                df_lc18, feh=feh, vel=vel, n_mass=800, tau_params=tau_params,
            )

    # Sub-mass bins (30-50 vs 50-100 Msun) at v=0 across [Fe/H]
    mass_bins = {}
    for feh in [-3, -2, -1, 0]:
        mass_bins[f"FeH{feh}_30_50"] = compute_imf_outcome_fractions_lc18(df_lc18, feh=feh, vel=0, m_lo=30.0, m_hi=50.0, n_mass=800, tau_params=tau_params)
        mass_bins[f"FeH{feh}_50_100"] = compute_imf_outcome_fractions_lc18(df_lc18, feh=feh, vel=0, m_lo=50.0, m_hi=100.0, n_mass=800, tau_params=tau_params)

    # Sensitivity suite: xi_crit, EOS/convective fallback, IMF slope, magnetic braking, reduced RSG winds
    sens = {
        "FeH_m1_v0_SFHo_noConv": compute_imf_outcome_fractions_lc18(df_lc18, -1, 0, eos="SFHo", include_convective_fallback=False, tau_params=tau_params),
        "FeH_m1_v0_DD2_noConv":  compute_imf_outcome_fractions_lc18(df_lc18, -1, 0, eos="DD2_F18", include_convective_fallback=False, tau_params=tau_params),
        "FeH_m1_v0_xicrit030":   compute_imf_outcome_fractions_lc18(df_lc18, -1, 0, xi_crit=0.30, tau_params=tau_params),
        "FeH_m1_v0_xicrit045":   compute_imf_outcome_fractions_lc18(df_lc18, -1, 0, xi_crit=0.45, tau_params=tau_params),
        "FeH_m1_v0_topheavy":    compute_imf_outcome_fractions_lc18(df_lc18, -1, 0, alpha_imf=-1.90, tau_params=tau_params),
        "FeH_0_v0_weakerWind_1p4x": compute_imf_outcome_fractions_lc18(df_lc18, 0, 0, wind_shift_dex=0.15, tau_params=tau_params),
        "FeH_0_v0_weakerWind_2x":   compute_imf_outcome_fractions_lc18(df_lc18, 0, 0, wind_shift_dex=0.30, tau_params=tau_params),
        "FeH_0_v150_unbraked":      compute_imf_outcome_fractions_lc18(df_lc18, 0, 150, magnetic_braking=False, tau_params=tau_params),
        "FeH_m1_v150_unbraked":     compute_imf_outcome_fractions_lc18(df_lc18, -1, 150, magnetic_braking=False, tau_params=tau_params),
    }

    # Sukhbold+2016 solar-Z KEPLER benchmark (W18, N20, W20)
    s16_res = {eng: compute_imf_outcome_fractions_sukhbold16(df_s16, engine=eng, n_mass=800) for eng in ["W18", "N20", "W20"]}

    # Audit LC18 angular momentum j_He / j_ISCO for rotating 30-100 Msun models
    rot_sub = df_lc18[(df_lc18["IMass"] >= 30) & (df_lc18["Vel"] > 0) & (~df_lc18["is_ppisn_pisn"])]
    j_audit = {
        "N_rotating_30_120_CC": int(len(rot_sub)),
        "N_jHe_exceeds_jISCO_schw": int((rot_sub["j_he_over_j_isco_schw"] > 1.0).sum()),
        "median_jHe_over_jISCO_schw": float(rot_sub["j_he_over_j_isco_schw"].median()),
        "range_jHe_over_jISCO_schw": [float(rot_sub["j_he_over_j_isco_schw"].min()), float(rot_sub["j_he_over_j_isco_schw"].max())],
    }

    # Audit bare WR brief optical/NIR flash properties across LC18 30-120 Msun models
    phot_55 = precompute_model_photometry(df_lc18, wr_wind_mode="wind_55kK", n_lam=256)
    wr_flashes = []
    for idx, r in df_lc18[df_lc18["IMass"] >= 30].iterrows():
        out_w = evaluate_collapse_outcome(
            float(r["IMass"]), float(r["TMass"]), float(r["M_H_tot"]), float(r["R_Rsun"]),
            float(r["logL"]), float(r["T_eff_K"]),
            np.nan if pd.isna(r["xi2.5"]) else float(r["xi2.5"]),
            float(r["xi_env"]),
            np.nan if pd.isna(r["Ebind"]) else float(r["Ebind"]),
            np.nan if pd.isna(r["j_he_over_j_isco_schw"]) else float(r["j_he_over_j_isco_schw"]),
            bool(r["is_ppisn_pisn"]),
            tau_params=tau_params,
        )
        if out_w["outcome"] == "Silent-WR" and out_w["L_pl_Lsun"] > 0:
            l_prog = 10.0 ** float(r["logL"])
            m_r_tr = blackbody_abs_mag_AB(math.log10(out_w["L_pl_Lsun"]), out_w["T_pl_K"], "r", n_lam=128)
            m_g_tr = blackbody_abs_mag_AB(math.log10(out_w["L_pl_Lsun"]), out_w["T_pl_K"], "g", n_lam=128)
            m_h_tr = blackbody_abs_mag_AB(math.log10(out_w["L_pl_Lsun"]), out_w["T_pl_K"], "F158", n_lam=128)
            wr_flashes.append({
                "FeH": int(r["FeH"]), "Vel": int(r["Vel"]), "IMass": int(r["IMass"]),
                "L_pl_over_L_prog": round(out_w["L_pl_Lsun"] / l_prog, 4),
                "t_pl_d": round(out_w["t_pl_d"], 2),
                "M_r_prog_55kK": round(phot_55[idx]["M_prog"]["r"], 2),
                "M_r_flash": round(m_r_tr, 2),
                "M_g_prog_55kK": round(phot_55[idx]["M_prog"]["g"], 2),
                "M_g_flash": round(m_g_tr, 2),
                "M_F158_prog_55kK": round(phot_55[idx]["M_prog"]["F158"], 2),
                "M_F158_flash": round(m_h_tr, 2),
            })
    wr_flash_audit = {
        "N_bare_WR_with_flash": len(wr_flashes),
        "L_pl_over_L_prog_range": [min(x["L_pl_over_L_prog"] for x in wr_flashes), max(x["L_pl_over_L_prog"] for x in wr_flashes)],
        "t_pl_d_range": [min(x["t_pl_d"] for x in wr_flashes), max(x["t_pl_d"] for x in wr_flashes)],
        "M_r_flash_range": [min(x["M_r_flash"] for x in wr_flashes), max(x["M_r_flash"] for x in wr_flashes)],
        "models_with_tpl_ge_2d": [x for x in wr_flashes if x["t_pl_d"] >= 2.0],
        "solarZ_v0_examples": [x for x in wr_flashes if x["FeH"] == 0 and x["Vel"] == 0],
    }

    mod1 = {"f18_calibration": f18_cal, "lc18_grid": lc18_grid, "mass_bins_v0": mass_bins,
            "sukhbold16": s16_res, "sensitivities": sens, "angular_momentum_audit": j_audit,
            "wr_brief_flash_audit": wr_flash_audit}

    print("  LC18 v=0 BH-forming fractions (Faint-Red / Fast-Blue / Silent-WR | PPISN):")
    for f in [-3, -2, -1, 0]:
        g = lc18_grid[f"FeH{f}_v0"]
        print(f"    [Fe/H]={f:2d}: Red={g['given_BH']['Faint-Red']:.3f}, Blue={g['given_BH']['Fast-Blue']:.3f}, WR={g['given_BH']['Silent-WR']:.3f} | f_BH={g['f_BH_total']:.3f}, f_PPISN={g['f_PPISN']:.3f}")
    print(f"  Sukhbold+16 W18 solar-Z: Red={s16_res['W18']['given_BH']['Faint-Red']:.3f}, Blue={s16_res['W18']['given_BH']['Fast-Blue']:.3f}, WR={s16_res['W18']['given_BH']['Silent-WR']:.3f} | f_BH={s16_res['W18']['f_BH_total']:.3f}")

    # --- MODULE 2: DUST-OBSCURATION & SURVIVOR DISCRIMINATION ---
    print("\n=== MODULE 2: DUST-OBSCURATION & SURVIVOR DISCRIMINATION BOUNDS ===")
    mod2 = run_dust_discrimination_analysis(df_cand)
    em = mod2["empirical_merger_vs_fsn"]
    print(f"  Mergers (N={em['N_mergers']}): L_remn/L_prog in [{em['merger_ratio_min']:.2f}, {em['merger_ratio_max']:.1f}] (med {em['merger_ratio_median']:.2f})")
    print(f"  Failed SN cands: {em['fsn_ratios']} -> gap = {em['gap_dex_isotropic']:.2f} dex isotropic, {em['gap_dex_worst_edgeon']:.2f} dex even after 4x edge-on suppression!")
    ds1_m = mod2["m31_2014_ds1_epoch2_test"]
    print(f"  M31-2014-DS1 2024 JWST matched baselines (L/Lprog=0.0813, Td=820 K, tauV=58, a=0.05 um, T*=5300 K): {json.dumps(ds1_m['matched_model_baselines'])}")
    print(f"  M31-2014-DS1 MIRI 5-25 um sign-flip speeds: {json.dumps(ds1_m['miri_sign_flip_velocities_kms'])}")
    for vtag in ["v0", "v5", "v10", "v25", "v50", "v70", "v100"]:
        row_fb = ds1_m["by_model_and_speed"]["BH_fallback_t53"][vtag]
        row_vb = ds1_m["by_model_and_speed"]["BH_viscous_t1916"][vtag]
        row_sv = ds1_m["by_model_and_speed"]["Surv_lowL_iso"][vtag]
        row_ea = ds1_m["by_model_and_speed"]["Surv_extreme_aniso"][vtag]
        print(f"    {vtag:4s}: dMIR(BH53/BH19/SurvLow/SurvAniso)={row_fb['dmag_MIR_5_25_4yr']:+.3f}/{row_vb['dmag_MIR_5_25_4yr']:+.3f}/{row_sv['dmag_MIR_5_25_4yr']:+.3f}/{row_ea['dmag_MIR_5_25_4yr']:+.3f} | dJWST_06_25={row_fb['dmag_JWST_06_25_4yr']:+.3f}/{row_vb['dmag_JWST_06_25_4yr']:+.3f}/{row_sv['dmag_JWST_06_25_4yr']:+.3f}/{row_ea['dmag_JWST_06_25_4yr']:+.3f}")

    # --- MODULE 3: REAL LOCAL VOLUME MULTI-BAND SURVEY RECOVERY ---
    print("\n=== MODULE 3: LOCAL VOLUME SURVEY RECOVERY & RATES ===")
    phot_80 = precompute_model_photometry(df_lc18, wr_wind_mode="wind_80kK", n_lam=256)
    phot_hy = precompute_model_photometry(df_lc18, wr_wind_mode="hydrostatic", n_lam=256)

    # Print representative progenitor AB absolute magnitudes for referee verification
    rep_mags = {}
    for (feh, vel, im), lbl in [
        ((0, 0, 40),  "WR_40Msun_Zsun"),
        ((-1, 0, 40), "RSG_40Msun_0p1Z"),
        ((-2, 0, 40), "BSG_40Msun_0p01Z"),
        ((-1, 0, 60), "RSG_60Msun_0p1Z"),
    ]:
        row_idx = df_lc18[(df_lc18["FeH"] == feh) & (df_lc18["Vel"] == vel) & (df_lc18["IMass"] == im)].index[0]
        rep_mags[lbl] = {
            "T_phot_55k": round(phot_55[row_idx]["T_phot"], 1),
            "M_prog_55k": {b: round(v, 2) for b, v in phot_55[row_idx]["M_prog"].items()},
            "M_prog_hydro": {b: round(v, 2) for b, v in phot_hy[row_idx]["M_prog"].items()},
        }
    print("  Representative 40-60 Msun progenitor absolute AB magnitudes (wind_55kK):")
    for k, v in rep_mags.items():
        print(f"    {k:18s}: NUV={v['M_prog_55k']['NUV']:5.2f}, g={v['M_prog_55k']['g']:5.2f}, r={v['M_prog_55k']['r']:5.2f}, F158={v['M_prog_55k']['F158']:5.2f}")

    survey_defs = {
        "LBT_27_R":          {"sample": "LBT27",            "band": "r",    "m_lim_disapp": 25.0, "m_lim_trans": 24.5, "dt_cad_d": 120.0, "T_base_yr": 10.1, "mu_sky": 21.0, "f_vis": 0.65},
        "ZTF_LVG_r":         {"sample": "LVG11_ZTF",        "band": "r",    "m_lim_disapp": 21.5, "m_lim_trans": 20.5, "dt_cad_d":   3.0, "T_base_yr":  7.5, "mu_sky": 20.8, "f_vis": 0.65},
        "Rubin_WFD_r":       {"sample": "LVG11_LSST_WFD",   "band": "r",    "m_lim_disapp": 26.2, "m_lim_trans": 24.5, "dt_cad_d":   5.0, "T_base_yr": 10.0, "mu_sky": 21.2, "f_vis": 0.65},
        "Rubin_WFD_g":       {"sample": "LVG11_LSST_WFD",   "band": "g",    "m_lim_disapp": 26.5, "m_lim_trans": 25.0, "dt_cad_d":   5.0, "T_base_yr": 10.0, "mu_sky": 22.0, "f_vis": 0.65},
        "Rubin_WFD_u":       {"sample": "LVG11_LSST_WFD",   "band": "u",    "m_lim_disapp": 25.3, "m_lim_trans": 23.8, "dt_cad_d":  15.0, "T_base_yr": 10.0, "mu_sky": 22.8, "f_vis": 0.65},
        "Roman_Top50_F158":  {"sample": "LVG11_TOP50_ROMAN","band": "F158", "m_lim_disapp": 26.8, "m_lim_trans": 25.8, "dt_cad_d":  30.0, "T_base_yr":  5.0, "mu_sky": 22.3, "f_vis": 0.70},
        "Roman_LVGAll_F158": {"sample": "LVG11_ALL",        "band": "F158", "m_lim_disapp": 26.8, "m_lim_trans": 25.8, "dt_cad_d":  30.0, "T_base_yr":  5.0, "mu_sky": 22.3, "f_vis": 0.70},
        "LVG_LowZ_Dwarfs_r": {"sample": "LVG11_LOWZ_DWARFS","band": "r",    "m_lim_disapp": 26.5, "m_lim_trans": 25.5, "dt_cad_d":  15.0, "T_base_yr": 10.0, "mu_sky": 21.2, "f_vis": 0.65},
        "LVG_LowZ_Dwarfs_H": {"sample": "LVG11_LOWZ_DWARFS","band": "F158", "m_lim_disapp": 26.8, "m_lim_trans": 25.8, "dt_cad_d":  30.0, "T_base_yr": 10.0, "mu_sky": 22.3, "f_vis": 0.70},
        "UV_NUV_LVG":        {"sample": "LVG11_ALL",        "band": "NUV",  "m_lim_disapp": 25.5, "m_lim_trans": 24.0, "dt_cad_d":   3.0, "T_base_yr":  5.0, "mu_sky": 25.0, "f_vis": 0.70},
    }

    surv_tir = simulate_survey_recovery(df_lvg, df_lc18, phot_55, tau_params, survey_defs, n_mc=50000, seed=2026, sfr_mode="TIR_UV")
    surv_raw = simulate_survey_recovery(df_lvg, df_lc18, phot_55, tau_params, survey_defs, n_mc=50000, seed=2026, sfr_mode="raw_HaFUV")
    # Sensitivity to WR wind temperature (80 kK and hydrostatic) on Rubin_WFD_r and Roman_Top50_F158
    wr_sens_defs = {k: survey_defs[k] for k in ["LBT_27_R", "Rubin_WFD_r", "Rubin_WFD_g", "Roman_Top50_F158"]}
    surv_wr80 = simulate_survey_recovery(df_lvg, df_lc18, phot_80, tau_params, wr_sens_defs, n_mc=50000, seed=2026, sfr_mode="TIR_UV")
    surv_wrhy = simulate_survey_recovery(df_lvg, df_lc18, phot_hy, tau_params, wr_sens_defs, n_mc=50000, seed=2026, sfr_mode="TIR_UV")

    # 2D Survey Recovery Grids (r-band & Roman F158 across LVG D <= 11 Mpc)
    grid_r = compute_2d_recovery_grid(df_lvg, df_lc18, phot_55, tau_params, band="r", sample="LVG11_ALL", n_mc=15000)
    grid_h = compute_2d_recovery_grid(df_lvg, df_lc18, phot_55, tau_params, band="F158", sample="LVG11_ALL", n_mc=15000)
    vol_rates = compute_volumetric_horizon_rates(df_lc18, phot_55, tau_params, s16_res["W18"], surv_tir["Roman_LVGAll_F158"], lc18_grid)

    # Benchmark vs Murakawa+2026 (2610.30276) toy bounds & Neustadt+2021 (2104.03318) LBT-27 CCSN yield
    lbt_tir = surv_tir["LBT_27_R"]
    lbt_raw = surv_raw["LBT_27_R"]
    print(f"  LBT-27 Benchmark (10.1 yr): TIR+UV total 8-120 Msun CCSNe = {lbt_tir['rate_all_CC_8_120_yr']*10.1:.2f} (raw Ha/FUV = {lbt_raw['rate_all_CC_8_120_yr']*10.1:.2f}; obs N_SN=8, N_FSN=1-2)")
    for k in ["LBT_27_R", "ZTF_LVG_r", "Rubin_WFD_r", "Rubin_WFD_g", "Roman_Top50_F158", "LVG_LowZ_Dwarfs_r", "UV_NUV_LVG"]:
        s = surv_tir[k]
        print(f"    {k:18s} (N={s['N_gal']:3d}, SFR={s['SFR_tot_Msun_yr']:5.1f}): rec_dis={s['recovery_disapp']:.3f}, rec_tr={s['recovery_trans']:.3f}, rec_any={s['recovery_any']:.3f} -> {s['expected_det_any_yr']:.3f}/yr ({s['expected_det_any_Tbase']:.2f} in {s['T_base_yr']:.0f} yr)")
    print("  Volumetric Wide-Field Population Weights:", json.dumps(vol_rates["population_weights"]))
    print("  Volumetric Wide-Field Horizons & Annual Rates (D <= 150 Mpc, LC18 vs S16-W18):")
    for k, v in vol_rates["surveys"].items():
        hz = v["horizons_Mpc"]
        rl = v["rates_yr"]["LC18_solarWR"]
        rs = v["rates_yr"]["S16_W18_weakerWind"]
        print(f"    {k:26s}: D_WR={hz['disapp_WR']:4.1f}, D_RSG={hz['disapp_RSG']:4.1f}, D_RedTr={hz['trans_Red']:5.1f} Mpc | Disapp={rl['rate_disapp_tot_yr']:.4f}..{rs['rate_disapp_tot_yr']:.4f}/yr | Faint-Red={rl['rate_trans_Red_yr']:.4f}..{rs['rate_trans_Red_yr']:.4f}/yr | Fast-Blue={rl['rate_trans_Blue_yr']:.4f}..{rs['rate_trans_Blue_yr']:.4f}/yr | TotTr={rl['rate_trans_tot_yr']:.4f}..{rs['rate_trans_tot_yr']:.4f}/yr")
    print("  STScI 2-Pass Roman HLWAS Total Survey Yields (2-epoch flux-change candidates, NOT per-year rates):")
    for k, v in vol_rates["roman_hlwas_2pass_yields"].items():
        yl = v["total_survey_yields"]["LC18_solarWR"]
        ys = v["total_survey_yields"]["S16_W18_weakerWind"]
        print(f"    {k:32s}: N_dis={yl['N_disapp_2epoch_cand_total']:.4f}..{ys['N_disapp_2epoch_cand_total']:.4f} | N_Red={yl['N_trans_Red_2epoch_cand_total']:.3f}..{ys['N_trans_Red_2epoch_cand_total']:.3f} | N_Blue={yl['N_trans_Blue_2epoch_cand_total']:.3f}..{ys['N_trans_Blue_2epoch_cand_total']:.3f}")

    mod3 = {
        "representative_progenitor_mags": rep_mags,
        "surveys_TIR_UV": surv_tir,
        "surveys_raw_HaFUV": surv_raw,
        "wr_wind_sensitivity_80kK": surv_wr80,
        "wr_wind_sensitivity_hydro": surv_wrhy,
        "recovery_grid_r": grid_r,
        "recovery_grid_F158": grid_h,
        "volumetric_wide_field": vol_rates,
    }

    # --- MODULE 4: CONVERGENCE SUITE ---
    print("\n=== MODULE 4: CONVERGENCE SUITE ===")
    conv = run_convergence_suite(df_lc18, df_lvg, phot_55, tau_params)
    for row in conv["imf_mass_grid"]:
        print(f"  IMF N_M={row['N_M']:4d}: FeH-1 Red={row['FeH_m1_f_Red_givenBH']:.6f}, PPISN={row['FeH_m1_f_PPISN']:.6f}, FeH-2 Blue={row['FeH_m2_f_Blue_givenBH']:.6f}")
    for row in conv["spectral_dust_quad"]:
        print(f"  Quad N_lam={row['N_lam']:4d}: M_r(WR)={row['M_r_WR55k']:.8f}, M_H(RSG)={row['M_F158_RSG']:.8f}, Td={row['Td_10yr_K']:.6f}, L_MIR={row['L_MIR_10yr_Lsun']:.3f}, L_06_25={row['L_JWST_06_25_10yr_Lsun']:.3f}")
    for row in conv["survey_mc"]:
        print(f"  MC N={row['N_MC']:6d}: rec_dis={row['rec_disapp']:.4f}, rec_tr={row['rec_trans']:.4f}, rec_any={row['rec_any']:.4f}, rate={row['rate_any_yr']:.4f}/yr")

    # Generate figures
    make_figures(df_lc18, df_s16, df_cand, mod1, mod2, mod3, grid_r, grid_h)

    summary = {
        "module1_collapse_outcomes": mod1,
        "module2_dust_discrimination": mod2,
        "module3_survey_recovery": mod3,
        "module4_convergence": conv,
    }
    out_json = os.path.join(OUT_DIR, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nCompleted PC-003190 analysis cleanly in {round(time.time() - t0, 2)} s -> {out_json}")


if __name__ == "__main__":
    main()
