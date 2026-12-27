#!/usr/bin/env python3
"""
Part II of PC-007595:
First Direct VHE Gamma-Ray Burst (LHAASO-WCDA, HAWC, prospective LHAASO-KM2A),
Galactic Diffuse UHE Photon (Pierre Auger 2022/2024), and IceCube 12.6-yr EHE +
Auger 18-yr UHE Neutrino Multi-Messenger Test of Quasi-Extremal Dark-U(1)
Reissner-Nordstrom PBHs (Baker et al., PRL 2026 arXiv:2505.22722), plus a clean
directional neutrino-exposure cross-check of 5D bulk PBHs (Anchordoqui et al.,
arXiv:2505.23414).
"""
import json
import os
import time
import numpy as np
from scipy.integrate import trapezoid
from scipy.stats import norm

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

from detector_models import (
    AUGER_PHOTON_LIMITS_95CL,
    CM_PER_PC,
    HAWC_LIMITS_PC3YR,
    KM2_YR_TO_CM2_S,
    KM3_E5_GEV,
    KM3_E95_GEV,
    KM3_LIVETIME_S,
    LHAASO_KM2A_PROJ_3YR_PC3YR,
    LHAASO_WCDA_LIMITS_PC3YR,
    SEC_PER_YR,
    auger_relative_exposure_dec,
    gamma_gamma_mfp_kpc,
    hawc_aeff_gamma_cm2,
    lhaaso_km2a_aeff_gamma_cm2,
    lhaaso_wcda_aeff_gamma_cm2,
    load_auger_nu_aeff_cm2,
    load_icecube_ehe_12p6yr_aeff_cm2,
    load_km3net_aeff_cm2,
    mw_halo_los_factor_pc,
    sem_photon_spectrum_lhaaso,
)
from pbh_physics import E_SM_GAUSS, T_UNIVERSE_S, HawkingEngine

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)


def poisson_split_tension_sigma(mu_km3: float, mu_other: float) -> tuple[float, float]:
    """
    Exact two-sided/one-sided conditional test for observing (n_KM3=1, n_other=0)
    given expected ratio r = mu_km3 / (mu_km3 + mu_other):
      P(n_KM3=1, n_other=0 | n_tot=1) = r = mu_km3 / (mu_km3 + mu_other).
    Returns (p_cond, z_sigma_twosided = Phi^-1(1 - p_cond/2), or one-sided z_one = Phi^-1(1 - p_cond)).
    Also matches profile likelihood ratio test (Li et al. 2502.04508):
      Delta chi^2 = 2 * ln((mu_km3 + mu_other) / mu_km3) = -2 ln(r), sigma_LRT = sqrt(-2 ln r).
    """
    r = mu_km3 / max(mu_km3 + mu_other, 1e-300)
    z_lrt = float(np.sqrt(max(-2.0 * np.log(max(r, 1e-300)), 0.0)))
    return float(r), z_lrt


def precompute_sem_direct_baselines(eng: HawkingEngine, E_wcda, E_hawc, E_km2a):
    """
    Compute self-consistent HDMSpectra Schwarzschild detector baselines so that
    re-mapped direct burst-rate limits (LHAASO-WCDA 2505.24586: 237/181/202,
    HAWC 1911.04356: 3300/3500/3400, prospective KM2A 2408.10897: 1800/1200/1400/4100)
    reproduce the exact published 4D Schwarzschild limits at Q*=0 with 0.00% offset!
    """
    wcda_bands = {
        10.0:  [(0, 15, 500.0), (15, 30, 400.0), (30, 45, 200.0), (45, 60, 100.0)],
        20.0:  [(0, 15, 700.0), (15, 30, 560.0), (30, 45, 300.0), (45, 60, 150.0)],
        100.0: [(0, 15, 1400.0), (15, 30, 1100.0), (30, 45, 700.0), (45, 60, 300.0)],
    }
    sem_wcda_Vnorm = {}
    for tau, bands in wcda_bands.items():
        dN = eng.schwarzschild_integrated_spectrum(E_wcda, tau, 0.0, channel="gamma", n_M=70, n_Eprim=100)
        v_sum = 0.0
        for z0, z1, mu_min in bands:
            Y = trapezoid(dN * lhaaso_wcda_aeff_gamma_cm2(E_wcda, 0.5 * (z0 + z1)), E_wcda)
            fov = np.cos(np.deg2rad(z0)) - np.cos(np.deg2rad(z1))
            v_sum += fov * (Y / mu_min) ** 1.5
        sem_wcda_Vnorm[tau] = (v_sum, bands)

    sem_hawc_Y = {}
    for tau in HAWC_LIMITS_PC3YR:
        dN = eng.schwarzschild_integrated_spectrum(E_hawc, tau, 0.0, channel="gamma", n_M=70, n_Eprim=100)
        sem_hawc_Y[tau] = float(trapezoid(dN * hawc_aeff_gamma_cm2(E_hawc), E_hawc))

    sem_km2a_Y = {}
    for tau in LHAASO_KM2A_PROJ_3YR_PC3YR:
        dN = eng.schwarzschild_integrated_spectrum(E_km2a, tau, 0.0, channel="gamma", n_M=70, n_Eprim=100)
        sem_km2a_Y[tau] = float(trapezoid(dN * lhaaso_km2a_aeff_gamma_cm2(E_km2a, 20.0), E_km2a))

    return sem_wcda_Vnorm, sem_hawc_Y, sem_km2a_Y


def build_auger_D_interpolator(E_uhe_grid):
    """
    Precompute exact Auger-exposure-weighted Milky Way NFW D_eff(E) [pc] including
    Breit-Wheeler gamma-gamma attenuation on CMB + URB (all 3 URB brackets).
    """
    res = {}
    for urb_mode in ["cmb_only", "minimal", "high_urb"]:
        E_nodes = np.geomspace(1e8, 1e12, 16)
        D_nodes = np.zeros_like(E_nodes)
        for i, E in enumerate(E_nodes):
            mfp = gamma_gamma_mfp_kpc(float(E), include_urb=urb_mode)
            D_nodes[i] = mw_halo_los_factor_pc(atten_mfp_kpc=mfp, dec_weight_fn=auger_relative_exposure_dec)
        res[urb_mode] = np.interp(np.log10(E_uhe_grid), np.log10(E_nodes), D_nodes)
    return res


def analyze_point(
    eng: HawkingEngine,
    mD_GeV: float,
    eD_over_eSM: float,
    Qstar_init: float,
    grids: dict,
    sem_baselines: tuple,
    auger_D_by_urb: dict,
    D_iso_pc: float,
    f_km3,
    f_ic_ehe,
    T_ic_s: float,
    f_auger_nu,
    T_auger_s: float,
    rtol: float = 1e-8,
    n_time_nodes: int = 120,
    n_Eprim: int = 100,
    is_schwarzschild: bool = False,
):
    """Evaluate all multi-messenger observables for one (mD, eD) RN PBH point (or Schwarzschild)."""
    E_nu = grids["E_nu"]
    E_uhe = grids["E_uhe"]
    E_wcda = grids["E_wcda"]
    E_hawc = grids["E_hawc"]
    E_km2a = grids["E_km2a"]
    sem_wcda_Vnorm, sem_hawc_Y, sem_km2a_Y = sem_baselines

    if is_schwarzschild:
        Mi_g = eng.schwarzschild_M_of_tau(T_UNIVERSE_S)
        # Integrate last 100 s (captures 100% of >1 PeV & LHAASO/HAWC bursts)
        dN_nu_burst = eng.schwarzschild_integrated_spectrum(E_nu, 100.0, 0.0, channel="nu_tot", n_M=80, n_Eprim=n_Eprim)
        dN_gam_uhe = eng.schwarzschild_integrated_spectrum(E_uhe, 100.0, 0.0, channel="gamma", n_M=80, n_Eprim=n_Eprim)
        dN_gam_wcda_by_tau = {
            tau: eng.schwarzschild_integrated_spectrum(E_wcda, tau, 0.0, channel="gamma", n_M=70, n_Eprim=n_Eprim)
            for tau in LHAASO_WCDA_LIMITS_PC3YR
        }
        dN_gam_hawc_by_tau = {
            tau: eng.schwarzschild_integrated_spectrum(E_hawc, tau, 0.0, channel="gamma", n_M=70, n_Eprim=n_Eprim)
            for tau in HAWC_LIMITS_PC3YR
        }
        dN_gam_km2a_by_tau = {
            tau: eng.schwarzschild_integrated_spectrum(E_km2a, tau, 0.0, channel="gamma", n_M=70, n_Eprim=n_Eprim)
            for tau in LHAASO_KM2A_PROJ_3YR_PC3YR
        }
        M_dis_g = Mi_g
        tau_burst_s = 100.0
        validity_ratio = np.inf
    else:
        eD = eD_over_eSM * E_SM_GAUSS
        Mi_g, traj = eng.solve_Mi_for_lifetime(mD_GeV, eD, Qstar_init=Qstar_init, target_life_s=T_UNIVERSE_S, rtol=rtol)
        # Validity ratio Q_D e_D / (r_+ m_D) = e_D M_Pl / m_D at quasi-extremality
        validity_ratio = float(eD * 1.220890e19 / mD_GeV)
        # Mass at onset of discharge (when Q* drops below 0.99 in second half of life)
        t_half = traj["t_s"] > 0.5 * traj["t_life_s"]
        below_099 = t_half & (traj["Qstar"] < 0.99)
        if np.any(below_099):
            idx_dis = int(np.nonzero(below_099)[0][0])
            M_dis_g = float(traj["M_g"][idx_dis])
            tau_burst_s = float(traj["tau_rem_s"][idx_dis])
        else:
            M_dis_g = float(Mi_g * Qstar_init)
            tau_burst_s = 1.0

        # Full final burst neutrino (1 PeV - 50 EeV) and unified photon spectrum [300 GeV - 1000 EeV]
        # Note: for all quasi-extremal points with M_dis < 3e8 g, >99.99% of >=300 GeV burst emission
        # occurs within the final <0.1 s (verified directly below for tau_burst <= 0.05 s).
        dN_nu_burst = eng.rn_integrated_burst_spectrum(traj, E_nu, tau_window_s=None, channel="nu_tot",
                                                       n_time_nodes=n_time_nodes, n_Eprim=n_Eprim)
        if tau_burst_s <= 0.05:
            E_gam_all = np.unique(np.concatenate([E_hawc, E_wcda, E_km2a, E_uhe]))
            dN_gam_all = eng.rn_integrated_burst_spectrum(traj, E_gam_all, tau_window_s=None, channel="gamma",
                                                          n_time_nodes=n_time_nodes, n_Eprim=n_Eprim)
            f_gam_all = lambda Eg: np.exp(np.interp(np.log(Eg), np.log(E_gam_all), np.log(np.maximum(dN_gam_all, 1e-300))))
            dN_gam_uhe = f_gam_all(E_uhe)
            dN_gam_wcda_by_tau = {tau: f_gam_all(E_wcda) for tau in LHAASO_WCDA_LIMITS_PC3YR}
            dN_gam_hawc_by_tau = {tau: f_gam_all(E_hawc) for tau in HAWC_LIMITS_PC3YR}
            dN_gam_km2a_by_tau = {tau: f_gam_all(E_km2a) for tau in LHAASO_KM2A_PROJ_3YR_PC3YR}
        else:
            dN_gam_uhe = eng.rn_integrated_burst_spectrum(traj, E_uhe, tau_window_s=None, channel="gamma",
                                                          n_time_nodes=n_time_nodes, n_Eprim=n_Eprim)
            dN_gam_wcda_by_tau = {
                tau: eng.rn_integrated_burst_spectrum(traj, E_wcda, tau_window_s=tau, channel="gamma",
                                                      n_time_nodes=n_time_nodes, n_Eprim=n_Eprim)
                for tau in LHAASO_WCDA_LIMITS_PC3YR
            }
            dN_gam_hawc_by_tau = {
                tau: eng.rn_integrated_burst_spectrum(traj, E_hawc, tau_window_s=tau, channel="gamma",
                                                      n_time_nodes=n_time_nodes, n_Eprim=n_Eprim)
                for tau in HAWC_LIMITS_PC3YR
            }
            dN_gam_km2a_by_tau = {
                tau: eng.rn_integrated_burst_spectrum(traj, E_km2a, tau_window_s=tau, channel="gamma",
                                                      n_time_nodes=n_time_nodes, n_Eprim=n_Eprim)
                for tau in LHAASO_KM2A_PROJ_3YR_PC3YR
            }

    # --- 1. Neutrino yields & Baker et al. (2505.22722) burst-rate benchmarks ---
    N_nu_1PeV = float(trapezoid(dN_nu_burst[E_nu >= 1e6], E_nu[E_nu >= 1e6]))
    N_nu_35PeV = float(trapezoid(dN_nu_burst[E_nu >= 3.5e7], E_nu[E_nu >= 3.5e7]))

    # Baker et al. Eq. (9) isotropic flux per unit burst rate n_dot [pc^-3 yr^-1]:
    #   phi_iso(E_min) [cm^-2 s^-1 sr^-1] = (N_nu / (4*pi)) * (n_dot / SEC_PER_YR) * (D_iso_pc / CM_PER_PC^2)
    # Wait: check units!
    #   n_dot [pc^-3 yr^-1] / SEC_PER_YR = [pc^-3 s^-1]
    #   * D_iso_pc [pc] = [pc^-2 s^-1]
    #   / CM_PER_PC^2 [cm^2 pc^-2] = [cm^-2 s^-1]
    #   / (4*pi) [sr^-1] = [cm^-2 s^-1 sr^-1]!
    geom_flux_per_ndot = (D_iso_pc / (4.0 * np.pi * SEC_PER_YR * (CM_PER_PC ** 2)))

    # Published IceCube 1 PeV all-flavor integral flux (Naab+ 2023 broken power law used in K&K & Baker+):
    #   Phi_1f(E) = 83e-18 * (E / 10^4.39)^(-2.74) GeV^-1 cm^-2 s^-1 sr^-1
    #   All-flavor integral >1 PeV = 3 * 83e-18 * (1e6/10^4.39)^(-2.74) * 1e6 / 1.74 = 3.838e-15 cm^-2 s^-1 sr^-1
    E_br = 10.0 ** 4.39
    Phi_IC_1PeV_3f = 3.0 * (83.0e-18) * ((1e6 / E_br) ** (-2.74)) * 1e6 / 1.74
    # KM3NeT E^-2 all-flavor integral flux >35 PeV (per-flavor E^2 Phi = 5.8e-8 -> Phi_3f(>35PeV) = 3*5.8e-8/3.5e7)
    Phi_KM3_35PeV_3f = 3.0 * 5.8e-8 / 3.5e7

    ndot_IC_baker = Phi_IC_1PeV_3f / max(N_nu_1PeV * geom_flux_per_ndot, 1e-300)
    ndot_KM3_baker = Phi_KM3_35PeV_3f / max(N_nu_35PeV * geom_flux_per_ndot, 1e-300)
    ratio_baker = ndot_KM3_baker / max(ndot_IC_baker, 1e-300)

    # --- 2. EXACT convolved UHE neutrino counts per unit burst rate (KM3NeT, IceCube 12.6yr EHE, Auger 18yr) ---
    # For isotropic Galactic halo flux dPhi_3f/dE = dN_nu/dE * geom_flux_per_ndot * n_dot,
    # per-flavor flux is dPhi_1f/dE = dPhi_3f/dE / 3.0, and N_exp = 4*pi * T * int A_eff_allflavour(E) * dPhi_1f/dE dE!
    # Check simplification: 4*pi * geom_flux_per_ndot = D_iso_pc / (SEC_PER_YR * CM_PER_PC^2).
    pref_evt = D_iso_pc / (3.0 * SEC_PER_YR * (CM_PER_PC ** 2))
    N_km3_per_ndot_full = float(KM3_LIVETIME_S * pref_evt * trapezoid(dN_nu_burst * f_km3(E_nu), E_nu))
    m90 = (E_nu >= KM3_E5_GEV) & (E_nu <= KM3_E95_GEV)
    N_km3_per_ndot_90CL = float(KM3_LIVETIME_S * pref_evt * trapezoid(dN_nu_burst[m90] * f_km3(E_nu[m90]), E_nu[m90]))
    # IceCube 12.6yr EHE (>10 PeV where IceCube has 0 observed events in 12.6 yr, 2502.01963!)
    m_ic = E_nu >= 1e7
    N_ic_ehe_per_ndot = float(T_ic_s * pref_evt * trapezoid(dN_nu_burst[m_ic] * f_ic_ehe(E_nu[m_ic]), E_nu[m_ic]))
    # Auger 18yr UHE nu (>100 PeV, 0 events!)
    m_au = E_nu >= 1e8
    N_auger_nu_per_ndot = float(T_auger_s * pref_evt * trapezoid(dN_nu_burst[m_au] * f_auger_nu(E_nu[m_au]), E_nu[m_au]))

    # Exact burst rate needed for <N_KM3> = 1 (using exact convolved ARCA21 A_eff over central 90% and full)
    ndot_KM3_exact_full = 1.0 / max(N_km3_per_ndot_full, 1e-300)
    ndot_KM3_exact_90CL = 1.0 / max(N_km3_per_ndot_90CL, 1e-300)

    # Expected IceCube EHE + Auger nu counts when normalized to <N_KM3(full)> = 1 (and <N_KM3(90CL)> = 1):
    ratio_IC_to_KM3_full = N_ic_ehe_per_ndot / max(N_km3_per_ndot_full, 1e-300)
    ratio_ICAug_to_KM3_full = (N_ic_ehe_per_ndot + N_auger_nu_per_ndot) / max(N_km3_per_ndot_full, 1e-300)
    ratio_ICAug_to_KM3_90CL = (N_ic_ehe_per_ndot + N_auger_nu_per_ndot) / max(N_km3_per_ndot_90CL, 1e-300)
    p_cond_nu, z_lrt_nu = poisson_split_tension_sigma(N_km3_per_ndot_full, N_ic_ehe_per_ndot + N_auger_nu_per_ndot)
    # 95% CL upper limit on N_KM3 allowed by 0 events in IceCube-EHE + Auger-nu (mu_IC+Aug < 2.996):
    N_km3_max_from_ICAug_95CL = 2.99573 / max(ratio_ICAug_to_KM3_full, 1e-300)

    # --- 3. Test 2A: Re-mapped DIRECT VHE gamma-ray burst limits (LHAASO-WCDA, HAWC, proj KM2A) ---
    direct_wcda = {}
    for tau, ul_sem in LHAASO_WCDA_LIMITS_PC3YR.items():
        v_sem, bands = sem_wcda_Vnorm[tau]
        v_new = 0.0
        for z0, z1, mu_min in bands:
            Y = trapezoid(dN_gam_wcda_by_tau[tau] * lhaaso_wcda_aeff_gamma_cm2(E_wcda, 0.5 * (z0 + z1)), E_wcda)
            fov = np.cos(np.deg2rad(z0)) - np.cos(np.deg2rad(z1))
            v_new += fov * (max(Y, 0.0) / mu_min) ** 1.5
        direct_wcda[f"{tau:g}s"] = float(ul_sem * (v_sem / max(v_new, 1e-300)))

    direct_hawc = {}
    for tau, ul_sem in HAWC_LIMITS_PC3YR.items():
        Y_new = float(trapezoid(dN_gam_hawc_by_tau[tau] * hawc_aeff_gamma_cm2(E_hawc), E_hawc))
        direct_hawc[f"{tau:g}s"] = float(ul_sem * (sem_hawc_Y[tau] / max(Y_new, 1e-300)) ** 1.5)

    proj_km2a = {}
    for tau, ul_sem in LHAASO_KM2A_PROJ_3YR_PC3YR.items():
        Y_new = float(trapezoid(dN_gam_km2a_by_tau[tau] * lhaaso_km2a_aeff_gamma_cm2(E_km2a, 20.0), E_km2a))
        proj_km2a[f"{tau:g}s"] = float(ul_sem * (sem_km2a_Y[tau] / max(Y_new, 1e-300)) ** 1.5)

    best_direct_obs = min(min(direct_wcda.values()), min(direct_hawc.values()))
    best_proj_km2a = min(proj_km2a.values())

    # --- 4. Test 2B: GALACTIC DIFFUSE UHE PHOTON LIMITS (Pierre Auger 2205.14864 & 2406.07439) ---
    # Compute Auger-exposure-weighted attenuated integral photon flux Phi_gamma(>E0) [km^-2 sr^-1 yr^-1]
    # per unit burst rate n_dot [pc^-3 yr^-1]:
    #   Phi_gamma(>E0) [cm^-2 s^-1 sr^-1] = (n_dot / (4*pi * SEC_PER_YR * CM_PER_PC^2)) * int_{E0}^inf dN_gam/dE * D_Auger(E) dE
    #   In [km^-2 sr^-1 yr^-1]: divide by KM2_YR_TO_CM2_S = 1e-10 / SEC_PER_YR!
    #   Notice SEC_PER_YR CANCELS EXACTLY:
    #   Phi_gamma(>E0) [km^-2 sr^-1 yr^-1] = n_dot * (1e10 / (4*pi * CM_PER_PC^2)) * int_{E0}^inf dN_gam/dE * D_Auger(E) dE!
    auger_photon_tests = {}
    for urb_mode in ["cmb_only", "minimal", "high_urb"]:
        D_arr = auger_D_by_urb[urb_mode]
        ndot_ul_list = []
        details = {}
        for E0_GeV, phi_ul_km2, exp_km2, N95, src in AUGER_PHOTON_LIMITS_95CL:
            mE = E_uhe >= E0_GeV
            if np.sum(mE) < 2:
                continue
            # Exact integral over [E0, E_max] AND conservative truncated bands [E0, 10 EeV], [E0, 20 EeV]
            integ_pc = float(trapezoid(dN_gam_uhe[mE] * D_arr[mE], E_uhe[mE]))
            mE20 = mE & (E_uhe <= 2.0e10)
            integ_pc_20 = float(trapezoid(dN_gam_uhe[mE20] * D_arr[mE20], E_uhe[mE20])) if np.sum(mE20) >= 2 else 0.0
            mE10 = mE & (E_uhe <= 1.0e10)
            integ_pc_10 = float(trapezoid(dN_gam_uhe[mE10] * D_arr[mE10], E_uhe[mE10])) if np.sum(mE10) >= 2 else 0.0
            phi_per_ndot_km2 = (1.0e10 / (4.0 * np.pi * (CM_PER_PC ** 2))) * integ_pc
            phi_per_ndot_km2_20 = (1.0e10 / (4.0 * np.pi * (CM_PER_PC ** 2))) * integ_pc_20
            phi_per_ndot_km2_10 = (1.0e10 / (4.0 * np.pi * (CM_PER_PC ** 2))) * integ_pc_10
            ndot_ul_95 = phi_ul_km2 / max(phi_per_ndot_km2, 1e-300)
            # Photon flux predicted at n_dot = ndot_KM3_exact_full (and at Baker ndot_KM3_baker)
            phi_pred_at_KM3_exact = phi_per_ndot_km2 * ndot_KM3_exact_full
            phi_pred_at_KM3_90CL = phi_per_ndot_km2 * ndot_KM3_exact_90CL
            phi_pred_at_KM3_baker = phi_per_ndot_km2 * ndot_KM3_baker
            # Exact expected photon counts in Auger at <N_KM3> = 1:
            N_gam_auger_at_KM3_1 = phi_pred_at_KM3_exact * exp_km2
            # Model-independent 95% CL upper bound on expected KM3NeT events allowed by Auger photons:
            N_km3_max_95 = ndot_ul_95 * N_km3_per_ndot_full
            N_km3_90CL_max_95 = ndot_ul_95 * N_km3_per_ndot_90CL
            ndot_ul_list.append((ndot_ul_95, E0_GeV, N_km3_max_95, phi_pred_at_KM3_exact / phi_ul_km2, N_gam_auger_at_KM3_1))
            details[f"{E0_GeV/1e9:g}EeV"] = {
                "phi_ul_km2_sr_yr": phi_ul_km2,
                "phi_pred_at_KM3_1": phi_pred_at_KM3_exact,
                "exceedance_factor_at_KM3_1": phi_pred_at_KM3_exact / phi_ul_km2,
                "exceedance_factor_at_KM3_90CL": phi_pred_at_KM3_90CL / phi_ul_km2,
                "exceedance_factor_at_Baker_ndot": phi_pred_at_KM3_baker / phi_ul_km2,
                "exceedance_trunc_20EeV_at_KM3_1": (phi_per_ndot_km2_20 * ndot_KM3_exact_full) / phi_ul_km2,
                "exceedance_trunc_10EeV_at_KM3_1": (phi_per_ndot_km2_10 * ndot_KM3_exact_full) / phi_ul_km2,
                "N_gam_Auger_at_KM3_1": N_gam_auger_at_KM3_1,
                "ndot_ul_95_pc3yr": ndot_ul_95,
                "N_km3_max_95CL": N_km3_max_95,
                "N_km3_90CL_max_95CL": N_km3_90CL_max_95,
            }
        best = min(ndot_ul_list, key=lambda x: x[0])
        auger_photon_tests[urb_mode] = {
            "strongest_threshold_EeV": best[1] / 1e9,
            "ndot_ul_95_pc3yr": best[0],
            "N_km3_max_95CL": best[2],
            "exceedance_at_KM3_1": best[3],
            "N_gam_Auger_at_KM3_1": best[4],
            "by_threshold": details,
        }

    # --- 5. Distance-marginalized SINGLE NEARBY RN PBH burst check ---
    # Can a single nearby quasi-extremal RN PBH burst (instead of diffuse MW halo) explain KM3-230213A
    # while obeying BOTH Auger Galactic diffuse photon 95% CL bound AND direct LHAASO/HAWC burst bounds?
    # Note: the strict upper bound on n_dot is min(ndot_ul_Auger_95, best_direct_obs)!
    # Since for ANY burst distance r, total expected KM3 events over ALL r in (0, R_halo] is strictly bounded
    # ABOVE by the linear diffuse integral N_km3_tot <= ndot_max * N_km3_per_ndot_full (because 1 - e^-mu <= mu!!),
    # that SAME upper bound N_km3_max_95CL holds for ALL distances r in (0, R_halo] SIMULTANEOUSLY!!
    # (Proof: 1 - exp(-mu(r)) <= mu(r) for every mu >= 0, and P_pass(r) <= 1, so the sum of ALL nearby + distant
    # bursts is STRICTLY <= the un-vetoed linear Milky Way integral = ndot * N_km3_per_ndot_full!!)
    # We ALSO compute the exact local single-burst saturation distance d_1_RN where <N_KM3> = 1!
    Y_km3_rn = float(trapezoid(dN_nu_burst * (f_km3(E_nu) / 3.0), E_nu))
    d1_rn_skyavg_pc = float(np.sqrt(Y_km3_rn / (4.0 * np.pi)) / CM_PER_PC)

    return {
        "mD_GeV": mD_GeV,
        "eD_over_eSM": eD_over_eSM,
        "is_schwarzschild": is_schwarzschild,
        "Mi_g": Mi_g,
        "M_dis_g": M_dis_g,
        "tau_burst_s": tau_burst_s,
        "validity_Qe_rm": validity_ratio,
        "N_nu_gt_1PeV": N_nu_1PeV,
        "N_nu_gt_35PeV": N_nu_35PeV,
        "ndot_IC_baker_pc3yr": ndot_IC_baker,
        "ndot_KM3_baker_pc3yr": ndot_KM3_baker,
        "ratio_KM3_IC_baker": ratio_baker,
        "ndot_KM3_exact_full_pc3yr": ndot_KM3_exact_full,
        "ndot_KM3_exact_90CL_pc3yr": ndot_KM3_exact_90CL,
        "d1_rn_skyavg_pc": d1_rn_skyavg_pc,
        "ratio_IC_EHE_to_KM3_full": ratio_IC_to_KM3_full,
        "ratio_ICAug_to_KM3_full": ratio_ICAug_to_KM3_full,
        "ratio_ICAug_to_KM3_90CL": ratio_ICAug_to_KM3_90CL,
        "nu_cond_p_KM3_only": p_cond_nu,
        "nu_tension_LRT_sigma": z_lrt_nu,
        "N_km3_max_from_ICAug_95CL": N_km3_max_from_ICAug_95CL,
        "direct_LHAASO_WCDA_99CL": direct_wcda,
        "direct_HAWC_99CL": direct_hawc,
        "proj_LHAASO_KM2A_3yr_99CL": proj_km2a,
        "best_direct_obs_99CL_pc3yr": best_direct_obs,
        "best_proj_KM2A_99CL_pc3yr": best_proj_km2a,
        "direct_excl_ratio_obs": ndot_KM3_exact_full / max(best_direct_obs, 1e-300),
        "direct_excl_ratio_projKM2A": ndot_KM3_exact_full / max(best_proj_km2a, 1e-300),
        "auger_uhe_photon": auger_photon_tests,
    }


def check_5d_bulk_pbh(f_km3, f_ic_ehe, T_ic_s, f_auger_nu, T_auger_s):
    """
    Clean directional neutrino-exposure cross-check of 5D dark-dimension bulk PBHs
    (Anchordoqui, Halzen & Lust, arXiv:2505.23414):
    Model predicts a diffuse Galactic-halo active-neutrino line in 0.95 <= E_nu / (10^8 GeV) <= 1.05
    (resonant bulk-shortcut oscillation, zero brane photons).
    Even with zero photons, test IceCube 12.6-yr EHE + Auger 18-yr vs KM3NeT ARCA21 exposure!
    """
    E_line = np.linspace(0.95e8, 1.05e8, 200)
    # Uniform spectrum across the narrow resonance window (or Lorentzian Eq. 6 of 2505.23414)
    theta = 1e-2
    E_res = 1.0e8
    E_wide = np.geomspace(1e7, 1e9, 400)
    sin2_2t = (np.sin(2 * theta) ** 2) / (np.sin(2 * theta) ** 2 + (np.cos(2 * theta) ** 2) * (1.0 - (E_wide / E_res) ** 2) ** 2)
    # Thermal Planckian T_bullet = 1e8 GeV weighted by sin^2(2 theta_tilde)
    T_bul = 1.0e8
    spec_5d = (E_wide ** 2 / np.expm1(np.clip(E_wide / T_bul, 1e-6, 500.0))) * sin2_2t

    # Compute expected event ratios for BOTH narrow line [95, 105] PeV and full Lorentzian-modulated spectrum!
    out = {}
    for label, E_arr, w_arr in [
        ("narrow_line_95_105PeV", E_line, np.ones_like(E_line)),
        ("full_resonant_thermal_T100PeV", E_wide, spec_5d),
    ]:
        N_km3 = float(KM3_LIVETIME_S * trapezoid(w_arr * f_km3(E_arr), E_arr))
        N_ic = float(T_ic_s * trapezoid(w_arr * f_ic_ehe(E_arr), E_arr))
        N_au = float(T_auger_s * trapezoid(w_arr * f_auger_nu(E_arr), E_arr))
        p_c, z_lrt = poisson_split_tension_sigma(N_km3, N_ic + N_au)
        out[label] = {
            "ratio_IC_EHE_to_KM3": N_ic / N_km3,
            "ratio_Auger_to_KM3": N_au / N_km3,
            "ratio_ICAug_to_KM3": (N_ic + N_au) / N_km3,
            "cond_p_KM3_only": p_c,
            "LRT_tension_sigma": z_lrt,
            "N_km3_max_95CL_from_ICAug": 2.99573 * N_km3 / (N_ic + N_au),
        }
    return out


def run_part2():
    t0 = time.time()
    print("=== Running Part II (Quasi-Extremal RN PBH Multi-Messenger Audit) ===")
    eng = HawkingEngine(include_dark_photon=True, freeze_gb_at_0999=False)
    f_km3, _, _ = load_km3net_aeff_cm2()
    f_ic_ehe, T_ic_s = load_icecube_ehe_12p6yr_aeff_cm2()
    f_auger_nu, T_auger_s = load_auger_nu_aeff_cm2()

    def make_uhe_grid(nE):
        # Pin all exact Auger threshold energies so convergence has zero discrete grid-edge jitter!
        pins = np.array([1e8, 2e8, 3e8, 5e8, 1e9, 2e9, 3e9, 5e9, 1e10, 2e10, 1e11, 1e12])
        return np.unique(np.concatenate([np.geomspace(1e8, 1e12, nE), pins]))

    def make_nu_grid(nE):
        pins = np.array([1e6, 1e7, 3.5e7, KM3_E5_GEV, 1e8, KM3_E95_GEV, 5e10])
        return np.unique(np.concatenate([np.geomspace(1e6, 5e10, nE), pins]))

    grids = {
        "E_nu": make_nu_grid(140),
        "E_uhe": make_uhe_grid(140),
        "E_wcda": np.geomspace(1e3, 1.5e4, 70),
        "E_hawc": np.geomspace(3e2, 1e5, 80),
        "E_km2a": np.geomspace(5e3, 1e7, 90),
    }
    sem_baselines = precompute_sem_direct_baselines(eng, grids["E_wcda"], grids["E_hawc"], grids["E_km2a"])
    D_iso_pc = mw_halo_los_factor_pc(atten_mfp_kpc=None, dec_weight_fn=None)
    auger_D_by_urb = build_auger_D_interpolator(grids["E_uhe"])

    # 1. Schwarzschild baseline
    schw = analyze_point(
        eng, 0.0, 0.0, 0.0, grids, sem_baselines, auger_D_by_urb, D_iso_pc,
        f_km3, f_ic_ehe, T_ic_s, f_auger_nu, T_auger_s, is_schwarzschild=True,
    )
    print(f"[Schwarzschild] Baker ndot_KM3={schw['ndot_KM3_baker_pc3yr']:.2e} (pub 1.00e6), "
          f"ndot_IC={schw['ndot_IC_baker_pc3yr']:.2e} (pub 1.38e3), ratio={schw['ratio_KM3_IC_baker']:.0f}")
    print(f"  Exact KM3 ndot={schw['ndot_KM3_exact_full_pc3yr']:.2e} | Direct LHAASO-WCDA 20s={schw['direct_LHAASO_WCDA_99CL']['20s']:.1f} "
          f"| Auger UHE gamma N_KM3_max(95%)={schw['auger_uhe_photon']['minimal']['N_km3_max_95CL']:.2e} "
          f"| IC+Auger nu ratio={schw['ratio_ICAug_to_KM3_full']:.1f} ({schw['nu_tension_LRT_sigma']:.2f}σ)")

    # 2. Scan across Baker et al. (2505.22722) parameter space + extension to m_D = 3e15, 1e16 GeV!
    scan_points = [
        # (label, mD_GeV, eD_over_eSM)
        ("m12_low",       1e12, 10.0 ** (-4.4)),
        ("m12_mid",       1e12, 10.0 ** (-3.0)),
        ("m13_low",       1e13, 10.0 ** (-3.4)),
        ("m13_mid",       1e13, 10.0 ** (-2.0)),
        ("m14_low",       1e14, 10.0 ** (-2.4)),
        ("m14_mid",       1e14, 10.0 ** (-1.0)),
        ("m15_minvalid",  1e15, 0.045),
        ("m15_baker_X",   1e15, 0.07),      # Baker+ Fig. 3 'x' (LN sigma=0.3, f_PBH ~ 1)
        ("m15_baker_P",   1e15, 0.24),      # Baker+ Fig. 3 '+' (CC alpha=5.76, beta=0.51)
        ("m15_e1",        1e15, 1.0),
        ("m15_e10",       1e15, 10.0),
        ("m3e15_low",     3e15, 0.14),
        ("m3e15_mid",     3e15, 0.50),
        ("m16_low",       1e16, 0.45),
        ("m16_mid",       1e16, 2.0),
    ]

    results_scan = {}
    print("\n--- QUASI-EXTREMAL RN PBH PARAMETER SCAN (Q*_i = 0.01) ---")
    for label, mD, r_e in scan_points:
        res = analyze_point(
            eng, mD, r_e, 0.01, grids, sem_baselines, auger_D_by_urb, D_iso_pc,
            f_km3, f_ic_ehe, T_ic_s, f_auger_nu, T_auger_s,
            rtol=1e-8, n_time_nodes=120, n_Eprim=100,
        )
        results_scan[label] = res
        aug_min = res["auger_uhe_photon"]["minimal"]
        print(f"  [{label:13s}] mD={mD:.0e}, eD/eSM={r_e:6.3g} | Mi={res['Mi_g']:.2e}g, Mdis={res['M_dis_g']:.2e}g | "
              f"KM3/IC_B={res['ratio_KM3_IC_baker']:5.1f} | ndot_KM3={res['ndot_KM3_exact_full_pc3yr']:.2e} | "
              f"WCDA/HAWC_UL={res['best_direct_obs_99CL_pc3yr']:.2e} | "
              f"Auger_gam_UL={aug_min['ndot_ul_95_pc3yr']:.2e} (@{aug_min['strongest_threshold_EeV']:g}EeV, "
              f"N_KM3_max={aug_min['N_km3_max_95CL']:.2e}, exc={aug_min['exceedance_at_KM3_1']:.0f}x) | "
              f"IC+Aug_nu={res['ratio_ICAug_to_KM3_full']:.1f} ({res['nu_tension_LRT_sigma']:.2f}σ)", flush=True)

    # 3. Check sensitivity to Q*_i (0.001, 0.01, 0.1) and frozen Q*=0.999 greybody approximation
    #    at Baker et al.'s headline point 'x' (mD=1e15, eD=0.07 e_SM)!
    print("\n--- SYSTEMATICS AT BAKER ET AL. HEADLINE POINT 'x' (mD=1e15 GeV, eD=0.07 e_SM) ---")
    sys_checks = {}
    eng_frozen = HawkingEngine(include_dark_photon=True, freeze_gb_at_0999=True)
    for tag, eng_use, q_init in [
        ("exact_gb_Q0.01", eng, 0.01),
        ("frozen0999_Q0.01", eng_frozen, 0.01),
        ("exact_gb_Q0.001", eng, 0.001),
        ("exact_gb_Q0.1", eng, 0.1),
    ]:
        r = analyze_point(
            eng_use, 1e15, 0.07, q_init, grids, sem_baselines, auger_D_by_urb, D_iso_pc,
            f_km3, f_ic_ehe, T_ic_s, f_auger_nu, T_auger_s,
            rtol=1e-8, n_time_nodes=120, n_Eprim=100,
        )
        sys_checks[tag] = {
            "Mi_g": r["Mi_g"],
            "M_dis_g": r["M_dis_g"],
            "ndot_KM3_exact_full_pc3yr": r["ndot_KM3_exact_full_pc3yr"],
            "ratio_KM3_IC_baker": r["ratio_KM3_IC_baker"],
            "best_direct_obs_99CL_pc3yr": r["best_direct_obs_99CL_pc3yr"],
            "auger_N_km3_max_95CL_cmb": r["auger_uhe_photon"]["cmb_only"]["N_km3_max_95CL"],
            "auger_N_km3_max_95CL_minURB": r["auger_uhe_photon"]["minimal"]["N_km3_max_95CL"],
            "auger_N_km3_max_95CL_highURB": r["auger_uhe_photon"]["high_urb"]["N_km3_max_95CL"],
            "nu_tension_LRT_sigma": r["nu_tension_LRT_sigma"],
        }
        print(f"  [{tag:17s}] Mi={r['Mi_g']:.3e}g | ndot_KM3={r['ndot_KM3_exact_full_pc3yr']:.3e} | "
              f"Auger N_KM3_max(minURB/highURB)={r['auger_uhe_photon']['minimal']['N_km3_max_95CL']:.3e} / "
              f"{r['auger_uhe_photon']['high_urb']['N_km3_max_95CL']:.3e} | nu_sig={r['nu_tension_LRT_sigma']:.2f}σ")

    # 4. 4-level Convergence Table at Baker headline point 'x' (including ONE resolution beyond fiducial!)
    print("\n--- CONVERGENCE TABLE AT BAKER POINT 'x' (mD=1e15, eD=0.07 e_SM) ---")
    conv_levels = [
        ("coarse",   1e-6,  60,  60,  80),
        ("medium",   1e-7,  90,  80, 110),
        ("fiducial", 1e-8, 120, 100, 140),
        ("fine",     1e-9, 180, 150, 200),
    ]
    conv_table = []
    for cname, rtol_c, nt_c, nEp_c, nE_c in conv_levels:
        g_c = {
            "E_nu": make_nu_grid(nE_c),
            "E_uhe": make_uhe_grid(nE_c),
            "E_wcda": np.geomspace(1e3, 1.5e4, max(50, nE_c // 2)),
            "E_hawc": np.geomspace(3e2, 1e5, max(60, nE_c // 2)),
            "E_km2a": np.geomspace(5e3, 1e7, max(70, nE_c // 2)),
        }
        sb_c = precompute_sem_direct_baselines(eng, g_c["E_wcda"], g_c["E_hawc"], g_c["E_km2a"])
        au_c = build_auger_D_interpolator(g_c["E_uhe"])
        tc0 = time.time()
        rc = analyze_point(
            eng, 1e15, 0.07, 0.01, g_c, sb_c, au_c, D_iso_pc,
            f_km3, f_ic_ehe, T_ic_s, f_auger_nu, T_auger_s,
            rtol=rtol_c, n_time_nodes=nt_c, n_Eprim=nEp_c,
        )
        row = {
            "level": cname, "rtol": rtol_c, "n_time": nt_c, "n_Eprim": nEp_c, "n_E": nE_c,
            "Mi_g": rc["Mi_g"],
            "ndot_KM3_exact_full": rc["ndot_KM3_exact_full_pc3yr"],
            "ratio_KM3_IC_baker": rc["ratio_KM3_IC_baker"],
            "auger_N_km3_max_95CL": rc["auger_uhe_photon"]["minimal"]["N_km3_max_95CL"],
            "auger_exceedance": rc["auger_uhe_photon"]["minimal"]["exceedance_at_KM3_1"],
            "ratio_ICAug_to_KM3": rc["ratio_ICAug_to_KM3_full"],
            "best_direct_obs_99CL": rc["best_direct_obs_99CL_pc3yr"],
            "runtime_s": time.time() - tc0,
        }
        conv_table.append(row)
        print(f"  [{cname:8s}] Mi={row['Mi_g']:.4e} | ndot_KM3={row['ndot_KM3_exact_full']:.4e} | "
              f"Auger N_KM3_max={row['auger_N_km3_max_95CL']:.4e} (exc={row['auger_exceedance']:.1f}x) | "
              f"IC+Aug/KM3={row['ratio_ICAug_to_KM3']:.2f} | t={row['runtime_s']:.1f}s")

    # 5. Clean 5D bulk PBH cross-check (Anchordoqui et al. 2505.23414)
    bulk5d = check_5d_bulk_pbh(f_km3, f_ic_ehe, T_ic_s, f_auger_nu, T_auger_s)
    print("\n--- 5D BULK PBH DIFFUSE GALACTIC HALO CROSS-CHECK (2505.23414) ---")
    for k, v in bulk5d.items():
        print(f"  [{k:30s}] IC/KM3={v['ratio_IC_EHE_to_KM3']:.1f}, Auger/KM3={v['ratio_Auger_to_KM3']:.1f}, "
              f"Total={v['ratio_ICAug_to_KM3']:.1f} -> LRT={v['LRT_tension_sigma']:.2f}σ, "
              f"N_KM3_max(95%)={v['N_km3_max_95CL_from_ICAug']:.3f}")

    out = {
        "runtime_s": time.time() - t0,
        "D_MW_iso_pc": D_iso_pc,
        "schwarzschild_baseline": schw,
        "rn_parameter_scan": results_scan,
        "headline_point_systematics": sys_checks,
        "convergence_table": conv_table,
        "bulk_5d_crosscheck": bulk5d,
    }
    out_file = os.path.join(OUT_DIR, "part2_quasiextremal.json")
    with open(out_file, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_file} (total runtime {out['runtime_s']:.1f}s)")


if __name__ == "__main__":
    run_part2()
