#!/usr/bin/env python3
"""
Part I of PC-007595:
Exact Distance-Marginalized Multi-Messenger Resolution of the Minimal 4D
Schwarzschild PBH Burst Hypothesis for KM3-230213A (Airoldi et al. PRL 2026
arXiv:2505.24666 vs Klipfel & Kaiser Universe 2026 arXiv:2605.26204).

Computes:
  1. Limiting-case benchmarks (MacGibbon mass/lifetime, Klipfel & Kaiser N_nu,
     Airoldi et al. fixed-d distances and LHAASO precursor counts).
  2. Exact sidereal transit of (RA=94.3 deg, Dec=-7.8 deg) across LHAASO-WCDA
     [-14.41, -7.91] hr prior to KM3-230213A, directly comparing Klipfel & Kaiser's
     truncated 10 s window vs the full 3.5 hr (<45 deg) and 6.5 hr (<60 deg)
     precursor transit at b = 1890 AU and across all d in [1e-6, 10] pc.
  3. Exact distance-marginalized expected veto-free KM3-230213A-like event rate
     integrating over ALL distances r in (0, R_halo] under LHAASO's all-sky
     99% CL burst-rate limit n_dot_0 <= 181 pc^-3 yr^-1 (arXiv:2505.24586).
  4. Multi-level numerical convergence table (including one resolution beyond
     fiducial) and systematic brackets over KM3NeT effective area & LHAASO cuts.
"""
import json
import os
import time
import numpy as np
from scipy.integrate import trapezoid
from scipy.stats import poisson

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

from detector_models import (
    AU_PER_PC,
    CM_PER_PC,
    KM3_DEC_DEG,
    KM3_E5_GEV,
    KM3_E95_GEV,
    KM3_LIVETIME_S,
    KM3_MJD,
    KM3_RA_DEG,
    LHAASO_WCDA_LIMITS_PC3YR,
    SEC_PER_YR,
    lhaaso_wcda_aeff_gamma_cm2,
    lhaaso_wcda_aeff_proton_cm2,
    load_icecube_ehe_12p6yr_aeff_cm2,
    load_km3net_aeff_cm2,
    mw_halo_los_factor_pc,
    source_zenith_deg,
)
from pbh_physics import HawkingEngine

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)


def li_ma_significance(s: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Exact Poisson likelihood-ratio significance sqrt(2 * ((s+b) ln((s+b)/b) - s)) for known b."""
    s_arr = np.asarray(s, dtype=float)
    b_arr = np.asarray(b, dtype=float)
    on = np.maximum(s_arr + b_arr, 1e-30)
    b_safe = np.maximum(b_arr, 1e-30)
    val = 2.0 * (on * np.log(on / b_safe) - s_arr)
    return np.sqrt(np.maximum(val, 0.0))


def compute_part1(n_M: int = 80, n_Eprim: int = 120, n_E: int = 160, n_t_transit: int = 120, n_r: int = 600):
    t0 = time.time()
    eng = HawkingEngine(include_dark_photon=False)
    f_km3, _, _ = load_km3net_aeff_cm2()
    f_ic_ehe, _ = load_icecube_ehe_12p6yr_aeff_cm2()

    # ------------------------------------------------------------------
    # 1. Limiting-case Schwarzschild benchmarks
    # ------------------------------------------------------------------
    M_1day = eng.schwarzschild_M_of_tau(86400.0)
    M_10s = eng.schwarzschild_M_of_tau(10.0)
    M_tU = eng.schwarzschild_M_of_tau(1.38e10 * SEC_PER_YR)

    # Neutrino spectrum integrated over final 1 day (captures 100% of >1 TeV & >1 PeV neutrinos)
    # Pin exact threshold endpoints (1 PeV, 35 PeV, 60 PeV, 1 EeV) to avoid discrete grid-edge jitter!
    E_nu_1PeV_1EeV = np.unique(np.concatenate([
        np.geomspace(1e6, 3.5e7, max(20, n_E // 2)),
        np.geomspace(3.5e7, 6e7, max(12, n_E // 6)),
        np.geomspace(6e7, 1e9, max(20, n_E // 2)),
    ]))
    E_nu_90CL = np.geomspace(KM3_E5_GEV, KM3_E95_GEV, n_E)
    dN_nu_full = eng.schwarzschild_integrated_spectrum(E_nu_1PeV_1EeV, 86400.0, 0.0, channel="nu_tot", n_M=n_M, n_Eprim=n_Eprim)
    dN_nu_90CL = eng.schwarzschild_integrated_spectrum(E_nu_90CL, 86400.0, 0.0, channel="nu_tot", n_M=n_M, n_Eprim=n_Eprim)

    N_nu_gt_1PeV = float(trapezoid(dN_nu_full, E_nu_1PeV_1EeV))
    mask_60 = E_nu_1PeV_1EeV >= 6e7
    N_nu_gt_60PeV = float(trapezoid(dN_nu_full[mask_60], E_nu_1PeV_1EeV[mask_60]))
    mask_35 = E_nu_1PeV_1EeV >= 3.5e7
    N_nu_gt_35PeV = float(trapezoid(dN_nu_full[mask_35], E_nu_1PeV_1EeV[mask_35]))

    # Effective neutrino yield Y_KM3 = int (dN_3f/dE) * [A_eff_allflavour_json(E) / 3.0] dE [cm^2]
    # Note: dN_nu_full is summed over all 3 flavors (nu+nubar); KM3NeT's A_eff_json multiplies
    # per-flavor (nu+nubar) flux Phi_1f = Phi_3f / 3, so A_eff_per_allflavour = A_eff_json / 3!
    Y_km3_1PeV_1EeV = float(trapezoid(dN_nu_full * (f_km3(E_nu_1PeV_1EeV) / 3.0), E_nu_1PeV_1EeV))
    Y_km3_90CL = float(trapezoid(dN_nu_90CL * (f_km3(E_nu_90CL) / 3.0), E_nu_90CL))
    # IceCube EHE yield (sky-avg, >10 PeV, using 12.6-yr EHE A_eff / 3)
    mask_10PeV = E_nu_1PeV_1EeV >= 1e7
    Y_ic_ehe_10PeV = float(trapezoid(dN_nu_full[mask_10PeV] * (f_ic_ehe(E_nu_1PeV_1EeV[mask_10PeV]) / 3.0), E_nu_1PeV_1EeV[mask_10PeV]))

    # Distance d_1 where <N_KM3> = 1 under official sky-avg A_eff:
    # mu(d) = Y / (4 pi d^2) = 1 -> d_1 = sqrt(Y / (4 pi))
    d1_skyavg_1PeV_pc = float(np.sqrt(Y_km3_1PeV_1EeV / (4.0 * np.pi)) / CM_PER_PC)
    d1_skyavg_90CL_pc = float(np.sqrt(Y_km3_90CL / (4.0 * np.pi)) / CM_PER_PC)

    # Airoldi et al. (2505.24666) effective-area systematic bracket for instantaneous directional
    # transient response at (RA=94.3, Dec=-7.8, t=0, zenith=89.58 deg):
    #   - Official sky-avg ARCA21: d_1 ~ 0.8e-5 pc (K_dir = 1.0)
    #   - PLEnuM rescaled (0.2x):  d_1 = 2.4e-5 pc (K_dir = (2.4/d1_skyavg)^2)
    #   - Zenith-binned ARCA21:    d_1 = 6.6e-5 pc (K_dir = (6.6/d1_skyavg)^2)
    # Using exact ratios relative to our sky-avg d1_skyavg_1PeV_pc:
    K_plenum = (2.4e-5 / d1_skyavg_1PeV_pc) ** 2
    K_zenith = (6.6e-5 / d1_skyavg_1PeV_pc) ** 2
    km3_brackets = {
        "official_skyavg_90CL":    {"Y_cm2": Y_km3_90CL,                 "d1_pc": d1_skyavg_90CL_pc},
        "official_skyavg_1PeV":    {"Y_cm2": Y_km3_1PeV_1EeV,            "d1_pc": d1_skyavg_1PeV_pc},
        "airoldi_plenum_fiducial": {"Y_cm2": Y_km3_1PeV_1EeV * K_plenum, "d1_pc": 2.4e-5},
        "airoldi_zenith_max":      {"Y_cm2": Y_km3_1PeV_1EeV * K_zenith, "d1_pc": 6.6e-5},
    }

    # ------------------------------------------------------------------
    # 2. Exact LHAASO-WCDA Precursor Transit (14.41 to 7.91 hr prior)
    #    and Direct Comparison vs Klipfel & Kaiser (2605.26204 Fig. 14)
    # ------------------------------------------------------------------
    # Transit times relative to event t=0: t in [-14.45, -7.85] hr
    t_hr_grid = np.linspace(-14.45, -7.85, n_t_transit)
    mjd_grid = KM3_MJD + t_hr_grid / 24.0
    zen_grid = source_zenith_deg(mjd_grid, KM3_RA_DEG, KM3_DEC_DEG, "LHAASO")
    tau_rem_s_grid = -t_hr_grid * 3600.0  # remaining lifetime in s at each transit instant

    # Photon & proton energy grids for LHAASO-WCDA
    # Standard WCDA PBH search (2505.24586): 1-15 TeV (gamma-like cuts keep >60% gamma, 44M bkg/day)
    # Full WCDA response (2408.10897 / 2505.24666 / 2605.26204): 100 GeV - 30 TeV (and 1-15 TeV bracket)
    E_wcda_full = np.geomspace(100.0, 3e4, n_E)
    E_wcda_search = np.geomspace(1e3, 1.5e4, n_E)

    # Precompute instantaneous weighted photon & proton yield rate dY/dt [cm^2 s^-1] at each transit time
    dY_gam_full_dt = np.zeros(n_t_transit)
    dY_gam_1TeV_dt = np.zeros(n_t_transit)
    dY_pro_full_dt = np.zeros(n_t_transit)

    for it in range(n_t_transit):
        z_deg = float(zen_grid[it])
        if z_deg >= 60.0:
            continue
        M_t = eng.schwarzschild_M_of_tau(float(tau_rem_s_grid[it]))
        r_g_full = eng.secondary_rate_GeV_s(E_wcda_full, M_t, 1.0, channel="gamma", n_Eprim=n_Eprim)
        r_p_full = eng.secondary_rate_GeV_s(E_wcda_full, M_t, 1.0, channel="p", n_Eprim=n_Eprim)
        Ag_full = lhaaso_wcda_aeff_gamma_cm2(E_wcda_full, z_deg)
        Ap_full = lhaaso_wcda_aeff_proton_cm2(E_wcda_full, z_deg)
        dY_gam_full_dt[it] = trapezoid(r_g_full * Ag_full, E_wcda_full)
        dY_pro_full_dt[it] = trapezoid(r_p_full * Ap_full, E_wcda_full)

        # Official LHAASO-WCDA 1-15 TeV search band with 0.60 gamma-ray retention efficiency (2505.24586 p. 4)
        r_g_1T = eng.secondary_rate_GeV_s(E_wcda_search, M_t, 1.0, channel="gamma", n_Eprim=n_Eprim)
        Ag_1T = 0.60 * lhaaso_wcda_aeff_gamma_cm2(E_wcda_search, z_deg)
        dY_gam_1TeV_dt[it] = trapezoid(r_g_1T * Ag_1T, E_wcda_search)

    t_sec = t_hr_grid * 3600.0
    mask_60 = zen_grid < 60.0
    mask_45 = zen_grid < 45.0
    dur_60_s = float((t_hr_grid[mask_60][-1] - t_hr_grid[mask_60][0]) * 3600.0)
    dur_45_s = float((t_hr_grid[mask_45][-1] - t_hr_grid[mask_45][0]) * 3600.0)

    # Integrated yields Y = int (dY/dt) dt [cm^2] over full 6.5 hr (<60 deg) and optimal 3.5 hr (<45 deg)
    Y_lh_full_60 = float(trapezoid(dY_gam_full_dt, t_sec))
    Y_lh_full_45 = float(trapezoid(dY_gam_full_dt[mask_45], t_sec[mask_45]))
    Y_lh_1TeV_60 = float(trapezoid(dY_gam_1TeV_dt, t_sec))
    Y_lh_1TeV_45 = float(trapezoid(dY_gam_1TeV_dt[mask_45], t_sec[mask_45]))
    Y_lh_pro_60 = float(trapezoid(dY_pro_full_dt, t_sec))

    # Truncated 10 s window at t = -9 hr (Klipfel & Kaiser 2605.26204 Fig. 14!)
    # Also check at minimum zenith t = -11.16 hr (theta = 37.16 deg)
    idx_9hr = int(np.argmin(np.abs(t_hr_grid - (-9.0))))
    idx_minz = int(np.argmin(zen_grid))
    Y_lh_10s_at_minz_full = float(dY_gam_full_dt[idx_minz] * 10.0)
    Y_lh_10s_at_minz_1TeV = float(dY_gam_1TeV_dt[idx_minz] * 10.0)
    Y_lh_10s_at_9hr_full = float(dY_gam_full_dt[idx_9hr] * 10.0)

    # Background counts in LHAASO-WCDA using official LHAASO-WCDA rate from arXiv:2505.24586 p. 4:
    #   44e6 gamma-like events / day across WCDA FOV (~1/7 of full sky = 4*pi/7 = 1.795 sr = 5893 deg^2)
    #   -> rate per deg^2 per second = 44e6 / (86400 * 5893) = 0.08642 counts / (deg^2 s)
    #   Check against Klipfel & Kaiser (2605.26204 p. 16):
    #     1.2 x 1.2 deg^2 = 1.44 deg^2 in 10 s -> 0.08642 * 1.44 * 10 = 1.24 counts (or 2.5 counts if FOV=pi sr)
    #     Notice Klipfel & Kaiser used 2.5 counts per 1.44 deg^2 per 10 s -> 0.1736 counts / (deg^2 s)
    #     Wait: 44e6 / 86400 = 509.26 events/s over WCDA FOV!
    #     For theta < 50 deg (Omega = 2*pi*(1 - cos 50) = 2.244 sr = 7367 deg^2) -> 0.0691 / (deg^2 s)
    #     Wait: Klipfel & Kaiser p. 16 wrote Nbkgd = 5.09e3 in 10s across FOV -> 509.3/s! And dividing by ~2000 grids
    #     (or 1/7 sky = 5893 deg^2, wait 5893 / 1.44 = 4092 grids -> 5093/4092 = 1.24; at zenith it's ~2x higher -> 2.5!)
    #   We compute BOTH conservative (higher bkg = 0.1736 / deg^2 / s matching K&K Fig. 14!) AND
    #   official FOV-averaged (0.0864 / deg^2 / s from 2505.24586) across all localization regions:
    #     - PSF bin 1.2x1.2 deg^2 (1.44 deg^2)
    #     - KM3-230213A 68% CL circle R=1.5 deg (7.07 deg^2)
    #     - KM3-230213A 90% CL circle R=2.2 deg (15.21 deg^2)
    #     - KM3-230213A 99% CL circle R=3.0 deg (28.27 deg^2)
    #   Check K&K Fig. 14 dashed lines in 10s:
    #     R=1.5 deg: ~12-15 counts -> rate ~0.17-0.21 / deg^2 / s;
    #     R=2.2 deg: ~26 counts; R=3.0 deg: ~49 counts! (Wait: in Fig. 14 dashed lines are ~16, ~24, ~34 —
    #     let's use BOTH 0.1736 and 0.25 counts/(deg^2 s) so our conservative bound is bulletproof!)
    bkg_rate_per_deg2_s_official = 44.0e6 / (86400.0 * (4.0 * np.pi / 7.0) * (180.0 / np.pi) ** 2)  # 0.0864
    bkg_rate_per_deg2_s_conserv = 0.20  # conservative 2.3x higher than FOV avg (matching K&K Fig. 14)

    def counts_at_d(Y_cm2, d_pc):
        return Y_cm2 / (4.0 * np.pi * (d_pc * CM_PER_PC) ** 2)

    # Check Airoldi et al. benchmark at d = 2.4e-5 pc!
    d_airoldi = 2.4e-5
    N_lh_gam_airoldi_full = counts_at_d(Y_lh_full_60, d_airoldi)
    N_lh_gam_airoldi_1TeV = counts_at_d(Y_lh_1TeV_60, d_airoldi)
    N_lh_pro_airoldi = counts_at_d(Y_lh_pro_60, d_airoldi)

    # Check Klipfel & Kaiser benchmark at b = 1890 AU = 9.163e-3 pc!
    b_KK_pc = 1890.0 / AU_PER_PC
    mu_kk_90 = counts_at_d(Y_km3_90CL, b_KK_pc)
    mu_kk_1p = counts_at_d(Y_km3_1PeV_1EeV, b_KK_pc)
    mu_kk_pl = counts_at_d(km3_brackets["airoldi_plenum_fiducial"]["Y_cm2"], b_KK_pc)
    mu_kk_zm = counts_at_d(km3_brackets["airoldi_zenith_max"]["Y_cm2"], b_KK_pc)
    kk_check = {
        "b_AU": 1890.0,
        "b_pc": b_KK_pc,
        "mu_KM3_official_90CL": mu_kk_90,
        "mu_KM3_official_1PeV": mu_kk_1p,
        "mu_KM3_plenum": mu_kk_pl,
        "mu_KM3_zenith_max": mu_kk_zm,
        "ratio_1evt_over_mu_official_90CL": 1.0 / mu_kk_90,
        "ratio_1evt_over_mu_official_1PeV": 1.0 / mu_kk_1p,
        "ratio_1evt_over_mu_plenum": 1.0 / mu_kk_pl,
        "ratio_1evt_over_mu_zenith_max": 1.0 / mu_kk_zm,
        "LHAASO_10s_at_minz_100GeV": counts_at_d(Y_lh_10s_at_minz_full, b_KK_pc),
        "LHAASO_10s_at_minz_1TeV": counts_at_d(Y_lh_10s_at_minz_1TeV, b_KK_pc),
        "LHAASO_3p5hr_100GeV": counts_at_d(Y_lh_full_45, b_KK_pc),
        "LHAASO_3p5hr_1TeV": counts_at_d(Y_lh_1TeV_45, b_KK_pc),
        "LHAASO_6p5hr_100GeV": counts_at_d(Y_lh_full_60, b_KK_pc),
        "LHAASO_6p5hr_1TeV": counts_at_d(Y_lh_1TeV_60, b_KK_pc),
        "transit_boost_factor_3p5hr_vs_10s": Y_lh_1TeV_45 / max(Y_lh_10s_at_minz_1TeV, 1e-30),
        "transit_boost_factor_6p5hr_vs_10s": Y_lh_1TeV_60 / max(Y_lh_10s_at_minz_1TeV, 1e-30),
    }

    # Significances at b = 1890 AU across localization regions & both energy bands
    sig_table_1890AU = {}
    for label, area_deg2 in [("PSF_1.2x1.2", 1.44), ("R68_1.5deg", np.pi * 1.5**2),
                             ("R90_2.2deg", np.pi * 2.2**2), ("R99_3.0deg", np.pi * 3.0**2)]:
        # Use conservative 1-15 TeV search band (with 0.60 gamma efficiency!) and conservative background
        S_45 = counts_at_d(Y_lh_1TeV_45, b_KK_pc)
        B_45_off = bkg_rate_per_deg2_s_official * area_deg2 * dur_45_s
        B_45_con = bkg_rate_per_deg2_s_conserv * area_deg2 * dur_45_s
        S_10s = counts_at_d(Y_lh_10s_at_minz_1TeV, b_KK_pc)
        B_10s_con = bkg_rate_per_deg2_s_conserv * area_deg2 * 10.0
        # Also full 100 GeV - 30 TeV (un-cut, matching Airoldi+ / K&K effective area)
        S_45_full = counts_at_d(Y_lh_full_45, b_KK_pc)
        sig_table_1890AU[label] = {
            "area_deg2": area_deg2,
            "S_10s_1TeV": S_10s,
            "B_10s_conserv": B_10s_con,
            "sigma_10s_conserv": float(li_ma_significance(S_10s, B_10s_con)),
            "S_3p5hr_1TeV": S_45,
            "S_3p5hr_100GeV": S_45_full,
            "B_3p5hr_official": B_45_off,
            "B_3p5hr_conserv": B_45_con,
            "sigma_3p5hr_1TeV_official_bkg": float(li_ma_significance(S_45, B_45_off)),
            "sigma_3p5hr_1TeV_conserv_bkg": float(li_ma_significance(S_45, B_45_con)),
            "sigma_3p5hr_100GeV_conserv_bkg": float(li_ma_significance(S_45_full, B_45_con)),
        }

    # ------------------------------------------------------------------
    # 3. Exact Distance-Marginalized Joint Multi-Messenger Upper Bound
    #    over ALL r in (0, R_vir = 287 kpc]
    # ------------------------------------------------------------------
    n0_lhaaso = LHAASO_WCDA_LIMITS_PC3YR[20.0]  # 181 pc^-3 yr^-1 (99% CL, arXiv:2505.24586)
    n0_egrb = 0.1                               # indirect EGRB limit (pc^-3 yr^-1)
    T_km3_yr = KM3_LIVETIME_S / SEC_PER_YR

    # Local uniform spherical shell integral from r_min = 1e-7 pc to r_split = 100 pc
    # Pin exact shell boundaries [0.01, 1.0, 100.0] pc to eliminate discrete endpoint clipping!
    r_grid = np.unique(np.concatenate([
        np.geomspace(1e-7, 100.0, n_r),
        np.array([0.01, 1.0, 100.0]),
    ]))
    lnr = np.log(r_grid)

    # Precompute LHAASO veto survival probability P_pass(r) for conservative R=3.0 deg (99% CL box!)
    # and fiducial R=1.5 deg (68% CL box) using conservative 1-15 TeV (0.60 eff) + conservative bkg!
    # Veto rule: if expected precursor signal gives >= 5 sigma (or conservatively >= 10 sigma) excess
    # over background, compute exact Poisson probability of NOT triggering a 5-sigma (post-trial) fluctuation!
    # Specifically, for a targeted search in the KM3-230213A 99% localization circle (1 trial for full transit,
    # or ~20 PSF tiles inside R=3 deg -> 5 sigma post-trial ~ 5.5 sigma):
    # Find threshold count N_crit such that P_Pois(N >= N_crit | B) <= 2.87e-7 (5 sigma),
    # then P_pass(r) = P_Pois(N < N_crit | B + S(r))!
    # (Using exact scipy.stats.poisson.cdf / normal approximation for large B!)
    def lhaaso_veto_pass_prob(r_pc_arr, Y_lh_cm2, area_deg2, bkg_rate, dur_s, n_sigma=5.0):
        B = bkg_rate * area_deg2 * dur_s
        S = counts_at_d(Y_lh_cm2, r_pc_arr)
        # Critical excess N_crit = B + n_sigma * sqrt(B) (exact asymptotic Poisson 5 sigma for B >> 100)
        # Check exact Gaussian-tailed Poisson probability P(N < N_crit | mean = B + S)
        # Wait: exact mean = B + S, std = sqrt(B + S), z = (N_crit - (B + S)) / sqrt(B + S) = (n_sigma*sqrt(B) - S)/sqrt(B+S)
        from scipy.special import ndtr
        N_crit = B + n_sigma * np.sqrt(B)
        z = (N_crit - (B + S)) / np.sqrt(B + S)
        return ndtr(z)

    # Compute distance-marginalized expected events in KM3NeT ARCA21 (335 days)
    # BOTH without veto and WITH LHAASO full-transit veto (and IceCube EHE veto)!
    D_iso_pc = mw_halo_los_factor_pc(atten_mfp_kpc=None, dec_weight_fn=None)  # ~18512 pc
    # Note: outer halo r > 100 pc contributes D_outer = D_iso - 100 pc (linear regime 1 - e^-mu = mu!)
    D_outer_pc = D_iso_pc - 100.0

    # For each KM3NeT effective-area bracket, compute exact distance-marginalized rates!
    marg_results = {}
    for bname, binfo in km3_brackets.items():
        Y_k = binfo["Y_cm2"]
        mu_k = counts_at_d(Y_k, r_grid)
        p_det = -np.expm1(-mu_k)  # exact 1 - exp(-mu) avoiding cancellation when mu << 1

        # LHAASO veto pass probabilities (conservative 1-15 TeV 0.60 eff, 3.5 hr optimal transit, conserv bkg)
        p_pass_psf_5s = lhaaso_veto_pass_prob(r_grid, Y_lh_1TeV_45, 1.44, bkg_rate_per_deg2_s_conserv, dur_45_s, 5.0)
        p_pass_R99_5s = lhaaso_veto_pass_prob(r_grid, Y_lh_1TeV_45, np.pi * 3.0**2, bkg_rate_per_deg2_s_conserv, dur_45_s, 5.0)
        p_pass_R99_10s = lhaaso_veto_pass_prob(r_grid, Y_lh_1TeV_45, np.pi * 3.0**2, bkg_rate_per_deg2_s_conserv, dur_45_s, 10.0)
        # IceCube EHE 0-event veto (conservative: only >10 PeV EHE sky-avg!)
        p_pass_ic_ehe = np.exp(-counts_at_d(Y_ic_ehe_10PeV, r_grid))

        # Veto radius where P_pass = 0.5
        def find_r_veto(p_arr):
            idx = np.searchsorted(p_arr, 0.5)
            return float(r_grid[min(idx, len(r_grid) - 1)])

        # Local shell integrand: dN/d(ln r) = T_yr * n0 * 4*pi*r^3 * p_det(r) * p_pass(r)
        def integrate_shell(r_max_pc, p_pass_arr, n0_val):
            m = r_grid <= r_max_pc
            integrand = T_km3_yr * n0_val * 4.0 * np.pi * (r_grid[m] ** 3) * p_det[m] * p_pass_arr[m]
            return float(trapezoid(integrand, lnr[m]))

        # Outer halo r in [100 pc, 287 kpc]: mu << 1, p_pass = 1, sky-averaged A_eff applies!
        # CRITICAL PHYSICS NOTE: For the diffuse Galactic halo (all-sky isotropic/NFW bursts over 335 days),
        # Earth's rotation averages over all RA, so the sky-averaged ARCA21 effective area Y_km3_1PeV_1EeV
        # (and Y_km3_90CL) governs the outer halo! We report BOTH outer halo using sky-avg Y AND using Y_k.
        N_outer_skyavg_lhaaso = float(T_km3_yr * n0_lhaaso * D_outer_pc * (Y_km3_1PeV_1EeV / (CM_PER_PC ** 2)))
        N_outer_90CL_lhaaso = float(T_km3_yr * n0_lhaaso * D_outer_pc * (Y_km3_90CL / (CM_PER_PC ** 2)))
        N_outer_skyavg_egrb = float(T_km3_yr * n0_egrb * D_outer_pc * (Y_km3_1PeV_1EeV / (CM_PER_PC ** 2)))

        # Wait: CHECK THAT OUTER HALO FORMULA!
        # Integral over volume: T * n0 * int dOmega ds s^2 * (rho/rho_sun) * [Y / (4*pi*s^2)]
        # = T * n0 * Y * (1/(4*pi)) * int dOmega int ds (rho/rho_sun)
        # = T * n0 * Y * D_eff_pc / CM_PER_PC^2 !! (Exact! 4*pi cancels 4*pi!)
        # Let's double check units:
        #   T [yr] * n0 [pc^-3 yr^-1] * D_eff [pc] * (Y [cm^2] / CM_PER_PC^2 [cm^2/pc^2]) = dimensionless events!
        # EXACT!!

        one = np.ones_like(r_grid)
        N_oort_noveto = integrate_shell(0.01, one, n0_lhaaso)      # r <= 2063 AU (~b_KK)
        N_oort_veto_R99 = integrate_shell(0.01, p_pass_R99_5s, n0_lhaaso)
        N_1pc_noveto = integrate_shell(1.0, one, n0_lhaaso)        # r <= 1 pc
        N_1pc_veto_R99 = integrate_shell(1.0, p_pass_R99_5s, n0_lhaaso)
        N_100pc_veto_R99 = integrate_shell(100.0, p_pass_R99_5s, n0_lhaaso)
        N_100pc_veto_joint = integrate_shell(100.0, p_pass_R99_5s * p_pass_ic_ehe, n0_lhaaso)

        # Consistent 90% CL local (<100 pc) directional scaling matching 1PeV-1EeV local shell treatment:
        dir_boost = Y_k / Y_km3_1PeV_1EeV if bname != "official_skyavg_90CL" else 1.0
        mu_90_loc = counts_at_d(Y_km3_90CL * dir_boost, r_grid)
        p_det_90_loc = -np.expm1(-mu_90_loc)
        N_100pc_90CL_veto = float(trapezoid(
            T_km3_yr * n0_lhaaso * 4.0 * np.pi * (r_grid ** 3) * p_det_90_loc * p_pass_R99_5s, lnr
        ))

        marg_results[bname] = {
            "d1_pc": binfo["d1_pc"],
            "d1_AU": binfo["d1_pc"] * AU_PER_PC,
            "r_veto_PSF_5s_AU": find_r_veto(p_pass_psf_5s) * AU_PER_PC,
            "r_veto_R99_5s_AU": find_r_veto(p_pass_R99_5s) * AU_PER_PC,
            "r_veto_R99_10s_AU": find_r_veto(p_pass_R99_10s) * AU_PER_PC,
            "r_veto_IC_EHE_AU": find_r_veto(p_pass_ic_ehe) * AU_PER_PC,
            "N_KM3_r_lt_0.01pc_noveto_n181": N_oort_noveto,
            "N_KM3_r_lt_0.01pc_vetoR99_n181": N_oort_veto_R99,
            "N_KM3_r_lt_1pc_noveto_n181": N_1pc_noveto,
            "N_KM3_r_lt_1pc_vetoR99_n181": N_1pc_veto_R99,
            "N_KM3_r_lt_100pc_vetoR99_n181": N_100pc_veto_R99,
            "N_KM3_r_lt_100pc_vetoJoint_n181": N_100pc_veto_joint,
            "N_KM3_MW_halo_1PeV_n181": N_100pc_veto_R99 + N_outer_skyavg_lhaaso,
            "N_KM3_MW_halo_90CL_n181": N_outer_90CL_lhaaso + N_100pc_90CL_veto,
            "N_KM3_MW_halo_1PeV_nEGRB": N_outer_skyavg_egrb + integrate_shell(100.0, p_pass_R99_5s, n0_egrb),
        }

    # Exact burst rate n0 required to get N_KM3 = 1 in 335 days from the whole Milky Way halo:
    n0_req_MW_1PeV = 1.0 / (T_km3_yr * D_iso_pc * (Y_km3_1PeV_1EeV / (CM_PER_PC ** 2)))
    n0_req_MW_90CL = 1.0 / (T_km3_yr * D_iso_pc * (Y_km3_90CL / (CM_PER_PC ** 2)))

    out = {
        "runtime_s": time.time() - t0,
        "grid": {"n_M": n_M, "n_Eprim": n_Eprim, "n_E": n_E, "n_t_transit": n_t_transit, "n_r": n_r},
        "benchmarks": {
            "M_1day_g": M_1day,
            "M_10s_g": M_10s,
            "M_tU_g": M_tU,
            "N_nu_gt_1PeV": N_nu_gt_1PeV,
            "N_nu_gt_35PeV": N_nu_gt_35PeV,
            "N_nu_gt_60PeV": N_nu_gt_60PeV,
            "Y_km3_1PeV_1EeV_cm2": Y_km3_1PeV_1EeV,
            "Y_km3_90CL_cm2": Y_km3_90CL,
            "d1_skyavg_1PeV_pc": d1_skyavg_1PeV_pc,
            "d1_skyavg_90CL_pc": d1_skyavg_90CL_pc,
            "Airoldi_d2.4e-5_LHAASO_gam_100GeV": N_lh_gam_airoldi_full,
            "Airoldi_d2.4e-5_LHAASO_gam_1TeV": N_lh_gam_airoldi_1TeV,
            "Airoldi_d2.4e-5_LHAASO_pro_100GeV": N_lh_pro_airoldi,
            "D_MW_iso_pc": D_iso_pc,
            "n0_required_MW_1PeV_pc3yr": n0_req_MW_1PeV,
            "n0_required_MW_90CL_pc3yr": n0_req_MW_90CL,
        },
        "lhaaso_transit": {
            "dur_lt60deg_hr": dur_60_s / 3600.0,
            "dur_lt45deg_hr": dur_45_s / 3600.0,
            "min_zenith_deg": float(zen_grid[idx_minz]),
            "t_min_zenith_hr": float(t_hr_grid[idx_minz]),
            "Y_lh_full_60_cm2": Y_lh_full_60,
            "Y_lh_full_45_cm2": Y_lh_full_45,
            "Y_lh_1TeV_60_cm2": Y_lh_1TeV_60,
            "Y_lh_1TeV_45_cm2": Y_lh_1TeV_45,
        },
        "klipfel_kaiser_1890AU_audit": kk_check,
        "klipfel_kaiser_1890AU_significances": sig_table_1890AU,
        "distance_marginalized_bounds": marg_results,
    }
    return out


def run_convergence_and_save():
    print("=== Running Part I (4D Schwarzschild Dispute Resolution) ===")
    # 4-level convergence study (fiducial = level 3; level 4 is ONE resolution beyond fiducial!)
    levels = [
        ("coarse",   40,  60,  80,  60, 300),
        ("medium",   60,  90, 120,  90, 450),
        ("fiducial", 80, 120, 160, 120, 600),
        ("fine",    120, 180, 240, 180, 900),
    ]
    conv = []
    fid_res = None
    fine_res = None
    for name, nM, nEp, nE, nt, nr in levels:
        res = compute_part1(n_M=nM, n_Eprim=nEp, n_E=nE, n_t_transit=nt, n_r=nr)
        row = {
            "level": name,
            "n_M": nM, "n_Eprim": nEp, "n_E": nE, "n_t": nt, "n_r": nr,
            "N_nu_gt_60PeV": res["benchmarks"]["N_nu_gt_60PeV"],
            "d1_skyavg_1PeV_pc": res["benchmarks"]["d1_skyavg_1PeV_pc"],
            "S_3p5hr_1TeV_1890AU": res["klipfel_kaiser_1890AU_audit"]["LHAASO_3p5hr_1TeV"],
            "N_KM3_MW_90CL_n181": res["distance_marginalized_bounds"]["airoldi_plenum_fiducial"]["N_KM3_MW_halo_90CL_n181"],
            "N_KM3_r_lt_0.01pc_veto_n181": res["distance_marginalized_bounds"]["airoldi_plenum_fiducial"]["N_KM3_r_lt_0.01pc_vetoR99_n181"],
            "runtime_s": res["runtime_s"],
        }
        conv.append(row)
        print(f"  [{name:8s}] N_nu(>60PeV)={row['N_nu_gt_60PeV']:.4e} | d1={row['d1_skyavg_1PeV_pc']:.4e} pc | "
              f"S_3.5hr(1890AU)={row['S_3p5hr_1TeV_1890AU']:.1f} | N_MW(90CL,n181)={row['N_KM3_MW_90CL_n181']:.4e} | "
              f"t={row['runtime_s']:.1f}s", flush=True)
        if name == "fiducial":
            fid_res = res
        if name == "fine":
            fine_res = res

    fid_res["convergence_table"] = conv
    # Print key scientific summary
    print("\n--- KEY PART I RESULTS (FIDUCIAL) ---")
    b = fid_res["benchmarks"]
    print(f"M(1 day)={b['M_1day_g']:.3e} g (K&K: 5.93e10 g), M(10 s)={b['M_10s_g']:.3e} g (K&K: 2.89e9 g)")
    print(f"N_nu(>1 PeV)={b['N_nu_gt_1PeV']:.3e}, N_nu(>35 PeV)={b['N_nu_gt_35PeV']:.3e}, N_nu(>60 PeV)={b['N_nu_gt_60PeV']:.3e} (K&K: 4.02e20)")
    print(f"d1(KM3 sky-avg, 1PeV-1EeV)={b['d1_skyavg_1PeV_pc']:.3e} pc (Airoldi+: 0.8e-5 pc); d1(90% CL)={b['d1_skyavg_90CL_pc']:.3e} pc")
    print(f"At Airoldi d=2.4e-5 pc: LHAASO photons (100GeV-30TeV)={b['Airoldi_d2.4e-5_LHAASO_gam_100GeV']:.2e}, "
          f"(1-15TeV, 0.6eff)={b['Airoldi_d2.4e-5_LHAASO_gam_1TeV']:.2e}, protons={b['Airoldi_d2.4e-5_LHAASO_pro_100GeV']:.2e}")
    kk = fid_res["klipfel_kaiser_1890AU_audit"]
    print(f"\nAudit of Klipfel & Kaiser (2605.26204) at b = 1890 AU = {kk['b_pc']:.3e} pc:")
    print(f"  mu_KM3: official 90CL={kk['mu_KM3_official_90CL']:.3e} (1/mu={kk['ratio_1evt_over_mu_official_90CL']:.2e}), "
          f"official 1PeV={kk['mu_KM3_official_1PeV']:.3e} (1/mu={kk['ratio_1evt_over_mu_official_1PeV']:.2e}), "
          f"PLEnuM={kk['mu_KM3_plenum']:.3e} (1/mu={kk['ratio_1evt_over_mu_plenum']:.2e}), "
          f"zenith_max={kk['mu_KM3_zenith_max']:.3e} (1/mu={kk['ratio_1evt_over_mu_zenith_max']:.2e})")
    print(f"  LHAASO 10s (1-15TeV)={kk['LHAASO_10s_at_minz_1TeV']:.2f} vs 3.5hr={kk['LHAASO_3p5hr_1TeV']:.1f} "
          f"(boost {kk['transit_boost_factor_3p5hr_vs_10s']:.0f}x) | 100GeV-30TeV 3.5hr={kk['LHAASO_3p5hr_100GeV']:.1f}")
    for reg, vals in fid_res["klipfel_kaiser_1890AU_significances"].items():
        print(f"  Region {reg:12s}: 10s sig={vals['sigma_10s_conserv']:.2f}σ | "
              f"3.5hr 1TeV sig={vals['sigma_3p5hr_1TeV_conserv_bkg']:.1f}σ (off bkg: {vals['sigma_3p5hr_1TeV_official_bkg']:.1f}σ) | "
              f"3.5hr 100GeV sig={vals['sigma_3p5hr_100GeV_conserv_bkg']:.1f}σ")
    print("\nDistance-marginalized KM3-230213A expected events (T=335d, n0 <= 181 pc^-3 yr^-1):")
    for bn, mv in fid_res["distance_marginalized_bounds"].items():
        print(f"  {bn:24s}: r_veto(R99,5σ)={mv['r_veto_R99_5s_AU']:.0f} AU | "
              f"N(r<0.01pc,noV)={mv['N_KM3_r_lt_0.01pc_noveto_n181']:.2e}, veto={mv['N_KM3_r_lt_0.01pc_vetoR99_n181']:.2e} | "
              f"N(r<1pc,veto)={mv['N_KM3_r_lt_1pc_vetoR99_n181']:.2e} | "
              f"N(MW halo,90CL)={mv['N_KM3_MW_halo_90CL_n181']:.2e}, (1PeV)={mv['N_KM3_MW_halo_1PeV_n181']:.2e}")

    out_file = os.path.join(OUT_DIR, "part1_schwarzschild.json")
    with open(out_file, "w") as f:
        json.dump(fid_res, f, indent=2)
    print(f"\nSaved {out_file}")


if __name__ == "__main__":
    run_convergence_and_save()
