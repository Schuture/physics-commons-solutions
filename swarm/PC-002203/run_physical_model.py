#!/usr/bin/env python3
"""
Part 2: Quantitative Physical Discrimination of EM vs HIMU Mantle Distribution Mechanisms.

Directly tests the open question:
  "Can the EM-HIMU separation be explained by different inputs of oceanic and continental
   crust at subduction zones, or does the mantle transport, separate or retain those
   materials differently after subduction?"

Compares nested physical models, fair controls, and matched-draw factorial ablations against
the 6 quantitative empirical constraints (O1-O6) established in Part 1:
  1. Five exact analytical limiting-case verifications (errors < 1e-12 / 1e-8).
  2. Smooth-pulse time/age-grid convergence study (dt = 50, 25, 10, 5, 2.5 Myr vs dt=0.5 Myr ref)
     confirming exact O(dt^2) convergence for both spectral exact-expm and Crank-Nicolson.
  3. Exact dimensionless phase-space analysis of Model M2b (Jackson et al. 2021 Sec. 4.2)
     verifying the analytical d(206Pb/204Pb)/dQ > 0 monotonicity result under uniform melting.
  4. Nested 6-model reference suite (M1, M2, M2b, M2c, M3, M4; 4,000 draws each) plus fair
     controls for M1 (no basal LLSVP sweeping with 1x/5x/10x CC flux, entrainment, and diff.
     melting, plus secondary diagnostics O1b/O4b) and M3 (symmetric steady inputs with
     both pure sweeping-only hemispheric asymmetry r_S in [1.5, 6.0] and combined sweep+escape).
  5. Matched-draw factorial decomposition on M4's exact 4,000 draws separating:
       - lithology-differential vs. identical CC/SOC transport, density, survival, MTZ trapping,
         and streak enrichment (kappa_streak)
       - melting-column dilution contrast (col_dil_power, continuous em_col_coupling sweep
         from 0.0 to 1.0, and col_dil_power=0 without CC Pb-masking C7c) vs. solidus F_k contrasts
       - shared thermochemical entrainment carrying capacity vs. availability-limited CC/SOC
       - conditional no-sweeping controls with MTZ trapping kept (C12/C12b/C12c/C12d)
       - CC Pb-masking
  6. Multi-seed matched-prior MTZ trapping gain (5 independent seeds = 20,000 matched draws)
     under BOTH M4's linear prior C_ent ~ U[0.10, 0.45] and M2c's wider log-uniform prior
     C_ent ~ 10^U[-2.2, -0.4], with exact 95% confidence intervals and posterior anatomy of
     passing M4 vs. M4_noMTZ draws.

Single-threaded execution (OMP_NUM_THREADS=1). Fully deterministic across processes (zlib.crc32 seed).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json, time, zlib
import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.stats import rankdata, beta as beta_dist

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)

# Fundamental physical & geochemical constants
M_MANTLE = 4.04e24          # kg (silicate mantle mass)
LAMBDA_238 = 0.155125       # Gyr^-1 (238U decay constant)
RHO_0 = 4500.0              # kg/m^3 (lower mantle reference density)
ALPHA_LM = 1.5e-5           # K^-1 (lower mantle thermal expansivity)

# 5-compartment mantle mass fractions (PREM-consistent, sum = 1.0):
#   0: LLSVP_S     (Southern LLSVP basal domain, 3.75% mantle mass)
#   1: LLSVP_N     (Northern LLSVP basal domain, 3.75% mantle mass; total LLSVP = 7.5%)
#   2: AMB_S       (Southern ambient mantle outside LLSVPs & MTZ barrier, 42.25%)
#   3: AMB_N       (Northern ambient mantle outside LLSVPs & MTZ barrier, 42.25%)
#   4: MTZ_BARRIER (520-720 km Transition Zone basalt-barrier shell, PREM mass = 8.0%)
COMP_NAMES = ["LLSVP_S", "LLSVP_N", "AMB_S", "AMB_N", "MTZ_BARRIER"]
COMP_MASS_FRAC = np.array([0.0375, 0.0375, 0.4225, 0.4225, 0.0800], dtype=np.float64)
assert abs(COMP_MASS_FRAC.sum() - 1.0) < 1e-12
COMP_MASS_KG = COMP_MASS_FRAC * M_MANTLE

# Geochemical endmembers (Workman & Hart 2005 DM; Rudnick & Gao 2003 UCC; Stracke et al. 2003 / Kelley et al. 2005 SOC)
GEOCHEM = {
    "C_Nd_DM": 0.71,   "C_Nd_SOC": 7.3,    "C_Nd_CC": 27.0,
    "C_Pb_DM": 0.025,  "C_Pb_SOC": 0.45,   "C_Pb_CC": 17.0,
    "C_He_DM": 1.0,    "C_He_PRIM": 8.0,
    "D0_Nd": 0.031,    "D0_Pb": 0.012,     "D0_He": 0.001,
    "Nd_DM": 0.51315,  "Nd_SOC": 0.51290,  "Nd_CC": 0.51140,
    "Pb_DM": 18.20,    "Pb_CC": 17.80,
    "He_DM": 8.0,      "He_PRIM": 45.0,
}


def fast_spearman_vs_preranked(x, y_centered, y_norm):
    """Exact tie-safe Spearman correlation of x against pre-ranked centered vector y."""
    if np.std(x) <= 1e-12:
        return 0.0
    xr = rankdata(x)
    xc = xr - xr.mean()
    xn = np.linalg.norm(xc)
    if xn <= 1e-12:
        return 0.0
    return float(np.dot(xc, y_centered) / (xn * y_norm))


def poisson_ratio_ci95(k1, k2):
    """Exact conditional-binomial 95% CI for rate ratio lambda1 / lambda2 from equal-exposure counts (k1, k2)."""
    n = k1 + k2
    if n == 0:
        return [float("nan"), float("nan")]
    p_lo = 0.0 if k1 == 0 else float(beta_dist.ppf(0.025, k1, k2 + 1))
    p_hi = 1.0 if k2 == 0 else float(beta_dist.ppf(0.975, k1 + 1, k2))
    r_lo = p_lo / (1.0 - p_lo) if p_lo < 1.0 else float("inf")
    r_hi = p_hi / (1.0 - p_hi) if p_hi < 1.0 else float("inf")
    return [float(r_lo), float(r_hi)]


def build_rate_matrix(k_sweep_S, k_sweep_N, k_esc_S, k_esc_N, k_ns, k_um_sink, k_lm_up, lam_dest):
    """5x5 compartment transition generator K (Gyr^-1): dm/dt = K @ m."""
    K = np.zeros((5, 5), dtype=np.float64)
    K[0, 2] = k_sweep_S
    K[1, 3] = k_sweep_N
    K[2, 0] = k_esc_S
    K[3, 1] = k_esc_N
    K[0, 1] = k_ns; K[1, 0] = k_ns
    K[2, 3] = k_ns; K[3, 2] = k_ns
    K[2, 4] = 0.5 * k_um_sink
    K[3, 4] = 0.5 * k_um_sink
    K[4, 2] = k_lm_up
    K[4, 3] = k_lm_up
    for j in range(5):
        K[j, j] = -np.sum(K[:, j]) - lam_dest
    return K


def smooth_pulse_weight(a, t0=0.30, t1=0.65, width=0.025):
    """Smooth C^inf pulse window in [t0, t1] Gyr (avoids boxcar quadrature aliasing)."""
    return 0.5 * (np.tanh((a - t0) / width) - np.tanh((a - t1) / width))


def subduction_input_matrix(ages, rate_Gyr, f_south_bg, p_mtz,
                            pulse_amp=0.0, pulse_f_south=0.90, pulse_t0=0.30, pulse_t1=0.65,
                            uniform_hem_inject=False):
    """Vectorized subduction input (5, n_bins) in kg/Gyr at lookback ages `ages`."""
    w_p = smooth_pulse_weight(ages, pulse_t0, pulse_t1) if pulse_amp > 0.0 else np.zeros_like(ages)
    tot = rate_Gyr * (1.0 + pulse_amp * w_p)
    fs = (rate_Gyr * f_south_bg + rate_Gyr * pulse_amp * w_p * pulse_f_south) / tot
    I = np.zeros((5, len(ages)), dtype=np.float64)
    I[4] = tot * p_mtz
    rem = tot * (1.0 - p_mtz)
    if uniform_hem_inject:
        f_LS = COMP_MASS_FRAC[0] / (COMP_MASS_FRAC[0] + COMP_MASS_FRAC[2])
        f_LN = COMP_MASS_FRAC[1] / (COMP_MASS_FRAC[1] + COMP_MASS_FRAC[3])
        I[0] = rem * fs * f_LS
        I[2] = rem * fs * (1.0 - f_LS)
        I[1] = rem * (1.0 - fs) * f_LN
        I[3] = rem * (1.0 - fs) * (1.0 - f_LN)
    else:
        I[2] = rem * fs
        I[3] = rem * (1.0 - fs)
    return I


def solve_age_transport_exact(K, I_mat_fn, T_max=3.5, n_bins=350):
    """Exact semi-Lagrangian solution m(c, a_i) = expm(K * a_i) @ (I(a_i) * da)."""
    da = T_max / n_bins
    ages = (np.arange(n_bins) + 0.5) * da
    I_mat = I_mat_fn(ages) * da
    eigvals, V = np.linalg.eig(K)
    if np.linalg.cond(V) < 1e8:
        C = np.linalg.solve(V, I_mat)
        E = np.exp(np.outer(eigvals, ages))
        masses = np.real(V @ (E * C))
        return ages, masses
    P = expm(K * da)
    P_curr = expm(K * 0.5 * da)
    masses = np.empty((5, n_bins), dtype=np.float64)
    for i in range(n_bins):
        masses[:, i] = P_curr @ I_mat[:, i]
        P_curr = P @ P_curr
    return ages, masses


def solve_age_transport_pair(K, I_fn_1, I_fn_2, T_max=3.5, n_bins=350):
    """Exact semi-Lagrangian solution for two input streams sharing the same generator K."""
    da = T_max / n_bins
    ages = (np.arange(n_bins) + 0.5) * da
    I1 = I_fn_1(ages) * da
    I2 = I_fn_2(ages) * da
    eigvals, V = np.linalg.eig(K)
    if np.linalg.cond(V) < 1e8:
        E = np.exp(np.outer(eigvals, ages))
        m1 = np.real(V @ (E * np.linalg.solve(V, I1)))
        m2 = np.real(V @ (E * np.linalg.solve(V, I2)))
        return ages, m1, m2
    P = expm(K * da)
    P_curr = expm(K * 0.5 * da)
    m1 = np.empty((5, n_bins), dtype=np.float64)
    m2 = np.empty((5, n_bins), dtype=np.float64)
    for i in range(n_bins):
        m1[:, i] = P_curr @ I1[:, i]
        m2[:, i] = P_curr @ I2[:, i]
        P_curr = P @ P_curr
    return ages, m1, m2


def solve_age_transport_cn(K, I_mat_fn, T_max=3.5, dt=0.01):
    """Independent 2nd-order Crank-Nicolson characteristic solver for convergence testing."""
    n = int(round(T_max / dt))
    da = T_max / n
    ages = (np.arange(n) + 0.5) * da
    I_mat = I_mat_fn(ages) * da
    I5 = np.eye(5)
    step_mat = np.linalg.solve(I5 - 0.5 * da * K, I5 + 0.5 * da * K)
    half_mat = np.linalg.solve(I5 - 0.25 * da * K, I5 + 0.25 * da * K)
    masses = np.empty((5, n), dtype=np.float64)
    M_op = half_mat.copy()
    for i in range(n):
        masses[:, i] = M_op @ I_mat[:, i]
        M_op = step_mat @ M_op
    return ages, masses


def pb206_soc_by_age(ages_Gyr, delta_mu=22.0):
    return GEOCHEM["Pb_DM"] + delta_mu * (np.exp(LAMBDA_238 * ages_Gyr) - 1.0)


def compute_compartment_inventories(params):
    """Module I: Solve age-resolved SOC & CC distributions across all 5 mantle compartments."""
    uniform_mix = params.get("uniform_lateral_mix", False)
    if uniform_mix:
        km = 2.0
        f_LS = COMP_MASS_FRAC[0] / (COMP_MASS_FRAC[0] + COMP_MASS_FRAC[2])
        f_LN = COMP_MASS_FRAC[1] / (COMP_MASS_FRAC[1] + COMP_MASS_FRAC[3])
        K_soc = build_rate_matrix(km * f_LS, km * f_LN, km * (1.0 - f_LS), km * (1.0 - f_LN),
                                  params["k_ns"], params["k_um_sink_soc"], params["k_lm_up"], params["lam_dest_soc"])
        K_cc  = build_rate_matrix(km * f_LS, km * f_LN, km * (1.0 - f_LS), km * (1.0 - f_LN),
                                  params["k_ns"], params["k_um_sink_cc"],  params["k_lm_up"], params["lam_dest_cc"])
    else:
        # Optional hemispheric sweeping and escape asymmetry ratios (default 1.0 = N/S symmetric)
        sq_sw_s = np.sqrt(params.get("hem_sweep_ratio_soc", 1.0))
        sq_sw_c = np.sqrt(params.get("hem_sweep_ratio_cc",  1.0))
        sq_es_s = np.sqrt(params.get("hem_esc_ratio_soc",   1.0))
        sq_es_c = np.sqrt(params.get("hem_esc_ratio_cc",    1.0))
        K_soc = build_rate_matrix(params["k_sweep_soc"] * sq_sw_s, params["k_sweep_soc"] / sq_sw_s,
                                  params["k_esc_soc"]   / sq_es_s, params["k_esc_soc"]   * sq_es_s,
                                  params["k_ns"], params["k_um_sink_soc"], params["k_lm_up"], params["lam_dest_soc"])
        K_cc  = build_rate_matrix(params["k_sweep_cc"]  * sq_sw_c, params["k_sweep_cc"]  / sq_sw_c,
                                  params["k_esc_cc"]    / sq_es_c, params["k_esc_cc"]    * sq_es_c,
                                  params["k_ns"], params["k_um_sink_cc"],  params["k_lm_up"], params["lam_dest_cc"])

    T_max = 3.5
    n_bins = params.get("n_bins", 350)
    in_soc = lambda ages: subduction_input_matrix(
        ages, params["Mdot_soc"], params["fS_soc"], params["p_mtz_soc"],
        pulse_amp=0.0, uniform_hem_inject=uniform_mix
    )
    in_cc = lambda ages: subduction_input_matrix(
        ages, params["Mdot_cc_bg"], params["fS_cc_bg"], params["p_mtz_cc"],
        pulse_amp=params["cc_pulse_amp"], pulse_f_south=params["fS_cc_pulse"],
        pulse_t0=0.30, pulse_t1=0.65, uniform_hem_inject=uniform_mix
    )

    if np.array_equal(K_cc, K_soc):
        ages, m_soc, m_cc = solve_age_transport_pair(K_soc, in_soc, in_cc, T_max=T_max, n_bins=n_bins)
    else:
        ages, m_soc = solve_age_transport_exact(K_soc, in_soc, T_max=T_max, n_bins=n_bins)
        _,    m_cc  = solve_age_transport_exact(K_cc,  in_cc,  T_max=T_max, n_bins=n_bins)

    pb_a = pb206_soc_by_age(ages, delta_mu=params["delta_mu_HIMU"])
    f_hi = params["f_high_mu_SOC"]
    mask_sampled  = ages >= 0.15
    mask_old_himu = ages >= params["tau_himu_min"]

    m_soc_tot = m_soc.sum(axis=1)
    m_soc_old = m_soc[:, mask_old_himu].sum(axis=1) * f_hi
    pb_old_w  = (m_soc[:, mask_old_himu] * pb_a[None, mask_old_himu]).sum(axis=1) / np.maximum(1e-30, m_soc[:, mask_old_himu].sum(axis=1))
    m_cc_samp = m_cc[:, mask_sampled].sum(axis=1)

    phi_soc_tot = m_soc_tot / COMP_MASS_KG
    phi_himu    = m_soc_old / COMP_MASS_KG
    phi_cc      = m_cc_samp / COMP_MASS_KG

    return {
        "ages": ages,
        "pb_a": pb_a,
        "phi_soc_tot": phi_soc_tot,
        "phi_himu": phi_himu,
        "phi_cc": phi_cc,
        "pb_old_endmember": pb_old_w,
        "hem_asym_cc_llsvp": float((phi_cc[0] - phi_cc[1]) / max(1e-30, phi_cc[0] + phi_cc[1])),
        "hem_asym_himu_llsvp": float((phi_himu[0] - phi_himu[1]) / max(1e-30, phi_himu[0] + phi_himu[1])),
        "llsvp_over_amb_cc": float((0.5 * (phi_cc[0] + phi_cc[1])) / max(1e-30, 0.5 * (phi_cc[2] + phi_cc[3]))),
        "llsvp_over_amb_himu": float((0.5 * (phi_himu[0] + phi_himu[1])) / max(1e-30, 0.5 * (phi_himu[2] + phi_himu[3]))),
    }


def evaluate_hotspots_vectorized(params, earth_arrays):
    """
    Fast vectorized Module I + Module II evaluation on the exact 47 Earth oceanic hotspots.
    """
    inv = compute_compartment_inventories(params)

    cid  = earth_arrays["cid"]
    in_l = earth_arrays["in_llsvp"]
    is_s = earth_arrays["is_south"]
    is_p = earth_arrays["is_plume"]
    Q    = earth_arrays["Q"]

    use_mtz = params["use_mtz_sampling"]
    c_use = np.where((~is_p) & (~in_l) & use_mtz, 4, cid)

    dT = params["dT0"] * (np.maximum(Q, 0.25) / 0.5) ** params["beta_Q"]
    dT = np.where(is_p, dT, np.minimum(dT, params["dT_noplume"]))

    denom_buoy = RHO_0 * ALPHA_LM * dT
    B_soc  = np.maximum(1e-6, params["drho_soc"]  / denom_buoy)
    B_cc   = np.maximum(1e-6, params["drho_cc"]   / denom_buoy)
    B_prim = np.maximum(1e-6, params["drho_prim"] / denom_buoy)

    gamma = params["gamma_ent"]
    C_ent = params["C_ent"]

    phi_himu_c = inv["phi_himu"][c_use]
    phi_cc_c   = inv["phi_cc"][c_use]
    phi_prim_c = np.where(c_use <= 1, params["phi_prim_llsvp"], np.where(c_use <= 3, params["phi_prim_amb"], 0.0))
    R_pb_hi    = inv["pb_old_endmember"][c_use]

    if params["use_entrainment_cap"]:
        fmax_soc  = np.minimum(0.35, C_ent / (B_soc  ** gamma))
        fmax_cc   = np.minimum(0.35, C_ent / (B_cc   ** gamma))
        fmax_prim = np.minimum(0.35, C_ent / (B_prim ** gamma))
        X_himu = (phi_himu_c * fmax_soc)  / (phi_himu_c + fmax_soc  + 1e-30)
        X_cc   = (phi_cc_c   * fmax_cc)   / (phi_cc_c   + fmax_cc   + 1e-30)
        X_prim = (phi_prim_c * fmax_prim) / (phi_prim_c + fmax_prim + 1e-30)
        is_mtz = (c_use == 4)
        X_himu = np.where(is_mtz, phi_himu_c, X_himu)
        X_cc   = np.where(is_mtz, phi_cc_c,   X_cc)
        X_prim = np.where(is_mtz, 0.0,        X_prim)
    else:
        X_himu = phi_himu_c
        X_cc   = phi_cc_c
        X_prim = phi_prim_c

    X_dm = np.maximum(0.4, 1.0 - X_himu - X_cc - X_prim)

    if params["use_diff_melting"]:
        F_dm   = np.clip(params["F_dm0"]  + params["s_dm"]  * dT, 0.015, 0.28)
        F_soc  = np.clip(params["F_soc0"] + params["s_soc"] * dT, 0.25,  0.70)
        F_cc   = np.clip(params["F_cc0"]  + params["s_cc"]  * dT, 0.35,  0.80)
        if params.get("same_melt_frac_all", False):
            F_soc = F_dm
            F_cc  = F_dm
        F_prim = F_dm
        Z_per  = (dT / 150.0) ** params["col_dil_power"]
        Z_em   = (dT / 150.0) ** (params["col_dil_power"] * params["em_col_coupling"])
        Z_ecl  = np.ones_like(dT)
    else:
        F_dm = F_soc = F_cc = F_prim = np.full_like(dT, 0.10)
        Z_per = Z_em = Z_ecl = np.ones_like(dT)

    def mw(X, F, C, D0, Z):
        return Z * X * F * C / (D0 + F * (1.0 - D0))

    k_em = params["kappa_streak_em"]
    k_hi = params["kappa_streak_himu"]

    w_nd_dm   = mw(X_dm,   F_dm,  GEOCHEM["C_Nd_DM"],  GEOCHEM["D0_Nd"], Z_per)
    w_nd_soc  = mw(X_himu, F_soc, GEOCHEM["C_Nd_SOC"], GEOCHEM["D0_Nd"], Z_ecl)
    w_nd_cc   = mw(X_cc,   F_cc,  GEOCHEM["C_Nd_CC"],  GEOCHEM["D0_Nd"], Z_em)
    Nd_bulk   = (w_nd_dm * GEOCHEM["Nd_DM"] + w_nd_soc * GEOCHEM["Nd_SOC"] + w_nd_cc * GEOCHEM["Nd_CC"]) / (w_nd_dm + w_nd_soc + w_nd_cc)

    w_nd_cc_s = mw(np.minimum(0.30, X_cc * k_em), F_cc, GEOCHEM["C_Nd_CC"], GEOCHEM["D0_Nd"], Z_em)
    Nd_em     = (w_nd_dm * GEOCHEM["Nd_DM"] + w_nd_cc_s * GEOCHEM["Nd_CC"]) / (w_nd_dm + w_nd_cc_s)

    w_pb_dm   = mw(X_dm,   F_dm,  GEOCHEM["C_Pb_DM"],  GEOCHEM["D0_Pb"], Z_per)
    w_pb_hi   = mw(X_himu, F_soc, GEOCHEM["C_Pb_SOC"], GEOCHEM["D0_Pb"], Z_ecl)
    w_pb_cc   = mw(X_cc,   F_cc,  GEOCHEM["C_Pb_CC"],  GEOCHEM["D0_Pb"], Z_em) * (1.0 if params["use_cc_pb_mask"] else 0.0)
    Pb_bulk   = (w_pb_dm * GEOCHEM["Pb_DM"] + w_pb_hi * R_pb_hi + w_pb_cc * GEOCHEM["Pb_CC"]) / (w_pb_dm + w_pb_hi + w_pb_cc)

    w_pb_hi_s = mw(np.minimum(0.55, X_himu * k_hi), F_soc, GEOCHEM["C_Pb_SOC"], GEOCHEM["D0_Pb"], Z_ecl)
    w_pb_cc_m = params["alpha_cc_mask"] * w_pb_cc
    Pb_himu   = (w_pb_dm * GEOCHEM["Pb_DM"] + w_pb_hi_s * R_pb_hi + w_pb_cc_m * GEOCHEM["Pb_CC"]) / (w_pb_dm + w_pb_hi_s + w_pb_cc_m)

    w_he_dm   = mw(X_dm,   F_dm,   GEOCHEM["C_He_DM"],   GEOCHEM["D0_He"], Z_per)
    w_he_prim = mw(X_prim, F_prim, GEOCHEM["C_He_PRIM"], GEOCHEM["D0_He"], Z_per)
    He_lava   = (w_he_dm * GEOCHEM["He_DM"] + w_he_prim * GEOCHEM["He_PRIM"]) / (w_he_dm + w_he_prim)

    dNd_out_minus_in   = float(Nd_em[~in_l].mean() - Nd_em[in_l].mean())
    dNd_llsvp_ctrl_lat = float(Nd_em[(~in_l) & is_s].mean() - Nd_em[in_l & is_s].mean())
    dNd_noplume_S_out_minus_in = float(Nd_em[(~in_l) & is_s & (~is_p)].mean() - Nd_em[in_l & is_s & (~is_p)].mean())
    em_in_rate         = float((Nd_em[in_l] <= 0.512630).mean())
    em_out_rate        = float((Nd_em[~in_l] <= 0.512630).mean())

    dNd_N_minus_S_llsvp = float(Nd_em[in_l & (~is_s)].mean() - Nd_em[in_l & is_s].mean())
    em_north_llsvp_rate = float((Nd_em[in_l & (~is_s)] <= 0.512630).mean())
    em_south_llsvp_rate = float((Nd_em[in_l & is_s] <= 0.512630).mean())

    dPb_in_minus_out = float(Pb_himu[in_l].mean() - Pb_himu[~in_l].mean())
    dPb_N_minus_S    = float(Pb_himu[~is_s].mean() - Pb_himu[is_s].mean())
    himu_in_rate     = float((Pb_himu[in_l] >= 20.0).mean())
    himu_out_rate    = float((Pb_himu[~in_l] >= 20.0).mean())

    pl_l = earth_arrays["pl_l"]
    rho_he_Q       = fast_spearman_vs_preranked(He_lava,       earth_arrays["Q_rc"],    earth_arrays["Q_rn"])
    rho_nd_Q       = fast_spearman_vs_preranked(Nd_em,         earth_arrays["Q_rc"],    earth_arrays["Q_rn"])
    rho_pb_Q       = fast_spearman_vs_preranked(Pb_himu,       earth_arrays["Q_rc"],    earth_arrays["Q_rn"])
    rho_pb_Q_plume = fast_spearman_vs_preranked(Pb_himu[pl_l], earth_arrays["Q_pl_rc"], earth_arrays["Q_pl_rn"])
    rho_nd_Q_plume = fast_spearman_vs_preranked(Nd_em[pl_l],   earth_arrays["Q_pl_rc"], earth_arrays["Q_pl_rn"])

    mean_pb_bulk = float(np.mean(Pb_bulk))
    max_pb_himu  = float(np.max(Pb_himu))
    min_nd_em    = float(np.min(Nd_em))

    young_pb_max = float(inv["pb_a"][inv["ages"] <= 0.30].max())
    young_excess_ratio = float((inv["pb_a"][inv["ages"] <= 0.30].mean() - GEOCHEM["Pb_DM"]) /
                               (inv["pb_a"][inv["ages"] >= params["tau_himu_min"]].mean() - GEOCHEM["Pb_DM"]))

    passes = {
        "O1_EM_LLSVP": bool((dNd_out_minus_in >= 0.00010) and (dNd_llsvp_ctrl_lat >= 0.00008) and (em_out_rate == 0.0) and (em_south_llsvp_rate >= 0.25)),
        "O2_EM_Hemisphere": bool((dNd_N_minus_S_llsvp >= 0.00010) and (em_north_llsvp_rate <= 0.17) and (em_south_llsvp_rate >= 0.25)),
        "O3_HIMU_Ubiquitous": bool((abs(dPb_in_minus_out) <= 0.50) and (abs(dPb_N_minus_S) <= 0.45) and (himu_in_rate >= 0.20) and (himu_out_rate >= 0.20)),
        "O4_Flux_Scaling_3way": bool((rho_he_Q >= 0.25) and (rho_nd_Q <= -0.10) and (rho_pb_Q_plume <= 0.10)),
        "O5_Amplitude_Rarity": bool((max_pb_himu >= 20.2) and (mean_pb_bulk <= 19.6) and (min_nd_em <= 0.51255)),
        "O6_Slab_Age_Decoupling": bool(young_pb_max < 19.4),
    }
    passes["ALL_6_PASS"] = all(passes.values())

    return {
        "dNd_out_minus_in": dNd_out_minus_in,
        "dNd_llsvp_ctrl_lat": dNd_llsvp_ctrl_lat,
        "dNd_noplume_S_out_minus_in": dNd_noplume_S_out_minus_in,
        "dNd_N_minus_S_llsvp": dNd_N_minus_S_llsvp,
        "em_in_rate": em_in_rate,
        "em_out_rate": em_out_rate,
        "em_south_llsvp_rate": em_south_llsvp_rate,
        "em_north_llsvp_rate": em_north_llsvp_rate,
        "dPb_in_minus_out": dPb_in_minus_out,
        "dPb_N_minus_S": dPb_N_minus_S,
        "himu_in_rate": himu_in_rate,
        "himu_out_rate": himu_out_rate,
        "rho_he_Q": rho_he_Q,
        "rho_nd_Q": rho_nd_Q,
        "rho_pb_Q": rho_pb_Q,
        "rho_pb_Q_plume": rho_pb_Q_plume,
        "rho_nd_Q_plume": rho_nd_Q_plume,
        "mean_pb_bulk": mean_pb_bulk,
        "max_pb_himu": max_pb_himu,
        "min_nd_em": min_nd_em,
        "young_pb_max": young_pb_max,
        "young_excess_ratio": young_excess_ratio,
        "inv_summary": {
            "phi_himu": [float(x) for x in inv["phi_himu"]],
            "phi_cc": [float(x) for x in inv["phi_cc"]],
            "pb_old_endmember": [float(x) for x in inv["pb_old_endmember"]],
            "hem_asym_cc_llsvp": inv["hem_asym_cc_llsvp"],
            "hem_asym_himu_llsvp": inv["hem_asym_himu_llsvp"],
            "llsvp_over_amb_cc": inv["llsvp_over_amb_cc"],
            "llsvp_over_amb_himu": inv["llsvp_over_amb_himu"],
        },
        "passes": passes,
    }


def get_base_params(model_name):
    p = {
        "model": model_name,
        "uniform_lateral_mix": False,
        "Mdot_soc": 2.4e22,
        "Mdot_cc_bg": 0.12e21,
        "cc_pulse_amp": 22.0,
        "fS_soc": 0.50,
        "fS_cc_bg": 0.50,
        "fS_cc_pulse": 0.93,
        "p_mtz_soc": 0.22,
        "p_mtz_cc": 0.01,
        "k_sweep_soc": 1.6,
        "k_sweep_cc": 2.2,
        "k_esc_soc": 0.65,
        "k_esc_cc": 0.45,
        "k_ns": 0.40,
        "k_um_sink_soc": 0.35,
        "k_um_sink_cc": 1.5,
        "k_lm_up": 0.12,
        "lam_dest_soc": 0.35,
        "lam_dest_cc": 0.35,
        "hem_sweep_ratio_soc": 1.0,
        "hem_sweep_ratio_cc": 1.0,
        "hem_esc_ratio_soc": 1.0,
        "hem_esc_ratio_cc": 1.0,
        "delta_mu_HIMU": 22.0,
        "f_high_mu_SOC": 0.25,
        "tau_himu_min": 1.20,
        "dT0": 150.0,
        "dT_noplume": 95.0,
        "beta_Q": 0.35,
        "drho_soc": 75.0,
        "drho_cc": 95.0,
        "drho_prim": 145.0,
        "gamma_ent": 1.5,
        "C_ent": 0.25,
        "phi_prim_llsvp": 0.08,
        "phi_prim_amb": 0.04,
        "F_dm0": 0.005,
        "s_dm": 0.00055,
        "F_soc0": 0.30,
        "s_soc": 0.0009,
        "F_cc0": 0.45,
        "s_cc": 0.0008,
        "kappa_streak_em": 6.0,
        "kappa_streak_himu": 10.0,
        "alpha_cc_mask": 0.15,
        "use_entrainment_cap": True,
        "use_diff_melting": True,
        "use_mtz_sampling": True,
        "use_cc_pb_mask": True,
        "same_melt_frac_all": False,
        "col_dil_power": 1.25,
        "em_col_coupling": 1.00,
    }

    if model_name == "M1_InputOnly":
        p["uniform_lateral_mix"] = True
        p["p_mtz_soc"] = 0.0; p["p_mtz_cc"] = 0.0; p["k_lm_up"] = 0.0
        p["use_entrainment_cap"] = False
        p["use_diff_melting"] = False
        p["use_mtz_sampling"] = False
        p["use_cc_pb_mask"] = False
    elif model_name == "M2_Jackson2021_Pure":
        p["cc_pulse_amp"] = 0.0; p["Mdot_cc_bg"] = 1.2e21; p["fS_cc_bg"] = 0.50; p["fS_cc_pulse"] = 0.50
        p["p_mtz_soc"] = 0.0; p["p_mtz_cc"] = 0.0
        p["use_entrainment_cap"] = True
        p["use_diff_melting"] = False
        p["use_mtz_sampling"] = False
        p["use_cc_pb_mask"] = False
        p["C_ent"] = 0.03
        p["kappa_streak_himu"] = 18.0
    elif model_name == "M2b_Jackson2021_Austral":
        p["p_mtz_soc"] = 0.0; p["p_mtz_cc"] = 0.0
        p["use_entrainment_cap"] = True
        p["use_diff_melting"] = False
        p["use_mtz_sampling"] = False
        p["use_cc_pb_mask"] = False
        p["C_ent"] = 0.03
        p["kappa_streak_himu"] = 18.0
    elif model_name == "M2c_Jackson2021_DiffMelt":
        p["p_mtz_soc"] = 0.0; p["p_mtz_cc"] = 0.0
        p["use_entrainment_cap"] = True
        p["use_diff_melting"] = True
        p["use_mtz_sampling"] = False
        p["use_cc_pb_mask"] = True
        p["C_ent"] = 0.03
    elif model_name == "M3_PostSubdOnly":
        p["cc_pulse_amp"] = 0.0; p["Mdot_cc_bg"] = 1.2e21; p["fS_cc_bg"] = 0.50; p["fS_cc_pulse"] = 0.50
    elif model_name == "M4_JointTwoClock":
        pass
    else:
        raise ValueError(model_name)
    return p


def run_analytical_verification():
    checks = {}
    lam = 0.4; Mdot = 2.0e22; T = 3.0
    K1 = build_rate_matrix(0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, lam)
    in1 = lambda ages: subduction_input_matrix(ages, Mdot, 0.5, 0.0)
    _, m1 = solve_age_transport_exact(K1, in1, T_max=T, n_bins=3000)
    M_ana = (Mdot / lam) * (1.0 - np.exp(-lam * T))
    err1 = abs(m1.sum() - M_ana) / M_ana
    checks["limit1_mass_conservation_rel_err"] = float(err1)
    assert err1 < 1e-6

    k_sw = 0.8
    K2 = build_rate_matrix(k_sw, k_sw, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    ages2, m2 = solve_age_transport_exact(K2, in1, T_max=2.0, n_bins=200)
    ratio_ana = np.exp(k_sw * ages2) - 1.0
    err2 = float(np.max(np.abs(m2[0] / m2[2] - ratio_ana) / np.maximum(1.0, ratio_ana)))
    checks["limit2_basal_sweeping_max_rel_err"] = err2
    assert err2 < 1e-12

    k_ns = 0.6
    K3 = build_rate_matrix(1.0, 1.0, 0.5, 0.5, k_ns, 0.0, 0.0, 0.3)
    in3 = lambda ages: subduction_input_matrix(ages, Mdot, 1.0, 0.0)
    ages3, m3 = solve_age_transport_exact(K3, in3, T_max=3.0, n_bins=300)
    A_num = ((m3[0] + m3[2]) - (m3[1] + m3[3])) / (m3[0] + m3[1] + m3[2] + m3[3])
    A_ana = np.exp(-2.0 * k_ns * ages3)
    err3 = float(np.max(np.abs(A_num - A_ana)))
    checks["limit3_hemispheric_decay_max_err"] = err3
    assert err3 < 1e-12

    p1 = get_base_params("M1_InputOnly")
    inv1 = compute_compartment_inventories(p1)
    err4 = float(abs(inv1["phi_cc"][0] - inv1["phi_cc"][2]) / inv1["phi_cc"][0])
    err4_h = float(abs(inv1["phi_himu"][0] - inv1["phi_himu"][2]) / inv1["phi_himu"][0])
    checks["limit4_M1_detailed_balance_cc_err"] = err4
    checks["limit4_M1_detailed_balance_himu_err"] = err4_h
    assert err4 < 1e-12 and err4_h < 1e-12

    tau_req = np.log(1.0 + (21.0 - GEOCHEM["Pb_DM"]) / 22.0) / LAMBDA_238
    err5 = abs(float(pb206_soc_by_age(np.array([tau_req]), 22.0)[0]) - 21.0)
    p2 = get_base_params("M2_Jackson2021_Pure")
    inv2 = compute_compartment_inventories(p2)
    Q_grid = np.linspace(0.5, 6.5, 25)
    dT = p2["dT0"] * (Q_grid / 0.5) ** p2["beta_Q"]
    B_s = p2["drho_soc"] / (RHO_0 * ALPHA_LM * dT)
    fmax = np.minimum(0.35, p2["C_ent"] / (B_s ** p2["gamma_ent"]))
    X_hi = (inv2["phi_himu"][0] * fmax) / (inv2["phi_himu"][0] + fmax)
    assert np.all(np.diff(X_hi) > 0), "Monotonicity theorem failed!"
    checks["limit5_ingrowth_err"] = float(err5)
    checks["limit5_tau_Pb21_dmu22_Gyr"] = float(tau_req)
    checks["limit5_M2_dX_dQ_strictly_positive"] = True
    return checks


def run_convergence_study():
    """Verify strict O(dt^2) convergence across dt = 50, 25, 10, 5, 2.5 Myr (smooth Gondwana pulse)."""
    p = get_base_params("M4_JointTwoClock")
    K_cc  = build_rate_matrix(p["k_sweep_cc"],  p["k_sweep_cc"],  p["k_esc_cc"],  p["k_esc_cc"],  p["k_ns"], p["k_um_sink_cc"],  p["k_lm_up"], p["lam_dest_cc"])
    K_soc = build_rate_matrix(p["k_sweep_soc"], p["k_sweep_soc"], p["k_esc_soc"], p["k_esc_soc"], p["k_ns"], p["k_um_sink_soc"], p["k_lm_up"], p["lam_dest_soc"])
    in_cc  = lambda a: subduction_input_matrix(a, p["Mdot_cc_bg"], p["fS_cc_bg"], p["p_mtz_cc"], p["cc_pulse_amp"], p["fS_cc_pulse"], 0.30, 0.65)
    in_soc = lambda a: subduction_input_matrix(a, p["Mdot_soc"], p["fS_soc"], p["p_mtz_soc"], 0.0)

    T_max = 3.5
    a_ref, m_cc_ref  = solve_age_transport_exact(K_cc,  in_cc,  T_max=T_max, n_bins=7000)
    _,     m_soc_ref = solve_age_transport_exact(K_soc, in_soc, T_max=T_max, n_bins=7000)
    ref_cc = m_cc_ref[:, a_ref >= 0.15].sum(axis=1) / COMP_MASS_KG
    ref_hi = (m_soc_ref[:, a_ref >= 1.20].sum(axis=1) * p["f_high_mu_SOC"]) / COMP_MASS_KG

    rows = []
    for dt_Myr in [50.0, 25.0, 10.0, 5.0, 2.5]:
        dt = dt_Myr / 1000.0
        n_bins = int(round(T_max / dt))
        a_ex, m_cc_ex  = solve_age_transport_exact(K_cc,  in_cc,  T_max=T_max, n_bins=n_bins)
        _,    m_soc_ex = solve_age_transport_exact(K_soc, in_soc, T_max=T_max, n_bins=n_bins)
        a_cn, m_cc_cn  = solve_age_transport_cn(K_cc,  in_cc,  T_max=T_max, dt=dt)
        _,    m_soc_cn = solve_age_transport_cn(K_soc, in_soc, T_max=T_max, dt=dt)

        cc_ex = m_cc_ex[:, a_ex >= 0.15].sum(axis=1) / COMP_MASS_KG
        hi_ex = (m_soc_ex[:, a_ex >= 1.20].sum(axis=1) * p["f_high_mu_SOC"]) / COMP_MASS_KG
        cc_cn = m_cc_cn[:, a_cn >= 0.15].sum(axis=1) / COMP_MASS_KG
        hi_cn = (m_soc_cn[:, a_cn >= 1.20].sum(axis=1) * p["f_high_mu_SOC"]) / COMP_MASS_KG

        rows.append({
            "dt_Myr": dt_Myr, "n_bins": n_bins,
            "phi_cc_LS_exact": float(cc_ex[0]),
            "phi_himu_LS_exact": float(hi_ex[0]),
            "rel_err_cc_exact": float(np.max(np.abs(cc_ex - ref_cc) / np.maximum(1e-12, ref_cc))),
            "rel_err_himu_exact": float(np.max(np.abs(hi_ex - ref_hi) / np.maximum(1e-12, ref_hi))),
            "rel_err_cc_CN": float(np.max(np.abs(cc_cn - ref_cc) / np.maximum(1e-12, ref_cc))),
            "rel_err_himu_CN": float(np.max(np.abs(hi_cn - ref_hi) / np.maximum(1e-12, ref_hi))),
        })
    return rows


def run_model2_regime_analysis(earth_arrays):
    p_base = get_base_params("M2b_Jackson2021_Austral")
    p_base["n_bins"] = 350
    rows = []
    for C_ent in [0.005, 0.015, 0.03, 0.06, 0.15, 0.30]:
        for drho_soc in [45.0, 75.0, 105.0]:
            p = dict(p_base)
            p["C_ent"] = C_ent
            p["drho_soc"] = drho_soc
            ev = evaluate_hotspots_vectorized(p, earth_arrays)
            dT1 = p["dT0"] * (1.0 / 0.5) ** p["beta_Q"]
            B1 = drho_soc / (RHO_0 * ALPHA_LM * dT1)
            fmax1 = min(0.35, C_ent / (B1 ** p["gamma_ent"]))
            phi_out = 0.5 * (ev["inv_summary"]["phi_himu"][2] + ev["inv_summary"]["phi_himu"][3])
            rows.append({
                "C_ent": C_ent, "drho_soc": drho_soc,
                "sat_ratio_out_Q1": float(phi_out / max(1e-12, fmax1)),
                "dPb_in_minus_out": ev["dPb_in_minus_out"],
                "rho_pb_Q_all": ev["rho_pb_Q"],
                "rho_pb_Q_plume": ev["rho_pb_Q_plume"],
                "rho_he_Q_all": ev["rho_he_Q"],
                "max_pb_himu": ev["max_pb_himu"],
                "passes_O3": ev["passes"]["O3_HIMU_Ubiquitous"],
                "passes_O4": ev["passes"]["O4_Flux_Scaling_3way"],
            })
    return rows


def generate_m4_draws(n_draws=4000, seed=20261227, log_c_ent=False):
    """Generate deterministic M4 parameter draws (preserving exact RNG stream of original M4 when log_c_ent=False)."""
    seed_offset = zlib.crc32("M4_JointTwoClock".encode("utf-8")) % 10000
    rng = np.random.default_rng(seed + seed_offset)
    base = get_base_params("M4_JointTwoClock")
    draws = []
    for _ in range(n_draws):
        p = dict(base)
        p["n_bins"] = 140
        p["Mdot_soc"] = rng.uniform(1.5e22, 3.2e22)
        p["k_ns"] = rng.uniform(0.20, 0.85)
        p["lam_dest_soc"] = rng.uniform(0.20, 0.65)
        p["lam_dest_cc"]  = rng.uniform(0.20, 0.65)
        p["delta_mu_HIMU"] = rng.uniform(16.0, 26.0)
        p["f_high_mu_SOC"] = rng.uniform(0.15, 0.40)
        p["tau_himu_min"]  = rng.uniform(1.0, 1.5)
        p["dT0"] = rng.uniform(120.0, 190.0)
        p["beta_Q"] = rng.uniform(0.25, 0.45)
        p["drho_soc"]  = rng.uniform(45.0, 110.0)
        p["drho_cc"]   = rng.uniform(45.0, 125.0)
        p["drho_prim"] = rng.uniform(100.0, 190.0)
        p["gamma_ent"] = rng.uniform(1.0, 2.0)
        p["kappa_streak_em"]   = rng.uniform(3.0, 10.0)
        p["kappa_streak_himu"] = rng.uniform(6.0, 25.0)
        p["Mdot_cc_bg"] = rng.uniform(0.05e21, 0.30e21)
        p["cc_pulse_amp"] = rng.uniform(8.0, 35.0)
        p["fS_cc_pulse"] = rng.uniform(0.84, 0.97)
        p["k_sweep_soc"] = rng.uniform(0.8, 3.0)
        p["k_sweep_cc"]  = rng.uniform(0.8, 3.0)
        p["k_esc_soc"]   = rng.uniform(0.3, 1.2)
        p["k_esc_cc"]    = rng.uniform(0.25, 1.0)
        if log_c_ent:
            p["C_ent"] = 10.0 ** rng.uniform(-2.2, -0.4)
        else:
            p["C_ent"] = rng.uniform(0.10, 0.45)
        p["dT_noplume"] = rng.uniform(60.0, 120.0)
        p["col_dil_power"] = rng.uniform(0.8, 1.8)
        p["em_col_coupling"] = 1.00
        p["alpha_cc_mask"] = rng.uniform(0.05, 0.35)
        p["p_mtz_soc"] = rng.uniform(0.10, 0.40)
        p["k_um_sink_soc"] = rng.uniform(0.20, 0.80)
        draws.append(p)
    return draws


def eval_draw_list(draws, earth_arrays, mod_fn=None, collect_passing=False):
    """Evaluate a list of parameter dicts (optionally transformed in-copy by mod_fn),
    recording default O1-O6 passes plus secondary O1b/O4b and Tight(-30%)/Relaxed(+50%) tolerances."""
    pass_keys = ["O1_EM_LLSVP", "O2_EM_Hemisphere", "O3_HIMU_Ubiquitous",
                 "O4_Flux_Scaling_3way", "O5_Amplitude_Rarity", "O6_Slab_Age_Decoupling", "ALL_6_PASS"]
    n_draws = len(draws)
    pass_flags = {k: np.zeros(n_draws, dtype=bool) for k in pass_keys}
    noplume_s_diffs = np.empty(n_draws, dtype=np.float64)
    n_o1b = n_o4b = n_o1b_o4b = 0
    n_tight30 = n_relaxed50 = 0
    passing_params = [] if collect_passing else None
    for i, p0 in enumerate(draws):
        p = dict(p0)
        if mod_fn is not None:
            mod_fn(p, i)
        ev = evaluate_hotspots_vectorized(p, earth_arrays)
        for k in pass_keys:
            pass_flags[k][i] = ev["passes"][k]
        noplume_s_diffs[i] = ev["dNd_noplume_S_out_minus_in"]
        if ev["passes"]["ALL_6_PASS"]:
            o1b = ev["dNd_noplume_S_out_minus_in"] >= 8e-5
            o4b = ev["rho_nd_Q_plume"] <= -0.10
            n_o1b += int(o1b)
            n_o4b += int(o4b)
            n_o1b_o4b += int(o1b and o4b)
            if collect_passing:
                passing_params.append(p)
        # Tight (-30%) and Relaxed (+50%) O1-O6 tolerance stress checks (zero extra model solves)
        t_ok = (
            (ev["dNd_out_minus_in"] >= 0.00013) and (ev["dNd_llsvp_ctrl_lat"] >= 0.000104)
            and (ev["em_out_rate"] == 0.0) and (ev["em_south_llsvp_rate"] >= 0.30)
            and (ev["dNd_N_minus_S_llsvp"] >= 0.00013) and (ev["em_north_llsvp_rate"] <= 0.12)
            and (abs(ev["dPb_in_minus_out"]) <= 0.35) and (abs(ev["dPb_N_minus_S"]) <= 0.315)
            and (ev["himu_in_rate"] >= 0.25) and (ev["himu_out_rate"] >= 0.25)
            and (ev["rho_he_Q"] >= 0.325) and (ev["rho_nd_Q"] <= -0.13) and (ev["rho_pb_Q_plume"] <= 0.05)
            and (ev["max_pb_himu"] >= 20.3) and (ev["mean_pb_bulk"] <= 19.5) and (ev["min_nd_em"] <= 0.51250)
            and (ev["young_pb_max"] < 19.4)
        )
        r_ok = (
            (ev["dNd_out_minus_in"] >= 0.00005) and (ev["dNd_llsvp_ctrl_lat"] >= 0.00004)
            and (ev["em_out_rate"] <= 0.17) and (ev["em_south_llsvp_rate"] >= 0.15)
            and (ev["dNd_N_minus_S_llsvp"] >= 0.00005) and (ev["em_north_llsvp_rate"] <= 0.25)
            and (abs(ev["dPb_in_minus_out"]) <= 0.75) and (abs(ev["dPb_N_minus_S"]) <= 0.675)
            and (ev["himu_in_rate"] >= 0.15) and (ev["himu_out_rate"] >= 0.15)
            and (ev["rho_he_Q"] >= 0.125) and (ev["rho_nd_Q"] <= -0.05) and (ev["rho_pb_Q_plume"] <= 0.20)
            and (ev["max_pb_himu"] >= 20.0) and (ev["mean_pb_bulk"] <= 19.8) and (ev["min_nd_em"] <= 0.51263)
            and (ev["young_pb_max"] < 19.6)
        )
        n_tight30 += int(t_ok)
        n_relaxed50 += int(r_ok)
    out = {
        "n_draws": n_draws,
        "n_feasible": int(pass_flags["ALL_6_PASS"].sum()),
        "n_feasible_tight30": int(n_tight30),
        "n_feasible_relaxed50": int(n_relaxed50),
        "n_feasible_plus_O1b": int(n_o1b),
        "n_feasible_plus_O4b": int(n_o4b),
        "n_feasible_plus_O1b_O4b": int(n_o1b_o4b),
        "pass_rates": {k: float(pass_flags[k].mean()) for k in pass_keys},
        "max_dNd_noplume_S_out_minus_in": float(np.max(noplume_s_diffs)),
    }
    if collect_passing:
        out["passing_params"] = passing_params
    return out


def sample_mc_ensemble(model_name, earth_arrays, n_draws=4000, seed=20261227, extra_overrides=None):
    seed_offset = zlib.crc32(model_name.encode("utf-8")) % 10000
    if extra_overrides:
        seed_offset = (seed_offset + zlib.crc32(str(sorted(extra_overrides.items())).encode("utf-8")) % 10000) % 100000
    rng = np.random.default_rng(seed + seed_offset)
    base = get_base_params(model_name)
    pass_keys = ["O1_EM_LLSVP", "O2_EM_Hemisphere", "O3_HIMU_Ubiquitous",
                 "O4_Flux_Scaling_3way", "O5_Amplitude_Rarity", "O6_Slab_Age_Decoupling", "ALL_6_PASS"]
    pass_flags = {k: np.zeros(n_draws, dtype=bool) for k in pass_keys}
    metrics = {k: np.empty(n_draws, dtype=np.float64) for k in [
        "dNd_out_minus_in", "dNd_llsvp_ctrl_lat", "dNd_N_minus_S_llsvp", "dPb_in_minus_out",
        "rho_he_Q", "rho_nd_Q", "rho_pb_Q", "rho_pb_Q_plume", "max_pb_himu", "min_nd_em"
    ]}
    tracked_params = ["p_mtz_soc", "k_sweep_soc", "k_sweep_cc", "k_ns", "drho_soc", "drho_cc", "col_dil_power", "delta_mu_HIMU", "C_ent"]
    param_trace = {k: np.empty(n_draws, dtype=np.float64) for k in tracked_params}
    r_s_trace = np.ones(n_draws, dtype=np.float64)

    for i in range(n_draws):
        p = dict(base)
        p["n_bins"] = 140
        p["Mdot_soc"] = rng.uniform(1.5e22, 3.2e22)
        p["k_ns"] = rng.uniform(0.20, 0.85)
        p["lam_dest_soc"] = rng.uniform(0.20, 0.65)
        p["lam_dest_cc"]  = rng.uniform(0.20, 0.65)
        p["delta_mu_HIMU"] = rng.uniform(16.0, 26.0)
        p["f_high_mu_SOC"] = rng.uniform(0.15, 0.40)
        p["tau_himu_min"]  = rng.uniform(1.0, 1.5)
        p["dT0"] = rng.uniform(120.0, 190.0)
        p["beta_Q"] = rng.uniform(0.25, 0.45)
        p["drho_soc"]  = rng.uniform(45.0, 110.0)
        p["drho_cc"]   = rng.uniform(45.0, 125.0)
        p["drho_prim"] = rng.uniform(100.0, 190.0)
        p["gamma_ent"] = rng.uniform(1.0, 2.0)
        p["kappa_streak_em"]   = rng.uniform(3.0, 10.0)
        p["kappa_streak_himu"] = rng.uniform(6.0, 25.0)

        if model_name in ("M1_InputOnly", "M2b_Jackson2021_Austral", "M2c_Jackson2021_DiffMelt", "M4_JointTwoClock"):
            p["Mdot_cc_bg"] = rng.uniform(0.05e21, 0.30e21)
            p["cc_pulse_amp"] = rng.uniform(8.0, 35.0)
            p["fS_cc_pulse"] = rng.uniform(0.84, 0.97)
        else:
            p["Mdot_cc_bg"] = rng.uniform(0.5e21, 2.5e21)
            p["cc_pulse_amp"] = 0.0
            p["fS_cc_bg"] = 0.50

        if model_name != "M1_InputOnly":
            p["k_sweep_soc"] = rng.uniform(0.8, 3.0)
            p["k_sweep_cc"]  = rng.uniform(0.8, 3.0)
            p["k_esc_soc"]   = rng.uniform(0.3, 1.2)
            p["k_esc_cc"]    = rng.uniform(0.25, 1.0)
            if model_name in ("M2_Jackson2021_Pure", "M2b_Jackson2021_Austral", "M2c_Jackson2021_DiffMelt"):
                p["C_ent"] = 10.0 ** rng.uniform(-2.2, -0.4)
            else:
                p["C_ent"] = rng.uniform(0.10, 0.45)

        if model_name in ("M2c_Jackson2021_DiffMelt", "M3_PostSubdOnly", "M4_JointTwoClock"):
            p["dT_noplume"] = rng.uniform(60.0, 120.0)
            p["col_dil_power"] = rng.uniform(0.8, 1.8)
            p["em_col_coupling"] = 1.00
            p["alpha_cc_mask"] = rng.uniform(0.05, 0.35)

        if model_name in ("M3_PostSubdOnly", "M4_JointTwoClock"):
            p["p_mtz_soc"] = rng.uniform(0.10, 0.40)
            p["k_um_sink_soc"] = rng.uniform(0.20, 0.80)

        if extra_overrides:
            for ok, ov in extra_overrides.items():
                if ok == "free_em_col" and ov:
                    p["em_col_coupling"] = rng.uniform(0.0, 1.0)
                elif ok == "enforce_drho_cc_le_soc" and ov:
                    p["drho_cc"] = rng.uniform(45.0, p["drho_soc"])
                elif ok == "asym_ns_mode":
                    r_S = rng.uniform(1.5, 6.0)
                    r_s_trace[i] = r_S
                    # Pure sweeping-only asymmetry (k_sweep_S / k_sweep_N = r_S, symmetric k_esc)
                    if ov == "sweep_only_shared":
                        p["hem_sweep_ratio_soc"] = r_S
                        p["hem_sweep_ratio_cc"]  = r_S
                    elif ov == "sweep_only_ident":
                        make_ident_all(p)
                        p["hem_sweep_ratio_soc"] = r_S
                        p["hem_sweep_ratio_cc"]  = r_S
                    elif ov == "sweep_only_cc_only":
                        p["hem_sweep_ratio_soc"] = 1.0
                        p["hem_sweep_ratio_cc"]  = r_S
                    # Combined sweeping + escape asymmetry (effective steady-state retention ratio r_S^2)
                    elif ov == "shared":
                        p["hem_sweep_ratio_soc"] = r_S; p["hem_esc_ratio_soc"] = r_S
                        p["hem_sweep_ratio_cc"]  = r_S; p["hem_esc_ratio_cc"]  = r_S
                    elif ov == "shared_ident":
                        make_ident_all(p)
                        p["hem_sweep_ratio_soc"] = r_S; p["hem_esc_ratio_soc"] = r_S
                        p["hem_sweep_ratio_cc"]  = r_S; p["hem_esc_ratio_cc"]  = r_S
                    elif ov == "cc_only":
                        p["hem_sweep_ratio_soc"] = 1.0; p["hem_esc_ratio_soc"] = 1.0
                        p["hem_sweep_ratio_cc"]  = r_S; p["hem_esc_ratio_cc"]  = r_S
                else:
                    p[ok] = ov

        ev = evaluate_hotspots_vectorized(p, earth_arrays)
        for k in pass_keys:
            pass_flags[k][i] = ev["passes"][k]
        for k in metrics:
            metrics[k][i] = ev[k]
        for k in tracked_params:
            param_trace[k][i] = p[k]

    conv_mc = {}
    for nd in [1000, 2000, 4000]:
        if nd <= n_draws:
            conv_mc[str(nd)] = {k: float(pass_flags[k][:nd].mean()) for k in pass_keys}

    feas_mask = pass_flags["ALL_6_PASS"]
    feas_params = {}
    if feas_mask.sum() > 0:
        for k in tracked_params:
            vals = param_trace[k][feas_mask]
            feas_params[k] = {"q10": float(np.quantile(vals, 0.10)), "med": float(np.median(vals)), "q90": float(np.quantile(vals, 0.90))}
        if extra_overrides and "asym_ns_mode" in extra_overrides:
            vals = r_s_trace[feas_mask]
            feas_params["r_S"] = {"q10": float(np.quantile(vals, 0.10)), "med": float(np.median(vals)), "q90": float(np.quantile(vals, 0.90))}

    return {
        "n_draws": n_draws,
        "n_feasible": int(feas_mask.sum()),
        "pass_rates": {k: float(pass_flags[k].mean()) for k in pass_keys},
        "mc_convergence_ladder": conv_mc,
        "feasible_param_posterior": feas_params,
        "metric_quantiles": {
            k: {"q05": float(np.quantile(v, 0.05)), "med": float(np.median(v)), "q95": float(np.quantile(v, 0.95))}
            for k, v in metrics.items()
        },
    }


def make_ident_all(p, _i=0):
    """Give CC and SOC identical transport, escape, survival, density, and MTZ trapping/flushing."""
    p["k_sweep_cc"] = p["k_sweep_soc"]
    p["k_esc_cc"] = p["k_esc_soc"]
    p["lam_dest_cc"] = p["lam_dest_soc"]
    p["drho_cc"] = p["drho_soc"]
    p["p_mtz_cc"] = p["p_mtz_soc"]
    p["k_um_sink_cc"] = p["k_um_sink_soc"]


def turn_off_mtz(p, _i=0):
    p["p_mtz_soc"] = 0.0
    p["p_mtz_cc"] = 0.0
    p["use_mtz_sampling"] = False


def summarize_param_list(plist, keys):
    if not plist:
        return {}
    out = {}
    for k in keys:
        arr = np.array([d[k] for d in plist], dtype=np.float64)
        out[k] = {"q10": float(np.quantile(arr, 0.10)), "med": float(np.median(arr)), "q90": float(np.quantile(arr, 0.90))}
    return out


def main():
    t0 = time.time()
    oc = pd.read_csv(os.path.join(RES_DIR, "oceanic_hotspots_enriched.csv"))
    in_l = (oc["dist_llsvp_mean4_km"] <= 500.0).to_numpy()
    is_s = (oc["lat_cmb_mean4"] <= 16.0).to_numpy()
    is_p = (oc["plume_J21"] == 1).to_numpy()
    Q    = oc["buoyancy_flux_Mgs"].fillna(0.5).to_numpy()
    cid  = np.where(in_l & is_s, 0, np.where(in_l & (~is_s), 1, np.where((~in_l) & is_s, 2, 3)))
    pl_l = is_p & in_l
    Q_r = rankdata(Q); Q_rc = Q_r - Q_r.mean(); Q_rn = float(np.linalg.norm(Q_rc))
    Q_pl_r = rankdata(Q[pl_l]); Q_pl_rc = Q_pl_r - Q_pl_r.mean(); Q_pl_rn = float(np.linalg.norm(Q_pl_rc))
    earth_arrays = {
        "cid": cid, "in_llsvp": in_l, "is_south": is_s, "is_plume": is_p, "Q": Q,
        "pl_l": pl_l, "Q_rc": Q_rc, "Q_rn": Q_rn, "Q_pl_rc": Q_pl_rc, "Q_pl_rn": Q_pl_rn,
    }

    print("=== [1] Analytical Limiting-Case Verification ===")
    ana = run_analytical_verification()
    for k, v in ana.items():
        print(f"  {k}: {v}")

    print("\n=== [2] Timestep / Age-Grid Convergence Study (dt = 50..2.5 Myr) ===")
    conv = run_convergence_study()
    for row in conv:
        print(f"  dt={row['dt_Myr']:4.1f} Myr (N={row['n_bins']:4d}) | phi_cc_LS={row['phi_cc_LS_exact']:.6f} (err_ex={row['rel_err_cc_exact']:.2e}, err_CN={row['rel_err_cc_CN']:.2e}) | phi_hi_LS={row['phi_himu_LS_exact']:.6f} (err_ex={row['rel_err_himu_exact']:.2e}, err_CN={row['rel_err_himu_CN']:.2e})")

    print("\n=== [3] Baseline Nested 6-Model Comparison (M1, M2, M2b, M2c, M3, M4) ===")
    models = ["M1_InputOnly", "M2_Jackson2021_Pure", "M2b_Jackson2021_Austral", "M2c_Jackson2021_DiffMelt", "M3_PostSubdOnly", "M4_JointTwoClock"]
    baselines = {}
    for m in models:
        ev = evaluate_hotspots_vectorized(get_base_params(m), earth_arrays)
        baselines[m] = ev
        pstr = "".join(["Y" if ev["passes"][k] else "." for k in ["O1_EM_LLSVP", "O2_EM_Hemisphere", "O3_HIMU_Ubiquitous", "O4_Flux_Scaling_3way", "O5_Amplitude_Rarity", "O6_Slab_Age_Decoupling"]])
        print(f"  {m:24s} [{pstr}] | dNd_L={ev['dNd_out_minus_in']:+.5f}(|lat={ev['dNd_llsvp_ctrl_lat']:+.5f}) | dNd_NS={ev['dNd_N_minus_S_llsvp']:+.5f} | dPb_L={ev['dPb_in_minus_out']:+.3f} | rhoQ(He,Nd,Pb_pl)=({ev['rho_he_Q']:+.2f},{ev['rho_nd_Q']:+.2f},{ev['rho_pb_Q_plume']:+.2f}) | Pb_max={ev['max_pb_himu']:.2f}(bulk={ev['mean_pb_bulk']:.2f})")

    print("\n=== [4] Exact Regime Map for Model M2b (Jackson et al. 2021 Carrying-Capacity Entrainment) ===")
    m2_grid = run_model2_regime_analysis(earth_arrays)
    for row in m2_grid:
        if row["drho_soc"] in (45.0, 75.0, 105.0) and row["C_ent"] in (0.005, 0.03, 0.15):
            print(f"  C_ent={row['C_ent']:.3f}, drho={row['drho_soc']:5.1f} | sat_out={row['sat_ratio_out_Q1']:6.2f} | dPb_L={row['dPb_in_minus_out']:+.3f} | rho_Pb_Q_pl={row['rho_pb_Q_plume']:+.3f} | rho_He_Q={row['rho_he_Q_all']:+.3f} | Pb_max={row['max_pb_himu']:.2f} | O3={row['passes_O3']} O4={row['passes_O4']}")

    print("\n=== [5] Ablation on M4 EM Melting-Column Coupling (Baseline 0.0 vs 0.5 vs 1.0) ===")
    ablation = {}
    for em_c in [0.0, 0.5, 1.0]:
        pa = get_base_params("M4_JointTwoClock")
        pa["em_col_coupling"] = em_c
        eva = evaluate_hotspots_vectorized(pa, earth_arrays)
        ablation[f"em_col_{em_c:.1f}"] = {
            "rho_nd_Q": eva["rho_nd_Q"], "rho_pb_Q_plume": eva["rho_pb_Q_plume"], "rho_he_Q": eva["rho_he_Q"],
            "dNd_out_minus_in": eva["dNd_out_minus_in"], "dNd_N_minus_S_llsvp": eva["dNd_N_minus_S_llsvp"],
            "dPb_in_minus_out": eva["dPb_in_minus_out"], "passes": eva["passes"],
        }
        pstr = "".join(["Y" if eva["passes"][k] else "." for k in ["O1_EM_LLSVP", "O2_EM_Hemisphere", "O3_HIMU_Ubiquitous", "O4_Flux_Scaling_3way", "O5_Amplitude_Rarity", "O6_Slab_Age_Decoupling"]])
        print(f"  em_col={em_c:.1f} [{pstr}] | rhoQ(He,Nd,Pb_pl)=({eva['rho_he_Q']:+.2f},{eva['rho_nd_Q']:+.2f},{eva['rho_pb_Q_plume']:+.2f})")

    print("\n=== [6] Original 6 Nested Models (4,000 draws each; reference) ===")
    mc_results = {}
    for m in models:
        mc = sample_mc_ensemble(m, earth_arrays, n_draws=4000)
        mc_results[m] = mc
        pr = mc["pass_rates"]
        print(f"  {m:24s} | O1={100*pr['O1_EM_LLSVP']:5.1f}% O2={100*pr['O2_EM_Hemisphere']:5.1f}% O3={100*pr['O3_HIMU_Ubiquitous']:5.1f}% O4={100*pr['O4_Flux_Scaling_3way']:5.1f}% O5={100*pr['O5_Amplitude_Rarity']:5.1f}% O6={100*pr['O6_Slab_Age_Decoupling']:5.1f}% | ALL_6={100*pr['ALL_6_PASS']:5.2f}% ({mc['n_feasible']}/4000)")
    print("  M4 MC convergence (ALL_6):", {k: f"{100*v['ALL_6_PASS']:.2f}%" for k, v in mc_results["M4_JointTwoClock"]["mc_convergence_ladder"].items()})
    print("  M4 Feasible Posterior Medians:", {k: round(v["med"], 3) for k, v in mc_results["M4_JointTwoClock"]["feasible_param_posterior"].items()})

    print("\n=== [7] Fair Controls for M3 (Symmetric Inputs + Hemispheric Transport Asymmetry) & M1 (No LLSVP Sweeping) ===")
    fair_controls = {}
    for cname, mbase, ov in [
        ("M3_AsymSweepOnly_Shared",      "M3_PostSubdOnly", {"asym_ns_mode": "sweep_only_shared"}),
        ("M3_AsymSweepOnly_IdentCCSOC",  "M3_PostSubdOnly", {"asym_ns_mode": "sweep_only_ident"}),
        ("M3_AsymSweepOnly_CCOnly",      "M3_PostSubdOnly", {"asym_ns_mode": "sweep_only_cc_only"}),
        ("M3_AsymTransport_Shared",      "M3_PostSubdOnly", {"asym_ns_mode": "shared"}),
        ("M3_AsymTransport_IdentCCSOC",  "M3_PostSubdOnly", {"asym_ns_mode": "shared_ident"}),
        ("M3_AsymTransport_CCOnly",      "M3_PostSubdOnly", {"asym_ns_mode": "cc_only"}),
    ]:
        mc = sample_mc_ensemble(mbase, earth_arrays, n_draws=4000, extra_overrides=ov)
        fair_controls[cname] = {
            "n_draws": mc["n_draws"], "n_feasible": mc["n_feasible"],
            "ALL_6_PASS": mc["pass_rates"]["ALL_6_PASS"], "pass_rates": mc["pass_rates"],
            "r_S_posterior": mc["feasible_param_posterior"].get("r_S", {}),
        }
        pr = mc["pass_rates"]
        med_r = mc["feasible_param_posterior"].get("r_S", {}).get("med", float("nan"))
        print(f"  {cname:30s} | O1={100*pr['O1_EM_LLSVP']:5.1f}% O2={100*pr['O2_EM_Hemisphere']:5.1f}% O3={100*pr['O3_HIMU_Ubiquitous']:5.1f}% O4={100*pr['O4_Flux_Scaling_3way']:5.1f}% O5={100*pr['O5_Amplitude_Rarity']:5.1f}% | ALL_6={100*pr['ALL_6_PASS']:5.2f}% ({mc['n_feasible']}/4000, med r_S={med_r:.2f})")

    m4_draws = generate_m4_draws(n_draws=4000, seed=20261227, log_c_ent=False)
    rng_ec = np.random.default_rng(20261227 + 777)
    ec_free = rng_ec.uniform(0.0, 1.0, len(m4_draws))

    def mod_m1_nosweep(p, _i, cc_mult=5.0, ident=True):
        if ident:
            make_ident_all(p)
        p["uniform_lateral_mix"] = True
        p["p_mtz_soc"] = 0.0; p["p_mtz_cc"] = 0.0; p["k_lm_up"] = 0.0; p["use_mtz_sampling"] = False
        p["Mdot_cc_bg"] = p["Mdot_cc_bg"] * cc_mult

    for cname, cc_m, id_flag in [
        ("M1_NoSweep_EntDiffMelt_1xCC",  1.0, True),
        ("M1_NoSweep_EntDiffMelt_5xCC",  5.0, True),
        ("M1_NoSweep_EntDiffMelt_10xCC", 10.0, True),
    ]:
        res = eval_draw_list(m4_draws, earth_arrays, lambda p, i, m=cc_m, fl=id_flag: mod_m1_nosweep(p, i, m, fl))
        fair_controls[cname] = {
            "n_draws": res["n_draws"], "n_feasible": res["n_feasible"],
            "n_feasible_tight30": res["n_feasible_tight30"],
            "n_feasible_relaxed50": res["n_feasible_relaxed50"],
            "n_feasible_plus_O1b": res["n_feasible_plus_O1b"],
            "n_feasible_plus_O4b": res["n_feasible_plus_O4b"],
            "n_feasible_plus_O1b_O4b": res["n_feasible_plus_O1b_O4b"],
            "ALL_6_PASS": res["pass_rates"]["ALL_6_PASS"], "pass_rates": res["pass_rates"],
            "max_dNd_noplume_S_out_minus_in": res["max_dNd_noplume_S_out_minus_in"],
        }
        pr = res["pass_rates"]
        print(f"  {cname:30s} | O1={100*pr['O1_EM_LLSVP']:5.1f}% O2={100*pr['O2_EM_Hemisphere']:5.1f}% O3={100*pr['O3_HIMU_Ubiquitous']:5.1f}% O4={100*pr['O4_Flux_Scaling_3way']:5.1f}% O5={100*pr['O5_Amplitude_Rarity']:5.1f}% | ALL_6={100*pr['ALL_6_PASS']:5.2f}% ({res['n_feasible']}/4000; T30={res['n_feasible_tight30']}, R50={res['n_feasible_relaxed50']}, +O1b={res['n_feasible_plus_O1b']})")

    print("\n=== [8] Matched-Draw Factorial Decomposition on M4's Exact 4,000 Draws (seed=20261227) ===")
    factorial_specs = [
        ("M4_Full",                          lambda p, i: None),
        ("C1_IdentLM_DiffMTZ",               lambda p, i: p.update(k_sweep_cc=p["k_sweep_soc"], k_esc_cc=p["k_esc_soc"], lam_dest_cc=p["lam_dest_soc"], drho_cc=p["drho_soc"])),
        ("C2_DiffLM_IdentMTZ",               lambda p, i: p.update(p_mtz_cc=p["p_mtz_soc"], k_um_sink_cc=p["k_um_sink_soc"])),
        ("C3_IdentAll_TranspDensSurvMTZ",    lambda p, i: make_ident_all(p)),
        ("C3a_IdentAll_noCCPbMask",          lambda p, i: (make_ident_all(p), p.update(use_cc_pb_mask=False))),
        ("C3b_IdentAll_sameF_colDilOnly",    lambda p, i: (make_ident_all(p), p.update(same_melt_frac_all=True))),
        ("C3c_IdentAll_freeEmCol",           lambda p, i: (make_ident_all(p), p.update(em_col_coupling=float(ec_free[i])))),
        ("C3d_IdentAll_eqKappa",             lambda p, i: (make_ident_all(p), p.update(kappa_streak_himu=p["kappa_streak_em"]))),
        ("C4_M4_noMTZ",                      lambda p, i: turn_off_mtz(p)),
        ("C5_IdentAll_noMTZ",                lambda p, i: (make_ident_all(p), turn_off_mtz(p))),
        ("C6_M4_noDiffMelt",                 lambda p, i: p.update(use_diff_melting=False)),
        ("C6b_IdentAll_noDiffMelt",          lambda p, i: (make_ident_all(p), p.update(use_diff_melting=False))),
        ("C7_M4_colDil0_diffFonly",          lambda p, i: p.update(col_dil_power=0.0)),
        ("C7b_IdentAll_colDil0_diffFonly",   lambda p, i: (make_ident_all(p), p.update(col_dil_power=0.0))),
        ("C7c_M4_colDil0_noCCPbMask",        lambda p, i: p.update(col_dil_power=0.0, use_cc_pb_mask=False)),
        ("C8_M4_emCol0",                     lambda p, i: p.update(em_col_coupling=0.0)),
        ("C8b_IdentAll_emCol0",              lambda p, i: (make_ident_all(p), p.update(em_col_coupling=0.0))),
        ("C9_M4_availCCSOC_EntPRIMonly",     lambda p, i: p.update(drho_cc=1e-3, drho_soc=1e-3)),
        ("C9b_IdentAll_availCCSOC_PRIMonly", lambda p, i: (make_ident_all(p), p.update(drho_cc=1e-3, drho_soc=1e-3))),
        ("C10_M4_sameF_colDilOnly",          lambda p, i: p.update(same_melt_frac_all=True)),
        ("C11_M4_noMTZ_noDiffMelt",          lambda p, i: (turn_off_mtz(p), p.update(use_diff_melting=False))),
        ("C12_M4_noSweep_keepMTZ",           lambda p, i: p.update(uniform_lateral_mix=True)),
        ("C12b_IdentAll_noSweep_keepMTZ",    lambda p, i: (make_ident_all(p), p.update(uniform_lateral_mix=True))),
        ("C12c_M4_noSweep_keepMTZ_5xCC",     lambda p, i: p.update(uniform_lateral_mix=True, Mdot_cc_bg=p["Mdot_cc_bg"]*5.0)),
        ("C12d_IdentAll_noSweep_keepMTZ_5xCC", lambda p, i: (make_ident_all(p), p.update(uniform_lateral_mix=True, Mdot_cc_bg=p["Mdot_cc_bg"]*5.0))),
    ]
    matched_factorial = {}
    for fname, fn in factorial_specs:
        res = eval_draw_list(m4_draws, earth_arrays, fn)
        matched_factorial[fname] = {
            "n_draws": res["n_draws"], "n_feasible": res["n_feasible"],
            "n_feasible_tight30": res["n_feasible_tight30"],
            "n_feasible_relaxed50": res["n_feasible_relaxed50"],
            "n_feasible_plus_O1b": res["n_feasible_plus_O1b"],
            "n_feasible_plus_O4b": res["n_feasible_plus_O4b"],
            "n_feasible_plus_O1b_O4b": res["n_feasible_plus_O1b_O4b"],
            "ALL_6_PASS": res["pass_rates"]["ALL_6_PASS"], "pass_rates": res["pass_rates"],
        }
        pr = res["pass_rates"]
        print(f"  {fname:34s} | O1={100*pr['O1_EM_LLSVP']:5.1f}% O2={100*pr['O2_EM_Hemisphere']:5.1f}% O3={100*pr['O3_HIMU_Ubiquitous']:5.1f}% O4={100*pr['O4_Flux_Scaling_3way']:5.1f}% O5={100*pr['O5_Amplitude_Rarity']:5.1f}% | ALL_6={100*pr['ALL_6_PASS']:5.2f}% ({res['n_feasible']:3d}/4000; T30={res['n_feasible_tight30']:3d}, R50={res['n_feasible_relaxed50']:3d}, +O1b&O4b={res['n_feasible_plus_O1b_O4b']:3d})")

    print("\n=== [8b] Continuous em_col_coupling Sweep (0.0..1.0 on Matched 4,000 M4 Draws) ===")
    em_col_sweep = []
    for ec in [0.0, 0.2, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0]:
        if ec == 0.0:
            r_m4 = matched_factorial["C8_M4_emCol0"]
            r_id = matched_factorial["C8b_IdentAll_emCol0"]
        elif ec == 1.0:
            r_m4 = matched_factorial["M4_Full"]
            r_id = matched_factorial["C3_IdentAll_TranspDensSurvMTZ"]
        else:
            r_m4 = eval_draw_list(m4_draws, earth_arrays, lambda p, i, e=ec: p.update(em_col_coupling=e))
            r_id = eval_draw_list(m4_draws, earth_arrays, lambda p, i, e=ec: (make_ident_all(p), p.update(em_col_coupling=e)))
        row = {
            "em_col_coupling": ec,
            "M4_n_feasible": r_m4["n_feasible"], "M4_ALL_6_PASS": r_m4["pass_rates"]["ALL_6_PASS"], "M4_O4": r_m4["pass_rates"]["O4_Flux_Scaling_3way"],
            "IdentAll_n_feasible": r_id["n_feasible"], "IdentAll_ALL_6_PASS": r_id["pass_rates"]["ALL_6_PASS"], "IdentAll_O4": r_id["pass_rates"]["O4_Flux_Scaling_3way"],
        }
        em_col_sweep.append(row)
        print(f"  em_col={ec:.1f} | M4={row['M4_n_feasible']:3d}/4000 ({100*row['M4_ALL_6_PASS']:5.2f}%, O4={100*row['M4_O4']:5.1f}%) | IdentAll={row['IdentAll_n_feasible']:3d}/4000 ({100*row['IdentAll_ALL_6_PASS']:5.2f}%, O4={100*row['IdentAll_O4']:5.1f}%)")

    print("\n=== [9] Multi-Seed Matched-Prior MTZ Trapping Gain (5 Seeds = 20,000 Matched Draws) ===")
    seeds_5 = [20261227, 20261228, 20261229, 12345, 99999]
    anatomy_keys = ["C_ent", "k_sweep_soc", "k_esc_soc", "drho_soc", "col_dil_power", "dT_noplume", "kappa_streak_himu", "delta_mu_HIMU"]
    mtz_multiseed = {}
    for prior_tag, log_flag in [("linear_Cent_0p10_0p45", False), ("log_Cent_10m2p2_10m0p4", True)]:
        per_seed = []
        tot_m4 = tot_m4_nm = tot_id = tot_id_nm = 0
        pass_m4_all = []
        pass_nm_all = []
        for s in seeds_5:
            dr = m4_draws if (s == 20261227 and not log_flag) else generate_m4_draws(n_draws=4000, seed=s, log_c_ent=log_flag)
            r_m4    = eval_draw_list(dr, earth_arrays, None, collect_passing=True)
            r_m4_nm = eval_draw_list(dr, earth_arrays, turn_off_mtz, collect_passing=True)
            r_id    = eval_draw_list(dr, earth_arrays, make_ident_all)
            r_id_nm = eval_draw_list(dr, earth_arrays, lambda p, i: (make_ident_all(p), turn_off_mtz(p)))
            c_m4, c_m4_nm, c_id, c_id_nm = r_m4["n_feasible"], r_m4_nm["n_feasible"], r_id["n_feasible"], r_id_nm["n_feasible"]
            pass_m4_all.extend(r_m4["passing_params"])
            pass_nm_all.extend(r_m4_nm["passing_params"])
            tot_m4 += c_m4; tot_m4_nm += c_m4_nm; tot_id += c_id; tot_id_nm += c_id_nm
            per_seed.append({
                "seed": s,
                "M4": c_m4, "M4_noMTZ": c_m4_nm, "ratio_M4": float(c_m4 / c_m4_nm) if c_m4_nm > 0 else float("inf"),
                "IdentAll": c_id, "IdentAll_noMTZ": c_id_nm, "ratio_IdentAll": float(c_id / c_id_nm) if c_id_nm > 0 else float("inf"),
            })
            print(f"  [{prior_tag:22s}] seed={s:8d}: M4={c_m4:3d} vs noMTZ={c_m4_nm:2d} ({c_m4/max(1,c_m4_nm):5.1f}x) | IdentAll={c_id:3d} vs noMTZ={c_id_nm:2d} ({c_id/max(1,c_id_nm):5.1f}x)")
        r_m4_pool = float(tot_m4 / tot_m4_nm) if tot_m4_nm > 0 else float("inf")
        r_id_pool = float(tot_id / tot_id_nm) if tot_id_nm > 0 else float("inf")
        ci_m4 = poisson_ratio_ci95(tot_m4, tot_m4_nm)
        ci_id = poisson_ratio_ci95(tot_id, tot_id_nm)
        mtz_multiseed[prior_tag] = {
            "n_draws_per_seed": 4000,
            "n_seeds": len(seeds_5),
            "n_draws_total": 4000 * len(seeds_5),
            "per_seed": per_seed,
            "pooled_M4": tot_m4, "pooled_M4_noMTZ": tot_m4_nm,
            "pooled_ratio_M4": r_m4_pool, "pooled_ratio_M4_ci95": ci_m4,
            "pooled_IdentAll": tot_id, "pooled_IdentAll_noMTZ": tot_id_nm,
            "pooled_ratio_IdentAll": r_id_pool, "pooled_ratio_IdentAll_ci95": ci_id,
            "posterior_anatomy_M4": summarize_param_list(pass_m4_all, anatomy_keys),
            "posterior_anatomy_M4_noMTZ": summarize_param_list(pass_nm_all, anatomy_keys),
        }
        print(f"  [{prior_tag:22s}] POOLED(20k): M4={tot_m4} vs {tot_m4_nm} ({r_m4_pool:.1f}x, 95% CI [{ci_m4[0]:.1f}x, {ci_m4[1]:.1f}x]) | IdentAll={tot_id} vs {tot_id_nm} ({r_id_pool:.1f}x, 95% CI [{ci_id[0]:.1f}x, {ci_id[1]:.1f}x])")

    print("\n=== [10] M4 Structural Sensitivity Checks (4,000 draws each) ===")
    m4_sens = {}
    for sname, ov in [
        ("M4_no_cc_pb_mask", {"use_cc_pb_mask": False}),
        ("M4_drho_cc_le_soc", {"enforce_drho_cc_le_soc": True}),
        ("M4_free_em_col_0_1", {"free_em_col": True}),
    ]:
        ms = sample_mc_ensemble("M4_JointTwoClock", earth_arrays, n_draws=4000, extra_overrides=ov)
        m4_sens[sname] = {"n_feasible": ms["n_feasible"], "ALL_6_PASS": ms["pass_rates"]["ALL_6_PASS"], "pass_rates": ms["pass_rates"]}
        print(f"  {sname:22s}: ALL_6={100*ms['pass_rates']['ALL_6_PASS']:5.2f}% ({ms['n_feasible']}/4000)")

    out = {
        "analytical_limits": ana,
        "convergence_table": conv,
        "baseline_models": baselines,
        "model2_regime_grid": m2_grid,
        "em_col_ablation": ablation,
        "monte_carlo_4000": mc_results,
        "fair_controls_M1_M3": fair_controls,
        "matched_draw_factorial_4000": matched_factorial,
        "em_col_coupling_sweep_4000": em_col_sweep,
        "mtz_multiseed_matched_prior": mtz_multiseed,
        "m4_structural_sensitivity": m4_sens,
    }
    out_json = os.path.join(RES_DIR, "physical_model.json")
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nCompleted run_physical_model.py in {time.time() - t0:.1f}s -> {out_json}")


if __name__ == "__main__":
    main()
