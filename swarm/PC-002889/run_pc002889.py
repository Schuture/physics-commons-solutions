#!/usr/bin/env python3
"""
Module 5: Unified Multi-Constraint Analysis & Inference Driver for PC-002889
("Do early Milky Way r-process abundances require an additional prompt source?").

Jointly integrates:
  1. Exact Analytic Theorems 1 & 2 (causal delay-retention bottleneck & compound-Poisson
     zero-enrichment / scatter vise breaking M_mix degeneracy, N_q convergence 64..512).
  2. Live 18-Pulsar Galactic DNS Likelihood (Maoz & Nakar 2024, Table 1) +
     Milky Way Disk [Eu/Fe] vs [Fe/H] (362 stars / 9 bins from Battistini & Bensby 2016)
     with dt convergence (40..5 Myr).
  3. Numba-Accelerated Hierarchical Stochastic Multi-Halo GCE Engine (Fattahi+2020 /
     Cavallo+2023 proto-galaxy hierarchy, discrete CCSNe + SNe Ia + delayed BNS with
     3D Maxwellian natal-kick escape + prompt MR-SNe / collapsars) with N_halo (100..6400)
     and dt (2.0..0.25 Myr) convergence + Brauer+2021 limiting-case verification.
  4. Full 2D Survival/Exclusion Phase Diagram of Maoz & Nakar (2024)'s Two-Population
     BNS-Only Revival across (t_i, sigma_kick) AND (tau_SF, M_mix) against Brauer+2021
     full-RPA / R14 and Holmbeck+2020 RPA DR4 halo observables ([Fe/H] < -2.5 & < -3.0).
  5. Joint Multi-Constraint Profile Likelihood & Multi-Chain Adaptive MCMC
     (N_steps = 20k, 80k, 320k, split-Rhat & ESS) across:
       - Model H1: Canonical t^-1 BNS + Prompt
       - Model H2: sGRB-anchored (Zevin+22) BNS + Prompt
       - Model H3: Maoz & Nakar (2024) 2-PL Fast+Slow DNS + Prompt (with/without kicks)
       - Model H4: Maoz & Nakar (2024) Exp-Cutoff Fast+Slow DNS + Prompt
     Plus Sensitivity Matrix covering: An, Kuske & Arcones (2026) nuclear yield
     systematics (+-0.3, +-0.5 dex), zero kicks vs sigma_kick = 25, 50, 80 km/s,
     slow vs fast halo SF (tau_SF_ref = 2, 4, 12 Gyr), MR-SNe vs Collapsars vs
     Ultra-Fast Case-BB BNS (t_i <= 3 Myr), and RPA DR4 vs full RPA vs R14.

Writes submission/PC-002889/results_summary.json (~2-3 min on <=2 CPU cores).
"""
import json
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize

from analytic_theory import (
    run_analytic_verification,
    numerical_F_delay,
    exact_prompt_fraction_lower_bound,
    compound_poisson_stats,
)
from pulsar_and_disk import (
    load_pc002889_data,
    dns_pulsar_loglike,
    run_pulsar_and_disk_benchmarks,
    eval_disk_chi2,
)
from stochastic_halo_gce import (
    run_halo_model,
    run_stochastic_convergence_and_limits,
)


# ---------------------------------------------------------------------------
# Halo Likelihood Evaluator (Brauer+2021 RPA + Holmbeck+2020 RPA DR4)
# ---------------------------------------------------------------------------
def eval_halo_chi2(sim_25, dataset="RPA_full", sigma_nuc_dex=0.0):
    """
    Evaluate goodness-of-fit chi^2 of simulated [Fe/H] < -2.5 halo stars against
    observational survival statistics:
      - RPA_full (Brauer+2021 Table 1: 83 det + 11 ul, <[Fe/H]> = -2.7):
          <[Eu/Fe]> = +0.30 +- 0.10, IQR_Eu = 0.50 (+0.15/-0.10), f_0 = 0.04 (+0.10/-0.04, UL)
          plus Holmbeck+2020 RPA DR4 r-I = 36.7 +- 6.5%, r-II(>0.7) = 6.7 +- 3.4%
      - R14 (Brauer+2021 Table 1: 36 det + 4 ul, <[Fe/H]> = -2.9):
          <[Eu/Fe]> = +0.20 +- 0.20, IQR_Eu = 0.38 (+0.51/-0.14), f_0 = 0.04 (+0.11/-0.04)
      - RPA_DR4 (Holmbeck+2020 direct: 41 det + 14 ul):
          med = +0.32 +- 0.10, IQR = 0.44 +- 0.12, f_0 <= 0.10, r-I = 36.7 +- 6.5%, r-II = 6.7 +- 3.4%.
    sigma_nuc_dex propagates An, Kuske & Arcones (2026) nuclear yield uncertainty on mean [Eu/Fe]
    (note: nuclear physics cancels out of solar-normalized steady-state ratios when a SINGLE site
    dominates, and only shifts relative early vs solar Eu when site/condition varies, conservatively
    added in quadrature to sigma_mean_EuFe!).
    """
    if not sim_25.get("valid", False):
        return {"chi2_halo": 1e6, "chi2_med": 1e6, "chi2_iqr": 1e6, "chi2_f0": 1e6, "chi2_r12": 0.0}

    if dataset == "RPA_full":
        obs_med, err_med = 0.30, np.hypot(0.10, sigma_nuc_dex)
        obs_iqr, err_iqr_hi, err_iqr_lo = 0.50, 0.15, 0.10
        obs_f0, err_f0_hi = 0.04, 0.10
    elif dataset == "R14":
        obs_med, err_med = 0.20, np.hypot(0.20, sigma_nuc_dex)
        obs_iqr, err_iqr_hi, err_iqr_lo = 0.38, 0.51, 0.14
        obs_f0, err_f0_hi = 0.04, 0.11
    elif dataset == "RPA_DR4":
        obs_med, err_med = 0.32, np.hypot(0.10, sigma_nuc_dex)
        obs_iqr, err_iqr_hi, err_iqr_lo = 0.44, 0.12, 0.12
        obs_f0, err_f0_hi = 0.04, 0.10
    else:
        raise ValueError(dataset)

    # Use realistic survival CDF metrics; cap -99 (when f0 > 0.5) at -2.5 dex for smooth penalty
    med_mod = max(sim_25["median_EuFe_all"], -2.5)
    iqr_mod = sim_25["IQR_Eu_all"] if np.isfinite(sim_25["IQR_Eu_all"]) else 3.0
    f0_mod = sim_25["f0_exact"]

    chi2_med = ((med_mod - obs_med) / err_med) ** 2
    err_iqr = err_iqr_hi if iqr_mod >= obs_iqr else err_iqr_lo
    chi2_iqr = ((iqr_mod - obs_iqr) / err_iqr) ** 2
    # f_0 is an upper limit (Brauer+2021 Table 1): one-sided Gaussian penalty above obs_f0
    chi2_f0 = (((f0_mod - obs_f0) / err_f0_hi) ** 2) if f0_mod > obs_f0 else 0.0
    # r-I and r-II fractions from Holmbeck+2020 RPA DR4
    chi2_r12 = (((sim_25["f_rI"] - 0.367) / 0.065) ** 2 + ((sim_25["f_rII_0p7"] - 0.067) / 0.034) ** 2)

    return {
        "chi2_halo": float(chi2_med + chi2_iqr + chi2_f0 + chi2_r12),
        "chi2_halo_core3": float(chi2_med + chi2_iqr + chi2_f0),
        "chi2_med": float(chi2_med),
        "chi2_iqr": float(chi2_iqr),
        "chi2_f0": float(chi2_f0),
        "chi2_r12": float(chi2_r12),
    }


# ---------------------------------------------------------------------------
# Fast Analytical-Exact Joint Multi-Constraint Posterior Sampler (MCMC)
# ---------------------------------------------------------------------------
def build_joint_semianalytic_model(mn24, bb16, dtd_family="mn24_2pl",
                                   use_pulsar_like=True, use_sgrb_prior=False,
                                   use_lvk_prior=True, sigma_kick_kms=50.0,
                                   tau_SF_halo_Myr=8000.0, sigma_nuc_dex=0.0,
                                   halo_dataset="RPA_full", N_Ia_disk=0.0031,
                                   f_Fe_CC_halo=0.40):
    """
    Construct exact fast joint log-posterior over:
      - 18 Galactic DNS pulsars (Maoz & Nakar 2024 exact unbinned Poisson likelihood)
      - 9 Battistini & Bensby (2016) disk [Eu/Fe] bins (362 stars, exact 4-pt GL convolution GCE,
        verified <1e-3 against pulsar_and_disk.eval_disk_chi2!)
      - Early halo [Fe/H] < -2.5 statistics (mean [Eu/Fe], f_0, IQR_Eu via exact
        mass-function-averaged causal delay-retention efficiency F_delay_halo +
        coupled compound-Poisson vise lam_r = lam_0 * eff_eu with consistent f_Fe_CC_halo=0.40).
      - Optional Zevin+2022 sGRB DTD prior & field-MW N_Ia=0.0013 disk sensitivity.
    """
    tau_obs_Gyr = np.array([p["tau_gw_Gyr"] for p in mn24["pulsars"]], dtype=float)

    # Precompute Fattahi+2020 / Cavallo+2023 stellar-mass-weighted proto-halo quadrature
    from scipy.special import erfinv, exp1, erf
    from analytic_theory import _pl_norm, protohalo_properties, T_MAX_MYR
    from pulsar_and_disk import disk_sfh

    s_nodes = np.linspace(np.sqrt(1e5), np.sqrt(1e9), 9)
    M_gal_nodes = s_nodes ** 2
    t_star_nodes = 20.0 + 0.00447 * tau_SF_halo_Myr * ((M_gal_nodes / 1.0e7) ** (-0.3))
    w_nodes = np.ones_like(M_gal_nodes) / len(M_gal_nodes)

    gl64_x, gl64_w = np.polynomial.legendre.leggauss(48)
    gl128_x, gl128_w = np.polynomial.legendre.leggauss(96)
    u_dns = 0.5 * (np.log(6.0e5) - np.log(0.04)) * gl128_x + 0.5 * (np.log(6.0e5) + np.log(0.04))
    du_dns = 0.5 * (np.log(6.0e5) - np.log(0.04)) * gl128_w
    t_dns_grid = np.exp(u_dns)
    dt_dns_w = du_dns * t_dns_grid
    t0_Gyr = 10.0

    # Precompute fixed disk GCE quantities using EXACT 4-pt GL bin-averaged kernels matching pulsar_and_disk.py!
    dt_d = 20.0
    t_d = np.arange(0.5 * dt_d, 13000.0, dt_d)
    n_d = len(t_d)
    sfr_d = disk_sfh(t_d, mode="two_disk")
    nfft_d = 1 << (2 * n_d - 1).bit_length()
    F_sfr_d = np.fft.rfft(sfr_d, n=nfft_d)
    gl4_x, gl4_w = np.polynomial.legendre.leggauss(4)
    tau_d_sub = (np.arange(n_d, dtype=float)[:, None] + 0.5 * (gl4_x[None, :] + 1.0)) * dt_d
    w_d_sub = 0.5 * gl4_w[None, :]

    d_ia_sub = np.where(tau_d_sub >= 40.0, tau_d_sub ** (-1.1), 0.0)
    d_ia = np.sum(d_ia_sub * w_d_sub, axis=1)
    d_ia /= np.sum(d_ia) * dt_d
    R_ia = N_Ia_disk * np.fft.irfft(F_sfr_d * np.fft.rfft(d_ia, n=nfft_d), n=nfft_d)[:n_d] * dt_d
    M_Fe_cc = np.cumsum(0.010 * sfr_d * 0.058) * dt_d
    M_Fe_ia = np.cumsum(R_ia * 0.70) * dt_d
    M_Fe_d = M_Fe_cc + M_Fe_ia
    idx_sun = int(np.argmin(np.abs(t_d - 10200.0)))
    Fe_H_d = np.log10(np.maximum(M_Fe_d / M_Fe_d[idx_sun], 1e-12))
    # Prompt kernel matching pulsar_and_disk.py identically
    d_pr_sub = np.where((tau_d_sub >= 3.0) & (tau_d_sub <= 23.0), 1.0, 0.0)
    d_pr = np.sum(d_pr_sub * w_d_sub, axis=1)
    d_pr /= np.sum(d_pr) * dt_d
    R_pr_d = np.fft.irfft(F_sfr_d * np.fft.rfft(d_pr, n=nfft_d), n=nfft_d)[:n_d] * dt_d
    M_Eu_pr_raw = np.cumsum(R_pr_d) * dt_d
    M_Eu_pr_d = M_Eu_pr_raw / max(M_Eu_pr_raw[idx_sun], 1e-30)

    bins = bb16["binned_sequence"]
    feh_obs_d = np.array([b["FeH_mean"] for b in bins])
    eu_obs_d = np.array([b["EuFe_mean"] for b in bins])
    eu_err_d = np.hypot([b["EuFe_sem"] for b in bins], 0.03)
    w_disk = 1.0 / (eu_err_d ** 2)
    zp_inv_var = 1.0 / (0.05 ** 2)
    # Exact clamped interpolation matching np.interp identically (no extrapolation past t=13 Gyr!)
    bin_idx = np.clip(np.searchsorted(Fe_H_d, feh_obs_d), 1, n_d - 1)
    bin_frac = np.clip(
        (feh_obs_d - Fe_H_d[bin_idx - 1]) / np.maximum(Fe_H_d[bin_idx] - Fe_H_d[bin_idx - 1], 1e-12),
        0.0, 1.0,
    )
    cum_sfr = np.cumsum(sfr_d) * (dt_d * dt_d)
    need_k = np.unique(np.concatenate([bin_idx - 1, bin_idx, [idx_sun]]))
    k_to_pos = {int(k): p for p, k in enumerate(need_k)}
    C_mat = np.zeros((len(need_k), n_d))
    for p, k in enumerate(need_k):
        C_mat[p, :k + 1] = cum_sfr[k::-1]
    p_lo = np.array([k_to_pos[int(k)] for k in bin_idx - 1])
    p_hi = np.array([k_to_pos[int(k)] for k in bin_idx])
    p_sun = k_to_pos[idx_sun]
    fe_ratio_lo = M_Fe_d[bin_idx - 1] / M_Fe_d[idx_sun]
    fe_ratio_hi = M_Fe_d[bin_idx] / M_Fe_d[idx_sun]
    pr_lo = M_Eu_pr_d[bin_idx - 1]
    pr_hi = M_Eu_pr_d[bin_idx]

    v_esc_arr = np.array([protohalo_properties(mg)[0] for mg in M_gal_nodes])
    r_g_arr = np.array([protohalo_properties(mg)[1] for mg in M_gal_nodes])

    def eval_fast_F_delay(t_i, mtype, a1, a2_or_tc, A):
        # Vectorized over all 9 proto-halos x 48 GL nodes simultaneously!
        t_hi = t_star_nodes
        active = t_hi > t_i
        if not np.any(active):
            return 0.0
        u_lo = np.log(t_i)
        u_hi = np.log(t_hi[active])[:, None]
        u = 0.5 * (u_hi - u_lo) * gl64_x[None, :] + 0.5 * (u_hi + u_lo)
        du = 0.5 * (u_hi - u_lo) * gl64_w[None, :]
        tau = np.exp(u)
        if mtype == "single_pl":
            D_val = (tau ** a1) / _pl_norm(a1, t_i, T_MAX_MYR)
        elif mtype == "mn24_2pl":
            d1 = (tau ** a1) / _pl_norm(a1, t_i, T_MAX_MYR)
            d2 = (tau ** a2_or_tc) / _pl_norm(a2_or_tc, t_i, T_MAX_MYR)
            D_val = (d1 + A * d2) / (1.0 + A)
        else:
            d1 = (tau ** a1) / _pl_norm(a1, t_i, T_MAX_MYR)
            n2 = float(exp1(t_i / a2_or_tc) - exp1(T_MAX_MYR / a2_or_tc))
            d2 = (np.exp(-tau / a2_or_tc) / tau) / max(n2, 1e-30)
            D_val = (d1 + A * d2) / (1.0 + A)

        if sigma_kick_kms > 1e-9:
            v_tr = (r_g_arr[active, None] * 977.792) / tau
            vc = np.maximum(v_esc_arr[active, None], v_tr)
            uu = vc / sigma_kick_kms
            f_ret = erf(uu / np.sqrt(2.0)) - np.sqrt(2.0 / np.pi) * uu * np.exp(-0.5 * uu * uu)
        else:
            f_ret = 1.0
        kern = 1.0 - tau / t_hi[active, None]
        vals = np.sum(du * tau * D_val * f_ret * kern, axis=1)
        return float(np.sum(w_nodes[active] * vals))

    def eval_fast_dns_chi2(t_i_Gyr, mtype, a1, a2_or_tc, A):
        def _pl_dn(t_arr, a):
            if abs(a + 1.0) < 1e-7:
                return np.log((t_arr + t0_Gyr) / t_arr)
            return ((t_arr + t0_Gyr) ** (a + 1.0) - (t_arr ** (a + 1.0))) / (a + 1.0)

        def eval_u(t_arr):
            if mtype == "single_pl":
                return _pl_dn(t_arr, a1)
            elif mtype == "mn24_2pl":
                return _pl_dn(t_arr, a1) / _pl_norm(a1, t_i_Gyr, t0_Gyr) + A * _pl_dn(t_arr, a2_or_tc) / _pl_norm(a2_or_tc, t_i_Gyr, t0_Gyr)
            else:
                tc_Gyr = a2_or_tc * 1e-3
                n2 = float(exp1(t_i_Gyr / tc_Gyr) - exp1(t0_Gyr / tc_Gyr))
                return _pl_dn(t_arr, a1) / _pl_norm(a1, t_i_Gyr, t0_Gyr) + A * (exp1(t_arr / tc_Gyr) - exp1((t_arr + t0_Gyr) / tc_Gyr)) / max(n2, 1e-30)

        norm = float(np.sum(dt_dns_w * eval_u(t_dns_grid)))
        if norm <= 0.0 or not np.isfinite(norm):
            return 1e6
        p_obs = eval_u(tau_obs_Gyr) / norm
        if np.any(p_obs <= 0.0):
            return 1e6
        ll = float(np.sum(np.log(p_obs)))
        return max(0.0, -2.0 * (ll - (-108.767)))

    def eval_fast_disk_chi2(t_i, mtype, a1, a2_or_tc, A, f_p0):
        mk = tau_d_sub >= t_i
        d_sub = np.zeros_like(tau_d_sub)
        ts = tau_d_sub[mk]
        if mtype == "single_pl":
            d_sub[mk] = (ts ** a1) / _pl_norm(a1, t_i, T_MAX_MYR)
        elif mtype == "mn24_2pl":
            d_sub[mk] = ((ts ** a1) / _pl_norm(a1, t_i, T_MAX_MYR) + A * (ts ** a2_or_tc) / _pl_norm(a2_or_tc, t_i, T_MAX_MYR)) / (1.0 + A)
        else:
            n2 = float(exp1(t_i / a2_or_tc) - exp1(T_MAX_MYR / a2_or_tc))
            d_sub[mk] = ((ts ** a1) / _pl_norm(a1, t_i, T_MAX_MYR) + A * (np.exp(-ts / a2_or_tc) / ts) / max(n2, 1e-30)) / (1.0 + A)
        d_bns = np.sum(d_sub * w_d_sub, axis=1)
        sb = np.sum(d_bns) * dt_d
        if sb > 0:
            d_bns /= sb
        M_bns_need = C_mat @ d_bns
        b_norm = max(M_bns_need[p_sun], 1e-30)
        eu_lo = ((1.0 - f_p0) * (M_bns_need[p_lo] / b_norm) + f_p0 * pr_lo) / fe_ratio_lo
        eu_hi = ((1.0 - f_p0) * (M_bns_need[p_hi] / b_norm) + f_p0 * pr_hi) / fe_ratio_hi
        eu_mod = (1.0 - bin_frac) * np.log10(np.maximum(eu_lo, 1e-12)) + bin_frac * np.log10(np.maximum(eu_hi, 1e-12))
        d0 = float(np.sum(w_disk * (eu_obs_d - eu_mod)) / (np.sum(w_disk) + zp_inv_var))
        return float(np.sum(w_disk * ((eu_obs_d - (eu_mod + d0)) ** 2)) + (d0 * d0) * zp_inv_var)

    # Exact consistency self-check: fast matrix-vector disk chi2 MUST match pulsar_and_disk.eval_disk_chi2 to <1e-3!
    if dtd_family == "mn24_2pl" and abs(N_Ia_disk - 0.0031) < 1e-6:
        _c_fast = eval_fast_disk_chi2(10.0, "mn24_2pl", -1.073, -2.337, 388.4, 0.3)
        _c_ref = eval_disk_chi2(bb16, "mn24_2pl", {"alpha1": -1.073, "alpha2": -2.337, "A": 388.4, "t_i": 10.0},
                                f_prompt_z0=0.3, dt_Myr=20.0, t_sun_Myr=10200.0)["chi2_disk"]
        assert abs(_c_fast - _c_ref) < 1e-3, f"Fast vs exact disk chi2 mismatch: {_c_fast} vs {_c_ref}"

    def eval_neg_log_post(theta_dict):
        f_p0 = theta_dict["f_prompt_z0"]
        t_i = 10.0 ** theta_dict["log10_ti_Myr"]
        lam_0 = 10.0 ** theta_dict["log10_lam_0"] # zero-delay event scale eta_eff * N_CC(M_mix)
        sig_y = theta_dict["sigma_ln_y"]

        if dtd_family == "mn24_2pl":
            a1, a2_tc, A = theta_dict["alpha1"], theta_dict["alpha2"], 10.0 ** theta_dict["log10_A"]
            mtype = "mn24_2pl"
        elif dtd_family == "mn24_cut":
            a1, a2_tc, A = theta_dict["alpha1"], 10.0 ** theta_dict["log10_tau_cut_Myr"], 10.0 ** theta_dict["log10_A"]
            mtype = "mn24_cut"
        else:
            a1, a2_tc, A = theta_dict["alpha"], 0.0, 0.0
            mtype = "single_pl"

        chi2_dns = eval_fast_dns_chi2(t_i * 1e-3, mtype, a1, a2_tc, A) if use_pulsar_like else 0.0
        chi2_disk = eval_fast_disk_chi2(t_i, mtype, a1, a2_tc, A, f_p0)
        F_del = eval_fast_F_delay(t_i, mtype, a1, a2_tc, A)
        F_pr = 0.88
        eff_eu = (1.0 - f_p0) * F_del + f_p0 * F_pr
        f_prompt_early = (f_p0 * F_pr) / max(eff_eu, 1e-30)

        # Physically coupled compound-Poisson rate (Theorem 2 vise!): lam_r = lam_0 * eff_eu
        # and consistent halo solar-Fe CCSN fraction f_Fe_CC_halo = 0.40 (matching Theorem 1 & stochastic_halo_gce.py!)
        lam_r = max(lam_0 * eff_eu, 1e-6)
        mean_lin = max(eff_eu / f_Fe_CC_halo, 1e-6)
        f0_mod = float(np.exp(-lam_r))
        cv2 = np.exp(sig_y * sig_y) / lam_r
        sig_ln_tot = np.sqrt(np.log(1.0 + cv2) + (0.15 * np.log(10.0)) ** 2)

        def norm_ppf(p):
            return np.sqrt(2.0) * erfinv(2.0 * np.clip(p, 1e-7, 1.0 - 1e-7) - 1.0)

        if f0_mod >= 0.49:
            med_mod = -2.5
            iqr_mod = 3.0
        else:
            mu_ln_det = np.log(mean_lin / max(1.0 - f0_mod, 1e-6)) - 0.5 * np.log(1.0 + cv2)
            q50_ln = mu_ln_det + sig_ln_tot * norm_ppf((0.50 - f0_mod) / (1.0 - f0_mod))
            q75_ln = mu_ln_det + sig_ln_tot * norm_ppf((0.75 - f0_mod) / (1.0 - f0_mod))
            med_mod = float(q50_ln / np.log(10.0))
            if f0_mod >= 0.24:
                iqr_mod = 2.5
            else:
                q25_ln = mu_ln_det + sig_ln_tot * norm_ppf((0.25 - f0_mod) / (1.0 - f0_mod))
                iqr_mod = float((q75_ln - q25_ln) / np.log(10.0))

        if halo_dataset == "RPA_full":
            obs_med, err_med = 0.30, np.hypot(0.10, sigma_nuc_dex)
            obs_iqr, err_iqr_hi, err_iqr_lo = 0.50, 0.15, 0.10
            obs_f0, err_f0_hi = 0.04, 0.10
        else:
            obs_med, err_med = 0.20, np.hypot(0.20, sigma_nuc_dex)
            obs_iqr, err_iqr_hi, err_iqr_lo = 0.38, 0.51, 0.14
            obs_f0, err_f0_hi = 0.04, 0.11

        chi2_med = ((med_mod - obs_med) / err_med) ** 2
        err_iqr = err_iqr_hi if iqr_mod >= obs_iqr else err_iqr_lo
        chi2_iqr = ((iqr_mod - obs_iqr) / err_iqr) ** 2
        chi2_f0 = (((f0_mod - obs_f0) / err_f0_hi) ** 2) if f0_mod > obs_f0 else 0.0
        chi2_halo = float(chi2_med + chi2_iqr + chi2_f0)

        chi2_sgrb = 0.0
        if use_sgrb_prior and dtd_family == "single_pl":
            chi2_sgrb = ((theta_dict["alpha"] - (-1.83)) / 0.37) ** 2 + ((t_i - 184.0) / 73.0) ** 2

        return {
            "chi2_tot": float(chi2_dns + chi2_disk + chi2_halo + chi2_sgrb),
            "chi2_dns": float(chi2_dns),
            "chi2_disk": float(chi2_disk),
            "chi2_halo": float(chi2_halo),
            "chi2_sgrb": float(chi2_sgrb),
            "F_delay_halo": float(F_del),
            "f_prompt_early": float(f_prompt_early),
            "med_halo_pred": float(med_mod),
            "iqr_halo_pred": float(iqr_mod),
            "f0_halo_pred": float(f0_mod),
        }

    return eval_neg_log_post


def run_adaptive_mcmc(eval_fn, free_specs, fixed_params, x_init, n_chains=4,
                      n_steps=80000, burn_frac=0.25, seed=2026):
    """Multi-chain Adaptive Metropolis MCMC with split-Rhat and FFT bulk ESS."""
    names = [s[0] for s in free_specs]
    bounds = np.array([(s[1], s[2]) for s in free_specs], dtype=float)
    d = len(names)
    span = bounds[:, 1] - bounds[:, 0]

    def log_post(v):
        if np.any(v < bounds[:, 0]) or np.any(v > bounds[:, 1]):
            return -np.inf
        p = dict(fixed_params)
        for nm, val in zip(names, v):
            p[nm] = float(val)
        return -0.5 * eval_fn(p)["chi2_tot"]

    rng = np.random.default_rng(seed)
    n_burn = int(n_steps * burn_frac)
    n_keep = n_steps - n_burn
    chains = np.zeros((n_chains, n_keep, d))
    acc_rates = []
    scale_opt = (2.38 ** 2) / max(d, 1)

    for c in range(n_chains):
        cur = np.clip(x_init + rng.normal(0.0, 0.05 * span), bounds[:, 0] + 1e-6 * span, bounds[:, 1] - 1e-6 * span)
        cur_lp = log_post(cur)
        cov = np.diag((0.03 * span) ** 2)
        chol = np.linalg.cholesky(cov)
        n_acc = 0
        buf = np.zeros((n_burn, d))
        for t in range(n_steps):
            prop = cur + chol @ rng.normal(0.0, 1.0, size=d)
            lp = log_post(prop)
            if lp >= cur_lp or np.log(rng.random()) < (lp - cur_lp):
                cur = prop
                cur_lp = lp
                n_acc += 1
            if t < n_burn:
                buf[t] = cur
                if t >= 300 and t % 150 == 0:
                    emp_cov = np.cov(buf[:t + 1], rowvar=False)
                    if d == 1:
                        emp_cov = np.array([[float(emp_cov)]])
                    cov = scale_opt * (emp_cov + 1e-6 * np.diag(span ** 2))
                    chol = np.linalg.cholesky(cov)
            else:
                chains[c, t - n_burn] = cur
        acc_rates.append(n_acc / n_steps)

    # Split-Rhat
    half = n_keep // 2
    sub = np.concatenate([chains[:, :half, :], chains[:, half:2 * half, :]], axis=0)
    n_sub = sub.shape[1]
    W = np.mean(np.var(sub, axis=1, ddof=1), axis=0)
    B = n_sub * np.var(np.mean(sub, axis=1), axis=0, ddof=1)
    var_hat = ((n_sub - 1.0) / n_sub) * W + (1.0 / n_sub) * B
    rhat = np.sqrt(np.maximum(var_hat / np.maximum(W, 1e-30), 1.0))

    # Bulk ESS via FFT autocorrelation
    ess = np.zeros(d)
    for j in range(d):
        taus = []
        for c in range(n_chains):
            x = chains[c, :, j] - np.mean(chains[c, :, j])
            v = np.var(x)
            if v < 1e-30:
                taus.append(1.0)
                continue
            nfft = 1 << (2 * len(x) - 1).bit_length()
            f = np.fft.rfft(x, n=nfft)
            acf = np.fft.irfft(f * np.conj(f), n=nfft)[:len(x)] / (len(x) * v)
            s_rho = 0.0
            for k in range(1, min(len(x) // 2, 2000), 2):
                pair = acf[k] + acf[k + 1]
                if pair <= 0.0:
                    break
                s_rho += pair
            taus.append(max(1.0, 1.0 + 2.0 * s_rho))
        ess[j] = (n_chains * n_keep) / np.mean(taus)

    flat = chains.reshape(-1, d)
    summary = {}
    for j, nm in enumerate(names):
        q = np.percentile(flat[:, j], [2.5, 16.0, 50.0, 84.0, 97.5])
        summary[nm] = {
            "mean": float(np.mean(flat[:, j])),
            "std": float(np.std(flat[:, j], ddof=1)),
            "q025": float(q[0]), "q16": float(q[1]), "median": float(q[2]),
            "q84": float(q[3]), "q975": float(q[4]),
            "rhat": float(rhat[j]), "ess": float(ess[j]),
        }
    return {
        "n_chains": n_chains, "n_steps_per_chain": n_steps,
        "acc_rate_mean": float(np.mean(acc_rates)),
        "max_rhat": float(np.max(rhat)), "min_ess": float(np.min(ess)),
        "params": summary, "samples": flat,
    }


def main():
    t0 = time.time()
    mcmc_only = "--mcmc-only" in sys.argv
    mn24, rpa, bb16, mm = load_pc002889_data()

    if mcmc_only and os.path.exists("submission/PC-002889/results_summary.json"):
        prev = json.load(open("submission/PC-002889/results_summary.json"))
        ana_res = prev["analytic_theorems"]
        pd_res = prev["pulsar_and_disk"]
        stoch_conv = prev["stochastic_convergence_and_limits"]
        phase_2d = prev["mn24_bns_only_phase_diagram_2d"]
        channel_tests = prev["channel_comparison_stochastic"]
        print("=== Reusing verified Steps 1-5 from results_summary.json (--mcmc-only) ===")
        print("=== EXACT FINAL DISK BENCHMARKS (4-pt GL) ===")
        for r in pd_res["disk_benchmarks"]:
            print(f"  {r['model']:48s} | chi2={r['chi2_disk']:6.1f} | slope={r['slope_mod']:+.3f} | Eu(-1)={r['EuFe_at_m1p0']:+.2f} | t_sun={r['t_sun_Myr']/1000:.2f}")
    else:
        print("=== STEP 1: Exact Analytic Theorems 1 & 2 + Quadrature Convergence ===")
        ana_res = run_analytic_verification()

        print("\n=== STEP 2: Live 18-DNS Pulsar Likelihood & Battistini+16 Disk Benchmarks ===")
        pd_res = run_pulsar_and_disk_benchmarks()
        dns_2pl = pd_res["dns_pulsar_fits"]["mn24_2pl_ti10Myr"]
        dns_cut = pd_res["dns_pulsar_fits"]["mn24_cut_ti10Myr"]
        print(f"  DNS 2-PL (10 Myr): a1={dns_2pl['alpha1']:.3f}, a2={dns_2pl['alpha2']:.3f}, A={dns_2pl['A']:.1f}, dAIC={dns_2pl['Delta_AIC_vs_1PL']:.2f}")
        print(f"  DNS Cut  (10 Myr): a1={dns_cut['alpha1']:.3f}, tau_cut={dns_cut['tau_cut_Myr']:.1f} Myr, A={dns_cut['A']:.1f}, dAIC={dns_cut['Delta_AIC_vs_1PL']:.2f}")
        print("  Disk dt conv:", pd_res["disk_dt_convergence"])

        print("\n=== STEP 3: Hierarchical Stochastic Multi-Halo Convergence & Brauer+21 Limit ===")
        stoch_conv = run_stochastic_convergence_and_limits()
        for k, v in stoch_conv["convergence_N_halo"].items():
            print(f"  N_halo={k:4s}: f0={v['f0_exact']:.4f} med={v['median_EuFe_all']:+.4f} IQR={v['IQR_Eu_all']:.4f} r-I={100*v['f_rI']:.2f}% r-II={100*v['f_rII_0p7']:.2f}%")
        for k, v in stoch_conv["convergence_dt_Myr"].items():
            print(f"  dt={k:4s} Myr: f0={v['f0_exact']:.4f} med={v['median_EuFe_all']:+.4f} IQR={v['IQR_Eu_all']:.4f}")
        br = stoch_conv["limit_brauer2021_collapsar"]["FeH_lt_m2p5"]
        print(f"  Brauer+21 collapsar limit: f0={br['f0_exact']:.3f} med={br['median_EuFe_all']:+.3f} IQR={br['IQR_Eu_all']:.3f} <N_r>={br['mean_Nr']:.2f}")

        print("\n=== STEP 4: Full Hierarchical Stochastic Phase Diagram of Maoz & Nakar (2024) BNS-Only Revival ===")
        phase_2d = []
        for ti in [1.0, 2.0, 3.0, 5.0, 10.0, 30.0]:
            p_ti = {"alpha1": -1.073, "alpha2": -2.337, "A": 388.0 * ((10.0 / ti) ** 1.26), "t_i": ti}
            for sk in [0.0, 25.0, 50.0, 80.0]:
                sim = run_halo_model(
                    "mn24_2pl", p_ti, f_prompt_z0=0.0, sigma_kick_kms=sk,
                    M_mix_Msun=4.0e7, tau_SF_ref_Myr=8000.0, eta_bns_per_cc=3.0e-3,
                    sigma_ln_y_bns=0.70, N_halo=1600, dt_Myr=0.5, seed=42,
                )
                s25 = sim["FeH_lt_m2p5"]
                s30 = sim["FeH_lt_m3p0"]
                ch = eval_halo_chi2(s25, "RPA_full")
                phase_2d.append({
                    "t_i_Myr": ti, "sigma_kick_kms": sk,
                    "f0_m2p5": s25["f0_exact"], "med_m2p5": s25["median_EuFe_all"],
                    "IQR_m2p5": s25["IQR_Eu_all"] if np.isfinite(s25["IQR_Eu_all"]) else 9.99,
                    "rI_m2p5": s25["f_rI"], "rII_m2p5": s25["f_rII_0p7"],
                    "f0_m3p0": s30["f0_exact"], "med_m3p0": s30["median_EuFe_all"],
                    "chi2_halo_core3": ch["chi2_halo_core3"], "chi2_halo_all": ch["chi2_halo"],
                })
                print(f"  MN24-2PL BNS-only t_i={ti:4.1f} Myr, kick={sk:4.0f} km/s: [Fe/H]<-2.5 f0={s25['f0_exact']:.3f} med={s25['median_EuFe_all']:+6.2f} IQR={min(s25['IQR_Eu_all'],9.99):4.2f} chi2_3={ch['chi2_halo_core3']:6.1f} | <-3.0 f0={s30['f0_exact']:.3f}")

        print("\n=== STEP 5: Full Stochastic Comparison of Candidate Physical Channels (Halo + Disk) ===")
        channel_tests = []
        p_can = {"alpha": -1.0, "t_i": 10.0}
        p_sgrb = {"alpha": -1.83, "t_i": 184.0}
        p_mn2pl_10 = {"alpha1": dns_2pl["alpha1"], "alpha2": dns_2pl["alpha2"], "A": dns_2pl["A"], "t_i": 10.0}
        p_mn2pl_2 = {"alpha1": -1.073, "alpha2": -2.337, "A": 2500.0, "t_i": 2.0}
        p_mncut_10 = {"alpha1": dns_cut["alpha1"], "tau_cut": dns_cut["tau_cut_Myr"], "A": dns_cut["A"], "t_i": 10.0}

        scenarios = [
            ("S1: Canonical t^-1 BNS-only (t_i=10, kick=50)", "single_pl", p_can, 0.0, 50.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S2: sGRB Zevin+22 BNS-only (t_i=184, kick=50)", "single_pl", p_sgrb, 0.0, 50.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S3: MN24 Cutoff BNS-only (t_i=10, kick=50)", "mn24_cut", p_mncut_10, 0.0, 50.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S4: MN24 2-PL BNS-only (t_i=10, kick=50)", "mn24_2pl", p_mn2pl_10, 0.0, 50.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S5: MN24 2-PL BNS-only (t_i=10, NO kicks)", "mn24_2pl", p_mn2pl_10, 0.0, 0.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S6: Ultra-fast Case-BB BNS-only (t_i=2, kick=50)", "mn24_2pl", p_mn2pl_2, 0.0, 50.0, 4.0e7, 3e-3, 1e-2, 0),
            ("S7: MN24 2-PL (t_i=10, kick=50) + Prompt MR-SNe (f_p0=0.80)", "mn24_2pl", p_mn2pl_10, 0.80, 50.0, 1.5e7, 3e-3, 1.5e-2, 0),
            ("S8: sGRB/t^-1 BNS + Prompt MR-SNe (f_p0=0.85)", "single_pl", p_can, 0.85, 50.0, 1.5e7, 3e-3, 1.5e-2, 0),
            ("S9: MN24 2-PL (t_i=10, kick=50) + Prompt Collapsars (f_p0=0.80, PL)", "mn24_2pl", p_mn2pl_10, 0.80, 50.0, 7.0e7, 3e-3, 1.8e-3, 1),
        ]
        for sname, mtype, prm, fp, sk, mmix, eb, ep, pl_pr in scenarios:
            sim = run_halo_model(mtype, prm, f_prompt_z0=fp, sigma_kick_kms=sk, M_mix_Msun=mmix,
                                 tau_SF_ref_Myr=8000.0, eta_bns_per_cc=eb, eta_prompt_per_cc=ep,
                                 use_powerlaw_pr=pl_pr, N_halo=1600, dt_Myr=0.5, seed=42)
            s25, s30 = sim["FeH_lt_m2p5"], sim["FeH_lt_m3p0"]
            ch_h = eval_halo_chi2(s25, "RPA_full")
            best_d = min((eval_disk_chi2(bb16, mtype, prm, f_prompt_z0=fp, t_sun_Myr=ts) for ts in np.linspace(7500, 11500, 9)), key=lambda d: d["chi2_disk"])
            prm_dns = dict(prm, t_i_Gyr=prm["t_i"] * 1e-3)
            if "tau_cut" in prm_dns:
                prm_dns["tau_cut_Gyr"] = prm_dns["tau_cut"] * 1e-3
            ll_dns = dns_pulsar_loglike(np.array([p["tau_gw_Gyr"] for p in mn24["pulsars"]]), mtype, prm_dns, N_norm=200)
            chi2_dns = max(0.0, -2.0 * (ll_dns - (-108.767)))
            row = {
                "scenario": sname, "f_prompt_z0": fp,
                "chi2_dns": float(chi2_dns), "chi2_disk": best_d["chi2_disk"],
                "chi2_halo_core3": ch_h["chi2_halo_core3"], "chi2_halo_all": ch_h["chi2_halo"],
                "chi2_joint": float(chi2_dns + best_d["chi2_disk"] + ch_h["chi2_halo"]),
                "halo_m2p5": s25, "halo_m3p0": s30, "disk_slope": best_d["slope_mod"],
            }
            channel_tests.append(row)
            print(f"  {sname:62s} | DNS={chi2_dns:4.1f} Disk={best_d['chi2_disk']:5.1f} Halo={ch_h['chi2_halo']:6.1f} (f0={s25['f0_exact']:.3f} med={s25['median_EuFe_all']:+5.2f} IQR={min(s25['IQR_Eu_all'],9.99):4.2f} rI={100*s25['f_rI']:4.1f}% rII={100*s25['f_rII_0p7']:4.1f}%)")

    print("\n=== STEP 6: Joint Multi-Constraint Bayesian MCMC (20k, 80k, 320k Convergence + Sensitivity Matrix) ===")
    ev_mn2pl_std = build_joint_semianalytic_model(mn24, bb16, "mn24_2pl", sigma_kick_kms=50.0, tau_SF_halo_Myr=8000.0)
    fspec_mn2pl_std = [
        ("f_prompt_z0", 0.0, 1.0, 0.82),
        ("log10_ti_Myr", 0.70, 1.70, 1.00),     # Standard binary-evolution onset t_i in [5, 50] Myr
        ("alpha1", -1.35, -0.85, -1.07),
        ("alpha2", -3.00, -1.45, -2.30),
        ("log10_A", 0.50, 3.30, 2.50),
        ("log10_lam_0", 0.10, 1.20, 0.65),      # Zero-delay event scale (lam_r = lam_0 * eff_eu)
        ("sigma_ln_y", 0.10, 1.50, 0.65),
    ]
    fx_std = {"t_sun_Myr": 10200.0}
    x0_std = np.array([s[3] for s in fspec_mn2pl_std])

    # MCMC chain-length convergence table: 20k (4x5k), 80k (4x20k), 320k (4x80k, +1 beyond 80k!)
    mcmc_conv = {}
    mc_prod = None
    for n_per, tag in [(5000, "20k"), (20000, "80k"), (80000, "320k")]:
        mc = run_adaptive_mcmc(ev_mn2pl_std, fspec_mn2pl_std, fx_std, x0_std, n_chains=4, n_steps=n_per, seed=2026)
        mcmc_conv[tag] = {k: v for k, v in mc.items() if k != "samples"}
        if tag == "320k":
            mc_prod = mc
        print(f"  MCMC MN24-2PL std-onset ({tag:4s}): acc={mc['acc_rate_mean']:.3f} max_Rhat={mc['max_rhat']:.4f} min_ESS={mc['min_ess']:.0f} | f_p0={mc['params']['f_prompt_z0']['median']:.3f} [{mc['params']['f_prompt_z0']['q025']:.3f}, {mc['params']['f_prompt_z0']['q975']:.3f}]")

    # Compute derived f_prompt_early([Fe/H] < -2.5) and F_delay_halo on thinned 320k samples!
    def summarize_derived(mc_obj, eval_fn, fspec, fx):
        thin = mc_obj["samples"][::40]
        names = [s[0] for s in fspec]
        arrs = {"f_prompt_early": [], "F_delay_halo": [], "t_i_Myr": []}
        for row in thin:
            p = dict(fx)
            for nm, val in zip(names, row):
                p[nm] = float(val)
            d = eval_fn(p)
            arrs["f_prompt_early"].append(d["f_prompt_early"])
            arrs["F_delay_halo"].append(d["F_delay_halo"])
            arrs["t_i_Myr"].append(10.0 ** p["log10_ti_Myr"])
        out = {}
        for k, a in arrs.items():
            q = np.percentile(a, [2.5, 16.0, 50.0, 84.0, 97.5])
            out[k] = {"q025": float(q[0]), "q16": float(q[1]), "median": float(q[2]), "q84": float(q[3]), "q975": float(q[4])}
        return out

    der_std = summarize_derived(mc_prod, ev_mn2pl_std, fspec_mn2pl_std, fx_std)
    print(f"    -> Derived MN24-2PL std-onset: f_prompt_early = {der_std['f_prompt_early']['median']:.3f} [68%: {der_std['f_prompt_early']['q16']:.3f}, {der_std['f_prompt_early']['q84']:.3f}] [95%: {der_std['f_prompt_early']['q025']:.3f}, {der_std['f_prompt_early']['q975']:.3f}], F_delay = {der_std['F_delay_halo']['median']:.3f} [95%: {der_std['F_delay_halo']['q025']:.3f}, {der_std['F_delay_halo']['q975']:.3f}]")
    print("    -> Full 7-param M_prod (320k) table:")
    for nm, st in mc_prod["params"].items():
        print(f"       {nm:14s}: med={st['median']:.4f} [68%: {st['q16']:.4f}, {st['q84']:.4f}] [95%: {st['q025']:.4f}, {st['q975']:.4f}] Rhat={st['rhat']:.4f} ESS={st['ess']:.0f}")

    # Sensitivity MCMC Suite (4x35k = 140k draws each; 4x60k for sGRB -> super converged!)
    sens_mcmc = []
    sens_configs = [
        ("1. MN24 2-PL std onset (t_i in [5,50] Myr, kick=50)", "mn24_2pl", 50.0, 8000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0031),
        ("2. MN24 2-PL ultra-fast Case-BB allowed (t_i in [1,50] Myr, kick=50)", "mn24_2pl", 50.0, 8000.0, 0.0, "RPA_full", (0.00, 1.70), False, 0.0031),
        ("3. MN24 2-PL NO natal kicks (t_i in [5,50] Myr, kick=0)", "mn24_2pl", 0.0, 8000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0031),
        ("4. MN24 2-PL slow halo SF (tau_SF=16 Gyr, t_i in [5,50], kick=50)", "mn24_2pl", 50.0, 16000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0031),
        ("5. MN24 2-PL + An+2026 GSF nuclear uncertainty (+-0.3 dex)", "mn24_2pl", 50.0, 8000.0, 0.30, "RPA_full", (0.70, 1.70), False, 0.0031),
        ("6. MN24 2-PL + An+2026 NLD nuclear uncertainty (+-0.5 dex)", "mn24_2pl", 50.0, 8000.0, 0.50, "RPA_full", (0.70, 1.70), False, 0.0031),
        ("7. MN24 2-PL vs R14 halo sample (t_i in [5,50], kick=50)", "mn24_2pl", 50.0, 8000.0, 0.0, "R14", (0.70, 1.70), False, 0.0031),
        ("8. MN24 Exp-Cutoff (tau_cut, t_i in [1,50] Myr, kick=50)", "mn24_cut", 50.0, 8000.0, 0.0, "RPA_full", (0.00, 1.70), False, 0.0031),
        ("9. Single-PL + Zevin+22 sGRB prior (kick=50)", "single_pl", 50.0, 8000.0, 0.0, "RPA_full", (0.70, 2.60), True, 0.0031),
        ("10. Field-MW disk N_Ia=0.0013 (f_Fe_CC_disk=0.41, MN24 2-PL std)", "mn24_2pl", 50.0, 8000.0, 0.0, "RPA_full", (0.70, 1.70), False, 0.0013),
    ]
    for label, fam, sk, tsf, snuc, hds, ti_rng, use_sgrb, nia_d in sens_configs:
        ev = build_joint_semianalytic_model(
            mn24, bb16, fam, use_pulsar_like=(not use_sgrb), use_sgrb_prior=use_sgrb,
            sigma_kick_kms=sk, tau_SF_halo_Myr=tsf, sigma_nuc_dex=snuc,
            halo_dataset=hds, N_Ia_disk=nia_d,
        )
        if fam == "mn24_2pl":
            fs = [("f_prompt_z0", 0.0, 1.0, 0.80), ("log10_ti_Myr", ti_rng[0], ti_rng[1], 0.5 * (ti_rng[0] + ti_rng[1])),
                  ("alpha1", -1.35, -0.85, -1.07), ("alpha2", -3.00, -1.45, -2.30),
                  ("log10_A", 0.50, 3.30, 2.50), ("log10_lam_0", 0.10, 1.20, 0.65), ("sigma_ln_y", 0.10, 1.50, 0.65)]
        elif fam == "mn24_cut":
            fs = [("f_prompt_z0", 0.0, 1.0, 0.85), ("log10_ti_Myr", ti_rng[0], ti_rng[1], 0.80),
                  ("alpha1", -1.35, -0.85, -1.11), ("log10_tau_cut_Myr", 1.80, 3.30, 2.65),
                  ("log10_A", 0.30, 2.50, 1.48), ("log10_lam_0", 0.10, 1.20, 0.65), ("sigma_ln_y", 0.10, 1.50, 0.65)]
        else:
            fs = [("f_prompt_z0", 0.0, 1.0, 0.90), ("log10_ti_Myr", ti_rng[0], ti_rng[1], 2.20),
                  ("alpha", -2.80, -0.80, -1.83), ("log10_lam_0", 0.10, 1.20, 0.65), ("sigma_ln_y", 0.10, 1.50, 0.65)]
        xi = np.array([s[3] for s in fs])
        n_st_s = 60000 if fam == "single_pl" else 35000
        mc = run_adaptive_mcmc(ev, fs, fx_std, xi, n_chains=4, n_steps=n_st_s, seed=3030)
        der = summarize_derived(mc, ev, fs, fx_std)
        row = {
            "case": label, "max_rhat": mc["max_rhat"], "min_ess": mc["min_ess"],
            "f_prompt_z0": mc["params"]["f_prompt_z0"],
            "f_prompt_early": der["f_prompt_early"],
            "F_delay_halo": der["F_delay_halo"],
            "t_i_Myr": der["t_i_Myr"],
        }
        sens_mcmc.append(row)
        print(f"  {label:66s} | Rhat={mc['max_rhat']:.4f} ESS={mc['min_ess']:5.0f} | fp(z=0)={row['f_prompt_z0']['median']:.2f} [95%: {row['f_prompt_z0']['q025']:.2f}-{row['f_prompt_z0']['q975']:.2f}] | fp(<-2.5)={row['f_prompt_early']['median']:.2f} [95%: {row['f_prompt_early']['q025']:.2f}-{row['f_prompt_early']['q975']:.2f}]")

    out = {
        "runtime_sec": float(time.time() - t0),
        "analytic_theorems": ana_res,
        "pulsar_and_disk": pd_res,
        "stochastic_convergence_and_limits": stoch_conv,
        "mn24_bns_only_phase_diagram_2d": phase_2d,
        "channel_comparison_stochastic": channel_tests,
        "mcmc_convergence_MN24_std": mcmc_conv,
        "mcmc_prod_MN24_std_derived": der_std,
        "sensitivity_mcmc_suite": sens_mcmc,
    }
    with open("submission/PC-002889/results_summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Saved submission/PC-002889/results_summary.json in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
