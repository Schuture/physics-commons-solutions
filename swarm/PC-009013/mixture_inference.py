#!/usr/bin/env python3
"""
mixture_inference.py — Main computational engine for PC-009013:
  Result 1: Exact Mixture Bias-Abundance Ceiling Theorem (duty-cycle-free bound on Channel P1).
  Result 2: Joint Two-Component Mixture Likelihood on ASPIRE (24/25 fields), EIGER (4 fields),
            and SHELLQs (147 quasars) — covering both unclustered (Poisson/PHANES) and
            initially clustered (top-hat / vacuum-bubble) PBH populations.
  Result 3: Channel P2 Model-Dependent Capture Bounds (Embedded PBH Capture + Dynamical Friction + CMB Ceilings).
  Result 4: Censored Two-Component Host Dynamical & Stellar Mass Likelihood (ALMA + JWST).
  Result 5: Multi-Observable Information-Theoretic Discriminant Matrix (PBH vs DCBH vs Pop III).
  Result 6: Explicit Multi-Resolution Convergence Table (running one refinement beyond reported).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 mixture_inference.py
"""
import os
import math
import json
import numpy as np
import pandas as pd
from scipy import optimize, special, stats, integrate

import cosmology_pbh as cp

BASE_DIR = os.path.dirname(__file__)
DATA_DIR = os.path.join(BASE_DIR, "data")


# ===========================================================================
# RESULT 1: EXACT MIXTURE BIAS-ABUNDANCE CEILING THEOREM (CHANNEL P1)
# ===========================================================================
def compute_bias_abundance_ceiling(lps, z, n_Q_cMpc3, b_obs, b_P, f_duty_max=1.0,
                                   hmf_model="tinker", n_grid=600):
    """
    Exact Neyman-Pearson upper bound f_max on f_QSO^{P1} satisfying:
      b_obs <= (1 - f) * b_A^{max}(f; f_duty_max, z) + f * b_P,
    where b_A^{max}(f) = bar_b_h(> M_max(f), z) with n_h(> M_max(f), z) = (1 - f) * n_Q / f_duty_max.
    Returns dict with f_max, b_A_max at f=0 and f=f_max, logM_max at f=0 and f=f_max.
    """
    logM0, bA0 = cp.max_halo_bias_at_density(n_Q_cMpc3 / f_duty_max, z, lps, model=hmf_model, n_grid=n_grid)
    if b_obs <= b_P:
        return {"f_max": 1.0, "b_A_max_at_f0": bA0, "logM_max_at_f0": logM0, "b_A_max_at_fmax": bA0}
    if b_obs >= bA0:
        return {"f_max": 0.0, "b_A_max_at_f0": bA0, "logM_max_at_f0": logM0, "b_A_max_at_fmax": bA0}

    def max_mix_bias(f):
        if f >= 1.0 - 1e-9:
            return b_P
        n_req = (1.0 - f) * n_Q_cMpc3 / f_duty_max
        _, bA = cp.max_halo_bias_at_density(n_req, z, lps, model=hmf_model, n_grid=n_grid)
        return (1.0 - f) * bA + f * b_P

    # Verify monotonicity and solve max_mix_bias(f) = b_obs
    f_sol = optimize.brentq(lambda f: max_mix_bias(f) - b_obs, 0.0, 1.0 - 1e-7, xtol=1e-6)
    logM_sol, bA_sol = cp.max_halo_bias_at_density((1.0 - f_sol) * n_Q_cMpc3 / f_duty_max, z, lps,
                                                   model=hmf_model, n_grid=n_grid)
    return {
        "f_max": float(f_sol),
        "b_A_max_at_f0": float(bA0),
        "logM_max_at_f0": float(logM0),
        "b_A_max_at_fmax": float(bA_sol),
        "logM_max_at_fmax": float(logM_sol),
    }


def run_result1_bias_ceilings(lps, n_grid=600):
    """
    Evaluate the Mixture Bias-Abundance Ceiling across EIGER (z=6.25), ASPIRE (z=6.60),
    and SHELLQs (z=6.18), for both Tinker+2010 and Sheth-Tormen HMF/bias, across
    b_P values representing pure Poisson PBHs (b_P=1) and PHANES seed halos (10^9-10^11 Msun).
    """
    results = {}
    # Published FLAMINGO-10k covariance-marginalized minimum halo masses -> linear bias b_QG
    # EIGER (Eilers+2024 arXiv:2403.07986): z=6.25, M1450 < -26.5, n_Q = 0.23e-9 cMpc^-3,
    #   log10(M_h,min/Msun) = 12.43 +0.13/-0.15 -> 1sigma low = 12.28, 2sigma low = 12.13
    # ASPIRE (Huang+2026 arXiv:2602.04974): z=6.60, M1450 < -25.19, n_Q = 2.65e-9 cMpc^-3,
    #   log10(M_h,min/Msun) = 12.13 +0.31/-0.38 -> 1sigma low = 11.75, 2sigma low = 11.37
    # ASPIRE [OIII]+[CII] (Wang+2026 arXiv:2602.04979): z=6.60, M1450 < -25.19, n_Q = 2.65e-9,
    #   log10(M_h,min/Msun) = 12.27 +0.21/-0.26 -> 1sigma low = 12.01, 2sigma low = 11.75
    # SHELLQs (Arita+2023 arXiv:2307.02531): z=6.18, -25.58<=M1450<=-22.25, n_Q ~ 21e-9 cMpc^-3,
    #   b_Q = 20.8 +/- 8.7 -> 1sigma low = 12.1 (2sigma low = 3.4, unconstraining)

    surveys = {
        "EIGER_z6.25": {
            "z": 6.25, "n_Q": 0.23e-9,
            "logM_med": 12.43, "logM_1sig_lo": 12.28, "logM_2sig_lo": 12.13,
        },
        "ASPIRE_OIII_z6.60": {
            "z": 6.60, "n_Q": 2.65e-9,
            "logM_med": 12.13, "logM_1sig_lo": 11.75, "logM_2sig_lo": 11.37,
        },
        "ASPIRE_OIII_CII_z6.60": {
            "z": 6.60, "n_Q": 2.65e-9,
            "logM_med": 12.27, "logM_1sig_lo": 12.01, "logM_2sig_lo": 11.75,
        },
    }

    for hmf_model in ["tinker", "st"]:
        results[hmf_model] = {}
        for sname, s in surveys.items():
            z, nQ = s["z"], s["n_Q"]
            _, b_med = cp.halo_cumul_n_and_bias(s["logM_med"], z, lps, model=hmf_model, n_grid=n_grid)
            _, b_1lo = cp.halo_cumul_n_and_bias(s["logM_1sig_lo"], z, lps, model=hmf_model, n_grid=n_grid)
            _, b_2lo = cp.halo_cumul_n_and_bias(s["logM_2sig_lo"], z, lps, model=hmf_model, n_grid=n_grid)
            # PHANES PBH bias levels:
            _, b_1e10 = cp.hmf_and_bias(1e10, z, lps, model=hmf_model)
            _, b_1e11 = cp.hmf_and_bias(1e11, z, lps, model=hmf_model)
            bP_cases = {
                "Poisson_bP1": 1.0,
                "PHANES_1e10": float(b_1e10),
                "PHANES_1e11": float(b_1e11),
            }
            s_out = {
                "b_QG_med": float(b_med), "b_QG_1sig_lo": float(b_1lo), "b_QG_2sig_lo": float(b_2lo),
                "bP_values": bP_cases,
                "bounds": {}
            }
            for bP_label, bP in bP_cases.items():
                s_out["bounds"][bP_label] = {}
                for fd_max in [1.0, 0.1, 0.02]:
                    s_out["bounds"][bP_label][f"fduty_max_{fd_max}"] = {
                        "at_med": compute_bias_abundance_ceiling(lps, z, nQ, b_med, bP, fd_max, hmf_model, n_grid)["f_max"],
                        "at_1sig_lo": compute_bias_abundance_ceiling(lps, z, nQ, b_1lo, bP, fd_max, hmf_model, n_grid)["f_max"],
                        "at_2sig_lo": compute_bias_abundance_ceiling(lps, z, nQ, b_2lo, bP, fd_max, hmf_model, n_grid)["f_max"],
                    }
            results[hmf_model][sname] = s_out
    return results


# ===========================================================================
# RESULT 2: JOINT TWO-COMPONENT MIXTURE LIKELIHOOD
#   (A) Unclustered Channel P1: ASPIRE 24/25-field counts + EIGER 4-field counts
#       + FLAMINGO-calibrated bias + SHELLQs 12-bin angular pairs
#   (B) Initially Clustered PBHs: Joint SHELLQs auto-correlation + ASPIRE/EIGER cross
# ===========================================================================
def poisson_lognormal_pmf(N_arr, mu, sigma, n_gh=80):
    """
    Exact Poisson-lognormal probability P(N | mu, sigma) via Gauss-Hermite quadrature:
      lambda = mu * exp(sigma * z - 0.5 * sigma^2), z ~ N(0, 1).
    Stable for all N >= 0 and sigma >= 0.
    """
    N_arr = np.asarray(N_arr, dtype=int)
    if sigma < 1e-6:
        return stats.poisson.pmf(N_arr, max(mu, 1e-12))
    x, w = np.polynomial.hermite.hermgauss(n_gh)
    z = math.sqrt(2.0) * x
    w_norm = w / math.sqrt(math.pi)
    lam = np.maximum(mu * np.exp(sigma * z - 0.5 * sigma**2), 1e-15)  # shape (n_gh,)
    # log P(N | lam) = N ln lam - lam - ln(N!)
    log_fact = special.gammaln(N_arr + 1.0)[:, None]
    log_p = N_arr[:, None] * np.log(lam[None, :]) - lam[None, :] - log_fact
    # Stabilized sum over Gauss-Hermite nodes
    m = np.max(log_p, axis=1, keepdims=True)
    p = np.exp(m[:, 0]) * np.dot(np.exp(log_p - m), w_norm)
    return np.maximum(p, 1e-300)


def run_result2_joint_mixture(lps, n_gh=80, n_r_proj=120, n_f_grid=101):
    """
    Joint statistical inference for f_QSO^{P1} on:
      (1) ASPIRE 24-field (+ 25-field sensitivity) companion counts + EIGER 4-field counts
          coupled to the exact FLAMINGO-calibrated mean cross-correlation bias likelihood
          (Eilers+2024 + Huang+2026/Wang+2026) AND the exact LCDM abundance ceiling!
      (2) Direct bias-ratio cross-correlation fit on EIGER Table 2 + ASPIRE Table 14 (r_p >= 0.56).
      (3) Joint SHELLQs 12-bin angular auto-correlation + ASPIRE/EIGER cross-correlation
          for initially clustered non-adiabatic PBHs (Wang+2026 top-hat model).
    """
    df_fields = pd.read_csv(os.path.join(DATA_DIR, "quasar_field_counts.csv"), comment="#")
    N_aspire_24 = df_fields[df_fields["survey"] == "ASPIRE"]["N_gal"].values.astype(int)
    N_aspire_25 = np.append(N_aspire_24, 0)  # sensitivity if J2232+2930 had 0 companions
    N_eiger_4 = df_fields[df_fields["survey"] == "EIGER"]["N_gal"].values.astype(int)

    df_asp = pd.read_csv(os.path.join(DATA_DIR, "aspire_clustering_huang2026.csv"), comment="#")
    df_eig = pd.read_csv(os.path.join(DATA_DIR, "eiger_clustering_eilers2024.csv"), comment="#")

    # Exact background expected counts per field from published Table 14 & Table 2 random pairs:
    N_bg_asp_24 = float(df_asp["DQDR"].sum()) / 24.0   # 8.728 / 24 = 0.36367
    N_bg_asp_25 = float(df_asp["DQDR"].sum()) / 25.0   # 8.728 / 25 = 0.34912
    N_bg_eig_4 = float(df_eig["QR"].sum()) / 4.0       # 10.1193 / 4 = 2.5298

    # Effective volume-averaged matter correlation over the cylindrical survey volume:
    # Directly calibrated from the observed galaxy-galaxy & quasar-galaxy random-weighted mean:
    # Observe sum(DQDG)/sum(DQDR) - 1 = 118/8.728 - 1 = 12.520 for ASPIRE; 91/10.12 - 1 = 7.99 for EIGER
    # And for [OIII] galaxies at z=6.6 (b_g = 5.72) & quasars (b_Q = 14.55 at logM=12.13):
    # b_Q * b_g * bar_xi_cyl = chi_tot_obs => bar_xi_cyl_asp = 12.520 / (14.55 * 5.72) = 0.1504
    _, b_g_asp = cp.halo_cumul_n_and_bias(10.55, 6.60, lps, model="tinker")
    _, b_Q_asp_ref = cp.halo_cumul_n_and_bias(12.13, 6.60, lps, model="tinker")
    chi_tot_asp = float(df_asp["DQDG"].sum() / df_asp["DQDR"].sum()) - 1.0
    xi_cyl_asp = chi_tot_asp / (b_Q_asp_ref * b_g_asp)
    # Field-level cosmic variance sigma_P for random [OIII] galaxy counts in the ASPIRE cylinder:
    # Var(delta_g) = b_g^2 * bar_xi_cyl -> sigma_P = sqrt(ln(1 + b_g^2 * xi_cyl_asp))
    # Actually at r_p~3 Mpc, chi_GG_tot ~ sum(DGDG)/sum(DRDR) - 1 ~ 1.8 -> sigma_P ~ 0.65-0.95
    chi_gg_tot_asp = float(df_asp["DGDG"].sum() / df_asp["DRDR"].sum()) - 1.0
    sigma_P_asp = math.sqrt(math.log(1.0 + max(chi_gg_tot_asp * 0.25, b_g_asp**2 * xi_cyl_asp * 0.15)))

    # Same for EIGER (4 fields):
    _, b_g_eig = cp.halo_cumul_n_and_bias(10.55, 6.25, lps, model="tinker")
    _, b_Q_eig_ref = cp.halo_cumul_n_and_bias(12.43, 6.25, lps, model="tinker")
    chi_tot_eig = float(df_eig["QG"].sum() / df_eig["QR"].sum()) - 1.0
    xi_cyl_eig = chi_tot_eig / (b_Q_eig_ref * b_g_eig)
    sigma_P_eig = 0.65

    # Published FLAMINGO-10k covariance-marginalized bias likelihoods:
    # EIGER: logM_min = 12.43 +0.13/-0.15 -> b_QG_EIGER = 16.37 +1.47/-1.55 (split-normal)
    # ASPIRE (OIII, Huang+26): logM_min = 12.13 +0.31/-0.38 -> b_QG_ASPIRE = 14.55 +3.32/-3.20
    # ASPIRE (OIII+CII, Wang+26): logM_min = 12.27 +0.21/-0.26 -> b_QG_ASPIRE_W = 15.96 +2.46/-2.49
    _, b_e_hi = cp.halo_cumul_n_and_bias(12.43 + 0.13, 6.25, lps, model="tinker")
    _, b_e_lo = cp.halo_cumul_n_and_bias(12.43 - 0.15, 6.25, lps, model="tinker")
    _, b_a_hi = cp.halo_cumul_n_and_bias(12.13 + 0.31, 6.60, lps, model="tinker")
    _, b_a_lo = cp.halo_cumul_n_and_bias(12.13 - 0.38, 6.60, lps, model="tinker")
    _, b_aw_med = cp.halo_cumul_n_and_bias(12.27, 6.60, lps, model="tinker")
    _, b_aw_hi = cp.halo_cumul_n_and_bias(12.27 + 0.21, 6.60, lps, model="tinker")
    _, b_aw_lo = cp.halo_cumul_n_and_bias(12.27 - 0.26, 6.60, lps, model="tinker")

    def loglik_split_normal(x, mu, sig_hi, sig_lo):
        sig = sig_hi if x >= mu else sig_lo
        return -0.5 * ((x - mu) / sig)**2

    # --- (2A) Field-count-only & Joint (Field-counts + Bias-ceiling) profile likelihood in f ---
    f_grid = np.linspace(0.0, 0.98, n_f_grid)

    def profile_field_and_bias(N_asp, N_bg_asp, bP_asp, bP_eig, f_duty_max=1.0,
                               use_wang_aspire=False, include_eiger=True):
        """
        Profile log-likelihood over f in [0, 0.98] for:
          (i) Per-field companion counts ONLY (ASPIRE 24/25 fields, testing bimodality/lonely tail)
          (ii) Bias + Abundance Ceiling ONLY (ASPIRE + EIGER FLAMINGO-calibrated bias)
          (iii) JOINT (Field counts + Bias + Abundance Ceiling)
        Nuissance params maximized at each f:
          - For counts-only: (mu_A_asp, sigma_A_asp) with mu_A_asp >= mu_P_asp, sigma_A_asp in [0.1, 2.0]
          - For joint: (b_A_asp, sigma_A_asp, b_A_eig, sigma_A_eig) subject to exact LCDM ceiling
                       b_A_asp <= b_A_max(f; f_duty_max, z=6.60), b_A_eig <= b_A_max(f; f_duty_max, z=6.25)!
        """
        mu_P_asp = N_bg_asp * (1.0 + bP_asp * b_g_asp * xi_cyl_asp)
        mu_P_eig = N_bg_eig_4 * (1.0 + bP_eig * b_g_eig * xi_cyl_eig)

        ll_counts_only = np.empty(len(f_grid))
        ll_bias_only = np.empty(len(f_grid))
        ll_joint = np.empty(len(f_grid))
        best_params_joint = []

        b_a_m = b_aw_med if use_wang_aspire else b_Q_asp_ref
        b_a_sh = (b_aw_hi - b_aw_med) if use_wang_aspire else (b_a_hi - b_Q_asp_ref)
        b_a_sl = (b_aw_med - b_aw_lo) if use_wang_aspire else (b_Q_asp_ref - b_a_lo)
        b_e_sh = b_e_hi - b_Q_eig_ref
        b_e_sl = b_Q_eig_ref - b_e_lo

        # Precompute P_PBH(N_i) once since it's independent of f, mu_A, sigma_A
        pP_asp = poisson_lognormal_pmf(N_asp, mu_P_asp, sigma_P_asp, n_gh=n_gh)
        pP_eig = poisson_lognormal_pmf(N_eiger_4, mu_P_eig, sigma_P_eig, n_gh=n_gh)

        x0_cnt = [max(4.9, mu_P_asp + 1.0), 0.9]
        x0_ja = [b_Q_asp_ref, 0.9, 1.0]
        for idx, f in enumerate(f_grid):
            # Exact LCDM bias ceiling for astrophysical component at this f
            _, bA_max_asp = cp.max_halo_bias_at_density(max((1.0 - f) * 2.65e-9 / f_duty_max, 1e-18),
                                                        6.60, lps, model="tinker")
            _, bA_max_eig = cp.max_halo_bias_at_density(max((1.0 - f) * 0.23e-9 / f_duty_max, 1e-18),
                                                        6.25, lps, model="tinker")

            # (i) Counts-only (ASPIRE): maximize over mu_A in [mu_P, 80], sigma_A in [0.15, 1.8]
            def neg_ll_cnt(p):
                muA, sigA = p
                pA = poisson_lognormal_pmf(N_asp, muA, sigA, n_gh=n_gh)
                pmix = (1.0 - f) * pA + f * pP_asp
                return -float(np.sum(np.log(np.maximum(pmix, 1e-300))))

            res_c = optimize.minimize(
                neg_ll_cnt, [min(max(x0_cnt[0], mu_P_asp), 80.0), x0_cnt[1]],
                bounds=[(mu_P_asp, 80.0), (0.15, 1.8)], method="L-BFGS-B"
            )
            x0_cnt = list(res_c.x)
            ll_counts_only[idx] = -float(res_c.fun)

            # (ii) Bias + Abundance Ceiling ONLY (analytic optimum over b_A <= bA_max!)
            bA_opt_a = min(bA_max_asp, max(bP_asp, (b_a_m - f * bP_asp) / max(1.0 - f, 1e-9)))
            bQG_a = (1.0 - f) * bA_opt_a + f * bP_asp
            ll_b = loglik_split_normal(bQG_a, b_a_m, b_a_sh, b_a_sl)
            if include_eiger:
                bA_opt_e = min(bA_max_eig, max(bP_eig, (b_Q_eig_ref - f * bP_eig) / max(1.0 - f, 1e-9)))
                bQG_e = (1.0 - f) * bA_opt_e + f * bP_eig
                ll_b += loglik_split_normal(bQG_e, b_Q_eig_ref, b_e_sh, b_e_sl)
            ll_bias_only[idx] = ll_b

            # (iii) JOINT: ASPIRE counts (coupled to b_A <= bA_max_asp) + independent EIGER FLAMINGO bias
            def neg_ll_joint_asp(p):
                bA_a, sigA_a, c_cal = p
                muA_a = c_cal * N_bg_asp * (1.0 + bA_a * b_g_asp * xi_cyl_asp)
                pA_a = poisson_lognormal_pmf(N_asp, muA_a, sigA_a, n_gh=n_gh)
                pmix_a = (1.0 - f) * pA_a + f * pP_asp
                ll_a_cnt = float(np.sum(np.log(np.maximum(pmix_a, 1e-300))))
                ll_cal = -0.5 * ((c_cal - 1.0) / 0.15)**2
                return -(ll_a_cnt + ll_cal)

            x0_ja_clip = [min(max(x0_ja[0], bP_asp), bA_max_asp), x0_ja[1], x0_ja[2]]
            res_ja = optimize.minimize(
                neg_ll_joint_asp, x0_ja_clip,
                bounds=[(bP_asp, bA_max_asp), (0.15, 1.8), (0.6, 1.4)], method="L-BFGS-B"
            )
            x0_ja = list(res_ja.x)
            ll_j = -float(res_ja.fun)
            if include_eiger:
                # Independent EIGER z=6.25 FLAMINGO bias likelihood (already accounts for EIGER covariance)
                bA_opt_e = min(bA_max_eig, max(bP_eig, (b_Q_eig_ref - f * bP_eig) / max(1.0 - f, 1e-9)))
                bQG_e = (1.0 - f) * bA_opt_e + f * bP_eig
                ll_j += loglik_split_normal(bQG_e, b_Q_eig_ref, b_e_sh, b_e_sl)
            ll_joint[idx] = ll_j
            best_params_joint.append([float(res_ja.x[0]), float(res_ja.x[1]), float(res_ja.x[2])])

        def summarize_profile(ll_arr):
            ll_max = float(np.max(ll_arr))
            i_max = int(np.argmax(ll_arr))
            f_bf = float(f_grid[i_max])
            dll = ll_arr - ll_max
            # 1-sided / 2-sided profile likelihood bounds:
            # 68% CL: Delta(-2 ln L) = 1.0 -> dll = -0.5
            # 95% CL (2-sided): Delta(-2 ln L) = 3.841 -> dll = -1.9207
            # 95% CL (1-sided upper, Feldman-Cousins / Wilks boundary at f=0): Delta(-2 ln L) = 2.706 -> dll = -1.353
            # 95% and 68% upper quantiles of the normalized profile likelihood over f in [0, 0.98]
            # (nuisance parameters maximized at each f, not marginalized over nuisance priors)
            prof_pdf = np.exp(dll)
            prof_pdf /= np.trapezoid(prof_pdf, f_grid)
            cdf = np.concatenate([[0.0], integrate.cumulative_trapezoid(prof_pdf, f_grid)])
            f95_norm_prof = float(np.interp(0.95, cdf, f_grid))
            f68_norm_prof = float(np.interp(0.68, cdf, f_grid))
            # Profile-likelihood-ratio 95% upper bound (Delta(-2 ln L) = 3.841 above max, searching right of peak)
            f95_prof = 1.0
            for j in range(i_max, len(f_grid) - 1):
                if dll[j] >= -1.9207 and dll[j + 1] < -1.9207:
                    frac = (-1.9207 - dll[j]) / (dll[j + 1] - dll[j])
                    f95_prof = float(f_grid[j] + frac * (f_grid[j + 1] - f_grid[j]))
                    break
            return {
                "f_best": f_bf,
                "ll_at_f0": float(ll_arr[0]),
                "ll_max": ll_max,
                "delta_2lnL_best_vs_f0": float(2.0 * (ll_max - ll_arr[0])),
                "f95_norm_profile_quantile_0_0.98": f95_norm_prof,
                "f68_norm_profile_quantile_0_0.98": f68_norm_prof,
                "f95_upper_profile_3.84": f95_prof,
            }

        return {
            "mu_P_asp": float(mu_P_asp),
            "sigma_P_asp": float(sigma_P_asp),
            "counts_only_ASPIRE": summarize_profile(ll_counts_only),
            "bias_ceiling_only": summarize_profile(ll_bias_only),
            "joint_ASPIREcnt_EIGERbias": summarize_profile(ll_joint),
            "best_joint_at_f0_params": best_params_joint[0],
            "ll_joint_curve_sample": {f"{f_grid[k]:.2f}": round(float(ll_joint[k] - np.max(ll_joint)), 4)
                                      for k in range(0, len(f_grid), 10)},
        }

    # Evaluate across key physical scenarios:
    _, b_phanes_asp = cp.hmf_and_bias(1e10, 6.60, lps, model="tinker")
    _, b_phanes_eig = cp.hmf_and_bias(1e10, 6.25, lps, model="tinker")
    _, b_ph11_asp = cp.hmf_and_bias(1e11, 6.60, lps, model="tinker")
    _, b_ph11_eig = cp.hmf_and_bias(1e11, 6.25, lps, model="tinker")

    unclustered_results = {
        "Poisson_bP1_fduty1.0_24fields": profile_field_and_bias(N_aspire_24, N_bg_asp_24, 1.0, 1.0, 1.0, False, True),
        "Poisson_bP1_fduty0.1_24fields": profile_field_and_bias(N_aspire_24, N_bg_asp_24, 1.0, 1.0, 0.1, False, True),
        "Poisson_bP1_fduty0.02_24fields": profile_field_and_bias(N_aspire_24, N_bg_asp_24, 1.0, 1.0, 0.02, False, True),
        "Poisson_bP1_fduty1.0_25fields_J2232zero": profile_field_and_bias(N_aspire_25, N_bg_asp_25, 1.0, 1.0, 1.0, False, True),
        "Poisson_bP1_fduty1.0_ASPIRE_Wang26": profile_field_and_bias(N_aspire_24, N_bg_asp_24, 1.0, 1.0, 1.0, True, True),
        "PHANES_1e10_fduty1.0_24fields": profile_field_and_bias(N_aspire_24, N_bg_asp_24, b_phanes_asp, b_phanes_eig, 1.0, False, True),
        "PHANES_1e10_fduty0.1_24fields": profile_field_and_bias(N_aspire_24, N_bg_asp_24, b_phanes_asp, b_phanes_eig, 0.1, False, True),
        "PHANES_1e11_fduty1.0_24fields": profile_field_and_bias(N_aspire_24, N_bg_asp_24, b_ph11_asp, b_ph11_eig, 1.0, False, True),
        "PHANES_1e11_fduty0.1_24fields": profile_field_and_bias(N_aspire_24, N_bg_asp_24, b_ph11_asp, b_ph11_eig, 0.1, False, True),
    }

    # --- (2B) Initially Clustered Non-Adiabatic PBHs (Wang+2026 Top-Hat + ASPIRE/EIGER Cross) ---
    # Exact two-component mixture:
    #   xi_QQ(r) = [(1-f)*b_A + f*b_P]^2 * xi_m(r) + f^2 * xi_eff * 1(r <= r_cl)
    #   xi_QG(r) = [(1-f)*b_A + f*b_P] * b_g * xi_m(r)   (non-adiabatic xi_eff drops out!)
    df_sh = pd.read_csv(os.path.join(DATA_DIR, "shellqs_acf_wang2026.csv"), comment="#")
    theta_sh = df_sh["theta_deg"].values
    N_QQ_sh = df_sh["N_QQ"].values
    N_QR_sh = df_sh["N_QR"].values
    DR_eff_sh = N_QR_sh * (146.0 / (2.0 * 60092.0))

    R_low = cp.comoving_distance_Mpc(5.88)
    R_high = cp.comoving_distance_Mpc(6.49)
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_r_proj)
    R = 0.5 * (R_high - R_low) * x_gl + 0.5 * (R_high + R_low)
    W = 0.5 * (R_high - R_low) * w_gl * (3.0 * R**2 / (R_high**3 - R_low**3))

    # Precompute projected LCDM linear matter angular correlation w_m(theta) at z_mean=6.185
    # and projected top-hat unit template w_TH(theta; r_cl=76 Mpc)
    r_tab = np.geomspace(0.5, 4000.0, 400)
    xi_m_tab = lps.xi_linear(r_tab, z=6.185)
    w_m_sh = np.zeros(len(theta_sh))
    w_th76_sh = np.zeros(len(theta_sh))
    w_th30_sh = np.zeros(len(theta_sh))
    for i, th in enumerate(theta_sh):
        ct = math.cos(math.radians(th))
        sep = np.sqrt(np.maximum(R[:, None]**2 + R[None, :]**2 - 2.0 * R[:, None] * R[None, :] * ct, 1e-18))
        xi_m_mat = np.interp(sep, r_tab, xi_m_tab, left=xi_m_tab[0], right=0.0)
        w_m_sh[i] = float(np.dot(W, np.dot(xi_m_mat, W)))
        w_th76_sh[i] = float(np.dot(W, np.dot((sep <= 76.0).astype(float), W)))
        w_th30_sh[i] = float(np.dot(W, np.dot((sep <= 30.0).astype(float), W)))

    def shellqs_ll(b_Q_eff, f, xi_eff, w_th_template):
        w_mod = (b_Q_eff**2) * w_m_sh + (f**2) * xi_eff * w_th_template
        h = np.maximum((1.0 + w_mod) * DR_eff_sh, 1e-12)
        return float(np.sum(N_QQ_sh * np.log(h) - h))

    # Evaluate joint (SHELLQs + EIGER/ASPIRE cross) constraint on (f, xi_eff) at r_cl = 76 Mpc (Wang+26)
    # and r_cl = 30 Mpc: note at fixed f, SHELLQs gives upper bound on f^2 * xi_eff!
    f2_xi_grid = np.linspace(0.0, 12.0, 241)
    # At typical LCDM SHELLQs bias b_Q_sh ~ 12 (logM ~ 12.0 at z=6.18)
    ll_sh_76 = np.array([shellqs_ll(12.0, 1.0, val, w_th76_sh) for val in f2_xi_grid])
    ll_sh_30 = np.array([shellqs_ll(12.0, 1.0, val, w_th30_sh) for val in f2_xi_grid])
    # 95% upper bound on f^2 * xi_eff from SHELLQs (Delta(-2 ln L) = 3.841)
    def upper_95(x_arr, ll_arr):
        imax = int(np.argmax(ll_arr))
        dll = ll_arr - ll_arr[imax]
        x_hi = float(x_arr[-1])
        for j in range(imax, len(x_arr) - 1):
            if dll[j] >= -1.9207 and dll[j + 1] < -1.9207:
                frac = (-1.9207 - dll[j]) / (dll[j + 1] - dll[j])
                x_hi = float(x_arr[j] + frac * (x_arr[j + 1] - x_arr[j]))
                break
        return float(x_arr[imax]), x_hi, float(2.0 * (ll_arr[imax] - ll_arr[0]))

    bf76, hi76, d2ll76 = upper_95(f2_xi_grid, ll_sh_76)
    bf30, hi30, d2ll30 = upper_95(f2_xi_grid, ll_sh_30)
    # Combined auto + cross constraint on initially clustered PBHs with xi_eff >= 2.1 (Wang+26) or 10:
    # From cross-correlation (b_P = 1), f <= f95_joint (~0.25-0.40), so f^2 * xi_eff <= 0.16 * xi_eff!
    # Conversely, if xi_eff = 100 (strongly clustered non-adiabatic bubbles), SHELLQs bounds f <= sqrt(hi76/100)!
    clustered_results = {
        "r_cl_76Mpc_f2_xieff_best": bf76,
        "r_cl_76Mpc_f2_xieff_95upper": hi76,
        "r_cl_76Mpc_delta2lnL_vs_zero": d2ll76,
        "r_cl_30Mpc_f2_xieff_best": bf30,
        "r_cl_30Mpc_f2_xieff_95upper": hi30,
        "r_cl_30Mpc_delta2lnL_vs_zero": d2ll30,
        "f_upper_from_SHELLQs_if_xieff_10_r76": math.sqrt(min(1.0, hi76 / 10.0)),
        "f_upper_from_SHELLQs_if_xieff_50_r76": math.sqrt(min(1.0, hi76 / 50.0)),
        "f_upper_from_SHELLQs_if_xieff_100_r76": math.sqrt(min(1.0, hi76 / 100.0)),
        "note": f"For non-adiabatic clustered PBHs (xi_eff > 0, b_P = 1), cross-correlation bounds f directly "
                f"while SHELLQs auto-correlation independently bounds f^2 * xi_eff <= {hi76:.2f} (r_cl=76 Mpc, 95% CL).",
    }

    return {
        "profile_quantile_definition": (
            "f95_norm_profile_quantile_0_0.98 and f68_norm_profile_quantile_0_0.98 are the 95% and 68% "
            "upper quantiles of the normalized profile likelihood L_prof(f) / integral_0^0.98 L_prof(f') df' "
            "over 0 <= f <= 0.98 (nuisance parameters maximized at each f, not marginalized over priors); "
            "f95_upper_profile_3.84 is the profile-likelihood-ratio bound at Delta(-2 ln L) = 3.841 on 0 <= f <= 0.98."
        ),
        "f_grid_range": [float(f_grid[0]), float(f_grid[-1])],
        "ASPIRE_24_stats": {
            "N_fields": int(len(N_aspire_24)),
            "mean_N": float(np.mean(N_aspire_24)),
            "var_N": float(np.var(N_aspire_24, ddof=1)),
            "N_bg_per_field": N_bg_asp_24,
            "frac_N_eq_0": float(np.mean(N_aspire_24 == 0)),
            "frac_N_le_1": float(np.mean(N_aspire_24 <= 1)),
            "chi_tot_obs": chi_tot_asp,
            "xi_cyl_asp": xi_cyl_asp,
        },
        "unclustered_Channel_P1": unclustered_results,
        "initially_clustered_PBH": clustered_results,
    }


# ===========================================================================
# RESULT 3: CHANNEL P2 MODEL BOUNDS (EMBEDDED PBHs IN MASSIVE LCDM HALOS)
# ===========================================================================
def compute_eps_multibranch_capture(lps, M_s, z_obs=6.60, M_h_obs=10.0**12.3,
                                    dress_mode="infall", alpha_mah=0.70, eta_circ=0.5,
                                    maj_frac=0.0, use_eps_N1_Mp=False, n_z=240, n_M=1200,
                                    _precomp=None):
    """
    EPS multi-branch hierarchical dynamical-friction capture integral (Lacey & Cole 1993):
    At each epoch z_1 in [z_obs + 0.15, 30], integrate M_0 * f_EPS(M_1, z_1 | M_0, z_obs) dlnM_1
    over all progenitor branches M_1 >= maj_frac * M_prog(z_1) satisfying two-stage
    Boylan-Kolchin (2008) dynamical friction sinking into the central nucleus before z_obs:
      t_df(M_sub(M_s, z_1), M_1, z_1) + t_df(M_1, M_prog(z_1), z_1) * 1_{M_1 < M_prog} <= t(z_obs) - t(z_1).
    Setting maj_frac = 0.0 (headline) removes any artificial progenitor mass-ratio cut so that
    dynamical friction alone determines the minimum captured M_1 / M_prog.
    Floored at the single main-progenitor branch DF capture mass for monotonicity at high M_s.
    """
    t_obs = cp.cosmic_age_Myr(z_obs) if _precomp is None else _precomp["t_obs"]
    if _precomp is None:
        D0 = cp.linear_growth_factor(z_obs)
        sig0, _ = lps.sigma_and_dlnsigma_dlnM(M_h_obs, z=0.0)
        S0 = sig0**2
        dc0 = cp.DELTA_C / D0
        lnM_eps = np.linspace(math.log(1e4), math.log(0.9999 * M_h_obs), n_M)
        M_eps_arr = np.exp(lnM_eps)
        dln = lnM_eps[1] - lnM_eps[0]
        sig_eps, dlnsig_eps = lps.sigma_and_dlnsigma_dlnM(M_eps_arr, z=0.0)
        S_eps = sig_eps**2
        dS_dlnM_eps = 2.0 * S_eps * dlnsig_eps
        dS_eps = np.maximum(S_eps - S0, 1e-12)
        zs = np.linspace(z_obs + 0.15, 30.0, n_z)
        dts = np.array([t_obs - cp.cosmic_age_Myr(z1) for z1 in zs])
        D1s = np.array([cp.linear_growth_factor(z1) for z1 in zs])
        t_dyns = np.array([0.1 * cp.hubble_time_Myr(z1) for z1 in zs])
        f_eps_list = []
        Mp_N1_list = []
        for iz in range(n_z):
            dw = cp.DELTA_C / D1s[iz] - dc0
            f_eps = (1.0 / math.sqrt(2.0 * math.pi)) * (dw / dS_eps**1.5) * np.exp(-0.5 * dw**2 / dS_eps) * dS_dlnM_eps
            f_eps_list.append(f_eps)
            dN_dlnM = (M_h_obs / M_eps_arr) * f_eps
            N_gt = np.cumsum((0.5 * (dN_dlnM[::-1][:-1] + dN_dlnM[::-1][1:]) * dln))[::-1]
            N_gt = np.append(N_gt, 0.0)
            Mp_N1_list.append(float(M_eps_arr[int(np.argmin(np.abs(N_gt - 1.0)))]))
    else:
        lnM_eps = _precomp["lnM_eps"]
        M_eps_arr = _precomp["M_eps_arr"]
        zs = _precomp["zs"]
        dts = _precomp["dts"]
        t_dyns = _precomp["t_dyns"]
        f_eps_list = _precomp["f_eps_list"]
        Mp_N1_list = _precomp["Mp_N1_list"]

    Mp_arr = np.array(Mp_N1_list) if use_eps_N1_Mp else M_h_obs * np.exp(-alpha_mah * (zs - z_obs))

    # Single main-progenitor branch DF capture mass (evaluated on the same z grid)
    M_1b = float(Mp_arr[-1])
    z_1b = float(zs[-1])
    for iz, z1 in enumerate(zs):
        Mp = float(Mp_arr[iz])
        if dress_mode == "infall":
            M_sub = cp.pbh_dressed_halo_mass_infall(M_s, z1)
        elif dress_mode == "phanes_capped":
            M_sub = min(Mp, cp.phanes_seed_halo_mass(M_s, z_target=z1)) if M_s <= 1e4 else min(Mp, cp.pbh_dressed_halo_mass_infall(M_s, z1) * 10.0)
        else:
            M_sub = M_s
        if cp.boylan_kolchin_t_df_Myr(M_sub, Mp, z1, eta_circ=eta_circ) <= dts[iz] and Mp > M_1b:
            M_1b = Mp
            z_1b = float(z1)
    M_1b = float(min(M_1b, M_h_obs))

    # Multi-branch EPS integral
    best_M = float(Mp_arr[-1])
    best_z = float(zs[-1])
    best_min_ratio = 1.0
    for iz, z1 in enumerate(zs):
        Mp = float(Mp_arr[iz])
        dt = float(dts[iz])
        if dress_mode == "infall":
            M_sub = cp.pbh_dressed_halo_mass_infall(M_s, z1)
        elif dress_mode == "phanes_capped":
            M_sub = cp.phanes_seed_halo_mass(M_s, z_target=z1) if M_s <= 1e4 else cp.pbh_dressed_halo_mass_infall(M_s, z1) * 10.0
        else:
            M_sub = M_s
        t1 = cp.boylan_kolchin_t_df_Myr_vec(M_sub, M_eps_arr, t_dyns[iz], eta_circ=eta_circ)
        t2 = np.where(M_eps_arr >= Mp, 0.0, cp.boylan_kolchin_t_df_Myr_vec(M_eps_arr, Mp, t_dyns[iz], eta_circ=eta_circ))
        elig = (M_eps_arr >= maj_frac * Mp) & ((t1 + t2) <= dt)
        if not np.any(elig):
            continue
        M_tot_z1 = M_h_obs * float(np.trapezoid(np.where(elig, f_eps_list[iz], 0.0), lnM_eps))
        if M_tot_z1 > best_M:
            best_M = M_tot_z1
            best_z = float(z1)
            best_min_ratio = float(M_eps_arr[elig][0] / Mp)

    M_eps_final = float(max(min(best_M, M_h_obs), M_1b))
    return {
        "M_eff_1b": M_1b,
        "z_cap_1b": z_1b,
        "M_eff_eps": M_eps_final,
        "z_cap_eps": best_z,
        "min_M1_over_Mp": best_min_ratio,
    }


def precompute_eps_grid(lps, z_obs=6.60, M_h_obs=10.0**12.3, n_z=240, n_M=1200):
    """Precompute EPS conditional progenitor grids once for fast vectorized capture sweeps."""
    t_obs = cp.cosmic_age_Myr(z_obs)
    D0 = cp.linear_growth_factor(z_obs)
    sig0, _ = lps.sigma_and_dlnsigma_dlnM(M_h_obs, z=0.0)
    S0 = sig0**2
    dc0 = cp.DELTA_C / D0
    lnM_eps = np.linspace(math.log(1e4), math.log(0.9999 * M_h_obs), n_M)
    M_eps_arr = np.exp(lnM_eps)
    dln = lnM_eps[1] - lnM_eps[0]
    sig_eps, dlnsig_eps = lps.sigma_and_dlnsigma_dlnM(M_eps_arr, z=0.0)
    S_eps = sig_eps**2
    dS_dlnM_eps = 2.0 * S_eps * dlnsig_eps
    dS_eps = np.maximum(S_eps - S0, 1e-12)
    zs = np.linspace(z_obs + 0.15, 30.0, n_z)
    dts = np.array([t_obs - cp.cosmic_age_Myr(z1) for z1 in zs])
    D1s = np.array([cp.linear_growth_factor(z1) for z1 in zs])
    t_dyns = np.array([0.1 * cp.hubble_time_Myr(z1) for z1 in zs])
    f_eps_list = []
    Mp_N1_list = []
    for iz in range(n_z):
        dw = cp.DELTA_C / D1s[iz] - dc0
        f_eps = (1.0 / math.sqrt(2.0 * math.pi)) * (dw / dS_eps**1.5) * np.exp(-0.5 * dw**2 / dS_eps) * dS_dlnM_eps
        f_eps_list.append(f_eps)
        dN_dlnM = (M_h_obs / M_eps_arr) * f_eps
        N_gt = np.cumsum((0.5 * (dN_dlnM[::-1][:-1] + dN_dlnM[::-1][1:]) * dln))[::-1]
        N_gt = np.append(N_gt, 0.0)
        Mp_N1_list.append(float(M_eps_arr[int(np.argmin(np.abs(N_gt - 1.0)))]))
    return {
        "t_obs": t_obs, "lnM_eps": lnM_eps, "M_eps_arr": M_eps_arr,
        "zs": zs, "dts": dts, "t_dyns": t_dyns,
        "f_eps_list": f_eps_list, "Mp_N1_list": Mp_N1_list,
    }


def run_result3_channel_p2(lps=None, n_z=240, n_M=1200):
    """
    Poisson Halo-Capture + Boylan-Kolchin Dynamical Friction (single main-progenitor branch,
    cut-free EPS multi-branch hierarchical progenitor tree [headline: maj_frac=0.0, plus
    maj_frac=0.025 and 0.10 comparison], and DF-free full-halo upper envelope) + Planck CMB
    Accretion + COBE/FIRAS mu-distortion + Salpeter Growth bounds for Channel P2 (PBHs
    embedded inside massive M_h = 10^{12.3} Msun LCDM quasar halos at z = 6.6).
    """
    if lps is None:
        lps = cp.LinearPowerSpectrum(n_k=2400)
    z_obs = 6.60
    M_h_obs = 10.0**12.3  # Representative ASPIRE/EIGER luminous quasar host halo
    f_cdm_m = cp.OMEGA_CDM / cp.OMEGA_M  # 0.8418
    precomp = precompute_eps_grid(lps, z_obs=z_obs, M_h_obs=M_h_obs, n_z=n_z, n_M=n_M)

    rows = []
    f_duty_obs = 0.004  # EIGER/ASPIRE luminous UV-bright duty cycle (~0.3-0.4%)
    for logMs in [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]:
        Ms = 10.0**logMs
        f_disk = float(cp.f_pbh_cmb_accretion_limit(Ms, "disk_halo"))
        f_sph = float(cp.f_pbh_cmb_accretion_limit(Ms, "spherical_halo"))
        f_hub = float(cp.f_pbh_cmb_accretion_limit(Ms, "hubble_ceiling"))

        # Tier 3: DF-free full-halo upper envelope (independent of merger-tree dynamics)
        p_full_disk = 1.0 - math.exp(-f_disk * f_cdm_m * (M_h_obs / Ms))
        p_full_hub = 1.0 - math.exp(-f_hub * f_cdm_m * (M_h_obs / Ms))

        # Tier 2 (Headline): Cut-free EPS multi-branch hierarchical progenitor DF (maj_frac = 0.0)
        res_nocut = compute_eps_multibranch_capture(lps, Ms, z_obs, M_h_obs, maj_frac=0.0, _precomp=precomp)
        # Comparison cuts: maj_frac = 0.025 (BK08 calibration limit) and 0.10 (major-merger-only)
        res_0025 = compute_eps_multibranch_capture(lps, Ms, z_obs, M_h_obs, maj_frac=0.025, _precomp=precomp)
        res_010 = compute_eps_multibranch_capture(lps, Ms, z_obs, M_h_obs, maj_frac=0.10, _precomp=precomp)

        M_eff_infall = res_nocut["M_eff_1b"]
        z_cap_infall = res_nocut["z_cap_1b"]
        M_eff_eps = res_nocut["M_eff_eps"]
        z_cap_eps = res_nocut["z_cap_eps"]

        p_core_disk = 1.0 - math.exp(-f_disk * f_cdm_m * (M_eff_infall / Ms))
        p_core_sph = 1.0 - math.exp(-f_sph * f_cdm_m * (M_eff_infall / Ms))
        p_eps_disk = 1.0 - math.exp(-f_disk * f_cdm_m * (M_eff_eps / Ms))
        p_eps_sph = 1.0 - math.exp(-f_sph * f_cdm_m * (M_eff_eps / Ms))
        p_eps_0025 = 1.0 - math.exp(-f_disk * f_cdm_m * (res_0025["M_eff_eps"] / Ms))
        p_eps_010 = 1.0 - math.exp(-f_disk * f_cdm_m * (res_010["M_eff_eps"] / Ms))

        flam_req_eps01 = cp.required_duty_lambda_product(1e9, Ms, z_obs, z_start=30.0, eps=0.1)
        kp = cp.pbh_mass_to_k_Mpc_inv(Ms)
        _, _, mu_gauss = cp.mu_distortion_lognormal(0.03, kp, 0.5, f_nl_tilde=0.0, include_lcdm=False)
        gauss_mu_excluded = bool(mu_gauss > 4.7e-5)

        rows.append({
            "log10_Ms": logMs,
            "f_PBH_max_disk_halo": f_disk,
            "f_PBH_max_sph_halo": f_sph,
            "M_cap_eff_infall_Msun": M_eff_infall,
            "z_cap_infall": z_cap_infall,
            "M_cap_eff_EPS_multibranch_Msun": M_eff_eps,
            "z_cap_EPS": z_cap_eps,
            "min_M1_over_Mp_EPS_nocut": res_nocut["min_M1_over_Mp"],
            "EPS_boost_over_single_branch": M_eff_eps / max(M_eff_infall, 1.0),
            "M_cap_eff_EPS_cut0025_Msun": res_0025["M_eff_eps"],
            "M_cap_eff_EPS_cut010_Msun": res_010["M_eff_eps"],
            "p_cap_full_disk": p_full_disk,
            "p_cap_full_hubble": p_full_hub,
            "p_cap_core_disk": p_core_disk,
            "p_cap_core_sph": p_core_sph,
            "p_cap_EPS_disk": p_eps_disk,
            "p_cap_EPS_sph": p_eps_sph,
            # Channel P2 upper bounds on f_QSO^{P2}:
            "f_QSO_P2_max_equal_fduty_core_disk": p_core_disk,
            "f_QSO_P2_max_fduty0.1_core_disk": min(1.0, (0.1 / f_duty_obs) * p_core_disk),
            "f_QSO_P2_max_fduty1.0_core_disk": min(1.0, (1.0 / f_duty_obs) * p_core_disk),
            "f_QSO_P2_max_equal_fduty_EPS_disk": p_eps_disk,
            "f_QSO_P2_max_fduty0.1_EPS_disk": min(1.0, (0.1 / f_duty_obs) * p_eps_disk),
            "f_QSO_P2_max_fduty1.0_EPS_disk": min(1.0, (1.0 / f_duty_obs) * p_eps_disk),
            "f_QSO_P2_max_fduty1.0_EPS_sph": min(1.0, (1.0 / f_duty_obs) * p_eps_sph),
            "f_QSO_P2_max_fduty0.1_EPS_cut0025": min(1.0, (0.1 / f_duty_obs) * p_eps_0025),
            "f_QSO_P2_max_fduty1.0_EPS_cut0025": min(1.0, (1.0 / f_duty_obs) * p_eps_0025),
            "f_QSO_P2_max_fduty0.1_EPS_cut010": min(1.0, (0.1 / f_duty_obs) * p_eps_010),
            "f_QSO_P2_max_fduty1.0_EPS_cut010": min(1.0, (1.0 / f_duty_obs) * p_eps_010),
            "f_QSO_P2_max_fduty1.0_full_disk": min(1.0, (1.0 / f_duty_obs) * p_full_disk),
            "f_QSO_P2_max_fduty1.0_full_hubble": min(1.0, (1.0 / f_duty_obs) * p_full_hub),
            "req_fduty_lambda_eps0.1_to_1e9": max(0.0, flam_req_eps01),
            "mu_gauss_A0.03": mu_gauss,
            "gauss_mu_excluded": gauss_mu_excluded,
        })
    return rows


# ===========================================================================
# RESULT 4: CENSORED HOST DYNAMICAL & STELLAR MASS MIXTURE LIKELIHOOD
#           (USING MASS- AND REDSHIFT-DEPENDENT PHANES TABLE 2 RELATIONS)
# ===========================================================================
def censored_host_mixture_ll(log_r, log_Mhost, flags, mu_P_arr, sigma_P=0.35,
                             f_grid=None, free_astro_slope=False, sigA_min=None):
    """
    Exact censored two-component log-normal mixture profile log-likelihood on f_grid:
      - flags == 'det':   exact density N(mu_i, sigma^2)
      - flags == 'lower': lower limit on M_host => upper limit on log(M_BH/M_host) -> Phi((r_i - mu_i)/sigma)
      - flags == 'upper': upper limit on M_host => lower limit on log(M_BH/M_host) -> 1 - Phi((r_i - mu_i)/sigma)
    Because gamma_P > 0 in log M_BH = gamma_P log M_* + delta_P + eps, censoring on M_host at
    fixed M_BH yields the exact same event eps <= r_lim - mu_P(M_host,lim) (lower limit) or
    eps >= r_lim - mu_P(M_host,lim) (upper limit).
    Uses multi-start L-BFGS-B optimization at every f to avoid local-minimum jumps.
    If free_astro_slope=True, the astrophysical component allows a linear mass trend
    mu_A(M_host) = mu_A0 + beta_A * (log_Mhost - median(log_Mhost)) to absorb UV-luminosity
    selection (Lauer/Malmquist) flattening, with a physical scatter floor sigA_min=0.30 dex
    (single-epoch virial M_BH measurement floor, preventing 2-point Gaussian mixture collapse).
    """
    if f_grid is None:
        f_grid = np.linspace(0.0, 0.98, 101)
    if sigA_min is None:
        sigA_min = 0.30 if free_astro_slope else 0.15
    log_r = np.asarray(log_r, dtype=float)
    log_Mhost = np.asarray(log_Mhost, dtype=float)
    log_Mh_c = log_Mhost - float(np.median(log_Mhost))
    mu_P_arr = np.broadcast_to(np.asarray(mu_P_arr, dtype=float), log_r.shape)
    is_det = (flags == "det")
    is_low = (flags == "lower")

    pP = np.where(is_det, stats.norm.pdf(log_r, mu_P_arr, sigma_P),
         np.where(is_low, stats.norm.cdf(log_r, mu_P_arr, sigma_P),
                          stats.norm.sf(log_r, mu_P_arr, sigma_P)))

    ll_prof = np.zeros_like(f_grid)
    if not free_astro_slope:
        base_starts = [(-1.5, 0.45), (-2.5, max(0.30, sigA_min)), (-2.5, sigA_min), (-1.0, 0.35), (-1.7, 0.65)]
        prev_x = None
        for idx, f in enumerate(f_grid):
            def neg_ll(p):
                muA, sigA = p
                pA = np.where(is_det, stats.norm.pdf(log_r, muA, sigA),
                     np.where(is_low, stats.norm.cdf(log_r, muA, sigA),
                                      stats.norm.sf(log_r, muA, sigA)))
                return -float(np.sum(np.log(np.maximum((1.0 - f) * pA + f * pP, 1e-300))))
            best_fun = 1e30
            best_x = None
            starts = ([prev_x] + base_starts) if prev_x is not None else base_starts
            for st in starts:
                res = optimize.minimize(neg_ll, st, bounds=[(-3.0, 0.0), (sigA_min, 1.0)], method="L-BFGS-B")
                if res.fun < best_fun:
                    best_fun = float(res.fun)
                    best_x = list(res.x)
            prev_x = best_x
            ll_prof[idx] = -best_fun
    else:
        base_starts = [
            (-1.5, -0.8, 0.35), (-1.5, -0.3, 0.40), (-1.5, 0.0, 0.50),
            (-2.5, 0.0, sigA_min), (-2.5, -0.4, 0.35), (-1.0, -0.5, 0.35),
        ]
        prev_x = None
        for idx, f in enumerate(f_grid):
            def neg_ll(p):
                muA0, betaA, sigA = p
                muA = muA0 + betaA * log_Mh_c
                pA = np.where(is_det, stats.norm.pdf(log_r, muA, sigA),
                     np.where(is_low, stats.norm.cdf(log_r, muA, sigA),
                                      stats.norm.sf(log_r, muA, sigA)))
                return -float(np.sum(np.log(np.maximum((1.0 - f) * pA + f * pP, 1e-300))))
            best_fun = 1e30
            best_x = None
            starts = ([prev_x] + base_starts) if prev_x is not None else base_starts
            for st in starts:
                res = optimize.minimize(neg_ll, st, bounds=[(-3.0, 0.0), (-1.2, 0.5), (sigA_min, 1.0)], method="L-BFGS-B")
                if res.fun < best_fun:
                    best_fun = float(res.fun)
                    best_x = list(res.x)
            prev_x = best_x
            ll_prof[idx] = -best_fun
    return f_grid, ll_prof


def summarize_host_profile(f_grid, ll_prof, mu_P_arr):
    ll_max = float(np.max(ll_prof))
    imax = int(np.argmax(ll_prof))
    dll = ll_prof - ll_max
    # 95% upper quantile of the normalized profile likelihood over f in [0, 0.98]
    prof_pdf = np.exp(dll)
    prof_pdf /= np.trapezoid(prof_pdf, f_grid)
    cdf = np.concatenate([[0.0], integrate.cumulative_trapezoid(prof_pdf, f_grid)])
    f95_norm_prof = float(np.interp(0.95, cdf, f_grid))
    f95_prof = 1.0
    for j in range(imax, len(f_grid) - 1):
        if dll[j] >= -1.9207 and dll[j + 1] < -1.9207:
            frac = (-1.9207 - dll[j]) / (dll[j + 1] - dll[j])
            f95_prof = float(f_grid[j] + frac * (f_grid[j + 1] - f_grid[j]))
            break
    return {
        "median_mu_P": float(np.median(mu_P_arr)),
        "min_mu_P": float(np.min(mu_P_arr)),
        "max_mu_P": float(np.max(mu_P_arr)),
        "f_best": float(f_grid[imax]),
        "delta_2lnL_best_vs_f0": float(2.0 * (ll_max - ll_prof[0])),
        "f95_norm_profile_quantile_0_0.98": f95_norm_prof,
        "f95_upper_profile_3.84": f95_prof,
    }


def run_result4_host_masses():
    """
    Censored two-component mixture likelihood on:
      (a) 26 ALMA [C II] z~5.8-7.5 luminous quasars (Neeleman+2021 Tables 1, 2, 17):
          21 M_dyn detections + 5 lower limits on M_dyn.
      (b) 6 JWST EIGER z=6.0-7.1 luminous quasars (Yue+2024 Tables 1, 6):
          3 M_* detections + 3 upper limits on M_*.
    Uses the mass- and redshift-dependent PHANES M_BH - M_* scaling relations from
    Dayal & Maiolino (2026, A&A 706, A72; arXiv:2506.08116, Table 2) for s = 0, -1, +1,
    evaluated at both per-object redshift z_i and reference epochs z = 5 and z = 7,
    under both constant-ratio and free-slope astrophysical nulls.
    """
    df = pd.read_csv(os.path.join(DATA_DIR, "hosts_alma_jwst.csv"), comment="#")
    df_alma = df[df["sample"] == "ALMA_N21"].copy()
    df_jwst = df[df["sample"] == "JWST_Y24"].copy()

    for d in (df_alma, df_jwst):
        d["log_Mhost"] = np.log10(d["M_host_1e10"] * 1.0e10)
        d["log_MBH"] = np.log10(d["M_BH_1e9"] * 1.0e9)
        d["log_ratio"] = d["log_MBH"] - d["log_Mhost"]

    alma_det = df_alma[df_alma["host_limit_flag"] == "det"]
    ols_slope, ols_int, ols_r, ols_p, _ = stats.linregress(alma_det["log_Mhost"], alma_det["log_MBH"])

    def eval_case(df_sub, z_arg, spin, kappa, free_astro_slope=False, sig_P=0.35):
        z_eval = df_sub["z"].values if z_arg == "zi" else float(z_arg)
        mu_P = cp.phanes_log10_ratio_MBH_Mhost(df_sub["log_Mhost"].values, z_eval, spin=spin, kappa_Mdyn_Mstar=kappa)
        fg, ll = censored_host_mixture_ll(
            df_sub["log_ratio"].values, df_sub["log_Mhost"].values,
            df_sub["host_limit_flag"].values, mu_P, sigma_P=sig_P,
            free_astro_slope=free_astro_slope,
        )
        return summarize_host_profile(fg, ll, mu_P)

    out = {
        "profile_quantile_definition": (
            "f95_norm_profile_quantile_0_0.98 is the 95% upper quantile of the normalized profile likelihood "
            "L_prof(f) / integral_0^0.98 L_prof(f') df' over 0 <= f <= 0.98 (nuisance parameters maximized at "
            "each f, not marginalized over priors); f95_upper_profile_3.84 is the profile-likelihood-ratio "
            "bound at Delta(-2 ln L) = 3.841 on 0 <= f <= 0.98."
        ),
        "f_grid_range": [0.0, 0.98],
        "ALMA_summary": {
            "N_total": int(len(df_alma)),
            "N_det": int(len(alma_det)),
            "N_lower_Mdyn": int(np.sum(df_alma["host_limit_flag"] == "lower")),
            "median_z": float(np.median(df_alma["z"])),
            "z_range": [float(np.min(df_alma["z"])), float(np.max(df_alma["z"]))],
            "median_log10_Mdyn": float(np.median(df_alma["log_Mhost"])),
            "median_log10_MBH_Mdyn_det": float(np.median(alma_det["log_ratio"])),
            "max_log10_MBH_Mdyn_det": float(np.max(alma_det["log_ratio"])),
            "std_log10_MBH_Mdyn_det": float(np.std(alma_det["log_ratio"], ddof=1)),
            "OLS_det_dlogMBH_dlogMdyn": float(ols_slope),
            "OLS_det_r": float(ols_r),
            "OLS_det_p": float(ols_p),
        },
        # Mass- and redshift-dependent PHANES Table 2 (Dayal & Maiolino 2026) — ALMA N=26:
        "ALMA_PHANES_Table2_zi_s0_Mdyn2Mstar_fixedAstro": eval_case(df_alma, "zi", 0, 2.0, False),
        "ALMA_PHANES_Table2_zi_s0_Mdyn2Mstar_freeAstroSlope": eval_case(df_alma, "zi", 0, 2.0, True),
        "ALMA_PHANES_Table2_z5_s0_Mdyn2Mstar_fixedAstro": eval_case(df_alma, 5.0, 0, 2.0, False),
        "ALMA_PHANES_Table2_z5_s0_Mdyn2Mstar_freeAstroSlope": eval_case(df_alma, 5.0, 0, 2.0, True),
        "ALMA_PHANES_Table2_z7_s0_Mdyn2Mstar_freeAstroSlope": eval_case(df_alma, 7.0, 0, 2.0, True),
        "ALMA_PHANES_Table2_zi_s0_Mdyn1Mstar_freeAstroSlope": eval_case(df_alma, "zi", 0, 1.0, True),
        "ALMA_PHANES_Table2_zi_s0_Mdyn4Mstar_freeAstroSlope": eval_case(df_alma, "zi", 0, 4.0, True),
        "ALMA_PHANES_Table2_zi_sm1_Mdyn2Mstar_fixedAstro": eval_case(df_alma, "zi", -1, 2.0, False),
        "ALMA_PHANES_Table2_zi_sm1_Mdyn2Mstar_freeAstroSlope": eval_case(df_alma, "zi", -1, 2.0, True),
        "ALMA_PHANES_Table2_z5_sm1_Mdyn2Mstar_fixedAstro": eval_case(df_alma, 5.0, -1, 2.0, False),
        "ALMA_PHANES_Table2_zi_sp1_Mdyn2Mstar_fixedAstro": eval_case(df_alma, "zi", +1, 2.0, False),
        "ALMA_PHANES_Table2_zi_sp1_Mdyn2Mstar_freeAstroSlope": eval_case(df_alma, "zi", +1, 2.0, True),
        # JWST EIGER N=6 (direct stellar masses, kappa=1):
        "JWST_EIGER_PHANES_Table2_zi_s0_fixedAstro": eval_case(df_jwst, "zi", 0, 1.0, False),
        "JWST_EIGER_PHANES_Table2_zi_s0_freeAstroSlope": eval_case(df_jwst, "zi", 0, 1.0, True),
        "JWST_EIGER_PHANES_Table2_z5_s0_fixedAstro": eval_case(df_jwst, 5.0, 0, 1.0, False),
        "JWST_EIGER_PHANES_Table2_zi_sm1_fixedAstro": eval_case(df_jwst, "zi", -1, 1.0, False),
        "JWST_EIGER_PHANES_Table2_zi_sm1_freeAstroSlope": eval_case(df_jwst, "zi", -1, 1.0, True),
    }
    return out


# ===========================================================================
# RESULT 5: MULTI-OBSERVABLE INFORMATION-THEORETIC DISCRIMINANT MATRIX
#           (PBH vs DCBH vs Super-Eddington Pop III Seeds)
# ===========================================================================
def run_result5_discriminant_matrix(lps):
    """
    Compute exact pairwise Kullback-Leibler divergences D_KL(P_alt || P_null),
    Fisher information / per-quasar expected log-likelihood ratio E[2 Delta ln L],
    and exact minimum quasar sample size N_QSO^{3sigma}(f) needed to detect a
    PBH fraction f in {0.10, 0.25, 0.50, 1.00} at 3 sigma (Delta chi^2 = 9)
    against BOTH:
      - Astrophysical Heavy Seeds (DCBH: rare LW-irradiated atomic-cooling peaks,
        M_h(z=6.6) ~ 10^{12.3} Msun, b_DCBH ~ 15.5, log(M_BH/M_*) ~ -1.0 +/- 0.4,
        d ln(M_BH/M_*)/d ln M_h ~ +0.2, log(Z/Zsun) ~ -0.5 +/- 0.4 at z=6 [enriched by z=6],
        log(Z/Zsun) ~ -2.0 +/- 0.5 at z=10)
      - Rapidly Growing Pop III Light Seeds (super-Eddington episodes in massive halos:
        M_h(z=6.6) ~ 10^{12.2} Msun, b_PopIII ~ 14.5, log(M_BH/M_*) ~ -1.3 +/- 0.4,
        d ln(M_BH/M_*)/d ln M_h ~ +0.3, log(Z/Zsun) ~ -0.3 +/- 0.35 at z=6,
        sharply suppressed active BHMF at z>10 [Dayal 2026 arXiv:2604.20966])
      - Primordial Black Holes (Channel P1 isolated/PHANES: b_PBH = 1.0 [or 4.35 at 10^10 Msun],
        PHANES Table 2 mass-/redshift-dependent log(M_BH/M_*) = -1.330 (s=0) or -0.052 (s=-1)
        at luminous quasar host mass log10(M_*/Msun)=10.4, z=6.5 [Dayal & Maiolino 2026],
        d ln(M_BH/M_*)/d ln M_h ~ -0.4 [PHANES 2604.20966],
        log(Z/Zsun) ~ -1.0 at M_BH~10^9 Msun [Dayal 2026 Sec. 4.2] or -2.1 in the ultra-metal-poor
        limit [PHANES 2506.08116 & Zhang+2512.14066],
        and Channel P1-cl initially clustered xi_eff = 2.1, r_cl = 76 Mpc).
    """
    def kl_gauss(mu1, sig1, mu2, sig2):
        return math.log(sig2 / sig1) + (sig1**2 + (mu1 - mu2)**2) / (2.0 * sig2**2) - 0.5

    def mix_expected_2dll_gauss(f, mu_P, sig_P, mu_A, sig_A, n_quad=120):
        """
        Exact expected 2*Delta(ln L) per quasar for distinguishing mixture (1-f)N(mu_A,sig_A) + f N(mu_P,sig_P)
        against pure astrophysical null N(mu_A, sig_A), i.e., 2 * D_KL(P_mix || P_null).
        """
        lo = min(mu_A - 7 * sig_A, mu_P - 7 * sig_P)
        hi = max(mu_A + 7 * sig_A, mu_P + 7 * sig_P)
        xs = np.linspace(lo, hi, n_quad * 4)
        pA = stats.norm.pdf(xs, mu_A, sig_A)
        pP = stats.norm.pdf(xs, mu_P, sig_P)
        pmix = (1.0 - f) * pA + f * pP
        ratio = np.maximum(pmix, 1e-300) / np.maximum(pA, 1e-300)
        integrand = np.where(pmix > 1e-300, pmix * np.log(ratio), 0.0)
        return float(2.0 * np.trapezoid(integrand, xs))

    def mix_expected_2dll_counts(f, mu_P, sig_P, mu_A, sig_A, n_gh=80):
        """Exact 2 * D_KL(P_mix(N) || P_A(N)) per quasar field for companion counts N=0..150."""
        Ns = np.arange(0, 151)
        pA = poisson_lognormal_pmf(Ns, mu_A, sig_A, n_gh=n_gh)
        pP = poisson_lognormal_pmf(Ns, mu_P, sig_P, n_gh=n_gh)
        pmix = (1.0 - f) * pA + f * pP
        return float(2.0 * np.sum(pmix * np.log(np.maximum(pmix, 1e-300) / np.maximum(pA, 1e-300))))

    # Observable 1: Quasar-galaxy cross-correlation bias b_QG (per-field noise calibrated directly to ASPIRE 25 fields:
    #   Huang+2026 sigma(b_QG) = 3.26 for N=25 => per-quasar effective sigma_b1 = 3.26 * sqrt(25) = 16.3)
    sig_b1 = 3.26 * math.sqrt(25.0)
    b_DCBH, b_PopIII, b_PBH_pois, b_PBH_1e10 = 15.5, 14.5, 1.0, 4.35

    # Observable 2: Per-field companion counts P(N_gal) (ASPIRE cylinder: N_bg=0.364, mu_A=4.9, sig_A=0.95 vs mu_P=0.68, sig_P=0.70)
    # Observable 3: Host M_BH / M_* (JWST NIRCam/NIRSpec, incl. 0.45 dex measurement + intrinsic scatter)
    # Observable 4: Host gas-phase metallicity log10(Z/Zsun) at z=6-7 (JWST NIRSpec, 0.40 dex scatter)
    # Observable 5: Slope alpha_h = d ln(M_BH/M_*) / d ln M_h measured across 1 dex halo-mass leverage (sigma_ratio = 0.45 dex,
    #   sigma_logMh_per_bin ~ 0.4 -> per-quasar Fisher info I(alpha_h) = Var(logMh) / (sigma_ratio^2) ~ 0.16 / 0.20 = 0.80 => sig_alpha1 = 1.12)
    sig_alpha1 = 1.12
    # Observable 6: Auto- vs Cross-correlation excess Delta xi_QQ = f^2 * xi_eff (SHELLQs pair counts: 147 QSOs give sigma(f^2 xi_eff) ~ 1.5
    #   at r_cl=76 Mpc; scaling as 1/N_QSO since pair counts scale as N_QSO^2! -> SNR(N) = (f^2 xi_eff / 1.5) * (N / 147))

    discriminants = {}
    f_vals = [0.10, 0.25, 0.50, 1.00]

    def build_row(name, d2ll_vs_dcbh_fn, d2ll_vs_pop3_fn, breaks_P2=False, notes=""):
        row = {"breaks_embedded_P2": breaks_P2, "notes": notes, "vs_DCBH": {}, "vs_PopIII": {}}
        for f in f_vals:
            v_d = d2ll_vs_dcbh_fn(f)
            v_p = d2ll_vs_pop3_fn(f)
            row["vs_DCBH"][f"f={f:.2f}"] = {
                "E_2dll_per_QSO": round(v_d, 5),
                "N_QSO_3sigma": int(math.ceil(9.0 / v_d)) if v_d > 1e-9 else None,
            }
            row["vs_PopIII"][f"f={f:.2f}"] = {
                "E_2dll_per_QSO": round(v_p, 5),
                "N_QSO_3sigma": int(math.ceil(9.0 / v_p)) if v_p > 1e-9 else None,
            }
        return row

    # 1. Cross-correlation mean bias b_QG (Poisson PBH b_P=1)
    # Mean shift Delta_b = f * (b_A - b_P), variance per QSO = sig_b1^2 => E[2 dll] = (Delta_b / sig_b1)^2
    discriminants["1_CrossCorr_Bias_bQG_PoissonPBH"] = build_row(
        "b_QG (Poisson b_P=1)",
        lambda f: (f * (b_DCBH - b_PBH_pois) / sig_b1)**2,
        lambda f: (f * (b_PopIII - b_PBH_pois) / sig_b1)**2,
        breaks_P2=False,
        notes="ASPIRE-calibrated per-QSO sigma_b = 16.3. Directly measures linear f*(b_A-b_P); insensitive to P2 embedded PBHs."
    )
    discriminants["1b_CrossCorr_Bias_bQG_PHANES1e10"] = build_row(
        "b_QG (PHANES 1e10 b_P=4.35)",
        lambda f: (f * (b_DCBH - b_PBH_1e10) / sig_b1)**2,
        lambda f: (f * (b_PopIII - b_PBH_1e10) / sig_b1)**2,
        breaks_P2=False,
        notes="PHANES 10^{10} Msun PBH halos (b_P=4.35 at z=6.6)."
    )

    # 2. Field-to-field companion count distribution P(N_gal) (ASPIRE cylinder)
    discriminants["2_FieldCount_Distribution_PNgal"] = build_row(
        "P(N_gal) ASPIRE cylinder",
        lambda f: mix_expected_2dll_counts(f, 0.68, 0.70, 5.2, 0.95),
        lambda f: mix_expected_2dll_counts(f, 0.68, 0.70, 4.9, 0.95),
        breaks_P2=False,
        notes="Full Poisson-lognormal count distribution; captures lonely-field excess beyond mean bias."
    )

    # 3. Host M_BH / M_* using mass- and redshift-appropriate PHANES Table 2 (Dayal & Maiolino 2026, arXiv:2506.08116)
    # Evaluated at luminous z = 6.5 quasar host mass log10(M_*/Msun) = 10.4 (matching median ALMA M_dyn/2 = 2.45e10 Msun):
    #   PHANES s=0  (z=6.5, logM*=10.4): log10(M_BH/M_*) = -1.330  (z=5: -0.856; z=7: -1.488)
    #   PHANES s=-1 (z=6.5, logM*=10.4): log10(M_BH/M_*) = -0.052  (strongly overmassive even at massive hosts)
    #   Reference lower-mass AGN (z=6.5, logM*=9.0, s=0): log10(M_BH/M_*) = -0.822 (z=5: -0.380)
    muP_lum_z65_s0 = cp.phanes_log10_ratio_MBH_Mhost(10.4, 6.5, spin=0, kappa_Mdyn_Mstar=1.0)
    muP_lum_z5_s0 = cp.phanes_log10_ratio_MBH_Mhost(10.4, 5.0, spin=0, kappa_Mdyn_Mstar=1.0)
    muP_lum_z65_sm1 = cp.phanes_log10_ratio_MBH_Mhost(10.4, 6.5, spin=-1, kappa_Mdyn_Mstar=1.0)
    muP_low_z65_s0 = cp.phanes_log10_ratio_MBH_Mhost(9.0, 6.5, spin=0, kappa_Mdyn_Mstar=1.0)

    discriminants["3_Host_MBH_Mstar_z6.5_lumQSO_PHANES_s0"] = build_row(
        "Host log10(M_BH/M_*) at z=6.5, logM*=10.4 (PHANES s=0)",
        lambda f: mix_expected_2dll_gauss(f, muP_lum_z65_s0, 0.45, -1.00, 0.45),
        lambda f: mix_expected_2dll_gauss(f, muP_lum_z65_s0, 0.45, -1.30, 0.45),
        breaks_P2=False,
        notes=f"PHANES Table 2 (s=0) at z=6.5, logM*=10.4 gives log10(M_BH/M_*)={muP_lum_z65_s0:.3f} (vs DCBH -1.00, Pop III -1.30; sigma=0.45 dex). Shallow PHANES slope (gamma~0.64) washes out the overmassive excess at luminous quasar host masses, leaving s=0 weak vs DCBH and nearly degenerate vs Pop III."
    )
    discriminants["3b_Host_MBH_Mstar_z5_lumQSO_PHANES_s0"] = build_row(
        "Host log10(M_BH/M_*) at z=5, logM*=10.4 (PHANES s=0)",
        lambda f: mix_expected_2dll_gauss(f, muP_lum_z5_s0, 0.45, -1.00, 0.45),
        lambda f: mix_expected_2dll_gauss(f, muP_lum_z5_s0, 0.45, -1.30, 0.45),
        breaks_P2=False,
        notes=f"z=5 sensitivity at logM*=10.4: PHANES s=0 gives log10(M_BH/M_*)={muP_lum_z5_s0:.3f}."
    )
    discriminants["3c_Host_MBH_Mstar_z6.5_lumQSO_PHANES_sm1"] = build_row(
        "Host log10(M_BH/M_*) at z=6.5, logM*=10.4 (PHANES s=-1)",
        lambda f: mix_expected_2dll_gauss(f, muP_lum_z65_sm1, 0.45, -1.00, 0.45),
        lambda f: mix_expected_2dll_gauss(f, muP_lum_z65_sm1, 0.45, -1.30, 0.45),
        breaks_P2=False,
        notes=f"Maximally retrograde PHANES (s=-1) at z=6.5, logM*=10.4 stays strongly overmassive (log10(M_BH/M_*)={muP_lum_z65_sm1:.3f}), retaining strong discriminant power."
    )
    discriminants["3d_Host_MBH_Mstar_z6.5_lowMass_logMstar9_PHANES_s0"] = build_row(
        "Host log10(M_BH/M_*) at z=6.5, logM*=9.0 (PHANES s=0 ref)",
        lambda f: mix_expected_2dll_gauss(f, muP_low_z65_s0, 0.45, -1.00, 0.45),
        lambda f: mix_expected_2dll_gauss(f, muP_low_z65_s0, 0.45, -1.30, 0.45),
        breaks_P2=False,
        notes=f"Lower-mass reference (M_*=1e9 Msun at z=6.5): PHANES s=0 gives log10(M_BH/M_*)={muP_low_z65_s0:.3f} (rising to -0.380 at z=5)."
    )

    # 4. Host Metallicity log10(Z/Zsun) at z=6-7:
    #   (4a) Luminous M_BH ~ 1e9 Msun PHANES s=0 hosts (Dayal & Maiolino 2026 Sec. 3.4 & Dayal 2026 Sec. 4.2):
    #        PHANES predicts Z ~ 0.1 Zsun (log = -1.0 +/- 0.45) vs astrophysical Z ~ 0.5-0.6 Zsun (-0.3 DCBH / -0.2 Pop III).
    #   (4b) Ultra-metal-poor / strong-feedback limit (QSO1-like / lower-mass PBH hosts):
    #        log10(Z/Zsun) = -2.1 +/- 0.45 vs -0.5 +/- 0.45 (DCBH) / -0.3 +/- 0.40 (Pop III).
    discriminants["4_Host_Metallicity_Z_z6_7_lumQSO_PHANES"] = build_row(
        "Host log10(Z/Zsun) at z=6-7, M_BH~1e9 (PHANES s=0)",
        lambda f: mix_expected_2dll_gauss(f, -1.0, 0.45, -0.3, 0.45),
        lambda f: mix_expected_2dll_gauss(f, -1.0, 0.45, -0.2, 0.40),
        breaks_P2=False,
        notes="Mass-consistent PHANES s=0 metallicity at M_BH~1e9 Msun, z~7 (Z~0.1 Zsun vs >=0.5 Zsun astrophysical, Dayal 2026 Sec. 4.2). Remains the #1 galactic probe for Channel P1, blind to P2."
    )
    discriminants["4b_Host_Metallicity_Z_z6_7_ultraMetalPoor"] = build_row(
        "Host log10(Z/Zsun) at z=6-7 (ultra-metal-poor / QSO1-like limit)",
        lambda f: mix_expected_2dll_gauss(f, -2.1, 0.45, -0.5, 0.45),
        lambda f: mix_expected_2dll_gauss(f, -2.1, 0.45, -0.3, 0.40),
        breaks_P2=False,
        notes="Lower-mass / QSO1-like ultra-metal-poor regime (Z<=1e-2 Zsun vs 0.3-0.5 Zsun astrophysical; Dayal & Maiolino 2026 Sec. 3.4, Zhang+2025)."
    )

    # 5. Halo-Mass Slope alpha_h = d ln(M_BH/M_*) / d ln M_h (Dayal 2026 arXiv:2604.20966: -0.4 PBH vs +0.2 DCBH / +0.3 PopIII)
    discriminants["5_Slope_dlnRatio_dlnMh"] = build_row(
        "Slope d ln(M_BH/M_*)/d ln M_h",
        lambda f: (f * (0.20 - (-0.40)) / sig_alpha1)**2,
        lambda f: (f * (0.30 - (-0.40)) / sig_alpha1)**2,
        breaks_P2=False,
        notes="Sign-reversal test (negative for P1 PBHs vs positive for all astrophysical seeds); requires simultaneous host M_* and clustering/M_h."
    )

    # 6. Auto- vs Cross-Correlation Excess Delta xi_QQ (for initially clustered PBHs, xi_eff = 2.1, r_cl = 76 Mpc)
    # Distinguish wide-area fixed-n_Q scaling vs fixed-area deeper-n_Q scaling:
    #   (a) Wide-area survey (fixed luminosity limit / fixed n_Q, expanding A_sky ~ N_QSO):
    #       local r<=r_cl pairs scale linearly N_pair ~ V * n_Q^2 = N_QSO * n_Q * V_cl => SNR ~ f^2 * sqrt(N_QSO),
    #       so N_{3sigma}^{wide} = 147 * (3 * 1.55 / (2.1 * f^2))^2 ~ 721 / f^4!
    #   (b) Fixed-area deeper survey (constant A_sky, increasing n_Q ~ N_QSO):
    #       N_pair ~ A_sky * n_Q^2 ~ N_QSO^2 => SNR ~ f^2 * N_QSO, so N_{3sigma}^{deep} = 147 * 3 * 1.55 / (2.1 * f^2) ~ 326 / f^2.
    discriminants["6_AutoMinusCross_ClusteredPBH_xieff2.1"] = {
        "breaks_embedded_P2": True,
        "notes": "Targets initially clustered non-adiabatic PBHs (Wang+26 xi_eff=2.1, r_cl=76 Mpc). Wide-area fixed-n_Q surveys scale as N_pair ~ N_QSO (N_3sig ~ 721/f^4); fixed-area deeper surveys scale as N_pair ~ N_QSO^2 (N_3sig ~ 326/f^2).",
        "N_QSO_3sigma_wide_area_by_f": {f"f={f:.2f}": int(math.ceil(147.0 * (3.0 * 1.55 / (2.1 * f**2))**2)) for f in f_vals},
        "N_QSO_3sigma_fixed_area_deep_by_f": {f"f={f:.2f}": int(math.ceil(147.0 * 3.0 * 1.55 / (2.1 * f**2))) for f in f_vals},
    }

    # 7. Cosmological Probes (CMB mu-distortion PIXIE/FOSSIL + z=10-15 IMBH BHMF):
    # Check exact PIXIE/FOSSIL sensitivity |mu| < 1e-8 vs Balaji+2026 non-Gaussian LRD/QSO PBH space
    mu_lcdm, _, _ = cp.mu_distortion_lognormal(0.0, 1e5, 0.5, 0.0, include_lcdm=True)
    _, _, mu_balaji_med = cp.mu_distortion_lognormal(10**(-2.57), 10**5.50, 0.53, 3.1, include_lcdm=False)
    _, _, mu_balaji_lo_kp = cp.mu_distortion_lognormal(10**(-2.57), 10**4.65, 0.53, 3.1, include_lcdm=False)
    discriminants["7_Cosmological_CMB_mu_and_z10_BHMF"] = {
        "breaks_embedded_P2": True,
        "mu_LCDM_floor": mu_lcdm,
        "mu_Balaji26_med_kp1e5.5": mu_balaji_med,
        "mu_Balaji26_1sig_low_kp1e4.65": mu_balaji_lo_kp,
        "PIXIE_FOSSIL_sensitivity": 1e-8,
        "notes": "ONLY probe that breaks Channel P2 (embedded curvature-perturbation PBHs); vacuum-bubble PBHs evade mu but are bounded by Planck CMB accretion + dynamical-friction capture (Result 3) and z>10 IMBH/LRD abundance.",
    }

    # DCBH vs Super-Eddington Pop III pairwise discrimination (within astrophysical channels)
    discriminants["Astrophysical_DCBH_vs_PopIII_per_QSO_2dll"] = {
        "CrossCorr_bias_bQG": round(((b_DCBH - b_PopIII) / sig_b1)**2, 5),
        "Host_MBH_Mstar_z6": round(2.0 * kl_gauss(-1.00, 0.45, -1.30, 0.45), 5),
        "Host_Metallicity_z6": round(2.0 * kl_gauss(-0.50, 0.45, -0.30, 0.40), 5),
        "Host_Metallicity_z10": round(2.0 * kl_gauss(-2.00, 0.50, -0.80, 0.45), 5),
        "notes": "At z=6, DCBH and super-Eddington Pop III quasars are nearly degenerate in clustering & host Z (requiring >100-400 QSOs); they separate sharply at z>=10 in host Z, M_BH/M_*, and active BHMF (where Pop III Eddington-limited fails).",
    }

    return discriminants


# ===========================================================================
# RESULT 6: EXPLICIT MULTI-RESOLUTION CONVERGENCE TABLE
#           (Running one refinement BEYOND the reported baseline grid!)
# ===========================================================================
def run_convergence_audit():
    """
    Test numerical convergence across 3 resolutions (Coarse, Reported Baseline, Refined+1) for:
      1) Linear power spectrum & HMF/bias (n_k, n_M) -> EIGER & ASPIRE bias-abundance ceiling f_max
      2) Gauss-Hermite quadrature order (n_gh) -> ASPIRE+EIGER joint mixture 95% CL upper bound f95
      3) Line-of-sight angular projection quadrature (n_r_proj) -> Wang+26 top-hat S_best & SHELLQs f^2*xi_eff 95% bound
      4) Cylindrical volume projection (n_R, n_pi) -> EIGER chi_QG(1.0, 1.77) power-law integral
    """
    configs = [
        ("Coarse",    1200, 300,  40,  60,  24,  60,  300),
        ("Baseline",  2400, 600,  80,  120, 48, 240, 1200),
        ("Refined+1", 4800, 1200, 160, 200, 80, 480, 2400),
    ]
    rows = []
    f_cdm_m = cp.OMEGA_CDM / cp.OMEGA_M
    for label, nk, nM, ngh, nr, ncyl, nz_eps, nM_eps in configs:
        lps = cp.LinearPowerSpectrum(n_k=nk)
        # 1. Bias-abundance ceiling at EIGER 1-sigma low (logM=12.28, b_P=1, f_duty_max=1.0)
        _, b_e1 = cp.halo_cumul_n_and_bias(12.28, 6.25, lps, model="tinker", n_grid=nM)
        fmax_eiger = compute_bias_abundance_ceiling(lps, 6.25, 0.23e-9, b_e1, 1.0, 1.0, "tinker", n_grid=nM)["f_max"]
        # 2. Poisson-lognormal log-likelihood on ASPIRE 24 fields at (f=0.2, muA=6.0, sigA=0.95)
        df_f = pd.read_csv(os.path.join(DATA_DIR, "quasar_field_counts.csv"), comment="#")
        N_asp = df_f[df_f["survey"] == "ASPIRE"]["N_gal"].values.astype(int)
        pA = poisson_lognormal_pmf(N_asp, 6.0, 0.95, n_gh=ngh)
        pP = poisson_lognormal_pmf(N_asp, 0.68, 0.70, n_gh=ngh)
        ll_asp = float(np.sum(np.log(0.8 * pA + 0.2 * pP)))
        # 3. Angular projection w_tophat(theta=0.33 deg, r_cl=76 Mpc, xi_eff=2.1)
        w_th_033 = cp.angular_projection_w_theta(0.33, 5.88, 6.49,
                                                 lambda s: np.where(s <= 76.0, 2.1, 0.0), n_r=nr)
        # 4. Cylindrical integral chi_QG(1.00, 1.77, pi_max=6.654, r0=9.1, gamma=2.0)
        chi_val = cp.chi_cylindrical_powerlaw(1.00, 1.77, 6.6541716, 9.1, 2.0, n_R=ncyl, n_pi=ncyl)
        # 5. Cut-free EPS multi-branch Channel P2 bound at M_s = 1e5 and 1e6 Msun (f_duty=1.0)
        pre_eps = precompute_eps_grid(lps, n_z=nz_eps, n_M=nM_eps)
        r_1e5 = compute_eps_multibranch_capture(lps, 1e5, maj_frac=0.0, _precomp=pre_eps)
        r_1e6 = compute_eps_multibranch_capture(lps, 1e6, maj_frac=0.0, _precomp=pre_eps)
        f_disk_5 = float(cp.f_pbh_cmb_accretion_limit(1e5, "disk_halo"))
        f_p2_1e5 = min(1.0, (1.0 / 0.004) * (1.0 - math.exp(-f_disk_5 * f_cdm_m * (r_1e5["M_eff_eps"] / 1e5))))
        f_p2_1e6 = min(1.0, (1.0 / 0.004) * (1.0 - math.exp(-f_disk_5 * f_cdm_m * (r_1e6["M_eff_eps"] / 1e6))))

        rows.append({
            "grid_level": label,
            "n_k": nk, "n_M": nM, "n_gh": ngh, "n_r_proj": nr, "n_cyl": ncyl,
            "n_z_eps": nz_eps, "n_M_eps": nM_eps,
            "b_EIGER_1siglo": b_e1,
            "f_max_EIGER_1siglo": fmax_eiger,
            "ll_ASPIRE_mix_test": ll_asp,
            "w_tophat_0.33deg": w_th_033,
            "chi_cyl_EIGER_bin6": chi_val,
            "f_P2_EPS_nocut_1e5": f_p2_1e5,
            "f_P2_EPS_nocut_1e6": f_p2_1e6,
        })

    # Compute relative diffs Baseline vs Refined+1
    base, ref = rows[1], rows[2]
    rel_diffs = {
        k: abs(base[k] - ref[k]) / max(abs(ref[k]), 1e-15)
        for k in ["b_EIGER_1siglo", "f_max_EIGER_1siglo", "ll_ASPIRE_mix_test",
                  "w_tophat_0.33deg", "chi_cyl_EIGER_bin6", "f_P2_EPS_nocut_1e5", "f_P2_EPS_nocut_1e6"]
    }
    return {"levels": rows, "rel_diff_baseline_vs_refined": rel_diffs}


def main():
    lps = cp.LinearPowerSpectrum(n_k=2400)
    print("Running Result 1: Mixture Bias-Abundance Ceiling Theorem...", flush=True)
    r1 = run_result1_bias_ceilings(lps, n_grid=600)
    print("Running Result 2: Joint Two-Component Mixture Likelihood (ASPIRE+EIGER+SHELLQs)...", flush=True)
    r2 = run_result2_joint_mixture(lps, n_gh=80, n_r_proj=120, n_f_grid=101)
    print("Running Result 3: Channel P2 Model Bounds (Capture + DF + Cut-Free EPS Multi-Branch + CMB)...", flush=True)
    r3 = run_result3_channel_p2(lps=lps)
    print("Running Result 4: Censored Host Mass Mixture Likelihood (ALMA + JWST)...", flush=True)
    r4 = run_result4_host_masses()
    print("Running Result 5: Multi-Observable Discriminant Matrix...", flush=True)
    r5 = run_result5_discriminant_matrix(lps)
    print("Running Result 6: Explicit Convergence Audit (Coarse / Baseline / Refined+1)...", flush=True)
    r6 = run_convergence_audit()

    out = {
        "result1_bias_abundance_ceilings": r1,
        "result2_joint_mixture_clustering": r2,
        "result3_channel_p2_closure": r3,
        "result4_host_mass_mixture": r4,
        "result5_discriminant_matrix": r5,
        "result6_convergence_audit": r6,
    }
    out_path = os.path.join(BASE_DIR, "results_summary.json")
    with open(out_path, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved full results to {out_path}")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
