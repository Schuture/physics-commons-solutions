#!/usr/bin/env python3
"""
sensitivity_and_plots.py — Sensitivity analyses & summary figures for PC-009013:
  1. Channel P2 sensitivity sweep for BOTH cut-free EPS multi-branch capture AND single
     main-progenitor branch capture across progenitor mass-ratio cuts (0, 0.025, 0.10),
     MAH slope alpha_mah in {0.50, 0.70, 0.90}, self-consistent EPS N(>M_prog)=1 MAH,
     orbital circularity eta_circ in {0.2, 0.5, 0.8}, subhalo dress model (infall vs
     PHANES-boosted), and CMB accretion geometry (disk+halo, spherical+halo, Hubble).
  2. Direct large-scale radial bias-ratio check on EIGER Table 2 & ASPIRE Table 14 (r_p >= 0.56).
  3. Deduplicated combined Channel P1 likelihood: ASPIRE+EIGER clustering/counts + strictly
     non-overlapping ALMA hosts (N=18) evaluated with the mass- and redshift-dependent
     PHANES Table 2 scaling relations (Dayal & Maiolino 2026, arXiv:2506.08116).
  4. Publication-grade summary figures saved in figures/.
"""
import os
import math
import json
import numpy as np
import pandas as pd
from scipy import optimize, stats, integrate
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import cosmology_pbh as cp
import mixture_inference as mi

BASE_DIR = os.path.dirname(__file__)
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def run_p2_sensitivity(lps):
    """
    Sweep progenitor mass-ratio cut, MAH slope, self-consistent EPS main-progenitor mass,
    orbital circularity, subhalo dress model, and CMB accretion ceiling for Channel P2
    (both EPS multi-branch [headline] and single main-progenitor branch).
    """
    z_obs = 6.60
    M_h_obs = 10.0**12.3
    f_cdm_m = cp.OMEGA_CDM / cp.OMEGA_M
    f_duty_obs = 0.004
    precomp = mi.precompute_eps_grid(lps, z_obs=z_obs, M_h_obs=M_h_obs, n_z=240, n_M=1200)

    eps_configs = [
        ("EPS cut-free baseline (a=0.70, eta=0.5, infall, disk)",      0.70, 0.5, "infall",        "disk_halo",      0.0,   False),
        ("EPS BK08 cut=0.025 (a=0.70, eta=0.5, infall, disk)",         0.70, 0.5, "infall",        "disk_halo",      0.025, False),
        ("EPS major-only cut=0.10 (a=0.70, eta=0.5, infall, disk)",    0.70, 0.5, "infall",        "disk_halo",      0.10,  False),
        ("EPS cut-free shallow MAH (a=0.50, eta=0.5, infall, disk)",   0.50, 0.5, "infall",        "disk_halo",      0.0,   False),
        ("EPS cut-free steep MAH (a=0.90, eta=0.5, infall, disk)",     0.90, 0.5, "infall",        "disk_halo",      0.0,   False),
        ("EPS cut-free self-consistent EPS Mp(z) (eta=0.5, disk)",     0.70, 0.5, "infall",        "disk_halo",      0.0,   True),
        ("EPS cut-free radial orbits (a=0.70, eta=0.2, infall, disk)", 0.70, 0.2, "infall",        "disk_halo",      0.0,   False),
        ("EPS cut-free circular orbits (a=0.70, eta=0.8, infall)",     0.70, 0.8, "infall",        "disk_halo",      0.0,   False),
        ("EPS cut-free PHANES-boosted dress (a=0.70, eta=0.5, disk)",  0.70, 0.5, "phanes_capped", "disk_halo",      0.0,   False),
        ("EPS cut-free spherical+halo CMB (a=0.70, eta=0.5, infall)",  0.70, 0.5, "infall",        "spherical_halo", 0.0,   False),
        ("EPS cut-free Hubble CMB (a=0.70, eta=0.5, infall)",          0.70, 0.5, "infall",        "hubble_ceiling", 0.0,   False),
    ]
    masses = [1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9]
    eps_out = {}
    single_out = {}
    for name, am, ec, dm, cmb, mf, use_n1 in eps_configs:
        eps_out[name] = {}
        is_single_key = (mf == 0.0 and not use_n1 and ec in (0.2, 0.5) and cmb in ("disk_halo", "spherical_halo"))
        if is_single_key:
            single_out[name.replace("EPS cut-free ", "Single-branch ")] = {}
        for Ms in masses:
            f_max = float(cp.f_pbh_cmb_accretion_limit(Ms, cmb))
            res = mi.compute_eps_multibranch_capture(
                lps, Ms, z_obs=z_obs, M_h_obs=M_h_obs, dress_mode=dm,
                alpha_mah=am, eta_circ=ec, maj_frac=mf, use_eps_N1_Mp=use_n1, _precomp=precomp,
            )
            p_eps = 1.0 - math.exp(-f_max * f_cdm_m * (res["M_eff_eps"] / Ms))
            mkey = f"1e{int(round(math.log10(Ms)))}"
            eps_out[name][mkey] = {
                "M_eff_eps": res["M_eff_eps"],
                "min_M1_over_Mp": res["min_M1_over_Mp"],
                "p_cap_eps": p_eps,
                "f_QSO_P2_max_fduty0.1": min(1.0, (0.1 / f_duty_obs) * p_eps),
                "f_QSO_P2_max_fduty1.0": min(1.0, (1.0 / f_duty_obs) * p_eps),
            }
            if is_single_key:
                p_1b = 1.0 - math.exp(-f_max * f_cdm_m * (res["M_eff_1b"] / Ms))
                single_out[name.replace("EPS cut-free ", "Single-branch ")][mkey] = {
                    "p_cap_core": p_1b,
                    "f_QSO_P2_max_fduty0.1": min(1.0, (0.1 / f_duty_obs) * p_1b),
                    "f_QSO_P2_max_fduty1.0": min(1.0, (1.0 / f_duty_obs) * p_1b),
                }

    # Summarize min-max EPS sensitivity envelope across dynamical/assembly/dress variations (fixed disk_halo CMB, maj_frac=0)
    dyn_keys = [
        "EPS cut-free baseline (a=0.70, eta=0.5, infall, disk)",
        "EPS cut-free shallow MAH (a=0.50, eta=0.5, infall, disk)",
        "EPS cut-free steep MAH (a=0.90, eta=0.5, infall, disk)",
        "EPS cut-free self-consistent EPS Mp(z) (eta=0.5, disk)",
        "EPS cut-free radial orbits (a=0.70, eta=0.2, infall, disk)",
        "EPS cut-free circular orbits (a=0.70, eta=0.8, infall)",
        "EPS cut-free PHANES-boosted dress (a=0.70, eta=0.5, disk)",
    ]
    envelope = {}
    for Ms in masses:
        mkey = f"1e{int(round(math.log10(Ms)))}"
        v1 = [eps_out[k][mkey]["f_QSO_P2_max_fduty1.0"] for k in dyn_keys]
        v01 = [eps_out[k][mkey]["f_QSO_P2_max_fduty0.1"] for k in dyn_keys]
        envelope[mkey] = {
            "fduty1.0_min": min(v1), "fduty1.0_max": max(v1),
            "fduty0.1_min": min(v01), "fduty0.1_max": max(v01),
        }

    return {
        "eps_multibranch": eps_out,
        "eps_dynamical_envelope_diskCMB": envelope,
        "single_branch": single_out,
    }


def run_direct_radial_bias_ratio(lps):
    """
    Direct large-scale bias-ratio fit b_QG / b_g = chi_QG(r_p) / chi_GG(r_p) on
    two-halo scales (r_p >= 0.56 h^-1 cMpc) from EIGER Table 2 and ASPIRE Table 14.
    """
    df_e = pd.read_csv(os.path.join(DATA_DIR, "eiger_clustering_eilers2024.csv"), comment="#")
    df_a = pd.read_csv(os.path.join(DATA_DIR, "aspire_clustering_huang2026.csv"), comment="#")

    sub_e = df_e[df_e["R_min_hMpc"] >= 0.55]
    def chi2_e(R):
        num = (sub_e["chi_QG"].values - R * sub_e["chi_GG"].values)**2
        den = sub_e["err_chi_QG"].values**2 + (R * sub_e["err_chi_GG"].values)**2
        return float(np.sum(num / den))
    res_e = optimize.minimize_scalar(chi2_e, bounds=(0.5, 25.0), method="bounded")
    Re_bf, c2_e = float(res_e.x), float(res_e.fun)
    Re_lo = optimize.brentq(lambda r: chi2_e(r) - (c2_e + 1.0), 0.5, Re_bf)
    Re_hi = optimize.brentq(lambda r: chi2_e(r) - (c2_e + 1.0), Re_bf, 25.0)

    sub_a = df_a[df_a["rp_min_hMpc"] >= 0.55]
    sig_qg_a = 0.5 * (sub_a["err_chi_QG_hi"].values + sub_a["err_chi_QG_lo"].values)
    sig_gg_a = 0.5 * (sub_a["err_chi_GG_hi"].values + sub_a["err_chi_GG_lo"].values)
    def chi2_a(R):
        num = (sub_a["chi_QG"].values - R * sub_a["chi_GG"].values)**2
        den = sig_qg_a**2 + (R * sig_gg_a)**2
        return float(np.sum(num / den))
    res_a = optimize.minimize_scalar(chi2_a, bounds=(0.5, 25.0), method="bounded")
    Ra_bf, c2_a = float(res_a.x), float(res_a.fun)
    Ra_lo = optimize.brentq(lambda r: chi2_a(r) - (c2_a + 1.0), 0.5, Ra_bf)
    Ra_hi = optimize.brentq(lambda r: chi2_a(r) - (c2_a + 1.0), Ra_bf, 25.0)

    _, bg_e = cp.halo_cumul_n_and_bias(10.55, 6.25, lps, model="tinker")
    _, bg_a = cp.halo_cumul_n_and_bias(10.55, 6.60, lps, model="tinker")
    return {
        "EIGER_2halo_ratio_bQ_bg": [Re_bf, Re_bf - Re_lo, Re_hi - Re_bf],
        "EIGER_2halo_bQ_direct": [Re_bf * bg_e, (Re_bf - Re_lo) * bg_e, (Re_hi - Re_bf) * bg_e],
        "EIGER_chi2_4bins": c2_e,
        "ASPIRE_2halo_ratio_bQ_bg": [Ra_bf, Ra_bf - Ra_lo, Ra_hi - Ra_bf],
        "ASPIRE_2halo_bQ_direct": [Ra_bf * bg_a, (Ra_bf - Ra_lo) * bg_a, (Ra_hi - Ra_bf) * bg_a],
        "ASPIRE_chi2_4bins": c2_a,
    }


def run_deduplicated_combined_p1_bound(lps):
    """
    Combine independent (1) ASPIRE 24-field counts + EIGER FLAMINGO bias WITH
    (2) ALMA Neeleman+2021 host M_dyn sample strictly DEDUPLICATED of any quasar
    appearing in ASPIRE or EIGER (removing all 8 J-name and Pan-STARRS P-name overlaps,
    leaving N=18 independent ALMA hosts), evaluated with the exact mass- and redshift-
    dependent PHANES Table 2 scaling relations (Dayal & Maiolino 2026, arXiv:2506.08116).
    """
    PANSTARRS_TO_JNAME = {
        "P036+03": "J0226+0302",
        "P167-13": "J1110-1329",
        "P231-20": "J1526-2050",
        "P323+12": "J2132+1217",
        "P007+04": "J0028+0457",
        "P009-10": "J0038-1025",
        "P183+05": "J1212+0505",
        "P308-21": "J2032-2114",
        "P359-06": "J2356-0622",
    }

    df_f = pd.read_csv(os.path.join(DATA_DIR, "quasar_field_counts.csv"), comment="#")
    df_h = pd.read_csv(os.path.join(DATA_DIR, "hosts_alma_jwst.csv"), comment="#")
    clust_names = set(df_f["field"].values)
    df_alma = df_h[df_h["sample"] == "ALMA_N21"].copy()
    df_alma["canonical_jname"] = df_alma["name"].map(lambda s: PANSTARRS_TO_JNAME.get(s, s))
    overlap_mask = df_alma["canonical_jname"].isin(clust_names)
    overlap = sorted(
        f"{n} (={cj})" if n != cj else n
        for n, cj in zip(df_alma.loc[overlap_mask, "name"], df_alma.loc[overlap_mask, "canonical_jname"])
    )
    df_alma_indep = df_alma[~overlap_mask].copy()
    df_alma_indep["log_Mhost"] = np.log10(df_alma_indep["M_host_1e10"] * 1.0e10)
    df_alma_indep["log_MBH"] = np.log10(df_alma_indep["M_BH_1e9"] * 1.0e9)
    df_alma_indep["log_ratio"] = df_alma_indep["log_MBH"] - df_alma_indep["log_Mhost"]

    f_grid = np.linspace(0.0, 0.98, 101)
    log_r = df_alma_indep["log_ratio"].values
    log_Mh = df_alma_indep["log_Mhost"].values
    z_indep = df_alma_indep["z"].values
    flags = df_alma_indep["host_limit_flag"].values

    def alma_ll_table2(z_arg, spin, kappa=2.0, free_astro_slope=False, sig_P=0.35):
        z_eval = z_indep if z_arg == "zi" else float(z_arg)
        mu_P = cp.phanes_log10_ratio_MBH_Mhost(log_Mh, z_eval, spin=spin, kappa_Mdyn_Mstar=kappa)
        _, ll = mi.censored_host_mixture_ll(
            log_r, log_Mh, flags, mu_P, sigma_P=sig_P,
            f_grid=f_grid, free_astro_slope=free_astro_slope,
        )
        return ll, mu_P

    # Clustering + counts profile likelihood on the same 101-point f_grid
    N_asp = df_f[df_f["survey"] == "ASPIRE"]["N_gal"].values.astype(int)
    df_asp = pd.read_csv(os.path.join(DATA_DIR, "aspire_clustering_huang2026.csv"), comment="#")
    N_bg = float(df_asp["DQDR"].sum()) / 24.0
    _, b_g_asp = cp.halo_cumul_n_and_bias(10.55, 6.60, lps, model="tinker")
    _, b_Q_asp = cp.halo_cumul_n_and_bias(12.13, 6.60, lps, model="tinker")
    chi_tot = float(df_asp["DQDG"].sum() / df_asp["DQDR"].sum()) - 1.0
    xi_cyl = chi_tot / (b_Q_asp * b_g_asp)
    chi_gg_tot = float(df_asp["DGDG"].sum() / df_asp["DRDR"].sum()) - 1.0
    sig_P = math.sqrt(math.log(1.0 + max(chi_gg_tot * 0.25, b_g_asp**2 * xi_cyl * 0.15)))
    _, b_e_med = cp.halo_cumul_n_and_bias(12.43, 6.25, lps, model="tinker")
    _, b_e_hi = cp.halo_cumul_n_and_bias(12.43 + 0.13, 6.25, lps, model="tinker")
    _, b_e_lo = cp.halo_cumul_n_and_bias(12.43 - 0.15, 6.25, lps, model="tinker")
    b_e_sh, b_e_sl = b_e_hi - b_e_med, b_e_med - b_e_lo

    def clust_ll_grid(bP_a, bP_e, fd_max):
        mu_P = N_bg * (1.0 + bP_a * b_g_asp * xi_cyl)
        pP = mi.poisson_lognormal_pmf(N_asp, mu_P, sig_P, n_gh=80)
        out = np.zeros_like(f_grid)
        x0 = [b_Q_asp, 0.9, 1.0]
        for idx, f in enumerate(f_grid):
            _, bA_max_a = cp.max_halo_bias_at_density(max((1.0 - f) * 2.65e-9 / fd_max, 1e-18), 6.60, lps, "tinker")
            _, bA_max_e = cp.max_halo_bias_at_density(max((1.0 - f) * 0.23e-9 / fd_max, 1e-18), 6.25, lps, "tinker")
            def neg_ll_a(p):
                bA, sigA, ccal = p
                muA = ccal * N_bg * (1.0 + bA * b_g_asp * xi_cyl)
                pA = mi.poisson_lognormal_pmf(N_asp, muA, sigA, n_gh=80)
                return -(float(np.sum(np.log(np.maximum((1.0 - f) * pA + f * pP, 1e-300)))) - 0.5 * ((ccal - 1.0) / 0.15)**2)
            x0_clip = [min(max(x0[0], bP_a), bA_max_a), x0[1], x0[2]]
            res = optimize.minimize(neg_ll_a, x0_clip,
                                    bounds=[(bP_a, bA_max_a), (0.15, 1.8), (0.6, 1.4)], method="L-BFGS-B")
            x0 = list(res.x)
            bA_opt_e = min(bA_max_e, max(bP_e, (b_e_med - f * bP_e) / max(1.0 - f, 1e-9)))
            bQG_e = (1.0 - f) * bA_opt_e + f * bP_e
            sig_e = b_e_sh if bQG_e >= b_e_med else b_e_sl
            out[idx] = -float(res.fun) - 0.5 * ((bQG_e - b_e_med) / sig_e)**2
        return out

    def summarize(ll_arr, mu_P_arr=None):
        ll_max = float(np.max(ll_arr))
        imax = int(np.argmax(ll_arr))
        dll = ll_arr - ll_max
        # 95% upper quantile of the normalized profile likelihood over f in [0, 0.98]
        prof_pdf = np.exp(dll)
        prof_pdf /= np.trapezoid(prof_pdf, f_grid)
        cdf = np.concatenate([[0.0], integrate.cumulative_trapezoid(prof_pdf, f_grid)])
        f95_norm_prof = float(np.interp(0.95, cdf, f_grid))
        f95_p = 1.0
        for j in range(imax, len(f_grid) - 1):
            if dll[j] >= -1.9207 and dll[j + 1] < -1.9207:
                f95_p = float(f_grid[j] + ((-1.9207 - dll[j]) / (dll[j + 1] - dll[j])) * (f_grid[j + 1] - f_grid[j]))
                break
        res = {
            "f_best": float(f_grid[imax]),
            "delta_2lnL_best_vs_f0": float(2.0 * (ll_max - ll_arr[0])),
            "f95_norm_profile_quantile_0_0.98": f95_norm_prof,
            "f95_profile_3.84": f95_p,
        }
        if mu_P_arr is not None:
            res["median_mu_P"] = float(np.median(mu_P_arr))
        return res

    _, b10_a = cp.hmf_and_bias(1e10, 6.60, lps, "tinker")
    _, b10_e = cp.hmf_and_bias(1e10, 6.25, lps, "tinker")

    ll_c_pois_1 = clust_ll_grid(1.0, 1.0, 1.0)
    ll_c_pois_01 = clust_ll_grid(1.0, 1.0, 0.1)
    ll_c_ph10_1 = clust_ll_grid(b10_a, b10_e, 1.0)
    ll_c_ph10_01 = clust_ll_grid(b10_a, b10_e, 0.1)

    ll_a_z5_s0_fix, mu_z5_s0 = alma_ll_table2(5.0, 0, 2.0, False)
    ll_a_z5_s0_free, _ = alma_ll_table2(5.0, 0, 2.0, True)
    ll_a_zi_s0_fix, mu_zi_s0 = alma_ll_table2("zi", 0, 2.0, False)
    ll_a_zi_s0_free, _ = alma_ll_table2("zi", 0, 2.0, True)
    ll_a_z7_s0_free, mu_z7_s0 = alma_ll_table2(7.0, 0, 2.0, True)
    ll_a_zi_s0_k1_free, mu_zi_s0_k1 = alma_ll_table2("zi", 0, 1.0, True)
    ll_a_zi_s0_k4_free, mu_zi_s0_k4 = alma_ll_table2("zi", 0, 4.0, True)
    ll_a_z5_sm1_fix, mu_z5_sm1 = alma_ll_table2(5.0, -1, 2.0, False)
    ll_a_zi_sm1_fix, mu_zi_sm1 = alma_ll_table2("zi", -1, 2.0, False)
    ll_a_zi_sm1_free, _ = alma_ll_table2("zi", -1, 2.0, True)
    ll_a_zi_sp1_fix, mu_zi_sp1 = alma_ll_table2("zi", +1, 2.0, False)
    ll_a_zi_sp1_free, _ = alma_ll_table2("zi", +1, 2.0, True)

    return {
        "profile_quantile_definition": (
            "f95_norm_profile_quantile_0_0.98 is the 95% upper quantile of the normalized profile likelihood "
            "L_prof(f) / integral_0^0.98 L_prof(f') df' over 0 <= f <= 0.98 (nuisance parameters maximized at "
            "each f, not marginalized over priors); f95_profile_3.84 is the profile-likelihood-ratio bound "
            "at Delta(-2 ln L) = 3.841 on 0 <= f <= 0.98."
        ),
        "f_grid_range": [float(f_grid[0]), float(f_grid[-1])],
        "overlapping_quasars_removed_from_ALMA": overlap,
        "N_ALMA_independent": int(len(df_alma_indep)),
        "ALMA_indep_median_z": float(np.median(z_indep)),
        "ALMA_indep_median_log10_Mdyn": float(np.median(log_Mh)),
        "f_grid": f_grid.tolist(),
        # Standalone deduplicated ALMA N=18 bounds (PHANES Table 2):
        "ALMA_indep_PHANES_z5_s0_fixedAstro": summarize(ll_a_z5_s0_fix, mu_z5_s0),
        "ALMA_indep_PHANES_z5_s0_freeAstro": summarize(ll_a_z5_s0_free, mu_z5_s0),
        "ALMA_indep_PHANES_zi_s0_fixedAstro": summarize(ll_a_zi_s0_fix, mu_zi_s0),
        "ALMA_indep_PHANES_zi_s0_freeAstro": summarize(ll_a_zi_s0_free, mu_zi_s0),
        "ALMA_indep_PHANES_z7_s0_freeAstro": summarize(ll_a_z7_s0_free, mu_z7_s0),
        "ALMA_indep_PHANES_zi_s0_Mdyn1Mstar_freeAstro": summarize(ll_a_zi_s0_k1_free, mu_zi_s0_k1),
        "ALMA_indep_PHANES_zi_s0_Mdyn4Mstar_freeAstro": summarize(ll_a_zi_s0_k4_free, mu_zi_s0_k4),
        "ALMA_indep_PHANES_z5_sm1_fixedAstro": summarize(ll_a_z5_sm1_fix, mu_z5_sm1),
        "ALMA_indep_PHANES_zi_sm1_fixedAstro": summarize(ll_a_zi_sm1_fix, mu_zi_sm1),
        "ALMA_indep_PHANES_zi_sm1_freeAstro": summarize(ll_a_zi_sm1_free, mu_zi_sm1),
        "ALMA_indep_PHANES_zi_sp1_fixedAstro": summarize(ll_a_zi_sp1_fix, mu_zi_sp1),
        "ALMA_indep_PHANES_zi_sp1_freeAstro": summarize(ll_a_zi_sp1_free, mu_zi_sp1),
        # Combined ASPIRE+EIGER clustering/counts + deduplicated ALMA N=18:
        "Combined_Poisson_fduty1.0_plus_ALMA_z5_s0_fixedAstro": summarize(ll_c_pois_1 + ll_a_z5_s0_fix),
        "Combined_Poisson_fduty1.0_plus_ALMA_zi_s0_fixedAstro": summarize(ll_c_pois_1 + ll_a_zi_s0_fix),
        "Combined_Poisson_fduty1.0_plus_ALMA_zi_s0_freeAstro": summarize(ll_c_pois_1 + ll_a_zi_s0_free),
        "Combined_Poisson_fduty0.1_plus_ALMA_zi_s0_freeAstro": summarize(ll_c_pois_01 + ll_a_zi_s0_free),
        "Combined_PHANES1e10_fduty1.0_plus_ALMA_zi_s0_freeAstro": summarize(ll_c_ph10_1 + ll_a_zi_s0_free),
        "Combined_PHANES1e10_fduty0.1_plus_ALMA_zi_s0_freeAstro": summarize(ll_c_ph10_01 + ll_a_zi_s0_free),
        "Combined_Poisson_fduty1.0_plus_ALMA_zi_sm1_fixedAstro": summarize(ll_c_pois_1 + ll_a_zi_sm1_fix),
        "Combined_Poisson_fduty1.0_plus_ALMA_zi_sm1_freeAstro": summarize(ll_c_pois_1 + ll_a_zi_sm1_free),
        "Combined_PHANES1e10_fduty1.0_plus_ALMA_zi_sm1_freeAstro": summarize(ll_c_ph10_1 + ll_a_zi_sm1_free),
        "Combined_Poisson_fduty1.0_plus_ALMA_zi_sp1_freeAstro": summarize(ll_c_pois_1 + ll_a_zi_sp1_free),
        "curves": {
            "clust_pois_1": (ll_c_pois_1 - np.max(ll_c_pois_1)).tolist(),
            "clust_pois_01": (ll_c_pois_01 - np.max(ll_c_pois_01)).tolist(),
            "clust_ph10_1": (ll_c_ph10_1 - np.max(ll_c_ph10_1)).tolist(),
            "alma_zi_s0_free": (ll_a_zi_s0_free - np.max(ll_a_zi_s0_free)).tolist(),
            "alma_zi_sm1_free": (ll_a_zi_sm1_free - np.max(ll_a_zi_sm1_free)).tolist(),
            "comb_pois_1_zi_s0_free": ((ll_c_pois_1 + ll_a_zi_s0_free) - np.max(ll_c_pois_1 + ll_a_zi_s0_free)).tolist(),
            "comb_pois_1_zi_sm1_free": ((ll_c_pois_1 + ll_a_zi_sm1_free) - np.max(ll_c_pois_1 + ll_a_zi_sm1_free)).tolist(),
        },
    }


def make_figures(comb, p2_rows, p2_sens, r5):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Figure 1: Profile likelihood curves for f_QSO^{P1}
    fg = np.array(comb["f_grid"])
    c = comb["curves"]
    fig, ax = plt.subplots(figsize=(7.1, 4.6), dpi=160)
    ax.plot(fg, -2.0 * np.array(c["alma_zi_s0_free"]), ":", lw=2.0, color="tab:gray",
            label=rf"ALMA indep. ($N={comb['N_ALMA_independent']}$, PHANES Table 2 $z_i, s=0$)")
    ax.plot(fg, -2.0 * np.array(c["clust_ph10_1"]), "--", lw=1.8, color="tab:blue",
            label=r"ASPIRE+EIGER ($10^{10}\,M_\odot$ PHANES, $f_{\rm duty}\leq 1$)")
    ax.plot(fg, -2.0 * np.array(c["clust_pois_1"]), "-", lw=2.2, color="tab:orange",
            label=r"ASPIRE+EIGER (Poisson $b_P=1$, $f_{\rm duty}\leq 1$)")
    ax.plot(fg, -2.0 * np.array(c["comb_pois_1_zi_s0_free"]), "-", lw=2.2, color="black",
            label=r"Combined: Clust+Counts ($f_{\rm duty}\leq 1$) + ALMA ($z_i, s=0$)")
    ax.plot(fg, -2.0 * np.array(c["clust_pois_01"]), "-.", lw=1.8, color="tab:green",
            label=r"ASPIRE+EIGER (Poisson $b_P=1$, $f_{\rm duty}\leq 0.1$)")
    ax.plot(fg, -2.0 * np.array(c["alma_zi_sm1_free"]), ":", lw=2.0, color="tab:purple",
            label=rf"ALMA indep. ($N={comb['N_ALMA_independent']}$, PHANES Table 2 $z_i, s=-1$)")
    ax.plot(fg, -2.0 * np.array(c["comb_pois_1_zi_sm1_free"]), "-", lw=2.0, color="tab:purple",
            label=r"Combined: Clust+Counts ($f_{\rm duty}\leq 1$) + ALMA ($z_i, s=-1$)")
    ax.axhline(3.841, color="crimson", ls="--", lw=1.2, label=r"95% CL ($\Delta(-2\ln\mathcal{L}) = 3.84$)")
    ax.set_xlim(0.0, 0.90)
    ax.set_ylim(0.0, 14.0)
    ax.set_xlabel(r"Primordial-seeded luminous $z\simeq 6$–$6.6$ quasar fraction $f_{\rm QSO}^{\rm P1}$")
    ax.set_ylabel(r"$-2\,\Delta\ln\mathcal{L}$")
    ax.set_title(r"Channel P1 Constraints: $z\simeq 6$–$6.6$ Clustering, Counts & PHANES Table 2 Hosts", fontsize=10.5)
    ax.legend(fontsize=7.6, loc="upper left", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_channel_p1_profile_likelihood.png"))
    plt.close(fig)

    # Figure 2: Channel P2 model-dependent bounds across seed mass M_s
    Ms = np.array([10.0**r["log10_Ms"] for r in p2_rows])
    f_eq_eps = np.array([r["f_QSO_P2_max_equal_fduty_EPS_disk"] for r in p2_rows])
    f_01_eps = np.array([r["f_QSO_P2_max_fduty0.1_EPS_disk"] for r in p2_rows])
    f_10_eps = np.array([r["f_QSO_P2_max_fduty1.0_EPS_disk"] for r in p2_rows])
    f_10_010 = np.array([r["f_QSO_P2_max_fduty1.0_EPS_cut010"] for r in p2_rows])
    f_10_1b = np.array([r["f_QSO_P2_max_fduty1.0_core_disk"] for r in p2_rows])
    f_full = np.array([r["f_QSO_P2_max_fduty1.0_full_disk"] for r in p2_rows])
    f_hub = np.array([r["f_QSO_P2_max_fduty1.0_full_hubble"] for r in p2_rows])

    # Sensitivity band (Ms >= 1e3) across MAH, circularity, EPS Mp, and PHANES dress
    env = p2_sens["eps_dynamical_envelope_diskCMB"]
    Ms_env = np.array([1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9])
    env_lo = np.array([env[f"1e{int(round(math.log10(m)))}"]["fduty1.0_min"] for m in Ms_env])
    env_hi = np.array([env[f"1e{int(round(math.log10(m)))}"]["fduty1.0_max"] for m in Ms_env])

    fig, ax = plt.subplots(figsize=(7.3, 4.8), dpi=160)
    ax.fill_between(Ms_env, env_lo, env_hi, color="gray", alpha=0.22,
                    label=r"Cut-free EPS sensitivity ($\alpha_{\rm mah}$, $\eta_{\rm circ}$, $M_{\rm prog}^{\rm EPS}$, dress; $f_{\rm duty}^{\rm P2}=1$)")
    ax.loglog(Ms, f_full, "--", lw=1.6, color="tab:blue", label=r"No-DF full-halo ($f_{\rm duty}^{\rm P2}=1$, Edd. CMB)")
    ax.loglog(Ms, f_hub, ":", lw=1.8, color="tab:orange", label=r"No-DF full-halo ($f_{\rm duty}^{\rm P2}=1$, Hubble CMB)")
    ax.loglog(Ms, f_10_eps, "o-", lw=2.3, color="black", label=r"Cut-free EPS multi-branch DF ($f_{\rm duty}^{\rm P2}=1.0$, disk+halo CMB)")
    ax.loglog(Ms, f_10_010, "x:", lw=1.3, color="dimgray", label=r"EPS major-only cut $M_1\geq 0.1 M_{\rm prog}$ ($f_{\rm duty}^{\rm P2}=1.0$)")
    ax.loglog(Ms, f_01_eps, "s-", lw=1.8, color="tab:green", label=r"Cut-free EPS multi-branch DF ($f_{\rm duty}^{\rm P2}=0.1$, disk+halo CMB)")
    ax.loglog(Ms, f_10_1b, "v--", lw=1.4, color="crimson", label=r"Single main-branch DF ($f_{\rm duty}^{\rm P2}=1.0$, disk+halo CMB)")
    ax.loglog(Ms, f_eq_eps, "^:", lw=1.5, color="tab:purple", label=r"Cut-free EPS multi-branch DF ($f_{\rm duty}^{\rm P2}=f_{\rm duty}^{\rm obs}=0.004$)")
    ax.axvspan(1e3, 1e9, color="orange", alpha=0.07, label=r"Gaussian COBE/FIRAS $\mu$-excluded ($A=0.03$)")
    ax.set_xlim(1e2, 1e9)
    ax.set_ylim(5e-7, 3.0)
    ax.set_xlabel(r"Primordial black hole seed mass $M_s\;[M_\odot]$")
    ax.set_ylabel(r"Model upper bound on embedded PBH quasar fraction $f_{\rm QSO}^{\rm P2}$")
    ax.set_title(r"Channel P2 Model Bounds: Captured PBHs in $10^{12.3}\,M_\odot$ Quasar Halos ($z=6.6$)", fontsize=10.5)
    ax.legend(fontsize=7.0, loc="lower left", framealpha=0.93)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_channel_p2_closure.png"))
    plt.close(fig)

    # Figure 3: Multi-observable discriminant N_QSO^{3sigma} vs f (PBH vs DCBH, luminous z~6.5 quasars)
    labels = [
        ("4b_Host_Metallicity_Z_z6_7_ultraMetalPoor",    r"Host $Z$ (ultra-metal-poor $10^{-2}\,Z_\odot$ limit)"),
        ("3c_Host_MBH_Mstar_z6.5_lumQSO_PHANES_sm1",     r"Host $M_{\rm BH}/M_*$ ($z=6.5$, PHANES $s=-1$)"),
        ("4_Host_Metallicity_Z_z6_7_lumQSO_PHANES",      r"Host $Z$ ($M_{\rm BH}\sim 10^9\,M_\odot$, PHANES $s=0$)"),
        ("2_FieldCount_Distribution_PNgal",              r"Full $P(N_{\rm gal})$ counts (spin-independent)"),
        ("1_CrossCorr_Bias_bQG_PoissonPBH",              r"Mean cross-bias $b_{\rm QG}$ ($b_P=1$)"),
        ("3_Host_MBH_Mstar_z6.5_lumQSO_PHANES_s0",       r"Host $M_{\rm BH}/M_*$ ($z=6.5, \log M_*=10.4$, PHANES $s=0$)"),
        ("5_Slope_dlnRatio_dlnMh",                       r"Slope $d\ln(M_{\rm BH}/M_*)/d\ln M_h$"),
    ]
    f_pts = [0.10, 0.25, 0.50, 1.00]
    fig, ax = plt.subplots(figsize=(7.3, 4.8), dpi=160)
    styles = ["o--", "s--", "o-", "s-", "^-", "v-", "P-"]
    for (key, lab), st in zip(labels, styles):
        ns = [r5[key]["vs_DCBH"][f"f={f:.2f}"]["N_QSO_3sigma"] for f in f_pts]
        ax.semilogy(f_pts, ns, st, lw=1.9, label=lab)
    ns_auto_wide = [r5["6_AutoMinusCross_ClusteredPBH_xieff2.1"]["N_QSO_3sigma_wide_area_by_f"][f"f={f:.2f}"] for f in f_pts]
    ns_auto_deep = [r5["6_AutoMinusCross_ClusteredPBH_xieff2.1"]["N_QSO_3sigma_fixed_area_deep_by_f"][f"f={f:.2f}"] for f in f_pts]
    ax.semilogy(f_pts, ns_auto_wide, "d-", lw=1.5, color="dimgray", label=r"Auto$-$Cross $\Delta\xi_{\rm QQ}$ (wide-area, $\propto f^{-4}$)")
    ax.semilogy(f_pts, ns_auto_deep, "d--", lw=1.4, color="silver", label=r"Auto$-$Cross $\Delta\xi_{\rm QQ}$ (fixed-area deep, $\propto f^{-2}$)")
    ax.axhline(25, color="teal", ls=":", lw=1.2, label=r"Current JWST ASPIRE ($N=25$)")
    ax.set_xlabel(r"Primordial-seeded quasar fraction $f_{\rm QSO}^{\rm PBH}$")
    ax.set_ylabel(r"Minimum sample size $N_{\rm QSO}^{3\sigma}$ (vs. DCBH heavy seeds)")
    ax.set_title(r"Discriminant Power for Luminous $z\simeq 6$–$7$ Quasars ($\log M_*\simeq 10.4$)")
    ax.legend(fontsize=7.2, loc="upper right", framealpha=0.93)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_discriminant_sample_sizes.png"))
    plt.close(fig)


if __name__ == "__main__":
    lps = cp.LinearPowerSpectrum(n_k=2400)
    with open(os.path.join(BASE_DIR, "results_summary.json")) as fp:
        base_res = json.load(fp)
    p2_sens = run_p2_sensitivity(lps)
    rad_ratio = run_direct_radial_bias_ratio(lps)
    comb = run_deduplicated_combined_p1_bound(lps)
    make_figures(comb, base_res["result3_channel_p2_closure"], p2_sens, base_res["result5_discriminant_matrix"])

    out = {
        "channel_p2_sensitivity": p2_sens,
        "direct_2halo_bias_ratio": rad_ratio,
        "deduplicated_combined_p1": {k: v for k, v in comb.items() if k not in ("f_grid", "curves")},
    }
    with open(os.path.join(BASE_DIR, "sensitivity_summary.json"), "w") as fp:
        json.dump(out, fp, indent=2)
    print(json.dumps(out, indent=2))
