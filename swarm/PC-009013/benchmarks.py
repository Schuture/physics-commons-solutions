#!/usr/bin/env python3
"""
benchmarks.py — Verify exact recovery of published limits BEFORE new mixture inference:
  1. Wang, Huang & Piao (2026, arXiv:2606.25602): pure-PBH (f_QSO^PBH = 1) Poisson and
     top-hat initially clustered angular correlation fits on SHELLQs Table 1.
  2. Eilers et al. (2024, arXiv:2403.07986) & Huang et al. (2026, arXiv:2602.04974):
     pure-LCDM (f_QSO^PBH = 0) power-law r_0^GG, r_0^QG, M_h,min, and f_duty from Tables 2 & 14.
  3. Balaji et al. (2026, arXiv:2611.12861) & Barroso Varela et al. (2026, arXiv:2611.26620)
     & Dayal & Maiolino (2026, arXiv:2506.08116): CMB mu-distortion, Planck CMB accretion
     ceiling, and PHANES PBH seed-halo growth.
"""
import os
import math
import json
import numpy as np
import pandas as pd
from scipy import optimize

import cosmology_pbh as cp

DATA_DIR = os.path.join(os.path.dirname(__file__), "data")


def benchmark_wang2026():
    """Replicate Wang, Huang & Piao (2026) pure-PBH Poisson & Top-Hat fits on SHELLQs Table 1."""
    df = pd.read_csv(os.path.join(DATA_DIR, "shellqs_acf_wang2026.csv"), comment="#")
    theta = df["theta_deg"].values
    N_QQ = df["N_QQ"].values
    N_QR = df["N_QR"].values
    # Exact normalization from Eq. (18) of Wang+2026: N_Q = 147, N_R = 60092
    N_Q, N_R = 147.0, 60092.0
    # Expected random pairs in unnormalized pair-count space:
    # DD / DR = (N_QQ / (N_Q*(N_Q-1)/2)) / (N_QR / (N_Q*N_R)) = N_QQ / DR_eff
    DR_eff = N_QR * ((N_Q - 1.0) / (2.0 * N_R))
    # Verify our DR_eff recovers Table 1 omega = N_QQ / DR_eff - 1
    omega_check = N_QQ / DR_eff - 1.0
    max_omega_err = float(np.max(np.abs(omega_check - df["omega"].values)))

    z_low, z_high = 5.88, 6.49
    z_mean = 0.5 * (z_low + z_high)

    # Precompute R1, R2 separation matrix for each theta bin for fast exact Eq. (21)
    R_low = cp.comoving_distance_Mpc(z_low)
    R_high = cp.comoving_distance_Mpc(z_high)
    x_gl, w_gl = np.polynomial.legendre.leggauss(120)
    R = 0.5 * (R_high - R_low) * x_gl + 0.5 * (R_high + R_low)
    W = 0.5 * (R_high - R_low) * w_gl * (3.0 * R**2 / (R_high**3 - R_low**3))
    sep_mats = []
    for th in theta:
        ct = math.cos(math.radians(th))
        s = np.sqrt(np.maximum(R[:, None]**2 + R[None, :]**2 - 2.0 * R[:, None] * R[None, :] * ct, 1e-18))
        sep_mats.append(s)

    def deviance_from_xi(xi_func):
        S = 0.0
        w_vals = []
        for i, smat in enumerate(sep_mats):
            xi_m = xi_func(smat)
            w_th = float(np.dot(W, np.dot(xi_m, W)))
            w_vals.append(w_th)
            h_i = max((1.0 + w_th) * DR_eff[i], 1e-12)
            S += 2.0 * (h_i - N_QQ[i] * math.log(h_i))
        return S, np.array(w_vals)

    # 1a. Null (w=0) deviance
    S_null, _ = deviance_from_xi(lambda s: np.zeros_like(s))

    # 1b. Wang+2026 Top-Hat clustered model: free params (xi_eff, r_cl [cMpc])
    def obj_tophat(p):
        xi_eff, r_cl = p
        if xi_eff < 0.0 or r_cl < 5.0 or r_cl > 250.0:
            return 1e12
        S, _ = deviance_from_xi(lambda s: np.where(s <= r_cl, xi_eff, 0.0))
        return S

    # Coarse grid then Nelder-Mead
    best_th = (1e12, 2.0, 75.0)
    for rcl in np.linspace(20.0, 140.0, 25):
        for xe in np.linspace(0.2, 6.0, 20):
            sval = obj_tophat((xe, rcl))
            if sval < best_th[0]:
                best_th = (sval, xe, rcl)
    res_th = optimize.minimize(obj_tophat, [best_th[1], best_th[2]], method="Nelder-Mead",
                               options={"xatol": 1e-3, "fatol": 1e-4})
    xi_eff_bf, r_cl_bf = float(res_th.x[0]), float(res_th.x[1])
    S_tophat_bf = float(res_th.fun)
    S_wang_ref, _ = deviance_from_xi(lambda s: np.where(s <= 76.0, 2.1, 0.0))

    # 1c. Wang+2026 Poisson model: free params (log10 f_PBH, log10 M_PBH)
    def obj_poisson(p):
        logf, logM = p
        if logf < -6.0 or logf > 0.0 or logM < 6.0 or logM > 14.0:
            return 1e12
        S, _ = deviance_from_xi(lambda s: cp.xi_pbh_poisson_wang2026(s, z_mean, 10.0**logf, 10.0**logM))
        return S

    # Note: in Eqs. (9)-(11), x_L-QL depends on a single combination of (f_PBH, M_PBH)!
    # Evaluate at Wang+2026's reported posterior region (f_PBH=1e-3, M_PBH=1e12) and find best-fit x_L-QL
    S_pois_wang_ref, w_pois_ref = deviance_from_xi(
        lambda s: cp.xi_pbh_poisson_wang2026(s, z_mean, 1e-3, 1e12)
    )
    # 1D scan over x_L-QL (in Mpc) to see exact Poisson optimum
    best_xlql = (1e12, 1.0)
    for xlql_Mpc in np.geomspace(0.5, 40.0, 60):
        # At x_qlnl = x_lql * (4/42)
        xq = xlql_Mpc * (4.0 / 42.0)
        S_val, _ = deviance_from_xi(lambda s: np.where(s <= xq, 200.0 * (xq / np.maximum(s, 1e-9))**1.8,
                                                       (xlql_Mpc / np.maximum(s, 1e-9))**2.25))
        if S_val < best_xlql[0]:
            best_xlql = (S_val, xlql_Mpc)
    # Compute x_L-QL at f=1e-3, M=1e12
    f0, M0 = 1e-3, 1e12
    xlql_wang_Mpc = ((f0**(1/3) / 4.0) * ((M0 * cp.H_LITTLE / 20.0)**(1/3)) *
                     (1.0 + 26.0 * f0 * (100.0 / (1.0 + z_mean)))**(2/3)) / (1000.0 * cp.H_LITTLE)

    return {
        "max_omega_table_check_err": max_omega_err,
        "S_null_w0": S_null,
        "tophat_best_xi_eff": xi_eff_bf,
        "tophat_best_r_cl_Mpc": r_cl_bf,
        "S_tophat_best": S_tophat_bf,
        "S_tophat_at_wang26_ref_2.1_76Mpc": S_wang_ref,
        "deltaS_tophat_vs_null": S_null - S_tophat_bf,
        "poisson_best_xLQL_Mpc": best_xlql[1],
        "poisson_xLQL_at_wang26_f1e-3_M1e12_Mpc": xlql_wang_Mpc,
        "S_poisson_best": best_xlql[0],
        "S_poisson_at_wang26_ref": S_pois_wang_ref,
        "deltaS_poisson_vs_null": S_null - best_xlql[0],
    }


def benchmark_eiger_aspire(lps):
    """Replicate Eilers+2024 (EIGER) & Huang+2026 (ASPIRE) power-law r0 & LCDM M_h,min / f_duty."""
    # EIGER (z=6.25, |dv|<=1000 km/s -> pi_max = 1000 * (1+z) / H(z) * h)
    z_e = 6.25
    pi_max_e_h = (1000.0 * (1.0 + z_e) / (cp.H0 * cp.E_z(z_e))) * cp.H_LITTLE  # ~6.8 h^-1 cMpc
    df_e = pd.read_csv(os.path.join(DATA_DIR, "eiger_clustering_eilers2024.csv"), comment="#")

    def fit_r0_gauss(Rmin, Rmax, y, sig, pi_max, gamma):
        def chi2(r0):
            if r0 <= 0.1:
                return 1e12
            mod = np.array([cp.chi_cylindrical_powerlaw(a, b, pi_max, r0, gamma) for a, b in zip(Rmin, Rmax)])
            return float(np.sum(((y - mod) / sig)**2))
        res = optimize.minimize_scalar(chi2, bounds=(0.5, 40.0), method="bounded")
        r0_bf = float(res.x)
        c2_bf = float(res.fun)
        # 1-sigma from Delta chi2 = 1
        r_lo = optimize.brentq(lambda r: chi2(r) - (c2_bf + 1.0), 0.2, r0_bf)
        r_hi = optimize.brentq(lambda r: chi2(r) - (c2_bf + 1.0), r0_bf, 40.0)
        return r0_bf, r0_bf - r_lo, r_hi - r0_bf, c2_bf

    # Fit EIGER chi_GG (gamma=1.8) and chi_QG (gamma=2.0)
    r0_gg_e = fit_r0_gauss(df_e["R_min_hMpc"], df_e["R_max_hMpc"], df_e["chi_GG"], df_e["err_chi_GG"], pi_max_e_h, 1.8)
    r0_qg_e = fit_r0_gauss(df_e["R_min_hMpc"], df_e["R_max_hMpc"], df_e["chi_QG"], df_e["err_chi_QG"], pi_max_e_h, 2.0)

    # ASPIRE (z=6.6, pi_max = 7.0 h^-1 cMpc, asymmetric errors -> average sigma or exact split-normal)
    df_a = pd.read_csv(os.path.join(DATA_DIR, "aspire_clustering_huang2026.csv"), comment="#")
    def fit_r0_asym(Rmin, Rmax, y, sig_hi, sig_lo, pi_max, gamma):
        def chi2(r0):
            if r0 <= 0.1:
                return 1e12
            mod = np.array([cp.chi_cylindrical_powerlaw(a, b, pi_max, r0, gamma) for a, b in zip(Rmin, Rmax)])
            sig = np.where(mod >= y, sig_hi, sig_lo)
            return float(np.sum(((y - mod) / sig)**2))
        res = optimize.minimize_scalar(chi2, bounds=(0.5, 40.0), method="bounded")
        r0_bf, c2_bf = float(res.x), float(res.fun)
        r_lo = optimize.brentq(lambda r: chi2(r) - (c2_bf + 1.0), 0.2, r0_bf)
        r_hi = optimize.brentq(lambda r: chi2(r) - (c2_bf + 1.0), r0_bf, 40.0)
        return r0_bf, r0_bf - r_lo, r_hi - r0_bf, c2_bf

    r0_gg_a = fit_r0_asym(df_a["rp_min_hMpc"], df_a["rp_max_hMpc"], df_a["chi_GG"],
                          df_a["err_chi_GG_hi"], df_a["err_chi_GG_lo"], 7.0, 1.8)
    r0_qg_a = fit_r0_asym(df_a["rp_min_hMpc"], df_a["rp_max_hMpc"], df_a["chi_QG"],
                          df_a["err_chi_QG_hi"], df_a["err_chi_QG_lo"], 7.0, 2.0)

    # Check HMF number densities & duty cycles at published M_h,min
    n_h_eiger, b_eiger = cp.halo_cumul_n_and_bias(12.43, 6.25, lps, model="tinker")
    n_h_aspire, b_aspire = cp.halo_cumul_n_and_bias(12.13, 6.60, lps, model="tinker")
    n_h_oiii_a, b_oiii_a = cp.halo_cumul_n_and_bias(10.55, 6.60, lps, model="tinker")
    f_duty_eiger = (0.23e-9) / n_h_eiger
    f_duty_aspire = (2.65e-9) / n_h_aspire

    return {
        "EIGER_pi_max_hMpc": pi_max_e_h,
        "EIGER_r0_GG_fit": r0_gg_e,   # Published: 4.1 +/- 0.3
        "EIGER_r0_QG_fit": r0_qg_e,   # Published: 9.1 +0.5/-0.6
        "ASPIRE_r0_GG_fit": r0_gg_a,  # Published: 4.7 +0.5/-0.6
        "ASPIRE_r0_QG_fit": r0_qg_a,  # Published: 8.9 +0.9/-1.0
        "EIGER_nh_gt_12.43_cMpc3": n_h_eiger,     # Published Eilers+24: 5.3e-8
        "EIGER_b_gt_12.43": b_eiger,
        "EIGER_fduty_check": f_duty_eiger,        # Published Eilers+24: 0.004
        "ASPIRE_nh_gt_12.13_cMpc3": n_h_aspire,
        "ASPIRE_b_gt_12.13": b_aspire,
        "ASPIRE_fduty_check": f_duty_aspire,      # Published Huang+26: 0.003
        "ASPIRE_b_OIII_gt_10.55": b_oiii_a,
    }


def benchmark_cmb_and_phanes():
    """Verify Balaji+2026 mu-distortion, Serpico+2020/Barroso Varela+2026 accretion, and PHANES halo growth."""
    # Balaji+2026 Table 1 LN marginalized medians: log10 A = -2.57, Delta = 0.53, log10 kp = 5.50, f_nl_tilde = 3.1
    #   Published marginalized medians: log10 mu = -6.4 (+1.8/-1.4), log10 mu_loop = -7.9 (+2.6/-0.9)
    mu_t_med, mu_l_med, mu_tot_med = cp.mu_distortion_lognormal(10**(-2.57), 10**(5.50), 0.53, f_nl_tilde=3.1)
    # Balaji+2026 Table 1 LN best-fit (in parentheses): log10 A = -2.62, Delta = 0.61, log10 kp = 6.26, f_nl_tilde = -7.9
    #   Published best-fit: log10 mu = -7.6 (incl. LCDM floor), log10 mu_loop = -9.6
    mu_t_bf, mu_l_bf, mu_tot_bf = cp.mu_distortion_lognormal(10**(-2.62), 10**(6.26), 0.61, f_nl_tilde=-7.9)
    # Direct Gaussian 10^6 Msun PBH (kp ~ 300 Mpc^-1, A = 0.05, Delta = 0.5): strongly violates |mu|<4.7e-5
    kp_1e6 = cp.pbh_mass_to_k_Mpc_inv(1e6)
    _, _, mu_gauss_1e6 = cp.mu_distortion_lognormal(0.05, kp_1e6, 0.5, f_nl_tilde=0.0)
    kp_1e4 = cp.pbh_mass_to_k_Mpc_inv(1e4)
    _, _, mu_gauss_1e4 = cp.mu_distortion_lognormal(0.05, kp_1e4, 0.5, f_nl_tilde=0.0)

    # PHANES seed-halo growth from M_pbh = 1e3, 1e4, 1e5, 1e6 Msun to z=6.6 and z=6.0
    phanes_halos = {}
    for logMs in [3.0, 4.0, 5.0, 6.0]:
        Ms = 10.0**logMs
        phanes_halos[f"Ms_1e{int(logMs)}"] = {
            "Mh_z34": 100.0 * Ms,
            "Mh_z6.6": cp.phanes_seed_halo_mass(Ms, z_target=6.6),
            "Mh_z6.0": cp.phanes_seed_halo_mass(Ms, z_target=6.0),
        }

    # PHANES Table 2 (Dayal & Maiolino 2026, arXiv:2506.08116) M_BH/M_* verification:
    # At M_* = 1e9 Msun, z=5: published ~0.4 (s=0) and ~1.6 (s=-1);
    # At typical ALMA quasar host M_* = 2.5e10 Msun (log M_* = 10.40), z=6.33: drops sharply for s=0.
    phanes_table2_check = {
        "z5_logMstar9.0_s0_ratio": 10.0**cp.phanes_log10_ratio_MBH_Mhost(9.0, 5.0, spin=0, kappa_Mdyn_Mstar=1.0),
        "z5_logMstar9.0_sm1_ratio": 10.0**cp.phanes_log10_ratio_MBH_Mhost(9.0, 5.0, spin=-1, kappa_Mdyn_Mstar=1.0),
        "z5_logMstar10.4_s0_MBH_Mstar": 10.0**cp.phanes_log10_ratio_MBH_Mhost(10.4, 5.0, spin=0, kappa_Mdyn_Mstar=1.0),
        "z6.33_logMstar10.4_s0_MBH_Mstar": 10.0**cp.phanes_log10_ratio_MBH_Mhost(10.4, 6.33, spin=0, kappa_Mdyn_Mstar=1.0),
        "z6.33_logMdyn10.7_s0_MBH_Mdyn_k2": 10.0**cp.phanes_log10_ratio_MBH_Mhost(10.7, 6.33, spin=0, kappa_Mdyn_Mstar=2.0),
        "z6.33_logMdyn10.7_sm1_MBH_Mdyn_k2": 10.0**cp.phanes_log10_ratio_MBH_Mhost(10.7, 6.33, spin=-1, kappa_Mdyn_Mstar=2.0),
    }

    return {
        "Balaji26_LN_med_log10_mu_tree": math.log10(max(mu_t_med, 1e-30)),
        "Balaji26_LN_med_log10_mu_loop": math.log10(max(mu_l_med, 1e-30)),
        "Balaji26_LN_med_log10_mu_tot": math.log10(max(mu_tot_med, 1e-30)),
        "Balaji26_LN_bf_log10_mu_tree": math.log10(max(mu_t_bf, 1e-30)),
        "Balaji26_LN_bf_log10_mu_loop": math.log10(max(mu_l_bf, 1e-30)),
        "Balaji26_LN_bf_log10_mu_tot": math.log10(max(mu_tot_bf, 1e-30)),
        "Gaussian_1e6Msun_kp": kp_1e6,
        "Gaussian_1e6Msun_mu": mu_gauss_1e6,
        "Gaussian_1e4Msun_kp": kp_1e4,
        "Gaussian_1e4Msun_mu": mu_gauss_1e4,
        "Serpico20_Barroso26_Edd_fmax": float(cp.f_pbh_cmb_accretion_limit(1e6, "eddington_ceiling")),
        "Barroso26_Hubble_fmax_eps0.1": float(cp.f_pbh_cmb_accretion_limit(1e6, "hubble_ceiling")),
        "PHANES_seed_halos": phanes_halos,
        "PHANES_Table2_scaling_check": phanes_table2_check,
    }


if __name__ == "__main__":
    lps = cp.LinearPowerSpectrum(n_k=2400)
    out = {
        "benchmark_wang2026": benchmark_wang2026(),
        "benchmark_eiger_aspire": benchmark_eiger_aspire(lps),
        "benchmark_cmb_phanes": benchmark_cmb_and_phanes(),
    }
    print(json.dumps(out, indent=2))
