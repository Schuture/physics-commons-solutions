#!/usr/bin/env python3
"""
Continuous-mass hierarchical model & per-survey selection/homogeneity audit for PC-013058:
  1. Fits a continuous linear host-mass model (both Tripp GLS slope and full errors-in-variables
     hierarchical model with linear M_B(log M*), R_B(log M*), X1_hat(log M*), and log tau_E(log M*)
     on N = 1309 selection- and Hoyt-mass-corrected Pantheon+ SNe at N_q = 64), comparing AIC/BIC
     directly against binary-step M1a (log M* = 10.0) and propagating calibrator zero-point shifts
     (-0.18 to +0.36 dex, z0MGS+0.19, external Prospector-bridged composite) without threshold-edge artifacts.
  2. Performs a per-survey (IDSURVEY) breakdown of delta_sel, GLS weights, and leave-one-survey-out
     sensitivity on S0_sel, S2_Hoyt, and M1a_sel.

Run (1 CPU core, ~75 s):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 check_continuous_mass_and_surveys.py
"""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from numba import njit
from scipy import optimize

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
sys.path.insert(0, HERE)
import analyze_dust_host_h0 as base
import followup_and_verify as fv
import revise_analysis as ra

OUT_JSON = os.path.join(HERE, "results_continuous_mass.json")


@njit(cache=True)
def loglik_continuous_mass_numba(xi, C_obs, sig_mu, dm_arr,
                                 MB0, gMB, X1_0, gX1, sig_X1,
                                 c_int0, gcint, sig_c, ltau0, gltau,
                                 RB0, gRB, sig_RB, sig_M, alpha, beta_int,
                                 gh_u, gh_w):
    """Exact ExGaussian errors-in-variables log-likelihood with continuous linear mass trends."""
    n = xi.shape[0]
    nq = gh_u.shape[0]
    sX1_2 = sig_X1 * sig_X1
    sc_2 = sig_c * sig_c
    sM_2 = sig_M * sig_M
    inv_sqrt2 = 0.7071067811865475
    log_2pi = 1.8378770664093453
    log_half = -0.6931471805599453
    total_ll = 0.0

    for i in range(n):
        dm = dm_arr[i]
        MB = MB0 + gMB * dm
        X1_hat = X1_0 + gX1 * dm
        c_int_hat = c_int0 + gcint * dm
        tau_E = np.exp(ltau0 + gltau * dm)
        if tau_E < 0.005:
            tau_E = 0.005
        elif tau_E > 0.5:
            tau_E = 0.5
        RB_hat = RB0 + gRB * dm
        if RB_hat < 0.8:
            RB_hat = 0.8
        elif RB_hat > 7.0:
            RB_hat = 7.0

        # Base Gaussian covariance for (mB_abs, x1, c)
        S00 = C_obs[i, 0, 0] + sig_mu[i] * sig_mu[i] + sM_2 + alpha * alpha * sX1_2 + beta_int * beta_int * sc_2
        S01 = C_obs[i, 0, 1] - alpha * sX1_2
        S02 = C_obs[i, 0, 2] + beta_int * sc_2
        S11 = C_obs[i, 1, 1] + sX1_2
        S12 = C_obs[i, 1, 2]
        S22 = C_obs[i, 2, 2] + sc_2

        # Cholesky / symmetric 3x3 inverse
        c00 = S11 * S22 - S12 * S12
        c01 = -(S01 * S22 - S12 * S02)
        c02 = S01 * S12 - S11 * S02
        det = S00 * c00 + S01 * c01 + S02 * c02
        if det <= 1e-24:
            return -1e30
        inv_det = 1.0 / det
        P00 = c00 * inv_det; P01 = c01 * inv_det; P02 = c02 * inv_det
        P11 = (S00 * S22 - S02 * S02) * inv_det
        P12 = -(S00 * S12 - S01 * S02) * inv_det
        P22 = (S00 * S11 - S01 * S01) * inv_det

        y0 = xi[i, 0] - (MB - alpha * X1_hat + beta_int * c_int_hat)
        y1 = xi[i, 1] - X1_hat
        y2 = xi[i, 2] - c_int_hat
        q_y = y0 * (P00 * y0 + P01 * y1 + P02 * y2) + y1 * (P01 * y0 + P11 * y1 + P12 * y2) + y2 * (P02 * y0 + P12 * y1 + P22 * y2)
        py0 = P00 * y0 + P01 * y1 + P02 * y2
        py2 = P02 * y0 + P12 * y1 + P22 * y2
        log_pre = -1.5 * log_2pi - 0.5 * np.log(det) - np.log(tau_E) + log_half
        inv_tau = 1.0 / tau_E

        max_ln = -1e300
        tmp = np.empty(nq)
        for q in range(nq):
            RB = RB_hat + sig_RB * gh_u[q]
            a_q = RB * RB * P00 + 2.0 * RB * P02 + P22
            if a_q <= 1e-18:
                tmp[q] = -1e300
                continue
            b_q = RB * py0 + py2 - inv_tau
            sqrt_a = np.sqrt(a_q)
            z = -b_q / (np.sqrt(2.0) * sqrt_a)
            ln_erx = base._log_exp_erfc_scalar(z)
            ln_val = log_pre - 0.5 * q_y + 0.5 * np.log(2.0 * np.pi / a_q) + ln_erx + np.log(gh_w[q])
            tmp[q] = ln_val
            if ln_val > max_ln:
                max_ln = ln_val
        s = 0.0
        for q in range(nq):
            s += np.exp(tmp[q] - max_ln)
        if s <= 0.0:
            return -1e30
        total_ll += max_ln + np.log(s)
    return total_ll


def predict_continuous_corr(df_sub, dm_arr, p, alpha_T, beta_T):
    """Bayesian posterior expectation E[mB + alpha_T x1 - beta_T c - mu - MB0 | c, x1, logM*] - const."""
    (MB0, gMB, X1_0, gX1, lsig_X1, c_int0, gcint, lsig_c, ltau0, gltau,
     RB0, gRB, lsig_RB, lsig_M, alpha, beta_int) = p
    sig_c = np.exp(lsig_c)
    c = df_sub["c"].values
    cerr = df_sub["cERR"].values
    x1 = df_sub["x1"].values
    c_int_h = c_int0 + gcint * dm_arr
    tau_arr = np.exp(ltau0 + gltau * dm_arr)
    RB_arr = RB0 + gRB * dm_arr
    sig_tot = np.sqrt(sig_c**2 + cerr**2)
    E_post = np.array([base.exgauss_post_mean_E(np.array([c[i]]), c_int_h[i], np.array([sig_tot[i]]), tau_arr[i])[0]
                       for i in range(len(c))])
    int_lum = gMB * dm_arr
    str_term = (alpha_T - alpha) * x1
    cint_term = (beta_int - beta_T) * (c - E_post)
    dust_term = (RB_arr - beta_T) * E_post
    return int_lum + str_term + cint_term + dust_term, {
        "int_total": int_lum + str_term + cint_term, "dust_total": dust_term, "E_post": E_post
    }


def main():
    t0 = time.time()
    df, covz = base.load_data()
    rr = json.load(open(os.path.join(HERE, "results_revised.json")))
    rv = json.load(open(os.path.join(HERE, "results_verification.json")))
    ext = json.load(open(os.path.join(DATA_DIR, "external_host_masses.json")))
    r22 = json.load(open(os.path.join(DATA_DIR, "r22_table6_hosts.json")))["by_ceph_dist"]
    DELTA_MASS = float(rr["meta"]["delta_mass_hoyt"])
    alpha_T, beta_T, const_T = rr["meta"]["alpha_T"], rr["meta"]["beta_T"], rr["meta"]["const_T"]

    mb_corr_hoyt, _, _, _ = ra.reconstruct_hoyt_lowz_mbcorr(df, DELTA_MASS)
    sel_info = ra.isolate_selection_bias(df, beta_T)
    df["m_b_corr_hoyt"] = mb_corr_hoyt
    df["delta_sel"] = sel_info["delta_sel_exg"]
    df["delta_sel_sv"] = sel_info["delta_sel_sv"]
    df["mB_selcorr"] = df["mB"].values - df["delta_sel"].values
    df["mB_selcorr_sv"] = df["mB"].values - df["delta_sel_sv"].values

    sib = float(df.loc[df["CID"] == "2001el", "HOST_LOGMASS"].iloc[0])
    m0 = np.where(df["CID"].values == "2021pit", sib, df["HOST_LOGMASS"].values)
    mlz = (df["IS_CALIBRATOR"].values == 0) & (df["zCMB"].values >= 0.01) & (df["zCMB"].values < 0.15) & (m0 > 0)
    is_cal_all = df["IS_CALIBRATOR"].values == 1
    m_hoyt = m0.copy(); m_hoyt[mlz] += DELTA_MASS
    m_clean = m_hoyt.copy()
    m_clean[df["CID"].values == "2008fv_comb"] = 11.702
    m_clean[df["CID"].values == "2021hpr"] = 11.702
    m_clean[df["CID"].values == "2005df_ANU"] = 10.375
    host_z0 = {round(rec["ceph_dist"], 4): rec["z0_logM_at_ceph_dist"] for rec in ext["z0mgs_calibrators"].values()}
    m_z0 = m_hoyt.copy()
    for i in np.where(is_cal_all)[0]:
        cdk = round(float(df["CEPH_DIST"].iloc[i]), 4)
        if cdk in host_z0: m_z0[i] = host_z0[cdk]

    # Build external Prospector-bridged composite
    df["PHYS_CID"] = df["CID"].replace({"2005df_ANU": "2005df", "2008fv_comb": "2008fv"})
    m_ext_comp = m_clean.copy()
    for i in np.where(is_cal_all)[0]:
        cd = round(float(df["CEPH_DIST"].iloc[i]), 4)
        sn = df["PHYS_CID"].iloc[i]
        vals = []
        if cd in host_z0: vals.append(host_z0[cd] + 0.187)
        if sn in ext["neill09_logM"]: vals.append(ext["neill09_logM"][sn] + 0.25)
        if sn in ext["uddin20_logM"]: vals.append(ext["uddin20_logM"][sn] + 0.43)
        if vals: m_ext_comp[i] = float(np.median(vals))

    df["HOST_LOGMASS_HOYT"] = m_hoyt
    df["HOST_LOGMASS_CLEAN"] = m_clean
    df["HOST_LOGMASS_Z0CAL"] = m_z0
    df["HOST_LOGMASS_EXT_COMP"] = m_ext_comp

    # =========================================================================
    # 1. Fit Continuous Linear Host-Mass Hierarchical Model (N = 1309, N_q = 64)
    # =========================================================================
    print("=== 1. Continuous Linear Host-Mass Hierarchical Model (No log M*=10 Threshold) ===")
    H0_ref = float(rr["selection_audit_and_baselines"]["hoyt_ref_H0"])
    pz_all = df[(df["IS_CALIBRATOR"] == 0) & (df["zHD"] > 0.023)].copy().reset_index(drop=True)
    pz_u = base.deduplicate_cids(pz_all, "minerr")
    mu0_pzu = base.mu0_lcdm(pz_u["zHD"].values, pz_u["zHEL"].values, om=base.OM_FID)
    C_pzu, _ = base.build_salt2_cov(pz_u); C_pzu = np.ascontiguousarray(C_pzu)
    sm_pzu = np.ascontiguousarray((5.0 / np.log(10.0)) * (250.0 / (base.C_LIGHT * pz_u["zHD"].values)))
    xi_sel = np.ascontiguousarray(np.column_stack([
        pz_u["mB_selcorr"].values - mu0_pzu + 5.0 * np.log10(H0_ref), pz_u["x1"].values, pz_u["c"].values
    ]))
    m_pzu_raw = pz_u["HOST_LOGMASS_HOYT"].values
    # For valid masses (>0), clip extreme tails to [7.5, 12.0]; missing (<=0) set to neutral 10.0
    dm_pzu = np.ascontiguousarray(np.where(m_pzu_raw > 0, np.clip(m_pzu_raw, 7.5, 12.0) - 10.0, 0.0))
    gh64_u, gh64_w = base.build_gh_nodes(64)

    def nll_cont(p):
        (MB0, gMB, X1_0, gX1, lsX1, c0, gc, lsc, lt0, glt, RB0, gRB, lsRB, lsM, a, b) = p
        val = loglik_continuous_mass_numba(
            xi_sel, C_pzu, sm_pzu, dm_pzu,
            MB0, gMB, X1_0, gX1, np.exp(lsX1), c0, gc, np.exp(lsc), lt0, glt,
            RB0, gRB, np.exp(lsRB), np.exp(lsM), a, b, gh64_u, gh64_w
        )
        return -val if np.isfinite(val) else 1e30

    # Initialize from exact M0 MLE + modest slopes (and verify exact zero-slope identity)
    p0_m0 = rr["selcorr_hoyt_models_Nq64"]["single"]["params"]["LM"]
    x0_a = np.array([
        p0_m0["M_B"], 0.0, p0_m0["X1_hat"], 0.0, np.log(p0_m0["sig_X1"]),
        p0_m0["c_int_hat"], 0.0, np.log(p0_m0["sig_c"]), np.log(p0_m0["tau_E"]), 0.0,
        p0_m0["RB_hat"], 0.0, np.log(p0_m0["sig_RB"]), np.log(p0_m0["sig_M"]),
        p0_m0["alpha"], p0_m0["beta_int"]
    ])
    x0_b = x0_a.copy(); x0_b[1] = -0.020; x0_b[3] = -0.35; x0_b[9] = 0.15; x0_b[11] = -0.30
    ll_z0_cont = -nll_cont(x0_a)
    ll_z0_base = base.loglik_single_sum_numba(
        xi_sel, C_pzu, sm_pzu, p0_m0["M_B"], p0_m0["X1_hat"], p0_m0["sig_X1"],
        p0_m0["c_int_hat"], p0_m0["sig_c"], p0_m0["tau_E"], p0_m0["RB_hat"],
        p0_m0["sig_RB"], p0_m0["sig_M"], p0_m0["alpha"], p0_m0["beta_int"], gh64_u, gh64_w, -1.0
    )
    assert abs(ll_z0_cont - ll_z0_base) < 1e-8, f"Likelihood mismatch: {ll_z0_cont} vs {ll_z0_base}"
    print(f"  Verified exact zero-slope likelihood identity: |diff| = {abs(ll_z0_cont - ll_z0_base):.2e}, M0 ll={ll_z0_cont:.3f}")

    bnds = [(-19.6, -18.8), (-0.15, 0.10), (-1.0, 1.0), (-1.5, 0.5), (np.log(0.25), np.log(2.0)),
            (-0.20, 0.05), (-0.08, 0.08), (np.log(0.015), np.log(0.15)),
            (np.log(0.015), np.log(0.25)), (-0.8, 0.8),
            (1.5, 5.5), (-1.5, 1.0), (np.log(0.05), np.log(2.5)), (np.log(0.01), np.log(0.22)),
            (0.05, 0.30), (1.0, 5.5)]
    best_res = None
    for x0 in (x0_a, x0_b):
        rc = optimize.minimize(nll_cont, x0, method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-12, "maxiter": 600})
        if best_res is None or rc.fun < best_res.fun:
            best_res = rc
    res_c = best_res
    assert res_c.success, f"Continuous fit failed: {res_c.message}"
    p_cont = res_c.x
    ll_cont = -float(res_c.fun)
    k_cont = len(p_cont)
    aic_cont = 2 * k_cont - 2 * ll_cont
    bic_cont = k_cont * np.log(len(pz_u)) - 2 * ll_cont
    ll_m1a = rr["selcorr_hoyt_models_Nq64"]["full"]["ll_max"]
    aic_m1a = rr["selcorr_hoyt_models_Nq64"]["full"]["aic"]
    bic_m1a = rr["selcorr_hoyt_models_Nq64"]["full"]["bic"]
    print(f"  Continuous linear model (k={k_cont}): ll={ll_cont:.3f}, AIC={aic_cont:.2f} (dAIC vs M1a={aic_cont-aic_m1a:+.2f}), BIC={bic_cont:.2f} (dBIC vs M1a={bic_cont-bic_m1a:+.2f})")
    print(f"    gMB={p_cont[1]:+.4f} mag/dex, gRB={p_cont[11]:+.3f}/dex, RB0(10)={p_cont[10]:.3f}, gX1={p_cont[3]:+.3f}/dex, gltau={p_cont[9]:+.3f}/dex")

    # Propagate continuous linear model across ALL calibrator mass scales!
    idx_shoes = covz["idx"]
    shoes_df = df.iloc[idx_shoes].copy().reset_index(drop=True)
    is_cal = shoes_df["IS_CALIBRATOR"].values == 1; is_hf = shoes_df["USED_IN_SH0ES_HF"].values == 1
    ord_idx = np.concatenate([np.where(is_cal)[0], np.where(is_hf)[0]])
    shoes_df = shoes_df.iloc[ord_idx].copy().reset_index(drop=True)
    n_cal = int(is_cal.sum()); C_tot = covz["STAT+SYS"][np.ix_(ord_idx, ord_idx)]
    cal_df = shoes_df.iloc[:n_cal].copy().reset_index(drop=True)
    hf_df = shoes_df.iloc[n_cal:].copy().reset_index(drop=True)
    mu0_hf = base.mu0_lowz(hf_df["zHD"].values)
    cal_sel = cal_df.copy(); cal_sel["mB"] = cal_df["mB_selcorr"].values
    hf_sel = hf_df.copy(); hf_sel["mB"] = hf_df["mB_selcorr"].values
    yc_sel = cal_sel["mB"].values + alpha_T * cal_sel["x1"].values - beta_T * cal_sel["c"].values + const_T - cal_sel["CEPH_DIST"].values
    yh_sel = hf_sel["mB"].values + alpha_T * hf_sel["x1"].values - beta_T * hf_sel["c"].values + const_T - mu0_hf
    _, W_tot = base.gls_shoes(yc_sel, yh_sel, C_tot, return_weights=True)
    w_cal = W_tot[1, :n_cal] * 5.0; w_hf = W_tot[1, n_cal:] * (-5.0)

    dm_hf_c = np.clip(hf_df["HOST_LOGMASS_HOYT"].values, 7.5, 12.0) - 10.0
    corr_h, comp_h = predict_continuous_corr(hf_sel, dm_hf_c, p_cont, alpha_T, beta_T)
    cont_cal_variants = {}
    for lbl, base_col, shift in [
        ("HOYT_CAL_m018", "HOST_LOGMASS_HOYT", -0.18),
        ("HOYT_CAL_0", "HOST_LOGMASS_HOYT", 0.0),
        ("HOYT_CAL_p013", "HOST_LOGMASS_HOYT", +0.13),
        ("HOYT_CAL_p036", "HOST_LOGMASS_HOYT", +0.36),
        ("CLEAN_CAL_0", "HOST_LOGMASS_CLEAN", 0.0),
        ("CLEAN_CAL_p036", "HOST_LOGMASS_CLEAN", +0.36),
        ("Z0MGS_CAL_0", "HOST_LOGMASS_Z0CAL", 0.0),
        ("Z0MGS_CAL_p019", "HOST_LOGMASS_Z0CAL", +0.19),
        ("EXT_PROSP_COMP", "HOST_LOGMASS_EXT_COMP", 0.0),
    ]:
        dm_c_arr = np.clip(cal_df[base_col].values + shift, 7.5, 12.0) - 10.0
        corr_c, comp_c = predict_continuous_corr(cal_sel, dm_c_arr, p_cont, alpha_T, beta_T)
        r = base.gls_shoes(yc_sel - corr_c, yh_sel - corr_h, C_tot)
        dM_g = float(w_cal @ corr_c - w_hf @ corr_h)
        dM_gi = float(w_cal @ comp_c["int_total"] - w_hf @ comp_h["int_total"])
        dM_gd = float(w_cal @ comp_c["dust_total"] - w_hf @ comp_h["dust_total"])
        cont_cal_variants[lbl] = {
            "H0": round(r["H0"], 3), "H0_err": round(r["H0_err"], 3),
            "dM_gls": round(dM_g, 5), "dM_gls_int": round(dM_gi, 5), "dM_gls_dust": round(dM_gd, 5),
            "gls_mass_gap_dex": round(float(w_cal @ dm_c_arr - w_hf @ dm_hf_c), 4),
        }
        print(f"    Cont [{lbl:16s}]: H0={r['H0']:.3f}±{r['H0_err']:.3f} | dM_gls={dM_g:+.4f} (int={dM_gi:+.4f}, dust={dM_gd:+.4f}) | gls_gap={cont_cal_variants[lbl]['gls_mass_gap_dex']:+.3f}")

    # =========================================================================
    # 2. Per-Survey (IDSURVEY) Selection & Leave-One-Survey-Out Audit
    # =========================================================================
    print("\n=== 2. Per-Survey Selection & Leave-One-Survey-Out Audit ===")
    pd_ = rr["selcorr_hoyt_models_Nq64"]["full"]["params"]
    ks = ["M_B", "X1_hat", "sig_X1", "c_int_hat", "sig_c", "tau_E", "RB_hat", "sig_RB", "sig_M", "alpha", "beta_int"]
    pl = tuple(pd_["LM"][k] for k in ks); ph = tuple(pd_["HM"][k] for k in ks)
    _, r_m1a_all, _, _, (yc_m1a, yh_m1a) = fv.exact_gls_decomp(
        cal_sel, hf_sel, mu0_hf, C_tot, pl, ph,
        cal_df["HOST_LOGMASS_HOYT"].values >= 10.0, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0,
        alpha_T, beta_T, const_T
    )
    yc_s2 = cal_df["m_b_corr_hoyt"].values - cal_df["CEPH_DIST"].values
    yh_s2 = hf_df["m_b_corr_hoyt"].values - mu0_hf
    yc_raw = cal_df["mB"].values + alpha_T * cal_df["x1"].values - beta_T * cal_df["c"].values + const_T - cal_df["CEPH_DIST"].values
    yh_raw = hf_df["mB"].values + alpha_T * hf_df["x1"].values - beta_T * hf_df["c"].values + const_T - mu0_hf

    # Check 9 common surveys with ExG vs per-survey cubic & +0.36 cal shift
    common_sv = sorted(set(cal_df["IDSURVEY"].value_counts()[lambda s: s >= 2].index) &
                       set(hf_df["IDSURVEY"].value_counts()[lambda s: s >= 5].index))
    km9 = shoes_df["IDSURVEY"].isin(common_sv).values
    cs_sv = cal_df.copy(); cs_sv["mB"] = cal_df["mB_selcorr_sv"].values
    hs_sv = hf_df.copy(); hs_sv["mB"] = hf_df["mB_selcorr_sv"].values
    _, r_sv_all, _, _, (yc_sv, yh_sv) = fv.exact_gls_decomp(
        cs_sv, hs_sv, mu0_hf, C_tot, pl, ph,
        cal_df["HOST_LOGMASS_HOYT"].values >= 10.0, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0,
        alpha_T, beta_T, const_T
    )
    r_sv_9 = base.gls_shoes(yc_sv[km9[:n_cal]], yh_sv[km9[n_cal:]], C_tot[np.ix_(km9, km9)])

    per_survey = {}
    for sv in sorted(hf_df["IDSURVEY"].unique()):
        m_hf = hf_df["IDSURVEY"].values == sv
        m_cal = cal_df["IDSURVEY"].values == sv
        keep = shoes_df["IDSURVEY"].values != sv
        r_loso_m1a = base.gls_shoes(yc_m1a[keep[:n_cal]], yh_m1a[keep[n_cal:]], C_tot[np.ix_(keep, keep)])
        r_loso_s2 = base.gls_shoes(yc_s2[keep[:n_cal]], yh_s2[keep[n_cal:]], C_tot[np.ix_(keep, keep)])
        per_survey[str(int(sv))] = {
            "n_cal": int(m_cal.sum()), "n_hf": int(m_hf.sum()),
            "in_9_common": int(sv) in common_sv,
            "hf_gls_weight_sum": round(float(w_hf[m_hf].sum()), 4),
            "hf_mean_z": round(float(hf_df.loc[m_hf, "zHD"].mean()), 4),
            "hf_mean_delta_sel": round(float(hf_df.loc[m_hf, "delta_sel"].mean()), 5),
            "loso_M1a_H0": round(r_loso_m1a["H0"], 3),
            "loso_M1a_shift": round(r_loso_m1a["H0"] - r_m1a_all["H0"], 3),
            "loso_S2_Hoyt_H0": round(r_loso_s2["H0"], 3),
        }
        if int(m_hf.sum()) >= 5:
            print(f"  Survey {int(sv):3d} (cal={int(m_cal.sum()):2d}, hf={int(m_hf.sum()):2d}, 9sv={int(sv) in common_sv}): w_hf={w_hf[m_hf].sum():.3f}, <z>={hf_df.loc[m_hf,'zHD'].mean():.3f}, <ds>={hf_df.loc[m_hf,'delta_sel'].mean():+.4f} | LOSO M1a={r_loso_m1a['H0']:.3f} ({r_loso_m1a['H0']-r_m1a_all['H0']:+.3f}), S2={r_loso_s2['H0']:.3f}")

    out = {
        "continuous_linear_mass_model": {
            "n": len(pz_u), "k": k_cont, "ll_max": round(ll_cont, 3),
            "aic": round(aic_cont, 2), "bic": round(bic_cont, 2),
            "dAIC_vs_M1a_binary": round(aic_cont - aic_m1a, 2),
            "dBIC_vs_M1a_binary": round(bic_cont - bic_m1a, 2),
            "params": {
                "MB0_at_10": round(float(p_cont[0]), 4), "gMB_mag_per_dex": round(float(p_cont[1]), 4),
                "X1_0": round(float(p_cont[2]), 3), "gX1_per_dex": round(float(p_cont[3]), 3),
                "RB0_at_10": round(float(p_cont[10]), 3), "gRB_per_dex": round(float(p_cont[11]), 3),
                "tau0_at_10": round(float(np.exp(p_cont[8])), 4), "gltau_per_dex": round(float(p_cont[9]), 3),
                "sig_RB": round(float(np.exp(p_cont[12])), 3), "sig_M": round(float(np.exp(p_cont[13])), 4),
                "alpha": round(float(p_cont[14]), 4), "beta_int": round(float(p_cont[15]), 3),
            },
            "calibrator_variants": cont_cal_variants,
        },
        "per_survey_selection_and_loso": {
            "common_9_surveys_ids": [int(s) for s in common_sv],
            "sv_cubic_all_H0": round(r_sv_all["H0"], 3),
            "sv_cubic_9sv_H0": round(r_sv_9["H0"], 3),
            "sv_cubic_9sv_shift": round(r_sv_9["H0"] - r_sv_all["H0"], 3),
            "by_survey": per_survey,
        },
        "runtime_sec": round(time.time() - t0, 1),
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nDONE in {out['runtime_sec']} s. Saved {OUT_JSON}")


if __name__ == "__main__":
    main()
