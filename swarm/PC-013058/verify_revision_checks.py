#!/usr/bin/env python3
"""
Independent revision verification checks for PC-013058:
  1. End-to-end synthetic Malmquist-selection + host-mass recovery test (H0_true = 70.0):
     verifies that isolating delta_sel from BBC biasCor_m_b and applying M1a recovers H0_true
     unbiasedly, while omitting selection, double-counting host mass, or using -0.60 dex
     biased low-z masses produce the expected biases.
  2. Smooth sigmoid host-mass transition (Brout+22 Eq. 2, tau_M in {0.0, 0.25, 0.50} dex)
     at M0 = 10.0 and M0 = 10.2 across Hoyt, Clean, and Leroy+19 z0MGS calibrators.
  3. Host-clustered bootstrap convergence (B = 200, 1000, 5000) on S2_Hoyt, S0_sel, and
     selection+Hoyt-corrected M1a (Hoyt, Clean, z0MGS calibrators).

Run (1 CPU core, ~15 s):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 submission/verify_revision_checks.py
"""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy import optimize

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
sys.path.insert(0, HERE)
import analyze_dust_host_h0 as base
import followup_and_verify as fv
import revise_analysis as ra

SEED = 20261228
OUT_JSON = os.path.join(HERE, "results_verification.json")


def run_synthetic_selection_recovery(pl, ph, alpha_T, beta_T, rng):
    """
    End-to-end synthetic recovery with BOTH:
      - Two-population host-mass dust+intrinsic physics (truth = revised M1a MLE)
      - Multi-redshift flux-limited Malmquist selection in the Hubble flow (z in [0.023, 0.12])
        and volume-limited CAL (|c|<0.15)
      - Synthetic 4D BBC biasCor_m_b(z_bin, c, x1, M*) computed from an independent MC
      - Exact same ExGaussian zero-CAL-anchored delta_sel isolation used in revise_analysis.py
    """
    H0_TRUE = 70.0
    z_bins = np.array([0.025, 0.045, 0.065, 0.090, 0.115])
    mu_bins = 5.0 * np.log10(299792.458 * z_bins / H0_TRUE) + 25.0  # true distance moduli
    mu_cal_t = 31.0
    m_lim_hf = 19.35  # realistic low-z survey flux limit (~ -0.011 mag mean HF selection bias)

    def draw_batch(n, params, mu_true, c_max=0.30, m_lim=None):
        MB, X1h, sX1, ch, sc, tau, RBh, sRB, sM, a, b = params
        out_mB, out_x1, out_c, out_mu, out_res = [], [], [], [], []
        tot = 0
        while tot < n:
            m = max(n * 3, 4000)
            X1 = rng.normal(X1h, sX1, m)
            ci = rng.normal(ch, sc, m)
            E = rng.exponential(tau, m)
            RB = rng.normal(RBh, sRB, m)
            eM = rng.normal(0.0, sM, m)
            c_obs = ci + E + rng.normal(0.0, 0.025, m)
            x1_obs = X1 + rng.normal(0.0, 0.12, m)
            mB_obs = MB + mu_true - a * X1 + b * ci + RB * E + eM + rng.normal(0.0, 0.04, m)
            ok = np.abs(c_obs) < c_max
            if m_lim is not None:
                p_det = 1.0 / (1.0 + np.exp((mB_obs - m_lim) / 0.30))
                ok &= (rng.random(m) < p_det)
            take = min(int(ok.sum()), n - tot)
            if take > 0:
                idx = np.where(ok)[0][:take]
                out_mB.append(mB_obs[idx]); out_x1.append(x1_obs[idx]); out_c.append(c_obs[idx])
                out_mu.append(np.full(take, mu_true))
                res_tripp = mB_obs[idx] + alpha_T * x1_obs[idx] - beta_T * c_obs[idx] - mu_true - pl[0]
                out_res.append(res_tripp)
                tot += take
        return pd.DataFrame({
            "mB": np.concatenate(out_mB), "x1": np.concatenate(out_x1),
            "c": np.concatenate(out_c), "cERR": np.full(n, 0.025),
            "mu_true": np.concatenate(out_mu), "tripp_bias": np.concatenate(out_res),
        })

    def fit_bbc_surface(df_g):
        # Smooth BBC biasCor(c, x1) = p0 + p1*c + p2*c^2 + p3*c^3 + p4*x1
        c = df_g["c"].values; x1 = df_g["x1"].values
        X = np.column_stack([np.ones_like(c), c, c**2, c**3, x1])
        coef, *_ = np.linalg.lstsq(X, df_g["tripp_bias"].values, rcond=None)
        return coef

    def eval_bbc_surface(coef, df_g):
        c = df_g["c"].values; x1 = df_g["x1"].values
        return coef[0] + coef[1]*c + coef[2]*c**2 + coef[3]*c**3 + coef[4]*x1

    # 1. Independent large MC to build exact BBC surfaces per (sample/z_bin, host_mass_bin)
    n_sim = 20000
    bbc_coef = {}
    for gname, pr in [("LM", pl), ("HM", ph)]:
        bbc_coef[("CAL", gname)] = fit_bbc_surface(draw_batch(n_sim, pr, mu_cal_t, 0.15, None))
        for iz, mub in enumerate(mu_bins):
            bbc_coef[(f"HF_{iz}", gname)] = fit_bbc_surface(draw_batch(n_sim, pr, mub, 0.30, m_lim_hf))

    # 2. Generate observed synthetic CAL (n=12000) and multi-z HF (n=20000) to keep MC noise < 0.03 km/s/Mpc
    f_c, f_h = 0.672, 0.716
    n_cal, n_hf_bin = 12000, 4000
    nc_h = int(n_cal * f_c); nc_l = n_cal - nc_h
    sim_cal = pd.concat([draw_batch(nc_l, pl, mu_cal_t, 0.15, None),
                         draw_batch(nc_h, ph, mu_cal_t, 0.15, None)], ignore_index=True)
    hm_c = np.concatenate([np.zeros(nc_l, bool), np.ones(nc_h, bool)])
    bc_cal = np.where(hm_c, eval_bbc_surface(bbc_coef[("CAL", "HM")], sim_cal),
                            eval_bbc_surface(bbc_coef[("CAL", "LM")], sim_cal))

    hf_parts, hm_h_parts, z_h_parts, bc_h_parts = [], [], [], []
    for iz, (zb, mub) in enumerate(zip(z_bins, mu_bins)):
        nh_h = int(n_hf_bin * f_h); nh_l = n_hf_bin - nh_h
        d_l = draw_batch(nh_l, pl, mub, 0.30, m_lim_hf)
        d_h = draw_batch(nh_h, ph, mub, 0.30, m_lim_hf)
        d_b = pd.concat([d_l, d_h], ignore_index=True)
        h_b = np.concatenate([np.zeros(nh_l, bool), np.ones(nh_h, bool)])
        bc_b = np.where(h_b, eval_bbc_surface(bbc_coef[(f"HF_{iz}", "HM")], d_b),
                             eval_bbc_surface(bbc_coef[(f"HF_{iz}", "LM")], d_b))
        hf_parts.append(d_b); hm_h_parts.append(h_b)
        z_h_parts.append(np.full(len(d_b), zb)); bc_h_parts.append(bc_b)
    sim_hf = pd.concat(hf_parts, ignore_index=True)
    hm_h = np.concatenate(hm_h_parts); z_h = np.concatenate(z_h_parts); bc_hf = np.concatenate(bc_h_parts)

    # 3. Isolate delta_sel using our EXACT ExGaussian zero-CAL-anchored + linear-z procedure!
    c_c, ce_c, y_c = sim_cal["c"].values, sim_cal["cERR"].values, bc_cal
    c_l, ce_l, y_l = sim_hf["c"].values, sim_hf["cERR"].values, bc_hf

    def pred_bs(c, cerr, is_hm, p):
        aL, aH, b_int, RL, RH, muL, muH, lscL, lscH, ltL, ltH = p[:11]
        EL = base.exgauss_post_mean_E(c, muL, np.sqrt(np.exp(2 * lscL) + cerr**2), np.exp(ltL))
        EH = base.exgauss_post_mean_E(c, muH, np.sqrt(np.exp(2 * lscH) + cerr**2), np.exp(ltH))
        return np.where(is_hm, aH + (b_int - beta_T) * (c - EH) + (RH - beta_T) * EH,
                               aL + (b_int - beta_T) * (c - EL) + (RL - beta_T) * EL)

    def loss_s(p):
        pc = pred_bs(c_c, ce_c, hm_c, p)
        phf = pred_bs(c_l, ce_l, hm_h, p) + p[11] + p[12] * z_h
        pen = 5000.0 * ((y_c[~hm_c] - pc[~hm_c]).mean()**2 + (y_c[hm_c] - pc[hm_c]).mean()**2)
        return 3.0 * np.sum((y_c - pc)**2) + np.sum((y_l - phf)**2) + pen

    p0 = [0.0, -0.03, 3.4, 3.4, 2.8, -0.07, -0.07, np.log(0.045), np.log(0.045), np.log(0.06), np.log(0.08), 0.0, -0.15]
    bnds = [(-0.3, 0.3), (-0.3, 0.3), (1.0, 5.0), (1.5, 5.5), (1.0, 5.0),
            (-0.2, 0.05), (-0.2, 0.05), (np.log(0.015), np.log(0.15)), (np.log(0.015), np.log(0.15)),
            (np.log(0.02), np.log(0.25)), (np.log(0.02), np.log(0.25)), (-0.15, 0.15), (-1.0, 0.5)]
    p_bs = optimize.minimize(loss_s, p0, method="L-BFGS-B", bounds=bnds).x
    ds_cal = bc_cal - pred_bs(c_c, ce_c, hm_c, p_bs)
    ds_hf = bc_hf - pred_bs(c_l, ce_l, hm_h, p_bs)

    # 4. Evaluate all estimators on the exact same synthetic sample!
    yc_raw = sim_cal["mB"].values + alpha_T * sim_cal["x1"].values - beta_T * sim_cal["c"].values - sim_cal["mu_true"].values
    yh_raw = sim_hf["mB"].values + alpha_T * sim_hf["x1"].values - beta_T * sim_hf["c"].values - (sim_hf["mu_true"].values + 5.0 * np.log10(H0_TRUE))
    dm_c, _ = base.predict_bayes_corr(sim_cal, hm_c, pl, ph, alpha_T, beta_T)
    dm_h, _ = base.predict_bayes_corr(sim_hf, hm_h, pl, ph, alpha_T, beta_T)

    # Simulate -0.60 dex biased HF mass (flipping 28% of HM HF SNe into LM, matching Pantheon+ 0.716 -> 0.516!)
    hm_h_biased = hm_h.copy()
    hm_idx = np.where(hm_h)[0]
    hm_h_biased[rng.choice(hm_idx, size=int(0.28 * len(hm_idx)), replace=False)] = False
    dm_h_biased, _ = base.predict_bayes_corr(sim_hf, hm_h_biased, pl, ph, alpha_T, beta_T)
    # Also simulate mistaken double-counting on larger CAL-vs-HF mass difference (f_c = 0.55 vs f_h = 0.75)
    w_cal_dc = np.where(hm_c, 0.55 / f_c, 0.45 / (1.0 - f_c))
    w_hf_dc = np.where(hm_h, 0.75 / f_h, 0.25 / (1.0 - f_h))
    h0_of = lambda yc, yh: float(10.0 ** ((yc.mean() - yh.mean()) / 5.0))
    h0_w = lambda yc, yh: float(10.0 ** ((np.average(yc, weights=w_cal_dc) - np.average(yh, weights=w_hf_dc)) / 5.0))
    return {
        "H0_true": H0_TRUE,
        "true_HF_selection_bias_mag": round(float(ds_hf.mean() - ds_cal.mean()), 5),
        "delta_sel_HF_LM_vs_HM": [round(float(ds_hf[~hm_h].mean()), 5), round(float(ds_hf[hm_h].mean()), 5)],
        "H0_raw_fixed_Tripp_no_sel": round(h0_of(yc_raw, yh_raw), 3),
        "H0_M1a_only_no_sel": round(h0_of(yc_raw - dm_c, yh_raw - dm_h), 3),
        "H0_S2_exact_BBC": round(h0_of(yc_raw - bc_cal, yh_raw - bc_hf), 3),
        "H0_delta_sel_plus_M1a_NO_double_count": round(h0_of(yc_raw - ds_cal - dm_c, yh_raw - ds_hf - dm_h), 3),
        "H0_mistaken_double_count_BBC_plus_M1a": round(h0_of(yc_raw - bc_cal - dm_c, yh_raw - bc_hf - dm_h), 3),
        "H0_biased_lowz_mass_plus_sel": round(h0_of(yc_raw - ds_cal - dm_c, yh_raw - ds_hf - dm_h_biased), 3),
        "mismatch_dfHM_0.20_exact_dsel_plus_M1a": round(h0_w(yc_raw - ds_cal - dm_c, yh_raw - ds_hf - dm_h), 3),
        "mismatch_dfHM_0.20_mistaken_double_count": round(h0_w(yc_raw - bc_cal - dm_c, yh_raw - bc_hf - dm_h), 3),
    }


def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    res_rev = json.load(open(os.path.join(HERE, "results_revised.json")))
    df, covz = base.load_data()
    ext = json.load(open(os.path.join(DATA_DIR, "external_host_masses.json")))
    hoyt_meta = json.load(open(os.path.join(DATA_DIR, "hoyt_mass_offset.json")))
    DELTA_MASS = float(hoyt_meta["delta_mass"])
    alpha_T = res_rev["meta"]["alpha_T"]; beta_T = res_rev["meta"]["beta_T"]; const_T = res_rev["meta"]["const_T"]

    # Unpack revised M1a MLE
    pdict = res_rev["selcorr_hoyt_models_Nq64"]["full"]["params"]
    ks = ["M_B", "X1_hat", "sig_X1", "c_int_hat", "sig_c", "tau_E", "RB_hat", "sig_RB", "sig_M", "alpha", "beta_int"]
    pl = tuple(pdict["LM"][k] for k in ks)
    ph = tuple(pdict["HM"][k] for k in ks)

    print("=== 1. Synthetic Malmquist-Selection + Host-Mass End-to-End Recovery Test ===")
    syn = run_synthetic_selection_recovery(pl, ph, alpha_T, beta_T, rng)
    for k, v in syn.items():
        print(f"  {k:40s}: {v}")

    # Reconstruct SH0ES selection-corrected & Hoyt-corrected dataframes
    mb_corr_hoyt, _, _, _ = ra.reconstruct_hoyt_lowz_mbcorr(df, DELTA_MASS)
    sel_info = ra.isolate_selection_bias(df, beta_T)
    df["m_b_corr_hoyt"] = mb_corr_hoyt
    df["delta_sel"] = sel_info["delta_sel_exg"]
    df["mB_selcorr"] = df["mB"].values - df["delta_sel"].values

    sib_1448 = float(df.loc[df["CID"] == "2001el", "HOST_LOGMASS"].iloc[0])
    m_orig = np.where(df["CID"].values == "2021pit", sib_1448, df["HOST_LOGMASS"].values)
    msk_lz = (df["IS_CALIBRATOR"].values == 0) & (df["zCMB"].values >= 0.01) & (df["zCMB"].values < 0.15) & (m_orig > 0)
    m_hoyt = m_orig.copy(); m_hoyt[msk_lz] += DELTA_MASS
    m_clean = m_hoyt.copy()
    m_clean[df["CID"].values == "2008fv_comb"] = 11.702
    m_clean[df["CID"].values == "2021hpr"] = 11.702
    m_clean[df["CID"].values == "2005df_ANU"] = 10.375
    host_z0 = {round(rec["ceph_dist"], 4): rec["z0_logM_at_ceph_dist"] for rec in ext["z0mgs_calibrators"].values()}
    m_z0 = m_hoyt.copy()
    for i in np.where(df["IS_CALIBRATOR"].values == 1)[0]:
        cdk = round(float(df["CEPH_DIST"].iloc[i]), 4)
        if cdk in host_z0: m_z0[i] = host_z0[cdk]
    df["HOST_LOGMASS_HOYT"] = m_hoyt; df["HOST_LOGMASS_CLEAN"] = m_clean; df["HOST_LOGMASS_Z0CAL"] = m_z0

    idx_shoes = covz["idx"]
    shoes_df = df.iloc[idx_shoes].copy().reset_index(drop=True)
    is_cal = shoes_df["IS_CALIBRATOR"].values == 1; is_hf = shoes_df["USED_IN_SH0ES_HF"].values == 1
    ord_idx = np.concatenate([np.where(is_cal)[0], np.where(is_hf)[0]])
    shoes_df = shoes_df.iloc[ord_idx].copy().reset_index(drop=True)
    n_cal = int(is_cal.sum()); C_tot = covz["STAT+SYS"][np.ix_(ord_idx, ord_idx)]
    cal_df = shoes_df.iloc[:n_cal].copy().reset_index(drop=True)
    hf_df = shoes_df.iloc[n_cal:].copy().reset_index(drop=True)
    mu0_hf = base.mu0_lowz(hf_df["zHD"].values)

    cal_sel_df = cal_df.copy(); cal_sel_df["mB"] = cal_df["mB_selcorr"].values
    hf_sel_df = hf_df.copy(); hf_sel_df["mB"] = hf_df["mB_selcorr"].values
    yc_sel_raw = cal_sel_df["mB"].values + alpha_T * cal_sel_df["x1"].values - beta_T * cal_sel_df["c"].values + const_T - cal_sel_df["CEPH_DIST"].values
    yh_sel_raw = hf_sel_df["mB"].values + alpha_T * hf_sel_df["x1"].values - beta_T * hf_sel_df["c"].values + const_T - mu0_hf
    _, W_tot = base.gls_shoes(yc_sel_raw, yh_sel_raw, C_tot, return_weights=True)
    w_cal = W_tot[1, :n_cal] * 5.0; w_hf = W_tot[1, n_cal:] * (-5.0)

    # ------------------------------------------------------------------
    # 2. Smooth Sigmoid Host-Mass Transition (Brout+22 Eq. 2: tau_M = 0.0, 0.25, 0.50 dex)
    # ------------------------------------------------------------------
    print("\n=== 2. Smooth Sigmoid Host-Mass Transition Check (tau_M = 0.0, 0.25, 0.50 dex) ===")
    dm_c_lm, _ = base.predict_bayes_corr(cal_sel_df, np.zeros(n_cal, bool), pl, ph, alpha_T, beta_T)
    dm_c_hm, _ = base.predict_bayes_corr(cal_sel_df, np.ones(n_cal, bool), pl, ph, alpha_T, beta_T)
    dm_h_lm, _ = base.predict_bayes_corr(hf_sel_df, np.zeros(len(hf_df), bool), pl, ph, alpha_T, beta_T)
    dm_h_hm, _ = base.predict_bayes_corr(hf_sel_df, np.ones(len(hf_df), bool), pl, ph, alpha_T, beta_T)

    smooth_res = {}
    for M0 in [10.0, 10.2]:
        for tau_M in [0.0, 0.25, 0.50]:
            for col_lbl, col in [("hoyt_cal", "HOST_LOGMASS_HOYT"), ("clean_cal", "HOST_LOGMASS_CLEAN"), ("z0mgs_cal", "HOST_LOGMASS_Z0CAL")]:
                if tau_M == 0.0:
                    wc = (cal_df[col].values >= M0).astype(float)
                    wh = (hf_df["HOST_LOGMASS_HOYT"].values >= M0).astype(float)
                else:
                    wc = 1.0 / (1.0 + np.exp(-(cal_df[col].values - M0) / tau_M))
                    wh = 1.0 / (1.0 + np.exp(-(hf_df["HOST_LOGMASS_HOYT"].values - M0) / tau_M))
                dm_c = (1.0 - wc) * dm_c_lm + wc * dm_c_hm
                dm_h = (1.0 - wh) * dm_h_lm + wh * dm_h_hm
                r = base.gls_shoes(yc_sel_raw - dm_c, yh_sel_raw - dm_h, C_tot)
                dM_g = float(w_cal @ dm_c - w_hf @ dm_h)
                key = f"M0_{M0:.1f}_tau_{tau_M:.2f}_{col_lbl}"
                smooth_res[key] = {
                    "M0": M0, "tau_M": tau_M, "cal_variant": col_lbl,
                    "H0": round(r["H0"], 3), "H0_err": round(r["H0_err"], 3),
                    "dM_gls": round(dM_g, 5),
                    "eff_fHM_cal_gls": round(float(w_cal @ wc), 4),
                    "eff_fHM_hf_gls": round(float(w_hf @ wh), 4),
                }
                print(f"  {key:30s}: H0={r['H0']:.3f}±{r['H0_err']:.3f} | dM_gls={dM_g:+.5f} | eff_fHM_gls={w_cal@wc:.3f}/{w_hf@wh:.3f}")

    # ------------------------------------------------------------------
    # 3. Host-Clustered Bootstrap Convergence (B = 200, 1000, 5000) on Revised Models
    # ------------------------------------------------------------------
    print("\n=== 3. Host-Clustered Bootstrap Convergence (B = 200, 1000, 5000) ===")
    cal_hosts = cal_df["CEPH_DIST"].values
    uniq_hosts = np.unique(cal_hosts)
    host_rows = [np.where(cal_hosts == h)[0] for h in uniq_hosts]
    hf_cids = hf_df["CID"].values
    uniq_hfcid = np.unique(hf_cids)
    hfcid_rows = [np.where(hf_cids == c)[0] for c in uniq_hfcid]
    w_c_diag = 1.0 / np.diag(C_tot)[:n_cal]
    w_h_diag = 1.0 / np.diag(C_tot)[n_cal:]

    def host_boot(yc_arr, yh_arr, B, sd):
        rb = np.random.default_rng(sd)
        nh, nf = len(host_rows), len(hfcid_rows)
        h0s = np.empty(B)
        for ib in range(B):
            ic = np.concatenate([host_rows[j] for j in rb.integers(0, nh, nh)])
            ihf = np.concatenate([hfcid_rows[j] for j in rb.integers(0, nf, nf)])
            mc = float(np.sum(w_c_diag[ic] * yc_arr[ic]) / np.sum(w_c_diag[ic]))
            mh = float(np.sum(w_h_diag[ihf] * yh_arr[ihf]) / np.sum(w_h_diag[ihf]))
            h0s[ib] = 10.0 ** ((mc - mh) / 5.0)
        return {"B": B, "H0_mean": round(float(h0s.mean()), 3), "H0_std": round(float(h0s.std(ddof=1)), 3),
                "H0_p16": round(float(np.percentile(h0s, 16)), 3), "H0_p84": round(float(np.percentile(h0s, 84)), 3)}

    yc_hoyt_s2 = cal_df["m_b_corr_hoyt"].values - cal_df["CEPH_DIST"].values
    yh_hoyt_s2 = hf_df["m_b_corr_hoyt"].values - mu0_hf
    dm_c_hoyt, _ = base.predict_bayes_corr(cal_sel_df, cal_df["HOST_LOGMASS_HOYT"].values >= 10.0, pl, ph, alpha_T, beta_T)
    dm_c_clean, _ = base.predict_bayes_corr(cal_sel_df, cal_df["HOST_LOGMASS_CLEAN"].values >= 10.0, pl, ph, alpha_T, beta_T)
    dm_c_z0, _ = base.predict_bayes_corr(cal_sel_df, cal_df["HOST_LOGMASS_Z0CAL"].values >= 10.0, pl, ph, alpha_T, beta_T)
    dm_h_hoyt, _ = base.predict_bayes_corr(hf_sel_df, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0, pl, ph, alpha_T, beta_T)

    boot_out = {}
    for lbl, yc, yh, off in [
        ("S2_Hoyt", yc_hoyt_s2, yh_hoyt_s2, 100),
        ("S0_sel", yc_sel_raw, yh_sel_raw, 200),
        ("M1a_sel_Hoyt", yc_sel_raw - dm_c_hoyt, yh_sel_raw - dm_h_hoyt, 300),
        ("M1a_sel_Clean", yc_sel_raw - dm_c_clean, yh_sel_raw - dm_h_hoyt, 400),
        ("M1a_sel_z0MGS", yc_sel_raw - dm_c_z0, yh_sel_raw - dm_h_hoyt, 500),
    ]:
        boot_out[lbl] = [host_boot(yc, yh, B, SEED + off + B) for B in [200, 1000, 5000]]
        print(f"  Boot {lbl:15s}: " + " -> ".join([f"B={x['B']}: {x['H0_mean']:.3f}±{x['H0_std']:.3f}" for x in boot_out[lbl]]))

    out = {
        "seed": SEED,
        "synthetic_selection_recovery": syn,
        "smooth_sigmoid_mass_transition": smooth_res,
        "host_bootstrap_revised": boot_out,
        "runtime_sec": round(time.time() - t0, 1),
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nDONE in {out['runtime_sec']} s. Saved {OUT_JSON}")


if __name__ == "__main__":
    main()
