#!/usr/bin/env python3
"""
Independent revision verification checks for PC-013058 (Round 2):
  1. Independent ground-truth validation of selection-vs-host-mass separation:
     (1A) Known injected-selection recovery battery on pure volume-limited BS21 synthetic data
          (6 valid selection models + 1 explicit +0.010 mag HF baseline-mismatch violation).
     (1B) Physical multi-redshift flux-limited Malmquist selection + host-mass recovery
          (H0_true = 70.0; m_lim = 19.35 and strong m_lim = 18.70), computing TRUE per-SN
          selection independently from paired volume-limited (m_lim = None) vs flux-limited
          BBC surfaces (delta_sel_true = b_BBC - b_vol) and comparing against recovered delta_sel.
     (1C) End-to-end synthetic M1a refit from scratch on mB_selcorr = mB - delta_sel_rec
          (comparing raw_no_sel vs oracle true_delta_sel vs rec_delta_sel_exg for H0 & (dMB, dRB)).
  2. Model-free non-parametric local-linear (c, M*)-matched biasCor_HF - biasCor_CAL diagnostic
     on Pantheon+SH0ES.dat (removing parametric BS21_nosel functional-form assumptions).
  3. Complete 37-host calibrator classification audit (unambiguous HM / LM vs catalog-discrepant
     hosts), independent external Prospector-bridged calibrator mass composite (z0MGS+0.187,
     Neill+09+0.25, Uddin+20+0.43), and continuous Uniform[-0.18, +0.36] dex zero-point prior
     marginalization quantifying sigma_cal_mass_scale.
  4. Smooth sigmoid host-mass transition (Brout+22 Eq. 2, tau_M in {0.0, 0.25, 0.50} dex)
     at M0 = 10.0 and M0 = 10.2 across Hoyt, Clean, z0MGS, upward shifts, and external composite.
  5. Host-clustered bootstrap convergence (B = 200, 1000, 5000).
  6. Extended 4x48k 3-pass-pilot MCMC convergence check for M1b (driving max split-Rhat < 1.05).

Run (1 CPU core, ~6 min):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 -u verify_revision_checks.py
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


def _fit_bbc_surface(df_g):
    c = df_g["c"].values
    x1 = df_g["x1"].values
    X = np.column_stack([np.ones_like(c), c, c**2, c**3, x1])
    coef, *_ = np.linalg.lstsq(X, df_g["tripp_bias"].values, rcond=None)
    return coef


def _eval_bbc_surface(coef, df_g):
    c = df_g["c"].values
    x1 = df_g["x1"].values
    return coef[0] + coef[1] * c + coef[2] * c**2 + coef[3] * c**3 + coef[4] * x1


def _isolate_exg_and_cub(sim_cal, hm_c, bc_cal, sim_hf, hm_h, z_h, bc_hf, beta_T):
    """Run BOTH ExG and joint-cubic CAL-anchored selection isolation identically to revise_analysis.py."""
    c_c, ce_c, y_c = sim_cal["c"].values, sim_cal["cERR"].values, bc_cal
    c_l, ce_l, y_l = sim_hf["c"].values, sim_hf["cERR"].values, bc_hf
    w_cal_term = 5.0 / len(y_c)
    w_hf_term = 1.0 / len(y_l)

    def pred_bs(c, cerr, is_hm, p):
        aL, aH, b_int, RL, RH, muL, muH, lscL, lscH, ltL, ltH = p[:11]
        EL = base.exgauss_post_mean_E(c, muL, np.sqrt(np.exp(2 * lscL) + cerr**2), np.exp(ltL))
        EH = base.exgauss_post_mean_E(c, muH, np.sqrt(np.exp(2 * lscH) + cerr**2), np.exp(ltH))
        return np.where(is_hm, aH + (b_int - beta_T) * (c - EH) + (RH - beta_T) * EH,
                               aL + (b_int - beta_T) * (c - EL) + (RL - beta_T) * EL)

    def loss_s(p):
        pc = pred_bs(c_c, ce_c, hm_c, p)
        phf = pred_bs(c_l, ce_l, hm_h, p) + p[11] + p[12] * z_h
        pen = 50.0 * ((y_c[~hm_c] - pc[~hm_c]).mean() ** 2 + (y_c[hm_c] - pc[hm_c]).mean() ** 2)
        return w_cal_term * np.sum((y_c - pc) ** 2) + w_hf_term * np.sum((y_l - phf) ** 2) + pen

    cv = np.concatenate([c_c, c_l])
    hv = np.concatenate([hm_c.astype(float), hm_h.astype(float)])
    ncv = np.concatenate([np.zeros(len(c_c)), np.ones(len(c_l))])
    zv = np.concatenate([np.zeros(len(c_c)), z_h])
    yv = np.concatenate([y_c, y_l])
    w2 = np.sqrt(np.concatenate([np.full(len(c_c), w_cal_term), np.full(len(c_l), w_hf_term)]))
    X2 = np.column_stack([
        (1 - hv), (1 - hv) * cv, (1 - hv) * cv**2, (1 - hv) * cv**3,
        hv, hv * cv, hv * cv**2, hv * cv**3, ncv, ncv * zv
    ])
    b_cub, *_ = np.linalg.lstsq(X2 * w2[:, None], yv * w2, rcond=None)
    eval_cub = lambda c, h: ((1 - h) * (b_cub[0] + b_cub[1] * c + b_cub[2] * c**2 + b_cub[3] * c**3)
                             + h * (b_cub[4] + b_cub[5] * c + b_cub[6] * c**2 + b_cub[7] * c**3))
    c_raw_c = eval_cub(c_c, hm_c.astype(float))
    b_cub[0] += (y_c - c_raw_c)[~hm_c].mean()
    b_cub[4] += (y_c - c_raw_c)[hm_c].mean()
    ds_cal_cub = y_c - eval_cub(c_c, hm_c.astype(float))
    ds_hf_cub = y_l - eval_cub(c_l, hm_h.astype(float))

    p0 = [0.0, -0.03, 3.4, 3.4, 2.8, -0.07, -0.07, np.log(0.045), np.log(0.045),
          np.log(0.06), np.log(0.08), float(np.clip(b_cub[8], -0.14, 0.14)), float(np.clip(b_cub[9], -0.9, 0.4))]
    bnds = [(-0.3, 0.3), (-0.3, 0.3), (1.0, 5.0), (1.5, 5.5), (1.0, 5.0),
            (-0.2, 0.05), (-0.2, 0.05), (np.log(0.015), np.log(0.15)), (np.log(0.015), np.log(0.15)),
            (np.log(0.02), np.log(0.25)), (np.log(0.02), np.log(0.25)), (-0.15, 0.15), (-1.0, 0.5)]
    res = optimize.minimize(loss_s, p0, method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-13, "gtol": 1e-9})
    p_bs = res.x
    ds_cal_exg = y_c - pred_bs(c_c, ce_c, hm_c, p_bs)
    ds_hf_exg = y_l - pred_bs(c_l, ce_l, hm_h, p_bs)
    return ds_cal_exg, ds_hf_exg, ds_cal_cub, ds_hf_cub


def run_synthetic_selection_validation(pl, ph, alpha_T, beta_T, rng):
    """Independent ground-truth validation: (1A) injected battery, (1B) paired Malmquist, (1C) full M1a refit."""
    H0_TRUE = 70.0
    z_bins = np.array([0.025, 0.045, 0.065, 0.090, 0.115])
    mu_bins = 5.0 * np.log10(299792.458 * z_bins / H0_TRUE) + 25.0
    mu_cal_t = 31.0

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

    n_sim = 30000
    vol_coef = {g: _fit_bbc_surface(draw_batch(n_sim, pr, mu_cal_t, 0.30, None)) for g, pr in [("LM", pl), ("HM", ph)]}

    # --- PART 1A: Known Injected-Selection Recovery Battery ---
    f_c, f_h = 0.672, 0.716
    n_cal, n_hf_bin = 8000, 2400
    nc_h = int(n_cal * f_c); nc_l = n_cal - nc_h
    sim_cal_v = pd.concat([draw_batch(nc_l, pl, mu_cal_t, 0.15, None),
                           draw_batch(nc_h, ph, mu_cal_t, 0.15, None)], ignore_index=True)
    hm_c = np.concatenate([np.zeros(nc_l, bool), np.ones(nc_h, bool)])
    bc_cal_vol = np.where(hm_c, _eval_bbc_surface(vol_coef["HM"], sim_cal_v),
                                _eval_bbc_surface(vol_coef["LM"], sim_cal_v))

    hf_v_parts, hm_v_parts, z_v_parts = [], [], []
    for zb, mub in zip(z_bins, mu_bins):
        nh_h = int(n_hf_bin * f_h); nh_l = n_hf_bin - nh_h
        d_b = pd.concat([draw_batch(nh_l, pl, mub, 0.30, None), draw_batch(nh_h, ph, mub, 0.30, None)], ignore_index=True)
        hf_v_parts.append(d_b)
        hm_v_parts.append(np.concatenate([np.zeros(nh_l, bool), np.ones(nh_h, bool)]))
        z_v_parts.append(np.full(len(d_b), zb))
    sim_hf_v = pd.concat(hf_v_parts, ignore_index=True)
    hm_hv = np.concatenate(hm_v_parts); z_hv = np.concatenate(z_v_parts)
    bc_hf_vol = np.where(hm_hv, _eval_bbc_surface(vol_coef["HM"], sim_hf_v),
                                _eval_bbc_surface(vol_coef["LM"], sim_hf_v))

    injected_battery = {}
    inj_cases = [
        ("zero_selection", np.zeros(len(sim_cal_v)), np.zeros(len(sim_hf_v)), 0.0),
        ("linear_z_ramp", np.zeros(len(sim_cal_v)), -0.15 * z_hv, 0.0),
        ("step_plus_ramp", np.zeros(len(sim_cal_v)), -0.008 - 0.15 * z_hv, 0.0),
        ("large_step_ramp", np.zeros(len(sim_cal_v)), -0.015 - 0.25 * z_hv, 0.0),
        ("color_coupled_ramp", np.zeros(len(sim_cal_v)), -0.15 * z_hv * (1.0 + 2.0 * sim_hf_v["c"].values), 0.0),
        ("nonzero_constant_cal_sel", np.full(len(sim_cal_v), -0.010), -0.008 - 0.15 * z_hv, 0.0),
        ("baseline_mismatch_plus001_HF", np.zeros(len(sim_cal_v)), -0.15 * z_hv, +0.010),
    ]
    for cname, s_c_inj, s_h_inj, hf_base_err in inj_cases:
        ds_c_e, ds_h_e, ds_c_q, ds_h_q = _isolate_exg_and_cub(
            sim_cal_v, hm_c, bc_cal_vol + s_c_inj,
            sim_hf_v, hm_hv, z_hv, bc_hf_vol + hf_base_err + s_h_inj, beta_T
        )
        true_dM = float(s_c_inj.mean() - s_h_inj.mean())
        rec_e = float(ds_c_e.mean() - ds_h_e.mean())
        rec_q = float(ds_c_q.mean() - ds_h_q.mean())
        injected_battery[cname] = {
            "true_dM_sel_mag": round(true_dM, 5),
            "rec_dM_sel_exg_mag": round(rec_e, 5),
            "rec_dM_sel_cub_mag": round(rec_q, 5),
            "err_exg_mag": round(rec_e - true_dM, 5),
            "err_cub_mag": round(rec_q - true_dM, 5),
            "err_exg_H0_km_s_Mpc": round(-(rec_e - true_dM) * (H0_TRUE * np.log(10.0) / 5.0), 3),
            "rec_ds_hf_HM_minus_LM_exg": round(float(ds_h_e[hm_hv].mean() - ds_h_e[~hm_hv].mean()), 5),
        }

    # --- PART 1B: Physical Multi-z Flux-Limited Malmquist Selection (True vs Recovered) ---
    physical_malmquist = {}
    end_to_end_refit = {}
    h0_of = lambda yc, yh: float(10.0 ** ((yc.mean() - yh.mean()) / 5.0))
    for tag, m_lim_hf in [("m_lim_19.35_pantheon_like", 19.35), ("m_lim_18.70_strong_selection", 18.70)]:
        bbc_coef = {}
        for gname, pr in [("LM", pl), ("HM", ph)]:
            bbc_coef[("CAL", gname)] = _fit_bbc_surface(draw_batch(n_sim, pr, mu_cal_t, 0.15, None))
            for iz, mub in enumerate(mu_bins):
                bbc_coef[(f"HF_{iz}", gname)] = _fit_bbc_surface(draw_batch(n_sim, pr, mub, 0.30, m_lim_hf))

        sim_cal = pd.concat([draw_batch(nc_l, pl, mu_cal_t, 0.15, None),
                             draw_batch(nc_h, ph, mu_cal_t, 0.15, None)], ignore_index=True)
        bc_cal = np.where(hm_c, _eval_bbc_surface(bbc_coef[("CAL", "HM")], sim_cal),
                                _eval_bbc_surface(bbc_coef[("CAL", "LM")], sim_cal))
        vol_cal = np.where(hm_c, _eval_bbc_surface(vol_coef["HM"], sim_cal),
                                 _eval_bbc_surface(vol_coef["LM"], sim_cal))

        hf_parts, hm_h_parts, z_h_parts, bc_h_parts, vol_h_parts = [], [], [], [], []
        for iz, (zb, mub) in enumerate(zip(z_bins, mu_bins)):
            nh_h = int(n_hf_bin * f_h); nh_l = n_hf_bin - nh_h
            d_b = pd.concat([draw_batch(nh_l, pl, mub, 0.30, m_lim_hf),
                             draw_batch(nh_h, ph, mub, 0.30, m_lim_hf)], ignore_index=True)
            h_b = np.concatenate([np.zeros(nh_l, bool), np.ones(nh_h, bool)])
            bc_b = np.where(h_b, _eval_bbc_surface(bbc_coef[(f"HF_{iz}", "HM")], d_b),
                                 _eval_bbc_surface(bbc_coef[(f"HF_{iz}", "LM")], d_b))
            v_b = np.where(h_b, _eval_bbc_surface(vol_coef["HM"], d_b),
                                _eval_bbc_surface(vol_coef["LM"], d_b))
            hf_parts.append(d_b); hm_h_parts.append(h_b)
            z_h_parts.append(np.full(len(d_b), zb)); bc_h_parts.append(bc_b); vol_h_parts.append(v_b)
        sim_hf = pd.concat(hf_parts, ignore_index=True)
        hm_h = np.concatenate(hm_h_parts); z_h = np.concatenate(z_h_parts)
        bc_hf = np.concatenate(bc_h_parts); vol_hf = np.concatenate(vol_h_parts)

        true_ds_cal = bc_cal - vol_cal
        true_ds_hf = bc_hf - vol_hf
        true_dM_sel = float(true_ds_cal.mean() - true_ds_hf.mean())

        ds_cal_e, ds_hf_e, ds_cal_q, ds_hf_q = _isolate_exg_and_cub(
            sim_cal, hm_c, bc_cal, sim_hf, hm_h, z_h, bc_hf, beta_T
        )
        rec_dM_e = float(ds_cal_e.mean() - ds_hf_e.mean())
        rec_dM_q = float(ds_cal_q.mean() - ds_hf_q.mean())

        yc_raw = sim_cal["mB"].values + alpha_T * sim_cal["x1"].values - beta_T * sim_cal["c"].values - sim_cal["mu_true"].values
        yh_raw = sim_hf["mB"].values + alpha_T * sim_hf["x1"].values - beta_T * sim_hf["c"].values - (sim_hf["mu_true"].values + 5.0 * np.log10(H0_TRUE))
        dm_c, _ = base.predict_bayes_corr(sim_cal, hm_c, pl, ph, alpha_T, beta_T)
        dm_h, _ = base.predict_bayes_corr(sim_hf, hm_h, pl, ph, alpha_T, beta_T)

        hm_h_biased = hm_h.copy()
        hm_idx = np.where(hm_h)[0]
        hm_h_biased[rng.choice(hm_idx, size=int(0.28 * len(hm_idx)), replace=False)] = False
        dm_h_biased, _ = base.predict_bayes_corr(sim_hf, hm_h_biased, pl, ph, alpha_T, beta_T)

        w_cal_dc = np.where(hm_c, 0.55 / f_c, 0.45 / (1.0 - f_c))
        w_hf_dc = np.where(hm_h, 0.75 / f_h, 0.25 / (1.0 - f_h))
        h0_w = lambda yc, yh: float(10.0 ** ((np.average(yc, weights=w_cal_dc) - np.average(yh, weights=w_hf_dc)) / 5.0))

        physical_malmquist[tag] = {
            "H0_true": H0_TRUE,
            "m_lim_hf": m_lim_hf,
            "true_dM_sel_cal_minus_hf_mag": round(true_dM_sel, 5),
            "rec_dM_sel_exg_mag": round(rec_dM_e, 5),
            "rec_dM_sel_cub_mag": round(rec_dM_q, 5),
            "err_dM_sel_exg_mag": round(rec_dM_e - true_dM_sel, 5),
            "err_dM_sel_cub_mag": round(rec_dM_q - true_dM_sel, 5),
            "true_ds_hf_LM_vs_HM": [round(float(true_ds_hf[~hm_h].mean()), 5), round(float(true_ds_hf[hm_h].mean()), 5)],
            "rec_ds_hf_LM_vs_HM_exg": [round(float(ds_hf_e[~hm_h].mean()), 5), round(float(ds_hf_e[hm_h].mean()), 5)],
            "H0_raw_fixed_Tripp_no_sel": round(h0_of(yc_raw, yh_raw), 3),
            "H0_S0_sel_true": round(h0_of(yc_raw - true_ds_cal, yh_raw - true_ds_hf), 3),
            "H0_S0_sel_recovered_exg": round(h0_of(yc_raw - ds_cal_e, yh_raw - ds_hf_e), 3),
            "H0_S0_sel_recovered_cub": round(h0_of(yc_raw - ds_cal_q, yh_raw - ds_hf_q), 3),
            "H0_M1a_only_no_sel": round(h0_of(yc_raw - dm_c, yh_raw - dm_h), 3),
            "H0_S2_exact_BBC": round(h0_of(yc_raw - bc_cal, yh_raw - bc_hf), 3),
            "H0_true_sel_plus_M1a": round(h0_of(yc_raw - true_ds_cal - dm_c, yh_raw - true_ds_hf - dm_h), 3),
            "H0_rec_sel_exg_plus_M1a": round(h0_of(yc_raw - ds_cal_e - dm_c, yh_raw - ds_hf_e - dm_h), 3),
            "H0_mistaken_double_count_BBC_plus_M1a": round(h0_of(yc_raw - bc_cal - dm_c, yh_raw - bc_hf - dm_h), 3),
            "H0_biased_lowz_mass_plus_sel": round(h0_of(yc_raw - ds_cal_e - dm_c, yh_raw - ds_hf_e - dm_h_biased), 3),
            "mismatch_dfHM_0.20_rec_dsel_plus_M1a": round(h0_w(yc_raw - ds_cal_e - dm_c, yh_raw - ds_hf_e - dm_h), 3),
            "mismatch_dfHM_0.20_mistaken_double_count": round(h0_w(yc_raw - bc_cal - dm_c, yh_raw - bc_hf - dm_h), 3),
        }

        # --- PART 1C: Full End-to-End Refit of M1a from scratch on m_lim=19.35 synthetic sample (N=2500 HF) ---
        if tag == "m_lim_19.35_pantheon_like":
            idx_sub = np.linspace(0, len(sim_hf) - 1, 2500, dtype=int)
            dhf_s = sim_hf.iloc[idx_sub].copy().reset_index(drop=True)
            hmh_s = hm_h[idx_sub]
            C_syn = np.zeros((len(dhf_s), 3, 3), dtype=np.float64)
            C_syn[:, 0, 0] = 0.04**2; C_syn[:, 1, 1] = 0.12**2; C_syn[:, 2, 2] = 0.025**2
            sm_syn = np.zeros(len(dhf_s), dtype=np.float64)
            gu32, gw32 = base.build_gh_nodes(32)
            end_to_end_refit["truth"] = {
                "H0_true": H0_TRUE, "dMB": round(float(ph[0] - pl[0]), 4),
                "RB_LM": round(float(pl[6]), 3), "RB_HM": round(float(ph[6]), 3),
                "dRB": round(float(pl[6] - ph[6]), 3),
            }
            for rlbl, ds_c_use, ds_h_use in [
                ("raw_no_sel", np.zeros(len(sim_cal)), np.zeros(len(sim_hf))),
                ("oracle_true_delta_sel", true_ds_cal, true_ds_hf),
                ("rec_delta_sel_exg", ds_cal_e, ds_hf_e),
            ]:
                mb_sub = dhf_s["mB"].values - ds_h_use[idx_sub]
                xi_syn = np.ascontiguousarray(np.column_stack([mb_sub - dhf_s["mu_true"].values, dhf_s["x1"].values, dhf_s["c"].values]))
                fit = base.fit_hm_model(xi_syn, C_syn, sm_syn, hmh_s, gu32, gw32, variant="full", restarts=1, seed=SEED, ftol=1e-11)
                plf, phf = fit["pl"], fit["ph"]
                c_df_u = sim_cal.copy(); c_df_u["mB"] = sim_cal["mB"].values - ds_c_use
                h_df_u = sim_hf.copy(); h_df_u["mB"] = sim_hf["mB"].values - ds_h_use
                dmcf, _ = base.predict_bayes_corr(c_df_u, hm_c, plf, phf, alpha_T, beta_T)
                dmhf, _ = base.predict_bayes_corr(h_df_u, hm_h, plf, phf, alpha_T, beta_T)
                h0_r = h0_of(yc_raw - ds_c_use - dmcf, yh_raw - ds_h_use - dmhf)
                end_to_end_refit[rlbl] = {
                    "dMB": round(float(phf[0] - plf[0]), 4),
                    "RB_LM": round(float(plf[6]), 3), "RB_HM": round(float(phf[6]), 3),
                    "dRB": round(float(plf[6] - phf[6]), 3),
                    "H0_refit": round(h0_r, 3),
                }

    return {
        "injected_selection_battery": injected_battery,
        "physical_malmquist_recovery": physical_malmquist,
        "end_to_end_synthetic_m1a_refit": end_to_end_refit,
    }


def run_nonparametric_loclin_biascor(cal_df, hf_df, mu0_hf, C_tot, alpha_T, beta_T, const_T):
    """Model-free local-linear (c, M*_orig)-matched biasCor_HF - biasCor_CAL diagnostic."""
    cal_c = cal_df["c"].values; cal_hm = cal_df["HOST_LOGMASS"].values >= 10.0; cal_bc = cal_df["biasCor_m_b"].values
    hf_c = hf_df["c"].values; hf_hm = hf_df["HOST_LOGMASS"].values >= 10.0; hf_bc = hf_df["biasCor_m_b"].values
    hf_z = hf_df["zHD"].values
    yc_raw = cal_df["mB"].values + alpha_T * cal_df["x1"].values - beta_T * cal_df["c"].values + const_T - cal_df["CEPH_DIST"].values
    yh_raw = hf_df["mB"].values + alpha_T * hf_df["x1"].values - beta_T * hf_df["c"].values + const_T - mu0_hf
    ov_c = np.abs(cal_c) < 0.15; ov_h = np.abs(hf_c) < 0.15
    km = np.concatenate([ov_c, ov_h])
    r_raw_ov = base.gls_shoes(yc_raw[ov_c], yh_raw[ov_h], C_tot[np.ix_(km, km)])
    r_raw_full = base.gls_shoes(yc_raw, yh_raw, C_tot)
    r_exg_ov = base.gls_shoes((yc_raw - cal_df["delta_sel"].values)[ov_c], (yh_raw - hf_df["delta_sel"].values)[ov_h], C_tot[np.ix_(km, km)])

    out = {
        "n_cal_c_lt_015": int(ov_c.sum()), "n_hf_c_lt_015": int(ov_h.sum()),
        "S0_raw_overlap_H0": round(r_raw_ov["H0"], 3),
        "S0_sel_exg_overlap_H0": round(r_exg_ov["H0"], 3),
        "S0_sel_exg_overlap_shift": round(r_exg_ov["H0"] - r_raw_ov["H0"], 3),
        "by_bandwidth": {},
    }
    for bw in [0.025, 0.030, 0.045]:
        ds_hf_ll = np.empty(len(hf_df))
        for i in range(len(hf_df)):
            m = (cal_hm == hf_hm[i])
            dc = cal_c[m] - hf_c[i]
            w = np.exp(-0.5 * (dc / bw) ** 2)
            X = np.column_stack([np.ones_like(dc), dc])
            sw = np.sqrt(w)
            beta, *_ = np.linalg.lstsq(X * sw[:, None], cal_bc[m] * sw, rcond=None)
            ds_hf_ll[i] = hf_bc[i] - beta[0]
        r_ov = base.gls_shoes(yc_raw[ov_c], (yh_raw - ds_hf_ll)[ov_h], C_tot[np.ix_(km, km)])
        r_full = base.gls_shoes(yc_raw, yh_raw - ds_hf_ll, C_tot)
        sl = np.polyfit(hf_z[ov_h], ds_hf_ll[ov_h], 1)
        out["by_bandwidth"][f"bw_{bw:.3f}"] = {
            "bw": bw,
            "mean_ds_hf_overlap": round(float(ds_hf_ll[ov_h].mean()), 5),
            "mean_ds_hf_LM_overlap": round(float(ds_hf_ll[ov_h & (~hf_hm)].mean()), 5),
            "mean_ds_hf_HM_overlap": round(float(ds_hf_ll[ov_h & hf_hm].mean()), 5),
            "z_slope_overlap": round(float(sl[0]), 4),
            "z_intercept_overlap": round(float(sl[1]), 5),
            "S0_sel_overlap_H0": round(r_ov["H0"], 3),
            "S0_sel_overlap_shift": round(r_ov["H0"] - r_raw_ov["H0"], 3),
            "S0_sel_full_H0": round(r_full["H0"], 3),
            "S0_sel_full_shift": round(r_full["H0"] - r_raw_full["H0"], 3),
        }
    return out


def run_per_host_calibrator_audit(cal_df, hf_df, cal_sel_df, hf_sel_df, mu0_hf, C_tot,
                                  d_func_hoyt, pl, ph, alpha_T, beta_T, const_T, ext, r22):
    """37-host classification audit, external Prospector-bridged composite, & Uniform[-0.18,+0.36] prior."""
    host_z0 = {round(rec["ceph_dist"], 4): (rec["host"], rec["z0_logM_at_ceph_dist"]) for rec in ext["z0mgs_calibrators"].values()}
    cdf = cal_df.copy()
    cdf["PHYS_CID"] = cdf["CID"].replace({"2005df_ANU": "2005df", "2008fv_comb": "2008fv"})

    hosts_seen = {}
    for _, r in cdf.iterrows():
        cd = round(float(r["CEPH_DIST"]), 4)
        if cd not in hosts_seen:
            hosts_seen[cd] = {
                "host": r22[f"{cd:.4f}"]["host"], "cids": set(),
                "pplus_clean": [], "z0": host_z0[cd][1] if cd in host_z0 else None, "neill": [], "uddin": [],
            }
        sn = r["PHYS_CID"]
        hosts_seen[cd]["cids"].add(sn)
        hosts_seen[cd]["pplus_clean"].append(float(r["HOST_LOGMASS_CLEAN"]))
        if sn in ext["neill09_logM"]: hosts_seen[cd]["neill"].append(ext["neill09_logM"][sn])
        if sn in ext["uddin20_logM"]: hosts_seen[cd]["uddin"].append(ext["uddin20_logM"][sn])

    n_hm, n_lm, n_disc = 0, 0, 0
    disc_list = []
    host_prosp_comp = {}
    for cd, rec in sorted(hosts_seen.items(), key=lambda kv: kv[1]["host"]):
        pm = float(np.median(rec["pplus_clean"]))
        z0p = rec["z0"] + 0.187 if rec["z0"] is not None else None
        nlp = float(np.median(rec["neill"])) + 0.25 if rec["neill"] else None
        udp = float(np.median(rec["uddin"])) + 0.43 if rec["uddin"] else None
        ext_vals = [x for x in [z0p, nlp, udp] if x is not None]
        comp = float(np.median(ext_vals)) if ext_vals else pm
        host_prosp_comp[cd] = comp
        all_vals = [pm] + ext_vals
        if all(v >= 10.0 for v in all_vals):
            n_hm += 1
        elif all(v < 10.0 for v in all_vals):
            n_lm += 1
        else:
            n_disc += 1
            disc_list.append({
                "host": rec["host"], "cids": sorted(rec["cids"]),
                "Pplus_clean": round(pm, 3),
                "z0MGS_p0187": round(z0p, 3) if z0p is not None else None,
                "Neill09_p025": round(nlp, 3) if nlp is not None else None,
                "Uddin20_p043": round(udp, 3) if udp is not None else None,
                "external_composite": round(comp, 3),
            })

    m_comp = np.array([host_prosp_comp[round(float(cd), 4)] for cd in cal_df["CEPH_DIST"].values])
    yc_h = cal_df["m_b_corr_hoyt"].values - cal_df["CEPH_DIST"].values
    yh_h = hf_df["m_b_corr_hoyt"].values - mu0_hf
    up = (cal_df["HOST_LOGMASS"].values < 10.0) & (m_comp >= 10.0)
    dn = (cal_df["HOST_LOGMASS"].values >= 10.0) & (m_comp < 10.0)
    yc_comp = yc_h.copy()
    yc_comp[up] -= d_func_hoyt(cal_df["c"].values[up])
    yc_comp[dn] += d_func_hoyt(cal_df["c"].values[dn])
    r_s2_comp = base.gls_shoes(yc_comp, yh_h, C_tot)
    _, r_m1a_comp, du_c, dg_c, _ = fv.exact_gls_decomp(
        cal_sel_df, hf_sel_df, mu0_hf, C_tot, pl, ph,
        m_comp >= 10.0, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0, alpha_T, beta_T, const_T
    )

    # Continuous Uniform[-0.18, +0.36] dex calibrator zero-point prior marginalization
    d_grid = np.linspace(-0.18, +0.36, 541)
    prior_marg = {}
    for lbl, col in [("HOYT_CAL", "HOST_LOGMASS_HOYT"), ("CLEAN_CAL", "HOST_LOGMASS_CLEAN")]:
        bm = cal_df[col].values
        h0s, dms = [], []
        for dc in d_grid:
            _, rm, _, dg, _ = fv.exact_gls_decomp(
                cal_sel_df, hf_sel_df, mu0_hf, C_tot, pl, ph,
                (bm + dc) >= 10.0, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0, alpha_T, beta_T, const_T
            )
            h0s.append(rm["H0"]); dms.append(dg["dM_gls_total"])
        h0s = np.array(h0s); dms = np.array(dms)
        prior_marg[lbl] = {
            "prior_range_dex": [-0.18, +0.36],
            "H0_mean": round(float(h0s.mean()), 3), "H0_std_cal_scale": round(float(h0s.std()), 3),
            "H0_min": round(float(h0s.min()), 3), "H0_max": round(float(h0s.max()), 3),
            "dM_gls_mean": round(float(dms.mean()), 5), "dM_gls_std_cal_scale": round(float(dms.std()), 5),
        }

    return m_comp, {
        "n_total_hosts": 37,
        "n_unambiguous_HM": n_hm, "n_unambiguous_LM": n_lm, "n_catalog_discrepant": n_disc,
        "discrepant_hosts": disc_list,
        "external_prospector_composite": {
            "S2_Hoyt_H0": round(r_s2_comp["H0"], 3), "S2_Hoyt_err": round(r_s2_comp["H0_err"], 3),
            "M1a_sel_H0": round(r_m1a_comp["H0"], 3), "M1a_sel_err": round(r_m1a_comp["H0_err"], 3),
            "dM_gls_total": dg_c["dM_gls_total"], "dM_gls_int": dg_c["dM_gls_int_total"],
            "dM_gls_dust": dg_c["dM_gls_dust_total"], "f_HM_cal_gls": dg_c["f_HM_cal_gls"],
        },
        "uniform_prior_marginalization": prior_marg,
    }


def run_m1b_extended_mcmc(df, cal_sel_df, hf_sel_df, cal_df, hf_df, mu0_hf, C_tot,
                          alpha_T, beta_T, const_T, H0_ref_hoyt):
    """Independent 3-pass-pilot 4x48k convergence verification for M1b (dust_only)."""
    pz_all = df[(df["IS_CALIBRATOR"] == 0) & (df["zHD"] > 0.023)].copy().reset_index(drop=True)
    pz_u = base.deduplicate_cids(pz_all, "minerr")
    mu0_pzu = base.mu0_lcdm(pz_u["zHD"].values, pz_u["zHEL"].values, om=base.OM_FID)
    C_pzu, _ = base.build_salt2_cov(pz_u); C_pzu = np.ascontiguousarray(C_pzu)
    sm_pzu = np.ascontiguousarray((5.0 / np.log(10.0)) * (250.0 / (base.C_LIGHT * pz_u["zHD"].values)))
    hm_pzu = (pz_u["HOST_LOGMASS_HOYT"].values >= 10.0)
    xi_sel = np.ascontiguousarray(np.column_stack([
        pz_u["mB_selcorr"].values - mu0_pzu + 5.0 * np.log10(H0_ref_hoyt), pz_u["x1"].values, pz_u["c"].values
    ]))
    gu32, gw32 = base.build_gh_nodes(32)
    f = base.fit_hm_model(xi_sel, C_pzu, sm_pzu, hm_pzu, gu32, gw32, variant="dust_only", restarts=2, seed=SEED, ftol=1e-13)
    # 3-pass pilot + 4x48k production
    lo = np.array([b[0] for b in f["bounds"]]); hi = np.array([b[1] for b in f["bounds"]])
    d = len(f["x_mle"]); rng = np.random.default_rng(SEED + 202)
    H = fv.numeric_hessian(f["nll"], f["x_mle"], lo, hi); H = 0.5 * (H + H.T)
    vals, vecs = np.linalg.eigh(H)
    cov0 = (vecs * (1.0 / np.maximum(vals, 0.5))) @ vecs.T
    sd = np.sqrt(np.diag(cov0))
    cap = np.minimum(1.0, (0.12 * (hi - lo)) / np.maximum(sd, 1e-12))
    cov0 = cov0 * np.outer(cap, cap)
    def lp(x):
        if np.any(x < lo) or np.any(x > hi): return -np.inf
        v = -f["nll"](x); return v if np.isfinite(v) else -np.inf
    scale = 2.38 / np.sqrt(d); L = np.linalg.cholesky(cov0 + 1e-10 * np.eye(d))
    xp = f["x_mle"].copy(); lpp = lp(xp)
    for n_pil in (4000, 6000, 8000):
        ps = np.empty((n_pil, d)); acc = 0
        for t in range(n_pil):
            q = xp + scale * (L @ rng.standard_normal(d)); lq = lp(q)
            if np.log(rng.random()) < lq - lpp: xp, lpp = q, lq; acc += 1
            ps[t] = xp
            if (t + 1) % 500 == 0:
                ar = acc / (t + 1)
                if ar < 0.20: scale *= 0.85
                elif ar > 0.28: scale *= 1.15
        ec = np.cov(ps[n_pil // 3:], rowvar=False) + 1e-9 * np.eye(d)
        L = np.linalg.cholesky(ec); acc2 = 0
        for _ in range(1000):
            q = xp + scale * (L @ rng.standard_normal(d)); lq = lp(q)
            if np.log(rng.random()) < lq - lpp: xp, lpp = q, lq; acc2 += 1
        scale *= np.clip((acc2 / 1000.0) / 0.235, 0.7, 1.3)
    n_chains, n_steps, burn_in = 4, 48000, 8000
    chains = np.empty((n_chains, n_steps, d), dtype=np.float64); tot_acc = 0
    for c in range(n_chains):
        xc = np.clip(f["x_mle"] + 0.7 * (L @ rng.standard_normal(d)), lo + 1e-5, hi - 1e-5); lpc = lp(xc)
        for t in range(n_steps):
            q = xc + scale * (L @ rng.standard_normal(d)); lq = lp(q)
            if np.log(rng.random()) < lq - lpc: xc, lpc = q, lq; tot_acc += 1
            chains[c, t] = xc
    post = chains[:, burn_in:, :]; T = post.shape[1]
    rhats, esss = [], []
    for j in range(d):
        sc = np.vstack([post[:, :T // 2, j], post[:, T // 2:, j]])
        m, n = sc.shape
        B = n * np.var(sc.mean(axis=1), ddof=1); W = np.mean(np.var(sc, axis=1, ddof=1))
        rhats.append(float(np.sqrt((((n - 1) / n) * W + B / n) / W)) if W > 0 else 1.0)
        iats = []
        for c in range(n_chains):
            y = post[c, :, j] - post[c, :, j].mean()
            ff = np.fft.rfft(y, n=2 * T); acf = np.fft.irfft(ff * np.conj(ff))[:T].real
            if acf[0] <= 0: continue
            acf /= acf[0]; tau = 1.0
            for lag in range(1, T // 2, 2):
                s = acf[lag] + (acf[lag + 1] if lag + 1 < T else 0.0)
                if s <= 0: break
                tau += 2.0 * s
            iats.append(tau)
        esss.append(float(n_chains * T / np.mean(iats)) if iats else 0.0)
    flat = post.reshape(-1, d)
    pstats = fv.extract_m1_post(flat, f["unpack"])
    idxs = np.linspace(0, len(flat) - 1, 600, dtype=int)
    hm_c = cal_df["HOST_LOGMASS_HOYT"].values >= 10.0; hm_h = hf_df["HOST_LOGMASS_HOYT"].values >= 10.0
    h0m, h0v = [], []
    for k in idxs:
        plk, phk = f["unpack"](flat[k])
        _, mr, _, _, _ = fv.exact_gls_decomp(cal_sel_df, hf_sel_df, mu0_hf, C_tot, plk, phk, hm_c, hm_h, alpha_T, beta_T, const_T)
        h0m.append(mr["H0"]); h0v.append(mr["H0_err"] ** 2)
    h0m = np.array(h0m)
    return {
        "n_chains": n_chains, "n_steps": n_steps, "burn_in": burn_in, "pilot_passes": [4000, 6000, 8000],
        "accept_rate": round(float(tot_acc / (n_chains * n_steps)), 4),
        "max_split_rhat": round(float(np.max(rhats)), 4),
        "min_ess": round(float(np.min(esss)), 1), "median_ess": round(float(np.median(esss)), 1),
        "dRB_mean": pstats["dRB_LM_minus_HM"]["mean"], "dRB_std": pstats["dRB_LM_minus_HM"]["std"],
        "RB_LM_mean": pstats["RB_LM"]["mean"], "RB_HM_mean": pstats["RB_HM"]["mean"],
        "H0_mean": round(float(h0m.mean()), 3),
        "H0_err_total": round(float(np.sqrt(np.mean(h0v) + np.var(h0m, ddof=1))), 3),
    }


def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    res_rev = json.load(open(os.path.join(HERE, "results_revised.json")))
    df, covz = base.load_data()
    ext = json.load(open(os.path.join(DATA_DIR, "external_host_masses.json")))
    r22 = json.load(open(os.path.join(DATA_DIR, "r22_table6_hosts.json")))["by_ceph_dist"]
    hoyt_meta = json.load(open(os.path.join(DATA_DIR, "hoyt_mass_offset.json")))
    DELTA_MASS = float(hoyt_meta["delta_mass"])
    alpha_T = res_rev["meta"]["alpha_T"]; beta_T = res_rev["meta"]["beta_T"]; const_T = res_rev["meta"]["const_T"]

    pdict = res_rev["selcorr_hoyt_models_Nq64"]["full"]["params"]
    ks = ["M_B", "X1_hat", "sig_X1", "c_int_hat", "sig_c", "tau_E", "RB_hat", "sig_RB", "sig_M", "alpha", "beta_int"]
    pl = tuple(pdict["LM"][k] for k in ks)
    ph = tuple(pdict["HM"][k] for k in ks)

    print("=== 1. Independent Ground-Truth Selection-Isolation Validation (1A, 1B, 1C) ===")
    syn = run_synthetic_selection_validation(pl, ph, alpha_T, beta_T, rng)
    for k, v in syn["injected_selection_battery"].items():
        print(f"  1A {k:30s}: true={v['true_dM_sel_mag']:+.5f}, rec_exg={v['rec_dM_sel_exg_mag']:+.5f} (err={v['err_exg_mag']:+.5f}), rec_cub={v['rec_dM_sel_cub_mag']:+.5f}")
    for tag, v in syn["physical_malmquist_recovery"].items():
        print(f"  1B [{tag}] true={v['true_dM_sel_cal_minus_hf_mag']:+.5f} vs rec_exg={v['rec_dM_sel_exg_mag']:+.5f}, S0_true={v['H0_S0_sel_true']}, S0_rec={v['H0_S0_sel_recovered_exg']}")
    print("  1C End-to-end M1a refit:", syn["end_to_end_synthetic_m1a_refit"])

    mb_corr_hoyt, _, _, d_func_hoyt = ra.reconstruct_hoyt_lowz_mbcorr(df, DELTA_MASS)
    sel_info = ra.isolate_selection_bias(df, beta_T)
    df["m_b_corr_hoyt"] = mb_corr_hoyt
    df["delta_sel"] = sel_info["delta_sel_exg"]
    df["mB_selcorr"] = df["mB"].values - df["delta_sel"].values

    sib_1448 = float(df.loc[df["CID"] == "2001el", "HOST_LOGMASS"].iloc[0])
    m_orig = np.where(df["CID"].values == "2021pit", sib_1448, df["HOST_LOGMASS"].values)
    msk_lz = (df["IS_CALIBRATOR"].values == 0) & (df["zCMB"].values >= 0.01) & (df["zCMB"].values < 0.15) & (m_orig > 0)
    is_cal_all = df["IS_CALIBRATOR"].values == 1
    m_hoyt = m_orig.copy(); m_hoyt[msk_lz] += DELTA_MASS
    m_clean = m_hoyt.copy()
    m_clean[df["CID"].values == "2008fv_comb"] = 11.702
    m_clean[df["CID"].values == "2021hpr"] = 11.702
    m_clean[df["CID"].values == "2005df_ANU"] = 10.375
    host_z0 = {round(rec["ceph_dist"], 4): rec["z0_logM_at_ceph_dist"] for rec in ext["z0mgs_calibrators"].values()}
    m_z0 = m_hoyt.copy()
    for i in np.where(is_cal_all)[0]:
        cdk = round(float(df["CEPH_DIST"].iloc[i]), 4)
        if cdk in host_z0: m_z0[i] = host_z0[cdk]

    df["HOST_LOGMASS_HOYT"] = m_hoyt
    df["HOST_LOGMASS_HOYT_P013"] = np.where(is_cal_all, m_hoyt + 0.130, m_hoyt)
    df["HOST_LOGMASS_HOYT_P036"] = np.where(is_cal_all, m_hoyt + 0.360, m_hoyt)
    df["HOST_LOGMASS_CLEAN"] = m_clean
    df["HOST_LOGMASS_CLEAN_P036"] = np.where(is_cal_all, m_clean + 0.360, m_clean)
    df["HOST_LOGMASS_Z0CAL"] = m_z0
    df["HOST_LOGMASS_Z0CAL_P019"] = np.where(is_cal_all, m_z0 + 0.190, m_z0)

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

    print("\n=== 2. Model-Free Non-Parametric Local-Linear (c, M*)-Matched biasCor Check ===")
    loclin_res = run_nonparametric_loclin_biascor(cal_df, hf_df, mu0_hf, C_tot, alpha_T, beta_T, const_T)
    for k, v in loclin_res["by_bandwidth"].items():
        print(f"  {k}: |c|<0.15 S0_sel={v['S0_sel_overlap_H0']} (shift={v['S0_sel_overlap_shift']:+.3f} vs ExG {loclin_res['S0_sel_exg_overlap_shift']:+.3f}) | Full={v['S0_sel_full_H0']} ({v['S0_sel_full_shift']:+.3f})")

    print("\n=== 3. Per-Host 37-Galaxy Calibrator Audit, Prospector Composite & Prior Marginalization ===")
    m_comp, per_host_res = run_per_host_calibrator_audit(
        cal_df, hf_df, cal_sel_df, hf_sel_df, mu0_hf, C_tot, d_func_hoyt, pl, ph, alpha_T, beta_T, const_T, ext, r22
    )
    cal_df["HOST_LOGMASS_EXT_COMP"] = m_comp
    print(f"  37 hosts: HM={per_host_res['n_unambiguous_HM']}, LM={per_host_res['n_unambiguous_LM']}, discrepant={per_host_res['n_catalog_discrepant']}")
    print("  External Prospector composite:", per_host_res["external_prospector_composite"])
    print("  Uniform[-0.18,+0.36] prior:", per_host_res["uniform_prior_marginalization"])

    print("\n=== 4. Smooth Sigmoid Host-Mass Transition Check (tau_M = 0.0, 0.25, 0.50 dex) ===")
    dm_c_lm, _ = base.predict_bayes_corr(cal_sel_df, np.zeros(n_cal, bool), pl, ph, alpha_T, beta_T)
    dm_c_hm, _ = base.predict_bayes_corr(cal_sel_df, np.ones(n_cal, bool), pl, ph, alpha_T, beta_T)
    dm_h_lm, _ = base.predict_bayes_corr(hf_sel_df, np.zeros(len(hf_df), bool), pl, ph, alpha_T, beta_T)
    dm_h_hm, _ = base.predict_bayes_corr(hf_sel_df, np.ones(len(hf_df), bool), pl, ph, alpha_T, beta_T)

    smooth_res = {}
    for M0 in [10.0, 10.2]:
        for tau_M in [0.0, 0.25, 0.50]:
            for col_lbl, col in [
                ("hoyt_cal", "HOST_LOGMASS_HOYT"),
                ("hoyt_cal_p013", "HOST_LOGMASS_HOYT_P013"),
                ("hoyt_cal_p036", "HOST_LOGMASS_HOYT_P036"),
                ("clean_cal", "HOST_LOGMASS_CLEAN"),
                ("clean_cal_p036", "HOST_LOGMASS_CLEAN_P036"),
                ("z0mgs_cal", "HOST_LOGMASS_Z0CAL"),
                ("z0mgs_cal_p019", "HOST_LOGMASS_Z0CAL_P019"),
                ("ext_prosp_comp", "HOST_LOGMASS_EXT_COMP"),
            ]:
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
                if M0 == 10.0 and col_lbl == "ext_prosp_comp":
                    print(f"  {key:32s}: H0={r['H0']:.3f}±{r['H0_err']:.3f} | dM_gls={dM_g:+.5f}")

    print("\n=== 5. Host-Clustered Bootstrap Convergence (B = 200, 1000, 5000) ===")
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
    m0_raw_c = cal_df["HOST_LOGMASS"].values
    up36 = (m0_raw_c > 0) & (m0_raw_c < 10.0) & (m0_raw_c + 0.36 >= 10.0)
    yc_hoyt_s2_p036 = yc_hoyt_s2.copy()
    yc_hoyt_s2_p036[up36] -= d_func_hoyt(cal_df["c"].values[up36])

    dm_c_hoyt, _ = base.predict_bayes_corr(cal_sel_df, cal_df["HOST_LOGMASS_HOYT"].values >= 10.0, pl, ph, alpha_T, beta_T)
    dm_c_hoyt_p036, _ = base.predict_bayes_corr(cal_sel_df, cal_df["HOST_LOGMASS_HOYT_P036"].values >= 10.0, pl, ph, alpha_T, beta_T)
    dm_c_clean, _ = base.predict_bayes_corr(cal_sel_df, cal_df["HOST_LOGMASS_CLEAN"].values >= 10.0, pl, ph, alpha_T, beta_T)
    dm_c_z0, _ = base.predict_bayes_corr(cal_sel_df, cal_df["HOST_LOGMASS_Z0CAL"].values >= 10.0, pl, ph, alpha_T, beta_T)
    dm_h_hoyt, _ = base.predict_bayes_corr(hf_sel_df, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0, pl, ph, alpha_T, beta_T)

    boot_out = {}
    for lbl, yc, yh, off in [
        ("S2_Hoyt", yc_hoyt_s2, yh_hoyt_s2, 100),
        ("S2_Hoyt_cal_p036", yc_hoyt_s2_p036, yh_hoyt_s2, 150),
        ("S0_sel", yc_sel_raw, yh_sel_raw, 200),
        ("M1a_sel_Hoyt", yc_sel_raw - dm_c_hoyt, yh_sel_raw - dm_h_hoyt, 300),
        ("M1a_sel_Hoyt_p036", yc_sel_raw - dm_c_hoyt_p036, yh_sel_raw - dm_h_hoyt, 350),
        ("M1a_sel_Clean", yc_sel_raw - dm_c_clean, yh_sel_raw - dm_h_hoyt, 400),
        ("M1a_sel_z0MGS", yc_sel_raw - dm_c_z0, yh_sel_raw - dm_h_hoyt, 500),
    ]:
        boot_out[lbl] = [host_boot(yc, yh, B, SEED + off + B) for B in [200, 1000, 5000]]
        print(f"  Boot {lbl:18s}: " + " -> ".join([f"B={x['B']}: {x['H0_mean']:.3f}±{x['H0_std']:.3f}" for x in boot_out[lbl]]))

    print("\n=== 6. Extended 3-Pass-Pilot 4x48k MCMC Convergence Check for M1b (dust_only) ===")
    m1b_conv = run_m1b_extended_mcmc(
        df, cal_sel_df, hf_sel_df, cal_df, hf_df, mu0_hf, C_tot,
        alpha_T, beta_T, const_T, float(res_rev["selection_audit_and_baselines"]["hoyt_ref_H0"])
    )
    print(f"  M1b 4x48k: acc={m1b_conv['accept_rate']}, max_rhat={m1b_conv['max_split_rhat']}, min_ess={m1b_conv['min_ess']}, med_ess={m1b_conv['median_ess']}, dRB={m1b_conv['dRB_mean']:+.3f}±{m1b_conv['dRB_std']:.3f}, H0={m1b_conv['H0_mean']:.3f}±{m1b_conv['H0_err_total']:.3f}")

    out = {
        "seed": SEED,
        "synthetic_selection_validation": syn,
        "nonparametric_loclin_biascor": loclin_res,
        "per_host_37_calibrator_audit": per_host_res,
        "smooth_sigmoid_mass_transition": smooth_res,
        "host_bootstrap_revised": boot_out,
        "m1b_extended_4x48k_convergence": m1b_conv,
        "runtime_sec": round(time.time() - t0, 1),
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nDONE in {out['runtime_sec']} s. Saved {OUT_JSON}")


if __name__ == "__main__":
    main()
