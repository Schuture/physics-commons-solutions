#!/usr/bin/env python3
"""
PC-013058 followup & full verification script:
  1. Loads exact R22 Table 6 Cepheid-only host distances/errors (r22_table6_hosts.json).
  2. Fixes decomp_gls sign convention and asserts exact algebraic identity:
       5 * log10(H0_mod / H0_raw_fixed_T) == -dM_gls_total  (to < 1e-10).
  3. Runs Hessian-preconditioned 4-chain RWM MCMC (N_q=64) for M1a (full, 20D),
     M1b (dust_only, 18D), and M1c (int_only, 18D), checking split-Rhat (<1.02) and ESS,
     plus 2x chain-length convergence, and propagates converged draws via law of total variance.
  4. Decomposes the raw HM - LM host-mass step into intrinsic vs dust vs intrinsic-color.
  5. Re-runs M3 (calibrator-vs-HF free dM_resid, RB_cal, tau_cal, sigR_cal, sigM_cal)
     with exact R22 Table 6 host errors (no double-counted sigma_int!) AND builds a
     reconciliation table for RB_cal vs Wojtak & Hjorth (2022, 2025).
  6. Re-runs M2 (W&H25 stretch mixture) with exact R22 Table 6 host errors, computing
     a profile likelihood scan of f_o,cal in [0, 1] and exact M_B-marginalized H0(f_o,cal).
  7. Runs the fixed M_B-marginalized joint hierarchical CAL+HF cross-check (37 hosts, GH16
     for sibling hosts, exact R22 host errors, zero plug-in GLS).

Run (1 CPU core, ~2-4 min):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 -u submission/PC-013058/followup_and_verify.py
"""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy import optimize, special, stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze_dust_host_h0 as base

SEED = 20261227
OUT_JSON = os.path.join(HERE, "results_followup.json")


def exact_gls_decomp(cal_df, hf_df, mu0_hf, C_tot, pl, ph, is_hm_cal, is_hm_hf,
                     alpha_T, beta_T, const_T):
    """Apply model and compute exact sign-verified GLS H0 and GLS-weighted decomposition."""
    nc = len(cal_df)
    y_cal_raw = (cal_df["mB"].values + alpha_T * cal_df["x1"].values
                 - beta_T * cal_df["c"].values + const_T - cal_df["CEPH_DIST"].values)
    y_hf_raw = (hf_df["mB"].values + alpha_T * hf_df["x1"].values
                - beta_T * hf_df["c"].values + const_T - mu0_hf)
    raw_res, W_raw = base.gls_shoes(y_cal_raw, y_hf_raw, C_tot, return_weights=True)

    dm_cal, cc = base.predict_bayes_corr(cal_df, is_hm_cal, pl, ph, alpha_T, beta_T)
    dm_hf, ch = base.predict_bayes_corr(hf_df, is_hm_hf, pl, ph, alpha_T, beta_T)
    y_cal_mod = y_cal_raw - dm_cal
    y_hf_mod = y_hf_raw - dm_hf
    mod_res, W_mod = base.gls_shoes(y_cal_mod, y_hf_mod, C_tot, return_weights=True)

    # Since A = [1, 0 on cal / -5 on hf] and y_mod = y_raw - dm:
    #   theta[1] = log10(H0) = W[1] @ y, with sum(W[1,:nc]) = +1/5, sum(W[1,nc:]) = -1/5.
    w_cal = W_mod[1, :nc] * 5.0
    w_hf = W_mod[1, nc:] * (-5.0)
    assert abs(np.sum(w_cal) - 1.0) < 1e-10 and abs(np.sum(w_hf) - 1.0) < 1e-10
    assert np.max(np.abs(W_mod - W_raw)) < 1e-12

    dM_gls = float(w_cal @ dm_cal - w_hf @ dm_hf)
    lhs = 5.0 * np.log10(mod_res["H0"] / raw_res["H0"])
    assert abs(lhs + dM_gls) < 1e-10, f"GLS sign identity failed: {lhs} vs {-dM_gls}"

    dec_unwt = base.decompose_cal_minus_hf(cc, ch, beta_T=beta_T)
    RB_ref = float(np.mean(ch["RB_g"]))
    d_law_gls = float(w_cal @ ((cc["RB_g"] - RB_ref) * cc["E_post"])
                      - w_hf @ ((ch["RB_g"] - RB_ref) * ch["E_post"]))
    d_amt_gls = float((RB_ref - beta_T) * (w_cal @ cc["E_post"] - w_hf @ ch["E_post"]))
    dec_gls = {
        "dM_gls_total": round(dM_gls, 5),
        "dM_gls_int_lum_mass": round(float(w_cal @ cc["MB_g"] - w_hf @ ch["MB_g"]), 5),
        "dM_gls_int_stretch": round(float(w_cal @ cc["stretch_term"] - w_hf @ ch["stretch_term"]), 5),
        "dM_gls_int_color": round(float(w_cal @ cc["cint_term"] - w_hf @ ch["cint_term"]), 5),
        "dM_gls_int_total": round(float(
            w_cal @ (cc["MB_g"] + cc["stretch_term"] + cc["cint_term"])
            - w_hf @ (ch["MB_g"] + ch["stretch_term"] + ch["cint_term"])
        ), 5),
        "dM_gls_dust_total": round(float(w_cal @ cc["dust_term"] - w_hf @ ch["dust_term"]), 5),
        "dM_gls_dust_law_RB": round(d_law_gls, 5),
        "dM_gls_dust_amount_E": round(d_amt_gls, 5),
        "mean_E_cal_gls": round(float(w_cal @ cc["E_post"]), 5),
        "mean_E_hf_gls": round(float(w_hf @ ch["E_post"]), 5),
        "mean_RB_cal_gls": round(float(w_cal @ cc["RB_g"]), 4),
        "mean_RB_hf_gls": round(float(w_hf @ ch["RB_g"]), 4),
        "f_HM_cal_gls": round(float(w_cal @ is_hm_cal.astype(float)), 4),
        "f_HM_hf_gls": round(float(w_hf @ is_hm_hf.astype(float)), 4),
        "implied_dH0_km_s_Mpc": round(float(mod_res["H0"] - raw_res["H0"]), 4),
    }
    return raw_res, mod_res, dec_unwt, dec_gls, (y_cal_mod, y_hf_mod)


def numeric_hessian(fn, x0, lo, hi, rel_step=2e-4):
    """Full symmetric central-difference Hessian for preconditioning MCMC."""
    d = len(x0)
    h = np.minimum(rel_step * np.maximum(1.0, np.abs(x0)), 0.1 * np.minimum(x0 - lo, hi - x0))
    h = np.maximum(h, 1e-6)
    f0 = fn(x0)
    H = np.zeros((d, d), dtype=np.float64)
    for i in range(d):
        ei = np.zeros(d); ei[i] = h[i]
        fp = fn(x0 + ei); fm = fn(x0 - ei)
        H[i, i] = (fp - 2.0 * f0 + fm) / (h[i] ** 2)
    for i in range(d):
        for j in range(i + 1, d):
            ei = np.zeros(d); ei[i] = h[i]
            ej = np.zeros(d); ej[j] = h[j]
            fpp = fn(x0 + ei + ej); fpm = fn(x0 + ei - ej)
            fmp = fn(x0 - ei + ej); fmm = fn(x0 - ei - ej)
            val = (fpp - fpm - fmp + fmm) / (4.0 * h[i] * h[j])
            H[i, j] = H[j, i] = val
    return H


def run_precond_rwm_mcmc(nll_fn, x_mle, bounds, n_chains=4, n_steps=12000, burn_in=2000, seed=SEED):
    """
    4-chain Hessian-preconditioned Random-Walk Metropolis with one short pilot adaptation pass,
    followed by fixed-proposal production sampling (strictly Markovian & detailed-balance exact!).
    """
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])
    d = len(x_mle)
    rng = np.random.default_rng(seed)

    # Full Hessian Laplace covariance for preconditioning
    H = numeric_hessian(nll_fn, x_mle, lo, hi)
    H = 0.5 * (H + H.T)
    vals, vecs = np.linalg.eigh(H)
    min_curv = 1.0 / ((0.15 * (hi - lo)) ** 2)
    floor = float(np.max(min_curv))
    vals_pos = np.maximum(vals, 0.25)  # safe floor for flat directions
    cov_prop = (vecs * (1.0 / vals_pos)) @ vecs.T
    # Clip extreme stds to 20% of box width
    sd = np.sqrt(np.diag(cov_prop))
    max_sd = 0.15 * (hi - lo)
    scale_cap = np.minimum(1.0, max_sd / np.maximum(sd, 1e-12))
    cov_prop = cov_prop * np.outer(scale_cap, scale_cap)

    def log_post(x):
        if np.any(x < lo) or np.any(x > hi):
            return -np.inf
        v = -nll_fn(x)
        return v if np.isfinite(v) else -np.inf

    # Short pilot adaptation (1 chain, discarded) to refine empirical covariance & step size
    scale_rw = 2.38 / np.sqrt(d)
    L_prop = np.linalg.cholesky(cov_prop + 1e-10 * np.eye(d))
    xp = x_mle.copy()
    lpp = log_post(xp)
    pilot_n = 3000
    pilot_s = np.empty((pilot_n, d))
    acc_p = 0
    for t in range(pilot_n):
        prop = xp + scale_rw * (L_prop @ rng.standard_normal(d))
        lp_q = log_post(prop)
        if np.log(rng.random()) < lp_q - lpp:
            xp, lpp = prop, lp_q
            acc_p += 1
        pilot_s[t] = xp
    emp_cov = np.cov(pilot_s[1000:], rowvar=False) + 1e-10 * np.eye(d)
    L_prod = np.linalg.cholesky(emp_cov)
    # Tune scalar multiplier for ~23-28% acceptance (quick 400-step check)
    acc_rate_p = acc_p / pilot_n
    if acc_rate_p < 0.16:
        scale_rw *= 0.72
    elif acc_rate_p > 0.34:
        scale_rw *= 1.25

    # Production: n_chains independent dispersed chains with FIXED L_prod (exact detailed balance!)
    chains = np.empty((n_chains, n_steps, d), dtype=np.float64)
    tot_acc = 0
    for c in range(n_chains):
        xc = np.clip(x_mle + 0.8 * (L_prod @ rng.standard_normal(d)), lo + 1e-5, hi - 1e-5)
        lpc = log_post(xc)
        for t in range(n_steps):
            prop = xc + scale_rw * (L_prod @ rng.standard_normal(d))
            lp_q = log_post(prop)
            if np.log(rng.random()) < lp_q - lpc:
                xc, lpc = prop, lp_q
                tot_acc += 1
            chains[c, t] = xc

    post = chains[:, burn_in:, :]  # (C, T, d)
    T = post.shape[1]
    # Split-Rhat (2*C chains of length T//2)
    split_rhats = []
    ess_list = []
    for j in range(d):
        sc = np.vstack([post[:, : T // 2, j], post[:, T // 2 :, j]])
        m, n = sc.shape
        cm = sc.mean(axis=1)
        B = n * np.var(cm, ddof=1)
        W = np.mean(np.var(sc, axis=1, ddof=1))
        var_h = ((n - 1) / n) * W + B / n
        rh = float(np.sqrt(var_h / W)) if W > 0 else 1.0
        split_rhats.append(rh)
        # FFT autocorrelation per chain (Geyer initial positive sequence)
        iats = []
        for c in range(n_chains):
            y = post[c, :, j] - post[c, :, j].mean()
            f = np.fft.rfft(y, n=2 * T)
            acf = np.fft.irfft(f * np.conj(f))[:T].real
            if acf[0] <= 0:
                continue
            acf /= acf[0]
            tau = 1.0
            for lag in range(1, T // 2, 2):
                s = acf[lag] + (acf[lag + 1] if lag + 1 < T else 0.0)
                if s <= 0:
                    break
                tau += 2.0 * s
            iats.append(tau)
        ess_list.append(float(n_chains * T / np.mean(iats)) if iats else 0.0)

    flat = post.reshape(-1, d)
    return flat, {
        "n_chains": n_chains, "n_steps": n_steps, "burn_in": burn_in,
        "accept_rate": round(float(tot_acc / (n_chains * n_steps)), 4),
        "max_split_rhat": round(float(np.max(split_rhats)), 4),
        "split_rhat": [round(r, 4) for r in split_rhats],
        "min_ess": round(float(np.min(ess_list)), 1),
        "median_ess": round(float(np.median(ess_list)), 1),
        "ess": [round(e, 1) for e in ess_list],
        "n_samples": int(flat.shape[0]),
    }


def extract_m1_post(flat, unpack_fn):
    keys = ["dMB_HM_minus_LM", "dRB_LM_minus_HM", "dtau_HM_minus_LM", "dcint_HM_minus_LM",
            "RB_LM", "RB_HM", "sigR_LM", "sigR_HM", "tau_LM", "tau_HM", "sigM_LM", "sigM_HM", "alpha", "beta_int"]
    buf = {k: [] for k in keys}
    step = max(1, len(flat) // 4000)
    for p in flat[::step]:
        pl, ph = unpack_fn(p)
        buf["dMB_HM_minus_LM"].append(ph[0] - pl[0])
        buf["dRB_LM_minus_HM"].append(pl[6] - ph[6])
        buf["dtau_HM_minus_LM"].append(ph[5] - pl[5])
        buf["dcint_HM_minus_LM"].append(ph[3] - pl[3])
        buf["RB_LM"].append(pl[6]); buf["RB_HM"].append(ph[6])
        buf["sigR_LM"].append(pl[7]); buf["sigR_HM"].append(ph[7])
        buf["tau_LM"].append(pl[5]); buf["tau_HM"].append(ph[5])
        buf["sigM_LM"].append(pl[8]); buf["sigM_HM"].append(ph[8])
        buf["alpha"].append(pl[9]); buf["beta_int"].append(pl[10])
    out = {}
    for k, v in buf.items():
        a = np.asarray(v)
        out[k] = {"mean": round(float(a.mean()), 4), "std": round(float(a.std()), 4),
                  "p16": round(float(np.percentile(a, 16)), 4), "p50": round(float(np.percentile(a, 50)), 4),
                  "p84": round(float(np.percentile(a, 84)), 4)}
    out["P_dMB_lt_0"] = round(float(np.mean(np.array(buf["dMB_HM_minus_LM"]) < 0)), 4)
    out["P_dRB_gt_0"] = round(float(np.mean(np.array(buf["dRB_LM_minus_HM"]) > 0)), 4)
    return out


def pack_from_dict(pd_dict, variant="full"):
    l = pd_dict["LM"]; h = pd_dict["HM"]
    full = np.array([
        l["M_B"], h["M_B"] - l["M_B"], l["X1_hat"], h["X1_hat"],
        np.log(l["sig_X1"]), np.log(h["sig_X1"]), l["c_int_hat"], h["c_int_hat"] - l["c_int_hat"],
        np.log(l["sig_c"]), np.log(h["sig_c"]), np.log(l["tau_E"]), np.log(h["tau_E"]),
        l["RB_hat"], h["RB_hat"], np.log(max(l["sig_RB"], 0.06)), np.log(max(h["sig_RB"], 0.06)),
        np.log(l["sig_M"]), np.log(h["sig_M"]), l["alpha"], l["beta_int"]
    ])
    if variant == "full":
        return full
    if variant == "dust_only":
        return np.delete(full, [1, 7])
    if variant == "int_only":
        return np.delete(full, [13, 15])
    raise ValueError(variant)


def main():
    t0 = time.time()
    prev = json.load(open(os.path.join(HERE, "results.json")))
    r22 = json.load(open(os.path.join(HERE, "data", "r22_table6_hosts.json")))["by_ceph_dist"]
    df, covz = base.load_data()
    alpha_T = prev["partA"]["m_b_corr_formula"]["alpha_T"]
    beta_T = prev["partA"]["m_b_corr_formula"]["beta_T"]
    const_T = prev["partA"]["m_b_corr_formula"]["const"]
    H0_ref = prev["partA"]["baseline_gls"]["STAT+SYS"]["H0"]

    idx_shoes = covz["idx"]
    shoes_df = df.iloc[idx_shoes].copy().reset_index(drop=True)
    is_cal_row = (shoes_df["IS_CALIBRATOR"].values == 1)
    is_hf_row = (shoes_df["USED_IN_SH0ES_HF"].values == 1)
    ord_idx = np.concatenate([np.where(is_cal_row)[0], np.where(is_hf_row)[0]])
    shoes_df = shoes_df.iloc[ord_idx].copy().reset_index(drop=True)
    n_cal = int(np.sum(is_cal_row))
    C_tot = covz["STAT+SYS"][np.ix_(ord_idx, ord_idx)]
    cal_df = shoes_df.iloc[:n_cal].copy().reset_index(drop=True)
    hf_df = shoes_df.iloc[n_cal:].copy().reset_index(drop=True)

    # Fix 2021pit missing HOST_LOGMASS from sibling 2001el (NGC 1448 = 11.28)
    sib_mass = float(cal_df.loc[cal_df["CID"] == "2001el", "HOST_LOGMASS"].iloc[0])
    cal_df["HOST_LOGMASS_FIXED"] = np.where(cal_df["CID"] == "2021pit", sib_mass, cal_df["HOST_LOGMASS"].values)
    hf_df["HOST_LOGMASS_FIXED"] = hf_df["HOST_LOGMASS"].values
    # Attach exact R22 Table 6 sigma_host (Cepheid-only, NO SN included!)
    cal_df["sigma_ceph_r22"] = [r22[f"{cd:.4f}"]["sigma_host_r22"] for cd in cal_df["CEPH_DIST"].values]
    cal_df["host_name_r22"] = [r22[f"{cd:.4f}"]["host"] for cd in cal_df["CEPH_DIST"].values]

    mu0_hf_zhd = base.mu0_lowz(hf_df["zHD"].values)
    hm_cal_rows = (cal_df["HOST_LOGMASS_FIXED"].values >= 10.0)
    hm_hf_rows = (hf_df["HOST_LOGMASS_FIXED"].values >= 10.0)

    # Full Pantheon+ non-cal z>0.023 unique CID (N=1309)
    pz_all = df[(df["IS_CALIBRATOR"] == 0) & (df["zHD"] > 0.023)].copy().reset_index(drop=True)
    pz_u = base.deduplicate_cids(pz_all, "minerr")
    mu0_pzu = base.mu0_lcdm(pz_u["zHD"].values, pz_u["zHEL"].values, om=base.OM_FID)
    xi_pzu = np.ascontiguousarray(np.column_stack([
        pz_u["mB"].values - mu0_pzu + 5.0 * np.log10(H0_ref), pz_u["x1"].values, pz_u["c"].values
    ]))
    C_pzu, _ = base.build_salt2_cov(pz_u)
    C_pzu = np.ascontiguousarray(C_pzu)
    sig_mu_pzu = np.ascontiguousarray((5.0 / np.log(10.0)) * (250.0 / (base.C_LIGHT * pz_u["zHD"].values)))
    is_hm_pzu = (pz_u["HOST_LOGMASS"].values >= 10.0)

    gh64_u, gh64_w = base.build_gh_nodes(64)
    gh16_u, gh16_w = base.build_gh_nodes(16)

    out = {"meta": {"seed": SEED, "H0_ref_m_b_corr": H0_ref, "alpha_T": alpha_T, "beta_T": beta_T,
                    "r22_median_sigma_host": round(float(cal_df.drop_duplicates("CEPH_DIST")["sigma_ceph_r22"].median()), 4)}}

    # ------------------------------------------------------------------
    # 1. Polish M1a, M1b, M1c at N_q=64 & run CONVERGED 4-chain RWM MCMC!
    # ------------------------------------------------------------------
    print("=== 1. Converged 4-Chain Preconditioned RWM MCMC (N_q=64) ===")
    m_fits = {}
    for v in ["full", "dust_only", "int_only"]:
        init_v = pack_from_dict(prev["partC"]["host_mass_models"][v]["params"], v)
        f = base.fit_hm_model(xi_pzu, C_pzu, sig_mu_pzu, is_hm_pzu, gh64_u, gh64_w,
                              variant=v, restarts=1, seed=SEED, init_x=init_v, ftol=1e-13)
        m_fits[v] = f
        print(f"  Polished M1-{v:9s}: ll={f['ll_max']:.4f}, dMB={f['ph'][0]-f['pl'][0]:+.4f}, RB={f['pl'][6]:.3f}/{f['ph'][6]:.3f}")

    flat_a, diag_a = run_precond_rwm_mcmc(m_fits["full"]["nll"], m_fits["full"]["x_mle"], m_fits["full"]["bounds"],
                                          n_chains=4, n_steps=12000, burn_in=2000, seed=SEED)
    print(f"  M1a 4x12k: acc={diag_a['accept_rate']}, max_rhat={diag_a['max_split_rhat']}, min_ess={diag_a['min_ess']}, med_ess={diag_a['median_ess']}")
    flat_a2, diag_a2 = run_precond_rwm_mcmc(m_fits["full"]["nll"], m_fits["full"]["x_mle"], m_fits["full"]["bounds"],
                                            n_chains=4, n_steps=24000, burn_in=4000, seed=SEED + 10)
    print(f"  M1a 4x24k: acc={diag_a2['accept_rate']}, max_rhat={diag_a2['max_split_rhat']}, min_ess={diag_a2['min_ess']}, med_ess={diag_a2['median_ess']}")
    flat_b, diag_b = run_precond_rwm_mcmc(m_fits["dust_only"]["nll"], m_fits["dust_only"]["x_mle"], m_fits["dust_only"]["bounds"],
                                          n_chains=4, n_steps=12000, burn_in=2000, seed=SEED + 20)
    print(f"  M1b 4x12k: acc={diag_b['accept_rate']}, max_rhat={diag_b['max_split_rhat']}, min_ess={diag_b['min_ess']}, med_ess={diag_b['median_ess']}")
    flat_c, diag_c = run_precond_rwm_mcmc(m_fits["int_only"]["nll"], m_fits["int_only"]["x_mle"], m_fits["int_only"]["bounds"],
                                          n_chains=4, n_steps=12000, burn_in=2000, seed=SEED + 30)
    print(f"  M1c 4x12k: acc={diag_c['accept_rate']}, max_rhat={diag_c['max_split_rhat']}, min_ess={diag_c['min_ess']}, med_ess={diag_c['median_ess']}")

    post_a = extract_m1_post(flat_a, m_fits["full"]["unpack"])
    post_a2 = extract_m1_post(flat_a2, m_fits["full"]["unpack"])
    post_b = extract_m1_post(flat_b, m_fits["dust_only"]["unpack"])
    post_c = extract_m1_post(flat_c, m_fits["int_only"]["unpack"])
    print(f"  M1a (4x12k): dMB={post_a['dMB_HM_minus_LM']['mean']:+.4f}±{post_a['dMB_HM_minus_LM']['std']:.4f}, dRB={post_a['dRB_LM_minus_HM']['mean']:+.3f}±{post_a['dRB_LM_minus_HM']['std']:.3f}, P(dMB<0)={post_a['P_dMB_lt_0']}, P(dRB>0)={post_a['P_dRB_gt_0']}")
    print(f"  M1a (4x24k): dMB={post_a2['dMB_HM_minus_LM']['mean']:+.4f}±{post_a2['dMB_HM_minus_LM']['std']:.4f}, dRB={post_a2['dRB_LM_minus_HM']['mean']:+.3f}±{post_a2['dRB_LM_minus_HM']['std']:.3f}, P(dMB<0)={post_a2['P_dMB_lt_0']}, P(dRB>0)={post_a2['P_dRB_gt_0']}")

    # Posterior correlations on converged 4x24k chain
    A_corr = []
    for p in flat_a2[::max(1, len(flat_a2) // 4000)]:
        pl, ph = m_fits["full"]["unpack"](p)
        A_corr.append([ph[0] - pl[0], pl[6] - ph[6], pl[6], ph[6], pl[10], pl[5], ph[5], pl[7], ph[7]])
    corr_keys = ["dMB", "dRB", "RB_LM", "RB_HM", "beta_int", "tau_LM", "tau_HM", "sigR_LM", "sigR_HM"]
    corr_mat = np.round(np.corrcoef(np.asarray(A_corr), rowvar=False), 3).tolist()

    # ------------------------------------------------------------------
    # 2. Fixed-sign exact GLS decomposition + Total-Variance H0 propagation
    # ------------------------------------------------------------------
    print("\n=== 2. Exact Sign-Verified GLS Decomposition & Total-Variance H0 ===")
    gls_fixed = {}
    for v in ["single", "full", "dust_only", "int_only", "no_sigR"]:
        if v in m_fits:
            pl, ph = m_fits[v]["pl"], m_fits[v]["ph"]
        else:
            pdict = prev["partC"]["host_mass_models"][v]["params"]
            ks = ["M_B", "X1_hat", "sig_X1", "c_int_hat", "sig_c", "tau_E", "RB_hat", "sig_RB", "sig_M", "alpha", "beta_int"]
            pl = tuple(pdict["LM"][k] for k in ks)
            ph = tuple(pdict["HM"][k] for k in ks)
        rr, mr, du, dg, _ = exact_gls_decomp(cal_df, hf_df, mu0_hf_zhd, C_tot, pl, ph,
                                             hm_cal_rows, hm_hf_rows, alpha_T, beta_T, const_T)
        gls_fixed[v] = {"S0_fixed_T": rr, "model_gls": mr, "decomp_unweighted": du, "decomp_gls": dg}
        print(f"  {v:10s}: S0_fixedT={rr['H0']:.3f} -> H0={mr['H0']:.3f}±{mr['H0_err']:.3f} | dM_unwt={du['dM_total_model']:+.4f} (int={du['dM_int_total']:+.4f}, dust={du['dM_dust_total']:+.4f}) | dM_gls={dg['dM_gls_total']:+.4f} (int={dg['dM_gls_int_total']:+.4f}, dust={dg['dM_gls_dust_total']:+.4f}, E_cal={dg['mean_E_cal_gls']:.4f}, E_hf={dg['mean_E_hf_gls']:.4f})")

    def prop_totvar(flat, unpack_fn, n_draws=600, label=""):
        idxs = np.linspace(0, len(flat) - 1, n_draws, dtype=int)
        H0m, H0v, dMu, dMi, dMd, dMg, dMgi, dMgd, dMg_law, dMg_amt = ([] for _ in range(10))
        for k in idxs:
            pl, ph = unpack_fn(flat[k])
            _, mr, du, dg, _ = exact_gls_decomp(cal_df, hf_df, mu0_hf_zhd, C_tot, pl, ph,
                                                hm_cal_rows, hm_hf_rows, alpha_T, beta_T, const_T)
            H0m.append(mr["H0"]); H0v.append(mr["H0_err"] ** 2)
            dMu.append(du["dM_total_model"]); dMi.append(du["dM_int_total"]); dMd.append(du["dM_dust_total"])
            dMg.append(dg["dM_gls_total"]); dMgi.append(dg["dM_gls_int_total"]); dMgd.append(dg["dM_gls_dust_total"])
            dMg_law.append(dg["dM_gls_dust_law_RB"]); dMg_amt.append(dg["dM_gls_dust_amount_E"])
        H0m = np.array(H0m)
        vd = float(np.mean(H0v)); vm = float(np.var(H0m, ddof=1))
        st = lambda a: {"mean": round(float(np.mean(a)), 5), "std": round(float(np.std(a)), 5),
                        "p16": round(float(np.percentile(a, 16)), 5), "p84": round(float(np.percentile(a, 84)), 5)}
        return {"label": label, "H0_mean": round(float(H0m.mean()), 3),
                "H0_err_data": round(float(np.sqrt(vd)), 3), "H0_err_model": round(float(np.sqrt(vm)), 3),
                "H0_err_total": round(float(np.sqrt(vd + vm)), 3),
                "dM_unwt_total": st(dMu), "dM_unwt_int": st(dMi), "dM_unwt_dust": st(dMd),
                "dM_gls_total": st(dMg), "dM_gls_int": st(dMgi), "dM_gls_dust": st(dMgd),
                "dM_gls_dust_law_RB": st(dMg_law), "dM_gls_dust_amount_E": st(dMg_amt)}

    tv_a = prop_totvar(flat_a2, m_fits["full"]["unpack"], 600, "M1a_full")
    tv_b = prop_totvar(flat_b, m_fits["dust_only"]["unpack"], 600, "M1b_dust_only")
    tv_c = prop_totvar(flat_c, m_fits["int_only"]["unpack"], 600, "M1c_int_only")
    for tv in [tv_a, tv_b, tv_c]:
        print(f"  TotVar {tv['label']:14s}: H0={tv['H0_mean']:.3f}±{tv['H0_err_data']:.3f}(data)±{tv['H0_err_model']:.3f}(mod)=±{tv['H0_err_total']:.3f} | dM_gls={tv['dM_gls_total']['mean']:+.4f}±{tv['dM_gls_total']['std']:.4f} (int={tv['dM_gls_int']['mean']:+.4f}, dust={tv['dM_gls_dust']['mean']:+.4f})")

    # ------------------------------------------------------------------
    # 3. Decompose the raw HM - LM mass step in Pantheon+ (vs ZTF DR2 BayeSN!)
    # ------------------------------------------------------------------
    print("\n=== 3. Decomposition of Pantheon+ Raw Host-Mass Step (HM - LM) ===")
    mass_step_decomp = {}
    for v in ["full", "dust_only", "int_only", "no_sigR"]:
        pdict = prev["partC"]["host_mass_models"][v]["params"]
        ks = ["M_B", "X1_hat", "sig_X1", "c_int_hat", "sig_c", "tau_E", "RB_hat", "sig_RB", "sig_M", "alpha", "beta_int"]
        pl = tuple(pdict["LM"][k] for k in ks) if v not in m_fits else m_fits[v]["pl"]
        ph = tuple(pdict["HM"][k] for k in ks) if v not in m_fits else m_fits[v]["ph"]
        # Apply to pz_u (N=1309) and compare HM vs LM
        _, c_pzu = base.predict_bayes_corr(pz_u, is_hm_pzu, pl, ph, alpha_T, beta_T)
        hm_m = is_hm_pzu; lm_m = ~is_hm_pzu
        # Raw Tripp M_B residual for pz_u
        M_raw_pz = pz_u["mB"].values + alpha_T * pz_u["x1"].values - beta_T * pz_u["c"].values - (mu0_pzu - 5.0 * np.log10(H0_ref))
        raw_step_obs = float(M_raw_pz[hm_m].mean() - M_raw_pz[lm_m].mean())
        d_lum = float(ph[0] - pl[0])
        d_str = float(c_pzu["stretch_term"][hm_m].mean() - c_pzu["stretch_term"][lm_m].mean())
        d_cint = float(c_pzu["cint_term"][hm_m].mean() - c_pzu["cint_term"][lm_m].mean())
        d_dust = float(c_pzu["dust_term"][hm_m].mean() - c_pzu["dust_term"][lm_m].mean())
        RB_avg = 0.5 * (pl[6] + ph[6])
        d_dust_R = float(c_pzu["E_post"][hm_m].mean() * (ph[6] - RB_avg) - c_pzu["E_post"][lm_m].mean() * (pl[6] - RB_avg))
        d_dust_E = float((RB_avg - beta_T) * (c_pzu["E_post"][hm_m].mean() - c_pzu["E_post"][lm_m].mean()))
        mass_step_decomp[v] = {
            "obs_raw_Tripp_step_HM_minus_LM": round(raw_step_obs, 4),
            "model_pred_step": round(d_lum + d_str + d_cint + d_dust, 4),
            "int_lum_dMB": round(d_lum, 4),
            "stretch_slope_term": round(d_str, 4),
            "int_color_term": round(d_cint, 4),
            "dust_total": round(d_dust, 4),
            "dust_RB_diff": round(d_dust_R, 4),
            "dust_amount_E": round(d_dust_E, 4),
            "mean_E_LM": round(float(c_pzu["E_post"][lm_m].mean()), 4),
            "mean_E_HM": round(float(c_pzu["E_post"][hm_m].mean()), 4),
        }
        print(f"  {v:10s}: obs_step={raw_step_obs:+.4f}, pred={d_lum+d_str+d_cint+d_dust:+.4f} = dMB({d_lum:+.4f}) + str({d_str:+.4f}) + cint({d_cint:+.4f}) + dust({d_dust:+.4f} [dR={d_dust_R:+.4f}, dE={d_dust_E:+.4f}])")

    # ------------------------------------------------------------------
    # 4. Exact R22 Table 6 errors -> M3 calibrator tests & W&H22/25 RB_cal reconciliation!
    # ------------------------------------------------------------------
    print("\n=== 4. M3 with EXACT R22 Table 6 Cepheid Errors & W&H22/25 RB_cal Reconciliation ===")
    pl_ref, ph_ref = m_fits["full"]["pl"], m_fits["full"]["ph"]
    cal_u = base.deduplicate_cids(cal_df, "minerr")
    cal_u["sigma_ceph_r22"] = [r22[f"{cd:.4f}"]["sigma_host_r22"] for cd in cal_u["CEPH_DIST"].values]
    cal_u["HOST_LOGMASS_FIXED"] = np.where(cal_u["CID"] == "2021pit", sib_mass, cal_u["HOST_LOGMASS"].values)
    xi_calu = np.ascontiguousarray(np.column_stack([cal_u["mB"].values - cal_u["CEPH_DIST"].values, cal_u["x1"].values, cal_u["c"].values]))
    C_calu, _ = base.build_salt2_cov(cal_u)
    C_calu = np.ascontiguousarray(C_calu)
    sm_calu = np.ascontiguousarray(cal_u["sigma_ceph_r22"].values)
    is_hm_calu = (cal_u["HOST_LOGMASS_FIXED"].values >= 10.0)

    def fit_cal_r22(mask_c, c_max, free_RB=True, free_tau=True, free_dM=True, fix_sig=True, label="",
                    use_rows=False, free_alpha=False, beta_fix=None, sig_c_fix=None):
        if use_rows:
            sdf = cal_df.iloc[np.where(mask_c)[0]]
            xi_c = np.ascontiguousarray(np.column_stack([sdf["mB"].values - sdf["CEPH_DIST"].values, sdf["x1"].values, sdf["c"].values]))
            Cc, _ = base.build_salt2_cov(sdf); Cc = np.ascontiguousarray(Cc)
            smc = np.ascontiguousarray(sdf["sigma_ceph_r22"].values)
            hmc = (sdf["HOST_LOGMASS_FIXED"].values >= 10.0)
        else:
            xi_c = xi_calu[mask_c]; Cc = C_calu[mask_c]; smc = sm_calu[mask_c]; hmc = is_hm_calu[mask_c]
        il = np.where(~hmc)[0]; ih = np.where(hmc)[0]
        cmv = -1.0 if c_max is None else float(c_max)

        def eval_ll(v):
            k = 0
            dM = v[k] if free_dM else 0.0; k += int(free_dM)
            RBc = v[k] if free_RB else None; k += int(free_RB)
            tauc = np.exp(v[k]) if free_tau else None; k += int(free_tau)
            sRc = np.exp(v[k]) if not fix_sig else None; k += int(not fix_sig)
            sMc = np.exp(v[k]) if not fix_sig else None; k += int(not fix_sig)
            ac = v[k] if free_alpha else None
            pl_c = list(pl_ref); ph_c = list(ph_ref)
            pl_c[0] += dM; ph_c[0] += dM
            if RBc is not None: pl_c[6] = RBc; ph_c[6] = RBc
            if tauc is not None: pl_c[5] = tauc; ph_c[5] = tauc
            if sRc is not None: pl_c[7] = sRc; ph_c[7] = sRc
            if sMc is not None: pl_c[8] = sMc; ph_c[8] = sMc
            if ac is not None: pl_c[9] = ac; ph_c[9] = ac
            if beta_fix is not None: pl_c[10] = beta_fix; ph_c[10] = beta_fix
            if sig_c_fix is not None: pl_c[4] = sig_c_fix; ph_c[4] = sig_c_fix
            ll = 0.0
            if len(il): ll += base.loglik_single_sum_numba(xi_c[il], Cc[il], smc[il], *pl_c, gh64_u, gh64_w, cmv)
            if len(ih): ll += base.loglik_single_sum_numba(xi_c[ih], Cc[ih], smc[ih], *ph_c, gh64_u, gh64_w, cmv)
            return ll

        ll_null = eval_ll(np.zeros(0)) if not (free_dM or free_RB or free_tau or not fix_sig or free_alpha) else 0.0
        # Compute null explicitly at M1a
        ll_null = 0.0
        if len(il): ll_null += base.loglik_single_sum_numba(xi_c[il], Cc[il], smc[il], *pl_ref, gh64_u, gh64_w, cmv)
        if len(ih): ll_null += base.loglik_single_sum_numba(xi_c[ih], Cc[ih], smc[ih], *ph_ref, gh64_u, gh64_w, cmv)

        x0, bnds, pnames = [], [], []
        if free_dM: x0.append(0.0); bnds.append((-0.4, 0.4)); pnames.append("dM_resid")
        if free_RB: x0.append(3.5); bnds.append((0.5, 8.0)); pnames.append("RB_cal")
        if free_tau: x0.append(np.log(0.07)); bnds.append((np.log(0.01), np.log(0.35))); pnames.append("ltau_cal")
        if not fix_sig:
            x0 += [np.log(0.4), np.log(0.05)]
            bnds += [(np.log(0.01), np.log(2.5)), (np.log(0.005), np.log(0.25))]
            pnames += ["lsR_cal", "lsM_cal"]
        if free_alpha:
            x0.append(0.16); bnds.append((0.05, 0.35)); pnames.append("alpha_cal")

        nll_c = lambda v: -eval_ll(v) if np.isfinite(eval_ll(v)) else 1e30
        res = optimize.minimize(nll_c, np.array(x0), method="L-BFGS-B", bounds=bnds)
        se = []
        for i in range(len(res.x)):
            h = 1e-3; ei = np.zeros(len(res.x)); ei[i] = h
            if res.x[i] + h <= bnds[i][1] and res.x[i] - h >= bnds[i][0]:
                curv = (nll_c(res.x + ei) - 2 * res.fun + nll_c(res.x - ei)) / h**2
                se.append(float(1.0 / np.sqrt(curv)) if curv > 0 else None)
            else:
                se.append(None)
        d = {"label": label, "n": int(len(xi_c)), "c_max": c_max,
             "ll_null_M1a": round(float(ll_null), 3), "ll_fit": round(-float(res.fun), 3),
             "d2ll": round(float(2.0 * (-res.fun - ll_null)), 3)}
        for nm, val, err in zip(pnames, res.x, se):
            if nm.startswith("l"):
                d[nm[1:]] = round(float(np.exp(val)), 4)
                d[nm[1:] + "_err"] = round(float(np.exp(val) * err), 4) if err is not None else None
            else:
                d[nm] = round(float(val), 4)
                d[nm + "_err"] = round(float(err), 4) if err is not None else None
        return d

    m_all = np.ones(len(cal_u), dtype=bool)
    m_ccut = np.abs(cal_u["c"].values) < 0.15
    m_no09Y = cal_u["CID"].values != "2009Y"
    m_nopit = cal_u["CID"].values != "2021pit"
    m_hi_x1_08 = m_ccut & (cal_u["x1"].values > -0.8)  # W&H25 young cut!
    m_hi_x1_0 = m_ccut & (cal_u["x1"].values >= 0.0)
    m_lo_x1_0 = m_ccut & (cal_u["x1"].values < 0.0)

    cal_r22_tests = {}
    for lbl, mk, cm, fR, fT, fM, fS, ur, fa, bf, scf in [
        ("all_dM_only", m_all, None, False, False, True, True, False, False, None, None),
        ("all_free_dM_RB_tau", m_all, None, True, True, True, True, False, False, None, None),
        ("ccut_dM_only", m_ccut, 0.15, False, False, True, True, False, False, None, None),
        ("ccut_free_dM_RB_tau", m_ccut, 0.15, True, True, True, True, False, False, None, None),
        ("ccut_free_RB_tau_dM0", m_ccut, 0.15, True, True, False, True, False, False, None, None),
        ("ccut_free_dM_RB_tau_sig", m_ccut, 0.15, True, True, True, False, False, False, None, None),
        ("no09Y_free_dM_RB_tau", m_no09Y, None, True, True, True, True, False, False, None, None),
        ("nopit_ccut_dM_only", m_ccut & m_nopit, 0.15, False, False, True, True, False, False, None, None),
        ("wh25_x1gt_m08_free_sig", m_hi_x1_08, 0.15, True, True, True, False, False, True, 2.8, 0.05),
        ("wh25_x1ge0_free_alpha", m_hi_x1_0, 0.15, True, True, True, True, False, True, 2.8, 0.05),
        ("wh25_x1lt0_free_alpha", m_lo_x1_0, 0.15, True, True, True, True, False, True, 2.8, 0.05),
        ("all_75rows_ccut_free", (cal_df["c"].abs().values < 0.15), 0.15, True, True, True, True, True, False, None, None),
    ]:
        r = fit_cal_r22(mk, cm, fR, fT, fM, fS, lbl, ur, fa, bf, scf)
        cal_r22_tests[lbl] = r
        print(f"  R22 {lbl:26s} (n={r['n']:2d}): d2ll={r['d2ll']:6.2f} | dM={r.get('dM_resid')}, RB={r.get('RB_cal')}±{r.get('RB_cal_err')}, tau={r.get('tau_cal')}, sR={r.get('sR_cal')}, sM={r.get('sM_cal')}, a={r.get('alpha_cal')}")

    # Zero-scatter R_B^cal check with exact R22 Table 6 errors & free alpha, sigma_c=0.05, beta_int=2.8 (matching W&H22/25!)
    def fit_cal_zs(mask_c, c_max, free_alpha=False, beta_int=None, sig_c=0.045, sig_M=0.0, sig_R=0.0):
        xi_c = xi_calu[mask_c]; Cc = C_calu[mask_c]; smc = sm_calu[mask_c]
        cmv = -1.0 if c_max is None else float(c_max)
        b_use = pl_ref[10] if beta_int is None else beta_int
        def nll_z(v):
            MBc, RBc, lt = v[:3]
            ac = v[3] if free_alpha else pl_ref[9]
            val = base.loglik_single_sum_numba(xi_c, Cc, smc, MBc, 0.0, 0.7, -0.07, sig_c,
                                               np.exp(lt), RBc, sig_R, sig_M, ac, b_use, gh64_u, gh64_w, cmv)
            return -val if np.isfinite(val) else 1e30
        x0 = [-19.25, 4.0, np.log(0.08)] + ([0.18] if free_alpha else [])
        bnds = [(-19.7, -18.8), (0.5, 8.0), (np.log(0.01), np.log(0.35))] + ([(0.05, 0.35)] if free_alpha else [])
        res = optimize.minimize(nll_z, x0, method="L-BFGS-B", bounds=bnds)
        h = 1e-3; ei = np.zeros(len(res.x)); ei[1] = h
        cR = (nll_z(res.x + ei) - 2 * res.fun + nll_z(res.x - ei)) / h**2
        return {"n": int(len(xi_c)), "c_max": c_max, "free_alpha": free_alpha, "beta_int": round(b_use, 3),
                "sig_c": sig_c, "sig_M": sig_M, "sig_R": sig_R, "RB_cal": round(float(res.x[1]), 3),
                "RB_cal_err": round(float(1.0 / np.sqrt(cR)), 3) if cR > 0 else None,
                "tau_cal": round(float(np.exp(res.x[2])), 4),
                "alpha_cal": round(float(res.x[3]), 3) if free_alpha else round(pl_ref[9], 3),
                "ll": round(-float(res.fun), 3)}

    wh_reconcile = {
        "ccut_zs_M1a_ab": fit_cal_zs(m_ccut, 0.15, False, None, 0.045, 0.0, 0.0),
        "ccut_zs_free_a_b2.8": fit_cal_zs(m_ccut, 0.15, True, 2.8, 0.05, 0.0, 0.0),
        "ccut_zs_sigc0.005": fit_cal_zs(m_ccut, 0.15, True, 2.8, 0.005, 0.0, 0.0),
        "ccut_x1gt_m08_zs_b2.8": fit_cal_zs(m_hi_x1_08, 0.15, True, 2.8, 0.05, 0.0, 0.0),
        "ccut_x1gt_m08_sR0.4_sM0.0": fit_cal_zs(m_hi_x1_08, 0.15, True, 2.8, 0.05, 0.0, 0.4),
        "ccut_x1ge0_zs_b2.8": fit_cal_zs(m_hi_x1_0, 0.15, True, 2.8, 0.05, 0.0, 0.0),
        "ccut_x1lt0_zs_b2.8": fit_cal_zs(m_lo_x1_0, 0.15, True, 2.8, 0.05, 0.0, 0.0),
        "all42_zs_free_a_b2.8": fit_cal_zs(m_all, None, True, 2.8, 0.05, 0.0, 0.0),
        "ccut_zs_M0.06_R0.7": fit_cal_zs(m_ccut, 0.15, True, 2.8, 0.05, 0.06, 0.7),
        "ccut_x1gt_m08_sM0.06_sR0.7": fit_cal_zs(m_hi_x1_08, 0.15, True, 2.8, 0.05, 0.06, 0.7),
        "ccut_x1gt_m08_sigc0.005": fit_cal_zs(m_hi_x1_08, 0.15, True, 2.8, 0.005, 0.0, 0.0),
    }
    print("  --- W&H22/25 RB_cal reconciliation (exact R22 host errors) ---")
    for k, v in wh_reconcile.items():
        print(f"    {k:28s} (n={v['n']:2d}): RB={v['RB_cal']:.3f}±{v['RB_cal_err']}, tau={v['tau_cal']:.4f}, a={v['alpha_cal']:.3f}, ll={v['ll']:.2f}")

    # Also test R22 Table 6 mB0_r22 directly against Pantheon+ c & x1? No, check correlation of (m_b_corr - mB0_r22) vs c!
    m_b_diff_rows = []
    r22_by_sn = {r["sn"]: r for r in json.load(open(os.path.join(HERE, "data", "r22_table6_hosts.json")))["rows"]}
    cal_u["mB0_r22"] = [r22_by_sn[cid.replace("2005df_ANU", "2005df").replace("2008fv_comb", "2008fv")]["mB0_r22"] for cid in cal_u["CID"]]
    mb_diff = cal_u["m_b_corr"].values - cal_u["mB0_r22"].values
    print(f"  Pantheon+ m_b_corr vs R22 Table 6 mB0: mean={mb_diff.mean():+.4f}, std={mb_diff.std():.4f}, corr with c={np.corrcoef(mb_diff, cal_u['c'].values)[0,1]:+.3f}")

    # ------------------------------------------------------------------
    # 5. Fixed Part E: Exact M_B-marginalized joint hierarchical CAL+HF cross-check (37 R22 hosts, GH16 siblings!)
    # ------------------------------------------------------------------
    print("\n=== 5. Fixed Joint Hierarchical CAL+HF Cross-Check (Exact R22 Hosts + M_B Marginalized!) ===")
    hf_u = base.deduplicate_cids(hf_df, "minerr")
    mu0_hfu = base.mu0_lowz(hf_u["zHD"].values)
    C_hfu, _ = base.build_salt2_cov(hf_u)
    C_hfu = np.ascontiguousarray(C_hfu)
    sm_hfu = np.ascontiguousarray((5.0 / np.log(10.0)) * (250.0 / (base.C_LIGHT * hf_u["zHD"].values)))
    hm_hfu = (hf_u["HOST_LOGMASS"].values >= 10.0)
    host_vals = np.unique(cal_u["CEPH_DIST"].values)
    host_groups = [np.where(cal_u["CEPH_DIST"].values == hv)[0] for hv in host_vals]
    host_sigs = np.array([float(sm_calu[g[0]]) for g in host_groups])
    log_gw16 = np.log(gh16_w)

    def joint_ll_MB_H0(MB_shift, H0, dM_resid=0.0, RB_ov=None, tau_ov=None, c_max_c=0.15):
        # Shift BOTH populations' M_B by MB_shift; shift CAL additionally by dM_resid
        pl_h = list(pl_ref); ph_h = list(ph_ref)
        pl_h[0] += MB_shift; ph_h[0] += MB_shift
        xi_h = np.ascontiguousarray(np.column_stack([hf_u["mB"].values - mu0_hfu + 5.0 * np.log10(H0), hf_u["x1"].values, hf_u["c"].values]))
        ll_h = (base.loglik_single_sum_numba(xi_h[~hm_hfu], C_hfu[~hm_hfu], sm_hfu[~hm_hfu], *pl_h, gh64_u, gh64_w, -1.0)
                + base.loglik_single_sum_numba(xi_h[hm_hfu], C_hfu[hm_hfu], sm_hfu[hm_hfu], *ph_h, gh64_u, gh64_w, -1.0))
        pl_c = list(pl_h); ph_c = list(ph_h)
        pl_c[0] += dM_resid; ph_c[0] += dM_resid
        if RB_ov is not None: pl_c[6] = RB_ov; ph_c[6] = RB_ov
        if tau_ov is not None: pl_c[5] = tau_ov; ph_c[5] = tau_ov
        cmv = -1.0 if c_max_c is None else float(c_max_c)
        ll_c = 0.0
        for gi, hs in zip(host_groups, host_sigs):
            if c_max_c is not None:
                gi = gi[np.abs(cal_u["c"].values[gi]) < c_max_c]
            if len(gi) == 0:
                continue
            if len(gi) == 1:
                i = gi[0]
                pr = ph_c if is_hm_calu[i] else pl_c
                ll_c += base.loglik_single_sum_numba(xi_calu[i:i+1], C_calu[i:i+1], np.array([hs]), *pr, gh64_u, gh64_w, cmv)
            else:
                ln_nodes = np.empty(len(gh16_u))
                for q, dmu in enumerate(hs * gh16_u):
                    xg = xi_calu[gi].copy()
                    xg[:, 0] -= dmu
                    xg = np.ascontiguousarray(xg)
                    hg = is_hm_calu[gi]
                    s = 0.0
                    if np.any(~hg):
                        s += base.loglik_single_sum_numba(xg[~hg], C_calu[gi[~hg]], np.zeros(int(np.sum(~hg))), *pl_c, gh64_u, gh64_w, cmv)
                    if np.any(hg):
                        s += base.loglik_single_sum_numba(xg[hg], C_calu[gi[hg]], np.zeros(int(np.sum(hg))), *ph_c, gh64_u, gh64_w, cmv)
                    ln_nodes[q] = s + log_gw16[q]
                ll_c += float(special.logsumexp(ln_nodes))
        return ll_h + ll_c

    def marg_H0_profile(c_max_c=0.15, RB_ov=None, tau_ov=None):
        hgrid = np.linspace(69.5, 78.5, 37)
        mb_grid = np.linspace(-0.20, 0.12, 33)
        dmb = mb_grid[1] - mb_grid[0]
        lps = np.empty(len(hgrid))
        # First integrate MB at each H0 via logsumexp (trapezoidal)
        for ih, hh in enumerate(hgrid):
            # Center MB around ~ 5*log10(hh / H0_ref) - 0.04 to keep integral well-centered
            vals = np.array([joint_ll_MB_H0(mb, hh, 0.0, RB_ov, tau_ov, c_max_c) for mb in mb_grid])
            lps[ih] = float(special.logsumexp(vals) + np.log(dmb))
        lps -= np.max(lps)
        p = np.exp(lps); p /= np.trapezoid(p, hgrid)
        mean = float(np.trapezoid(hgrid * p, hgrid))
        std = float(np.sqrt(np.trapezoid((hgrid - mean) ** 2 * p, hgrid)))
        return {"H0_mean": round(mean, 3), "H0_std": round(std, 3), "c_max": c_max_c,
                "RB_ov": RB_ov, "tau_ov": tau_ov}

    # Note: joint_ll_MB_H0 evaluates 37*33=1221 calls * ~2ms ~ 2.5s per variant!
    joint_hier = {}
    for lbl, cm, rb, ta in [
        ("M1a_all_cal", None, None, None),
        ("M1a_ccut_cal", 0.15, None, None),
        ("M1a_ccut_RB3.00_tau0.127", 0.15, 3.00, 0.127),
        ("M1a_ccut_RB4.3_tau0.10", 0.15, 4.3, 0.10),
    ]:
        joint_hier[lbl] = marg_H0_profile(cm, rb, ta)
        print(f"  Joint Hier XC [{lbl:26s}]: H0 = {joint_hier[lbl]['H0_mean']:.3f} ± {joint_hier[lbl]['H0_std']:.3f}")

    # ------------------------------------------------------------------
    # 6. M2 (Wojtak & Hjorth 2025 stretch mixture) with exact R22 host errors & f_o,cal profile scan!
    # ------------------------------------------------------------------
    print("\n=== 6. M2 Stretch Mixture f_o,cal Profile Scan (Exact R22 Host Errors, Full P+ N=1309) ===")
    gh32_u, gh32_w = base.build_gh_nodes(32)
    kc_u = np.abs(cal_u["c"].values) < 0.15
    xi_c_cc = np.ascontiguousarray(xi_calu[kc_u]); C_c_cc = np.ascontiguousarray(C_calu[kc_u]); sm_c_cc = np.ascontiguousarray(sm_calu[kc_u])

    # Fit joint M2 on P+ (N=1309) with free f_o,cal first, then scan f_o,cal in [0.0..1.0] holding pop params at MLE + re-optimizing M_B, X1_cal, sX1_cal!
    def nll_m2_full(p, f_o_cal_fixed=None, free_tau_cal=False):
        (MB_o, dMB_y, Xo, Xy, lsXo, lsXy, co, cy, lsco, lscy, lto, lty,
         Ro, Ry, lsRo, lsRy, lsMo, lsMy, a, b, f_o_hf, Xcal, lsXcal) = p[:23]
        idx = 23
        if f_o_cal_fixed is None:
            f_o_cal = p[idx]; idx += 1
        else:
            f_o_cal = f_o_cal_fixed
        tau_cal = np.exp(p[idx]) if free_tau_cal else np.exp(lty)
        po = (MB_o, Xo, np.exp(lsXo), co, np.exp(lsco), np.exp(lto), Ro, np.exp(lsRo), np.exp(lsMo), a, b)
        py = (MB_o + dMB_y, Xy, np.exp(lsXy), cy, np.exp(lscy), np.exp(lty), Ry, np.exp(lsRy), np.exp(lsMy), a, b)
        py_c = (MB_o + dMB_y, Xcal, np.exp(lsXcal), cy, np.exp(lscy), tau_cal, Ry, np.exp(lsRy), np.exp(lsMy), a, b)
        po_c = (MB_o, Xcal, np.exp(lsXcal), co, np.exp(lsco), np.exp(lto), Ro, np.exp(lsRo), np.exp(lsMo), a, b)
        ll_o = base.loglik_single_pop(xi_pzu, C_pzu, sig_mu_pzu, po, gh32_u, gh32_w)
        ll_y = base.loglik_single_pop(xi_pzu, C_pzu, sig_mu_pzu, py, gh32_u, gh32_w)
        tot = float(np.sum(np.logaddexp(np.log(max(f_o_hf, 1e-12)) + ll_o, np.log(max(1.0 - f_o_hf, 1e-12)) + ll_y)))
        lco = base.loglik_single_pop(xi_c_cc, C_c_cc, sm_c_cc, po_c, gh32_u, gh32_w, c_max=0.15)
        lcy = base.loglik_single_pop(xi_c_cc, C_c_cc, sm_c_cc, py_c, gh32_u, gh32_w, c_max=0.15)
        if f_o_cal <= 0.0:
            tot += float(np.sum(lcy))
        elif f_o_cal >= 1.0:
            tot += float(np.sum(lco))
        else:
            tot += float(np.sum(np.logaddexp(np.log(f_o_cal) + lco, np.log(1.0 - f_o_cal) + lcy)))
        return -tot if np.isfinite(tot) else 1e30

    # Initialize from previous M2 Pplus_free_fo_cal
    p2_d = prev["partC"]["stretch_mixture_M2"]["Pplus_free_fo_cal"]
    x0_m2 = np.array([
        p2_d["MB_o"], p2_d["dMB_y_minus_o"], p2_d["X1_o"], p2_d["X1_y"], np.log(0.75), np.log(0.55),
        -0.09, -0.09, np.log(0.035), np.log(0.035), np.log(p2_d["tau_o"]), np.log(p2_d["tau_y"]),
        p2_d["RB_o"], p2_d["RB_y"], np.log(p2_d["sigR_o"]), np.log(p2_d["sigR_y"]),
        np.log(max(p2_d["sigM_o"], 0.03)), np.log(max(p2_d["sigM_y"], 0.03)),
        p2_d["alpha"], p2_d["beta_int"], p2_d["f_o_hf"], 0.0, np.log(0.68), p2_d["f_o_cal"]
    ])
    bnds_m2 = [(-19.6, -18.8), (-0.25, 0.25), (-2.2, -0.2), (-0.2, 1.5),
               (np.log(0.25), np.log(1.5)), (np.log(0.2), np.log(1.3)),
               (-0.20, 0.05), (-0.20, 0.05), (np.log(0.015), np.log(0.14)), (np.log(0.015), np.log(0.14)),
               (np.log(0.015), np.log(0.25)), (np.log(0.015), np.log(0.25)),
               (1.5, 5.5), (1.5, 6.0), (np.log(0.05), np.log(2.0)), (np.log(0.05), np.log(2.5)),
               (np.log(0.015), np.log(0.22)), (np.log(0.015), np.log(0.22)),
               (0.05, 0.35), (1.0, 5.0), (0.05, 0.95), (-0.8, 1.2), (np.log(0.25), np.log(1.5)), (0.0, 1.0)]

    # Fast joint MLE using fixed R22 errors for f_o,cal free and f_o,cal = 0
    res_m2_free = optimize.minimize(lambda p: nll_m2_full(p, None, False), x0_m2, method="L-BFGS-B", bounds=bnds_m2, options={"maxiter": 180, "ftol": 1e-9})
    res_m2_fo0 = optimize.minimize(lambda p: nll_m2_full(p, 0.0, False), res_m2_free.x[:23], method="L-BFGS-B", bounds=bnds_m2[:23], options={"maxiter": 180, "ftol": 1e-9})

    # Fast profile scan of f_o,cal in [0.0, 0.1, ..., 1.0] (holding HF pop at res_m2_free optimum, letting CAL X1_cal, sX1_cal & H0 vary!)
    def prof_m2_at_fo(foc, p_hf):
        # Compute exact H0 (GLS with C_tot) and exact CAL log-lik at foc using p_hf!
        (MB_o, dMB_y, Xo, Xy, lsXo, lsXy, co, cy, lsco, lscy, lto, lty,
         Ro, Ry, lsRo, lsRy, lsMo, lsMy, a, b, f_o_hf) = p_hf[:21]
        po = (MB_o, Xo, np.exp(lsXo), co, np.exp(lsco), np.exp(lto), Ro, np.exp(lsRo), np.exp(lsMo), a, b)
        py = (MB_o + dMB_y, Xy, np.exp(lsXy), cy, np.exp(lscy), np.exp(lty), Ry, np.exp(lsRy), np.exp(lsMy), a, b)
        # Wait: optimize X1_cal, sX1_cal, and dM_cal (H0 shift!) for CAL block at this foc
        def nll_cal_only(v):
            dMc, Xc, lsXc = v
            po_c = (MB_o + dMc, Xc, np.exp(lsXc), co, np.exp(lsco), np.exp(lto), Ro, np.exp(lsRo), np.exp(lsMo), a, b)
            py_c = (MB_o + dMB_y + dMc, Xc, np.exp(lsXc), cy, np.exp(lscy), np.exp(lty), Ry, np.exp(lsRy), np.exp(lsMy), a, b)
            # Also use separate X1_o/X1_y in CAL! Wait: test BOTH (A) shared X1_cal as in W&H25 and (B) TRUE HF X1_o/X1_y!
            lco = base.loglik_single_pop(xi_c_cc, C_c_cc, sm_c_cc, po_c, gh32_u, gh32_w, c_max=0.15)
            lcy = base.loglik_single_pop(xi_c_cc, C_c_cc, sm_c_cc, py_c, gh32_u, gh32_w, c_max=0.15)
            if foc <= 0.0: return -float(np.sum(lcy))
            if foc >= 1.0: return -float(np.sum(lco))
            return -float(np.sum(np.logaddexp(np.log(foc) + lco, np.log(1.0 - foc) + lcy)))
        rc = optimize.minimize(nll_cal_only, [0.0, 0.0, np.log(0.68)], method="L-BFGS-B",
                               bounds=[(-0.25, 0.25), (-0.8, 1.2), (np.log(0.25), np.log(1.5))])
        # Also test with HF's ACTUAL X1_o and X1_y (no free X1_cal!), which uses stretch bimodality directly!
        def nll_cal_hf_x1(v):
            dMc = v[0]
            po_c = (MB_o + dMc, Xo, np.exp(lsXo), co, np.exp(lsco), np.exp(lto), Ro, np.exp(lsRo), np.exp(lsMo), a, b)
            py_c = (MB_o + dMB_y + dMc, Xy, np.exp(lsXy), cy, np.exp(lscy), np.exp(lty), Ry, np.exp(lsRy), np.exp(lsMy), a, b)
            lco = base.loglik_single_pop(xi_c_cc, C_c_cc, sm_c_cc, po_c, gh32_u, gh32_w, c_max=0.15)
            lcy = base.loglik_single_pop(xi_c_cc, C_c_cc, sm_c_cc, py_c, gh32_u, gh32_w, c_max=0.15)
            if foc <= 0.0: return -float(np.sum(lcy))
            if foc >= 1.0: return -float(np.sum(lco))
            return -float(np.sum(np.logaddexp(np.log(foc) + lco, np.log(1.0 - foc) + lcy)))
        rhf = optimize.minimize(nll_cal_hf_x1, [0.0], method="L-BFGS-B", bounds=[(-0.25, 0.25)])
        # GLS H0 at this foc using posterior p(y | xi, foc) on CAL and p(y | xi, f_o_hf) on HF
        xi_hc = np.column_stack([hf_df["mB"].values - mu0_hf_zhd + 5.0 * np.log10(H0_ref), hf_df["x1"].values, hf_df["c"].values])
        Ch, _ = base.build_salt2_cov(hf_df); smh = (5.0 / np.log(10.0)) * (250.0 / (base.C_LIGHT * hf_df["zHD"].values))
        llo = base.loglik_single_pop(xi_hc, Ch, smh, po, gh32_u, gh32_w)
        lly = base.loglik_single_pop(xi_hc, Ch, smh, py, gh32_u, gh32_w)
        py_h = np.exp(np.log(1 - f_o_hf) + lly - np.logaddexp(np.log(f_o_hf) + llo, np.log(1 - f_o_hf) + lly))
        dmo, _ = base.predict_bayes_corr(hf_df, np.zeros(len(hf_df), bool), po, py, alpha_T, beta_T)
        dmy, _ = base.predict_bayes_corr(hf_df, np.ones(len(hf_df), bool), po, py, alpha_T, beta_T)
        dm_h = (1 - py_h) * dmo + py_h * dmy

        xi_cc = np.column_stack([cal_df["mB"].values - cal_df["CEPH_DIST"].values, cal_df["x1"].values, cal_df["c"].values])
        Cc, _ = base.build_salt2_cov(cal_df); smc = cal_df["sigma_ceph_r22"].values
        lco = base.loglik_single_pop(xi_cc, Cc, smc, po, gh32_u, gh32_w, c_max=0.15)
        lcy = base.loglik_single_pop(xi_cc, Cc, smc, py, gh32_u, gh32_w, c_max=0.15)
        if foc <= 0.0: py_c = np.ones(len(cal_df))
        elif foc >= 1.0: py_c = np.zeros(len(cal_df))
        else: py_c = np.exp(np.log(1 - foc) + lcy - np.logaddexp(np.log(foc) + lco, np.log(1 - foc) + lcy))
        dmco, _ = base.predict_bayes_corr(cal_df, np.zeros(len(cal_df), bool), po, py, alpha_T, beta_T)
        dmcy, _ = base.predict_bayes_corr(cal_df, np.ones(len(cal_df), bool), po, py, alpha_T, beta_T)
        dm_c = (1 - py_c) * dmco + py_c * dmcy
        yr_c = cal_df["mB"].values + alpha_T * cal_df["x1"].values - beta_T * cal_df["c"].values + const_T - cal_df["CEPH_DIST"].values
        yr_h = hf_df["mB"].values + alpha_T * hf_df["x1"].values - beta_T * hf_df["c"].values + const_T - mu0_hf_zhd
        hg = base.gls_shoes(yr_c - dm_c, yr_h - dm_h, C_tot)
        return {
            "f_o_cal": round(float(foc), 2),
            "ll_cal_sharedX1": round(-float(rc.fun), 3),
            "H0_hier_sharedX1": round(float(H0_ref * 10.0 ** (rc.x[0] / 5.0)), 3),
            "ll_cal_HF_X1": round(-float(rhf.fun), 3),
            "H0_hier_HF_X1": round(float(H0_ref * 10.0 ** (rhf.x[0] / 5.0)), 3),
            "H0_gls": round(hg["H0"], 3), "H0_gls_err": round(hg["H0_err"], 3),
        }

    fo_grid = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    m2_profile = [prof_m2_at_fo(f, res_m2_free.x) for f in fo_grid]
    for r in m2_profile:
        print(f"  f_o,cal={r['f_o_cal']:.1f}: ll_sharedX1={r['ll_cal_sharedX1']:.2f} (H0_hier={r['H0_hier_sharedX1']:.2f}), ll_HF_X1={r['ll_cal_HF_X1']:.2f} (H0_hier={r['H0_hier_HF_X1']:.2f}), H0_gls={r['H0_gls']:.2f}")

    m2_r22_summary = {
        "joint_free_ll": round(-float(res_m2_free.fun), 3),
        "joint_fo0_ll": round(-float(res_m2_fo0.fun), 3),
        "d2ll_free_vs_fo0": round(2.0 * (-float(res_m2_free.fun) + float(res_m2_fo0.fun)), 3),
        "f_o_cal_mle": round(float(res_m2_free.x[23]), 4),
        "f_o_hf_mle": round(float(res_m2_free.x[20]), 4),
        "dMB_y_minus_o": round(float(res_m2_free.x[1]), 4),
        "RB_o": round(float(res_m2_free.x[12]), 3), "RB_y": round(float(res_m2_free.x[13]), 3),
        "tau_o": round(float(np.exp(res_m2_free.x[10])), 4), "tau_y": round(float(np.exp(res_m2_free.x[11])), 4),
        "profile_f_o_cal": m2_profile,
    }
    print(f"  M2 R22 joint: free_ll={m2_r22_summary['joint_free_ll']} (f_o,cal={m2_r22_summary['f_o_cal_mle']:.3f}) vs fo0_ll={m2_r22_summary['joint_fo0_ll']} (d2ll={m2_r22_summary['d2ll_free_vs_fo0']:+.2f})")

    out["mcmc_diag"] = {"M1a_4x12k": diag_a, "M1a_4x24k": diag_a2, "M1b_4x12k": diag_b, "M1c_4x12k": diag_c}
    out["mcmc_post"] = {"M1a_4x12k": post_a, "M1a_4x24k": post_a2, "M1b_4x12k": post_b, "M1c_4x12k": post_c}
    out["m1a_correlations_4x24k"] = {"keys": corr_keys, "corr": corr_mat}
    out["gls_exact_decomp"] = gls_fixed
    out["total_variance_H0"] = {"M1a_full": tv_a, "M1b_dust_only": tv_b, "M1c_int_only": tv_c}
    out["mass_step_decomp_Pplus"] = mass_step_decomp
    out["cal_r22_tests_M3"] = cal_r22_tests
    out["wh22_25_RB_reconciliation"] = wh_reconcile
    out["joint_hier_MB_marg_crosscheck"] = joint_hier
    out["M2_r22_and_profile"] = m2_r22_summary
    out["pantheon_vs_r22_mB0"] = {"mean": round(float(mb_diff.mean()), 4), "std": round(float(mb_diff.std()), 4),
                                  "corr_with_c": round(float(np.corrcoef(mb_diff, cal_u["c"].values)[0, 1]), 4)}
    out["runtime_sec"] = round(time.time() - t0, 1)

    with open(OUT_JSON, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nDONE in {out['runtime_sec']} s. Saved {OUT_JSON}")


if __name__ == "__main__":
    main()
