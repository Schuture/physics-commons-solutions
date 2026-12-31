#!/usr/bin/env python3
"""
Standalone deep GMST error-covariance validation suite for PC-001250
(N=200,000, dt=0.5 yr, seed=20261225), extending run_gmst_covariance_analysis.py
with four independent checks:

  1. Individual 40-model CMIP6 IV distribution: reweights C2 separately under
     each of the 40 clean CMIP6 stochastic 3-layer EBM models in
     data/4xCO2_cummins_ebm3.csv (Sigma_obs^Had5 + Sigma_IV^(m)), plus
     within-period-correlated coverage uncertainty (Had5_fullcorr_CMIP6_EBM3)
     and instantaneous-sample CMIP6 IV (Had5_CMIP6_EBM3_inst).
  2. Multi-decadal windowing sensitivity (3 vs 4 vs 5 vs 6 vs 8 contiguous
     windows spanning 1901-2025 rel. 1850-1900 with full KxK Had5 + CMIP6 EBM3
     and IGCC Table 5 + CMIP6 EBM3 covariances) and exact invertible
     level+trend basis-invariance verification.
  3. Exact 200-realization HadCRUT5.1.0.0 non-Gaussian mixture marginalization
     (testing the Gaussian observational-covariance approximation) and
     observational target-mean sensitivity (IGCC 4-dataset mean vs HadCRUT5.1
     mean vs cooler -0.023 K shift).
  4. Normalized marginal log-evidence (ln Z), relative log Bayes factors, and
     posterior-predictive Mahalanobis chi-squared diagnostics (D^2 = R^T S^-1 R)
     across all 17 covariance specifications in gmst_covariance_outputs.json.
  5. Exact N=200,000 window-by-window residuals (plus MAR(2) multi-window check),
     exact self-normalized importance-sampling Monte Carlo SEs (and paired-
     difference SEs between covariance specs), and a completely independent
     N=200,000 replication (seed=20261226) across 9 key covariance specs.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 -u run_gmst_covariance_extensions.py
"""
import csv
import json
import os
import sys
import time
import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov
from scipy.special import logsumexp
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_aerosol_nz as rz
import run_sensitivities as rs
import run_review_analyses as rr
import run_gmst_covariance_analysis as rg

DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "gmst_covariance_extensions.json")


def build_window_operator(windows, nT=176):
    """Kx176 operator mapping 1850..2025 annual GMST to window means minus 1850-1900."""
    yrs = np.arange(1850, 1850 + nT)
    W = np.zeros((len(windows), nT), dtype=float)
    w0 = np.zeros(nT, dtype=float)
    w0[(yrs >= 1850) & (yrs <= 1900)] = 1.0 / 51.0
    for idx, (y0, y1) in enumerate(windows):
        m = (yrs >= y0) & (yrs <= y1)
        W[idx, m] = 1.0 / float(np.sum(m))
        W[idx, :] -= w0
    return W


def load_full_176_components(data_dir=DATA_DIR):
    """Load full 176x176 HadCRUT5.1 observational data and all 40 individual CMIP6 EBM3 autocovariances."""
    had_path = os.path.join(data_dir, "HadCRUT.5.1.0.0.analysis.ensemble_series.global.annual.csv")
    with open(had_path) as fp:
        hrows = list(csv.reader(fp))
    h_filt = [r for r in hrows[1:] if 1850 <= int(r[0]) <= 2025]
    nT = len(h_filt)
    assert nT == 176
    cov_sd = np.array([float(r[2]) for r in h_filt], dtype=float)
    ens = np.array([[float(x) for x in r[3:]] for r in h_filt], dtype=float)  # (176, 200)
    S_ens_176 = np.cov(ens, ddof=1)
    S_cov_176 = np.diag(cov_sd ** 2)
    S_meas_176 = S_ens_176 + S_cov_176

    ebm_path = os.path.join(data_dir, "4xCO2_cummins_ebm3.csv")
    with open(ebm_path) as fp:
        crows = list(csv.DictReader(fp))
    lags = np.abs(np.arange(nT)[:, None] - np.arange(nT)[None, :])
    seen = set()
    models = []
    C_iv_avg_list = []
    C_iv_inst_list = []
    for r in crows:
        m = r["model"]
        if m in seen or r["conv"] != "TRUE":
            continue
        v = {k: float(r[k]) for k in [
            "gamma", "C1", "C2", "C3", "kappa1", "kappa2", "kappa3", "epsilon", "sigma_eta", "sigma_xi"
        ]}
        if not (v["gamma"] > 0.5 and v["C1"] > 1.8 and v["C2"] > v["C1"] and v["C3"] > v["C2"]
                and v["kappa1"] > 0.3 and v["kappa2"] > 0 and v["kappa3"] > 0
                and 0.5 <= v["epsilon"] <= 2.5 and v["sigma_eta"] > 0 and v["sigma_xi"] > 0):
            continue
        seen.add(m)
        g, C1, C2, C3 = v["gamma"], v["C1"], v["C2"], v["C3"]
        k1, k2, k3, eps = v["kappa1"], v["kappa2"], v["kappa3"], v["epsilon"]
        A = np.array([
            [-g, 0.0, 0.0, 0.0],
            [1.0 / C1, -(k1 + k2) / C1, k2 / C1, 0.0],
            [0.0, k2 / C2, -(k2 + eps * k3) / C2, (eps * k3) / C2],
            [0.0, 0.0, k3 / C3, -k3 / C3],
        ])
        Q = np.diag([v["sigma_eta"] ** 2, (v["sigma_xi"] / C1) ** 2, 0.0, 0.0])
        P = solve_continuous_lyapunov(A, -Q)
        Ad1 = expm(A * 1.0)
        acov_inst = np.zeros(nT, dtype=float)
        Ak = np.eye(4)
        for L in range(nT):
            acov_inst[L] = (Ak @ P)[1, 1]
            Ak = Ak @ Ad1
        Ad5 = expm(A * 0.2)
        C_sub = np.zeros((nT + 1) * 5, dtype=float)
        Ak = np.eye(4)
        for kk in range(len(C_sub)):
            C_sub[kk] = (Ak @ P)[1, 1]
            Ak = Ak @ Ad5
        acov_avg = np.array([
            C_sub[np.abs(5 * L + np.arange(5)[:, None] - np.arange(5)[None, :])].mean()
            for L in range(nT)
        ])
        models.append(m)
        C_iv_avg_list.append(acov_avg[lags])
        C_iv_inst_list.append(acov_inst[lags])

    C_iv_avg_mean_176 = np.mean(C_iv_avg_list, axis=0)
    C_iv_inst_mean_176 = np.mean(C_iv_inst_list, axis=0)
    return {
        "ens": ens,
        "cov_sd": cov_sd,
        "S_ens_176": S_ens_176,
        "S_cov_176": S_cov_176,
        "S_meas_176": S_meas_176,
        "models": models,
        "C_iv_avg_list": C_iv_avg_list,
        "C_iv_avg_mean_176": C_iv_avg_mean_176,
        "C_iv_inst_mean_176": C_iv_inst_mean_176,
    }


def non_gmst_c2_loglik(res, prior):
    """Exact non-GMST part of C2_IGCC2025_full log-likelihood (EEI + CO2 + ERFari + ERFaci)."""
    return (
        -0.5 * ((res["OHC_1971_2024_ZJ"] - 554.5) / 66.0) ** 2
        - 0.5 * ((res["C_2025"] - 425.65) / 3.0) ** 2
        + norm.logpdf(prior["erf_ari_25"], -0.199, 0.122)
        - norm.logpdf(prior["erf_ari_25"], -0.20, 0.20)
        + rz.skewnorm_logpdf_from_q(prior["erf_aci_25"], -1.369, -0.763, -0.226)
    )


def summarize_from_weights(w, prior, aer_25, T25, p0_d_Tfut, p0_h_Tfut):
    ess = float(1.0 / np.sum(w * w))
    s_d = rr.summarize_thresholds_extended(T25, p0_d_Tfut, w, start_yr=2025)
    s_h = rr.summarize_thresholds_extended(T25, p0_h_Tfut, w, start_yr=2025)
    return {
        "ESS": ess,
        "ERF_aer_p50": rz.w_quantiles(aer_25, w)["p50"],
        "ERF_aer_p05": rz.w_quantiles(aer_25, w)["p05"],
        "ERF_aer_p95": rz.w_quantiles(aer_25, w)["p95"],
        "ECS_p50": rz.w_quantiles(prior["ECS"], w)["p50"],
        "TCR_p50": rz.w_quantiles(prior["TCR"], w)["p50"],
        "T25_p50": rz.w_quantiles(T25, w)["p50"],
        "P_alr_15": s_d["P_already_gt1p5"],
        "P0_drop_dT_pk_p50": s_d["dT_pk50"]["p50"],
        "P0_drop_pk15": s_d["gt1p5"]["pk50"]["P_total"],
        "P0_drop_m20_15": s_d["gt1p5"]["m20"]["P_total"],
        "P0_drop_new_m20_15": s_d["gt1p5"]["m20"]["P_newly_crossing"],
        "P0_drop_pk20": s_d["gt2p0"]["pk50"]["P_total"],
        "P0_hold_dT_pk_p50": s_h["dT_pk50"]["p50"],
        "P0_hold_pk15": s_h["gt1p5"]["pk50"]["P_total"],
        "P0_hold_m20_15": s_h["gt1p5"]["m20"]["P_total"],
        "P0_hold_new_m20_15": s_h["gt1p5"]["m20"]["P_newly_crossing"],
        "P0_hold_pk20": s_h["gt2p0"]["pk50"]["P_total"],
    }


def weights_from_cov(R, S, ll_non_gmst):
    invS = np.linalg.inv(S)
    quad = np.einsum("ni,ij,nj->n", R, invS, R)
    ll = ll_non_gmst - 0.5 * quad
    ll -= np.max(ll)
    w = np.exp(ll)
    w /= np.sum(w)
    return w, quad


def main():
    t0 = time.time()
    print("=== PC-001250 Deep GMST Covariance Validation Suite (N=200,000, dt=0.5 yr) ===")
    inp = json.load(open(os.path.join(DATA_DIR, "igcc2025_fair_inputs.json")))
    years, base_em = rz.build_emissions_arrays(inp, end_yr=2120)
    prior = rz.sample_prior(200_000, inp["cmip6_2layer_fits"], seed=20261225)
    eb = inp["erf_best"]
    sol_25, vol_25 = float(eb["solar"][-1]), float(eb["volcanic"][-1])

    # Load 176x176 components
    comp176 = load_full_176_components(DATA_DIR)
    W3 = build_window_operator([(1951, 1980), (1995, 2014), (2016, 2025)])
    igcc_176 = np.asarray(inp["gmst_K"], dtype=float)
    y3_igcc_exact = W3 @ igcc_176
    y3_igcc_round = np.array([0.258, 0.838, 1.256])
    y3_had5 = W3 @ comp176["ens"].mean(axis=1)
    print(f"Loaded 176x176 HadCRUT5.1 + {len(comp176['models'])} CMIP6 EBM3 models ({time.time()-t0:.1f}s)")
    print(f"  y3_igcc_exact={np.round(y3_igcc_exact, 4)}, y3_had5={np.round(y3_had5, 4)}, diff={np.round(y3_had5-y3_igcc_exact, 4)}")

    # Simulate P0_zero_all with save_hist=True to extract multi-window anomalies, then free T_hist!
    em_p0, hal_p0, lu_p0, con_p0 = rz.make_pathway_emissions(years, base_em, inp, "P0_zero_all")
    res_p0 = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, substeps=2, save_hist=True)
    T_hist_176 = res_p0["T_hist"][:, 100:276]  # years 1850..2025 (176 columns)
    print(f"Simulated P0_drop with full 1850-2025 history ({time.time()-t0:.1f}s)")

    # Pre-extract multi-window model anomaly matrices BEFORE freeing T_hist
    window_sets = {
        "W3_primary": [(1951, 1980), (1995, 2014), (2016, 2025)],
        "W4_with_1901_1950": [(1901, 1950), (1951, 1980), (1995, 2014), (2016, 2025)],
        "W5_post1950_contig": [(1951, 1970), (1971, 1990), (1991, 2005), (2006, 2015), (2016, 2025)],
        "W6_1926_2025_contig": [(1926, 1945), (1946, 1965), (1966, 1985), (1986, 2005), (2006, 2015), (2016, 2025)],
        "W8_1901_2025_contig": [(1901, 1920), (1921, 1940), (1941, 1960), (1961, 1980), (1981, 1995), (1996, 2005), (2006, 2015), (2016, 2025)],
    }
    R_windows = {}
    W_ops = {}
    for wname, wins in window_sets.items():
        Wk = build_window_operator(wins)
        W_ops[wname] = Wk
        # Model window anomalies: (N, K) = T_hist_176 @ Wk.T
        M_k = T_hist_176 @ Wk.T
        y_k = y3_igcc_round if wname == "W3_primary" else (Wk @ igcc_176)
        R_windows[wname] = M_k - y_k[None, :]
    # Also verify exact match of W3_primary residuals with res_p0's stored window means
    R3 = np.column_stack([
        res_p0["T_1951_1980"] - 0.258,
        res_p0["T_1995_2014"] - 0.838,
        res_p0["T_2016_2025"] - 1.256,
    ])
    max_w3_resid_diff = float(np.max(np.abs(R_windows["W3_primary"] - R3)))
    print(f"Max W3 residual check vs res_p0: {max_w3_resid_diff:.3e}")

    # Free T_hist immediately to keep RAM low
    del T_hist_176
    res_p0["T_hist"] = None

    # Simulate P0_hold_2025_nat from hist_cache
    hc = res_p0["hist_cache"]
    res_p0_h = rs.run_post2025_coupled(
        years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, hc,
        sol_fut=sol_25, vol_fut=vol_25, substeps=2
    )
    print(f"Simulated P0_hold_nat ({time.time()-t0:.1f}s)")

    T25 = res_p0["T_2025"]
    aer_25 = res_p0["aer_2025"]
    p0_d_Tfut = res_p0["T_fut_rel"]
    p0_h_Tfut = res_p0_h["T_fut_rel"]
    ll_non_gmst = non_gmst_c2_loglik(res_p0, prior)

    # Cross-check exact weight reproduction vs rz.compute_weights
    S_prim = rz.load_documented_gmst_covariance("Had5_CMIP6_EBM3")
    w_ref, ess_ref = rz.compute_weights(res_p0, prior, mode="C2_IGCC2025_full")
    w_chk, _ = weights_from_cov(R3, S_prim, ll_non_gmst)
    max_w_diff = float(np.max(np.abs(w_ref - w_chk)))
    print(f"Exact weight check vs rz.compute_weights: max_diff={max_w_diff:.3e}, ESS={ess_ref:.2f}")
    assert max_w_diff < 1e-15

    # =========================================================================
    # MODULE 1: 40 individual CMIP6 models + full-corr coverage + instant IV
    # =========================================================================
    print("\n--- Module 1: 40 Individual CMIP6 Model IV Posteriors ---")
    S_obs_had = W3 @ comp176["S_meas_176"] @ W3.T
    cmip_per_model = {}
    for m_name, C_iv_m in zip(comp176["models"], comp176["C_iv_avg_list"]):
        S_m = S_obs_had + W3 @ C_iv_m @ W3.T
        w_m, _ = weights_from_cov(R3, S_m, ll_non_gmst)
        d_m = summarize_from_weights(w_m, prior, aer_25, T25, p0_d_Tfut, p0_h_Tfut)
        d_m["ann_iv_sd_K"] = float(np.sqrt(C_iv_m[0, 0]))
        d_m["cov_diag_sd_K"] = np.sqrt(np.diag(S_m)).tolist()
        d_m["sigma_level_K"] = rg.cov_diagnostics(S_m)["sigma_level_K"]
        d_m["d32_K"] = rg.cov_diagnostics(S_m)["diff_sd_21_32_31_K"][1]
        cmip_per_model[m_name] = d_m

    # Quantiles across the 40 individual CMIP6 models
    metrics_40 = [
        "ann_iv_sd_K", "sigma_level_K", "d32_K", "ESS", "ERF_aer_p50", "ECS_p50", "TCR_p50",
        "T25_p50", "P_alr_15", "P0_drop_dT_pk_p50", "P0_drop_pk15", "P0_drop_m20_15",
        "P0_drop_new_m20_15", "P0_drop_pk20", "P0_hold_dT_pk_p50", "P0_hold_pk15",
        "P0_hold_m20_15", "P0_hold_new_m20_15", "P0_hold_pk20",
    ]
    cmip_40_dist = {}
    for mk in metrics_40:
        vals = np.array([cmip_per_model[m][mk] for m in comp176["models"]], dtype=float)
        cmip_40_dist[mk] = {
            "min": float(np.min(vals)),
            "p05": float(np.percentile(vals, 5)),
            "p16": float(np.percentile(vals, 16)),
            "p50": float(np.median(vals)),
            "mean": float(np.mean(vals)),
            "p84": float(np.percentile(vals, 84)),
            "p95": float(np.percentile(vals, 95)),
            "max": float(np.max(vals)),
        }
    print(f"  40 CMIP6 models P_alr_15: p50={cmip_40_dist['P_alr_15']['p50']*100:.1f}%, "
          f"16-84%=[{cmip_40_dist['P_alr_15']['p16']*100:.1f}%, {cmip_40_dist['P_alr_15']['p84']*100:.1f}%], "
          f"5-95%=[{cmip_40_dist['P_alr_15']['p05']*100:.1f}%, {cmip_40_dist['P_alr_15']['p95']*100:.1f}%]")
    print(f"  40 CMIP6 models P0_drop m20_15: p50={cmip_40_dist['P0_drop_m20_15']['p50']*100:.1f}%, "
          f"16-84%=[{cmip_40_dist['P0_drop_m20_15']['p16']*100:.1f}%, {cmip_40_dist['P0_drop_m20_15']['p84']*100:.1f}%], "
          f"new_m20 5-95%=[{cmip_40_dist['P0_drop_new_m20_15']['p05']*100:.1f}%, {cmip_40_dist['P0_drop_new_m20_15']['p95']*100:.1f}%]")
    print(f"  40 CMIP6 models P0_hold m20_15: p50={cmip_40_dist['P0_hold_m20_15']['p50']*100:.1f}%, "
          f"16-84%=[{cmip_40_dist['P0_hold_m20_15']['p16']*100:.1f}%, {cmip_40_dist['P0_hold_m20_15']['p84']*100:.1f}%], "
          f"new_m20 5-95%=[{cmip_40_dist['P0_hold_new_m20_15']['p05']*100:.1f}%, {cmip_40_dist['P0_hold_new_m20_15']['p95']*100:.1f}%]")

    # Extra observational/IV variants: full-correlated coverage & instantaneous CMIP6 IV
    rg_comp = rg.build_all_components(DATA_DIR)
    extra_cov_variants = {}
    for vname, S_v in [
        ("Had5_fullcorr_cov_CMIP6_EBM3", rg_comp["S_obs_had_corr_cov"] + rg_comp["S_iv_cmip_mean"]),
        ("Had5_CMIP6_EBM3_instantaneous", rg_comp["S_obs_had"] + rg_comp["S_iv_cmip_inst_mean"]),
        ("IGCC_fullcorr_cov_CMIP6_EBM3", rg_comp["S_obs_had_corr_cov"] + max(0.0, 0.070**2 - float(rg_comp["S_obs_had_corr_cov"][2, 2])) * np.ones((3, 3)) + rg_comp["S_iv_cmip_mean"]),
    ]:
        w_v, _ = weights_from_cov(R3, S_v, ll_non_gmst)
        d_v = summarize_from_weights(w_v, prior, aer_25, T25, p0_d_Tfut, p0_h_Tfut)
        d_v["matrix"] = rg.cov_diagnostics(S_v)
        extra_cov_variants[vname] = d_v
        print(f"  {vname:32s}: ESS={d_v['ESS']:.0f}, aer={d_v['ERF_aer_p50']:.3f}, alr15={d_v['P_alr_15']*100:.1f}%, "
              f"m20={d_v['P0_drop_m20_15']*100:.1f}({d_v['P0_drop_new_m20_15']*100:.1f})/{d_v['P0_hold_m20_15']*100:.1f}({d_v['P0_hold_new_m20_15']*100:.1f})")

    # =========================================================================
    # MODULE 2: Multi-decadal windowing sensitivity (3..8 windows) + basis invariance
    # =========================================================================
    print("\n--- Module 2: Multi-Decadal Windowing (3..8 windows) & Basis Invariance ---")
    G = json.load(open(os.path.join(HERE, "gmst_covariance_outputs.json")))
    mar2_fp = G["components"]["mar2_mle_fixed_point"]
    lags_176 = np.abs(np.arange(176)[:, None] - np.arange(176)[None, :])
    C_iv_mar2_176 = (
        (mar2_fp["sigma_fast_K"] ** 2) * (mar2_fp["alpha_fast"] ** lags_176)
        + (mar2_fp["sigma_slow_K"] ** 2) * (mar2_fp["alpha_slow"] ** lags_176)
    )
    S_tot_176_had5 = comp176["S_meas_176"] + comp176["C_iv_avg_mean_176"]
    S_tot_176_mar2 = comp176["S_meas_176"] + C_iv_mar2_176
    sb_struct_sq = max(0.0, 0.070 ** 2 - float(S_obs_had[2, 2]))
    multi_window_results = {}
    for wname, wins in window_sets.items():
        Wk = W_ops[wname]
        K = len(wins)
        S_k_had5 = Wk @ S_tot_176_had5 @ Wk.T
        S_k_igcc = S_k_had5 + sb_struct_sq * np.ones((K, K))
        S_k_mar2 = Wk @ S_tot_176_mar2 @ Wk.T
        # Exact N=200,000 W3-primary posterior mean residuals on these windows
        w3_mean_res_on_wk = np.sum(w_ref[:, None] * R_windows[wname], axis=0).tolist()
        for obs_tag, S_k in [("Had5_CMIP6_EBM3", S_k_had5), ("IGCC_CMIP6_EBM3", S_k_igcc), ("Had5_MAR2_MLE", S_k_mar2)]:
            w_k, q_k = weights_from_cov(R_windows[wname], S_k, ll_non_gmst)
            d_k = summarize_from_weights(w_k, prior, aer_25, T25, p0_d_Tfut, p0_h_Tfut)
            d_k["K_windows"] = K
            d_k["windows"] = wins
            d_k["post_mean_D2"] = float(np.sum(w_k * q_k))
            d_k["post_mean_D2_per_dof"] = float(np.sum(w_k * q_k) / K)
            d_k["w3_primary_mean_resid_K"] = w3_mean_res_on_wk
            d_k["own_post_mean_resid_K"] = np.sum(w_k[:, None] * R_windows[wname], axis=0).tolist()
            key = f"{wname}__{obs_tag}"
            multi_window_results[key] = d_k
            print(f"  {key:40s} (K={K}): ESS={d_k['ESS']:6.0f}, D2/K={d_k['post_mean_D2_per_dof']:.2f}, "
                  f"aer={d_k['ERF_aer_p50']:.3f}, alr15={d_k['P_alr_15']*100:.1f}%, "
                  f"D_m20={d_k['P0_drop_m20_15']*100:.1f}({d_k['P0_drop_new_m20_15']*100:.1f}), "
                  f"H_m20={d_k['P0_hold_m20_15']*100:.1f}({d_k['P0_hold_new_m20_15']*100:.1f}), "
                  f">2.0={d_k['P0_drop_pk20']*100:.2f}/{d_k['P0_hold_pk20']*100:.2f}")

    # Exact invertible basis-invariance check: level (2016-2025) + two inter-period differences
    M_lt = np.array([
        [0.0, 0.0, 1.0],
        [-1.0, 1.0, 0.0],
        [0.0, -1.0, 1.0],
    ], dtype=float)
    R_lt = R3 @ M_lt.T
    S_lt = M_lt @ S_prim @ M_lt.T
    w_lt, q_lt = weights_from_cov(R_lt, S_lt, ll_non_gmst)
    basis_invariance = {
        "transform_matrix": M_lt.tolist(),
        "transformed_sd_K": np.sqrt(np.diag(S_lt)).tolist(),
        "max_abs_weight_diff": float(np.max(np.abs(w_lt - w_ref))),
        "max_abs_quad_diff": float(np.max(np.abs(q_lt - np.einsum("ni,ij,nj->n", R3, np.linalg.inv(S_prim), R3)))),
    }
    print(f"  Basis-invariance check (level+diffs): max_w_diff={basis_invariance['max_abs_weight_diff']:.3e}, "
          f"max_quad_diff={basis_invariance['max_abs_quad_diff']:.3e}")

    # =========================================================================
    # MODULE 3: Exact 200-realization HadCRUT5.1 mixture & target sensitivity
    # =========================================================================
    print("\n--- Module 3: Exact 200-Realization HadCRUT5.1 Mixture & Target Sensitivity ---")
    # Each HadCRUT5.1 realization mapped to the 3 windows: (200, 3)
    Y_had_200 = (W3 @ comp176["ens"]).T  # (200, 3)
    Y_had_mean = Y_had_200.mean(axis=0)
    # Centered perturbations around IGCC target [0.258, 0.838, 1.256]
    Y_mix_igcc = y3_igcc_round[None, :] + (Y_had_200 - Y_had_mean[None, :])  # (200, 3)
    # Conditional covariance given realization k: coverage variance + CMIP6 EBM3 IV
    S_cond = W3 @ (comp176["S_cov_176"] + comp176["C_iv_avg_mean_176"]) @ W3.T
    invS_cond = np.linalg.inv(S_cond)
    M3 = np.column_stack([res_p0["T_1951_1980"], res_p0["T_1995_2014"], res_p0["T_2016_2025"]])  # (N, 3)

    def mixture_200_weights(Y_200):
        ll_mix = np.empty(len(M3), dtype=float)
        bs = 20_000
        for i0 in range(0, len(M3), bs):
            i1 = min(i0 + bs, len(M3))
            # diff: (bs, 200, 3)
            diff = M3[i0:i1, None, :] - Y_200[None, :, :]
            quad = np.einsum("bki,ij,bkj->bk", diff, invS_cond, diff)
            ll_mix[i0:i1] = logsumexp(-0.5 * quad, axis=1) - np.log(len(Y_200))
        ll = ll_non_gmst + ll_mix
        ll -= np.max(ll)
        w = np.exp(ll)
        w /= np.sum(w)
        return w

    w_mix_igcc = mixture_200_weights(Y_mix_igcc)
    w_mix_had5 = mixture_200_weights(Y_had_200)
    w_gauss_had5, _ = weights_from_cov(M3 - Y_had_mean[None, :], S_prim, ll_non_gmst)
    # Exact unrounded IGCC 3-window mean [0.2577, 0.8383, 1.2560]
    w_gauss_igcc_exact, _ = weights_from_cov(M3 - y3_igcc_exact[None, :], S_prim, ll_non_gmst)
    # Symmetric cooler shift (IGCC - (Had5 - IGCC), ~ -0.023 K NOAA-like side)
    y3_cool = y3_igcc_round - (Y_had_mean - y3_igcc_exact)
    w_gauss_cool, _ = weights_from_cov(M3 - y3_cool[None, :], S_prim, ll_non_gmst)

    mixture_and_target = {}
    for tname, wt, y_used in [
        ("Gaussian_IGCC_primary", w_ref, y3_igcc_round.tolist()),
        ("Gaussian_IGCC_unrounded", w_gauss_igcc_exact, y3_igcc_exact.tolist()),
        ("Mixture200_IGCC_centered", w_mix_igcc, y3_igcc_round.tolist()),
        ("Gaussian_HadCRUT5p1_target", w_gauss_had5, Y_had_mean.tolist()),
        ("Mixture200_HadCRUT5p1_target", w_mix_had5, Y_had_mean.tolist()),
        ("Gaussian_cooler_minus0p023K", w_gauss_cool, y3_cool.tolist()),
    ]:
        d_t = summarize_from_weights(wt, prior, aer_25, T25, p0_d_Tfut, p0_h_Tfut)
        d_t["target_3win_K"] = y_used
        mixture_and_target[tname] = d_t
        print(f"  {tname:30s}: ESS={d_t['ESS']:6.0f}, aer={d_t['ERF_aer_p50']:.3f}, T25={d_t['T25_p50']:.3f}, "
              f"alr15={d_t['P_alr_15']*100:.1f}%, D_m20={d_t['P0_drop_m20_15']*100:.1f}({d_t['P0_drop_new_m20_15']*100:.1f}), "
              f"H_m20={d_t['P0_hold_m20_15']*100:.1f}({d_t['P0_hold_new_m20_15']*100:.1f})")

    # =========================================================================
    # MODULE 4: Normalized Marginal Log-Evidence (ln Z) & Mahalanobis chi^2 PPC
    # =========================================================================
    print("\n--- Module 4: Marginal Log-Evidence (ln Z) & Mahalanobis chi^2 across 17 Specs ---")
    # Normalized non-GMST weights p(theta | EEI, CO2, ERFari, ERFaci)
    ll_ng = ll_non_gmst - np.max(ll_non_gmst)
    w_ng = np.exp(ll_ng)
    w_ng /= np.sum(w_ng)
    ess_ng = float(1.0 / np.sum(w_ng * w_ng))
    print(f"  Non-GMST C2 base ESS = {ess_ng:.1f}")

    evidence_table = {}
    lnZ_primary = None
    for spec_name, spec_obj in G["covariance_specifications"].items():
        S_sp = np.asarray(spec_obj["matrix"]["cov_K2"], dtype=float)
        sign, logdet = np.linalg.slogdet(2.0 * np.pi * S_sp)
        assert sign > 0
        invS_sp = np.linalg.inv(S_sp)
        quad = np.einsum("ni,ij,nj->n", R3, invS_sp, R3)
        # Exact normalized 3D Gaussian log p(y_GMST | m(theta), S)
        log_p_gmst = -0.5 * (logdet + quad)
        # Marginal evidence Z(S) = E_{theta ~ p(.|non-GMST)}[p(y_GMST | m(theta), S)]
        # = sum_i w_ng_i * exp(log_p_gmst_i)
        lnZ = float(logsumexp(np.log(np.maximum(w_ng, 1e-300)) + log_p_gmst))
        # Posterior weights under full C2
        ll_full = ll_non_gmst + log_p_gmst
        ll_full -= np.max(ll_full)
        w_sp = np.exp(ll_full)
        w_sp /= np.sum(w_sp)
        ess_sp = float(1.0 / np.sum(w_sp * w_sp))
        # Posterior predictive Mahalanobis D^2 (expected ~ 3 for well-calibrated 3D model)
        d2_post_mean = float(np.sum(w_sp * quad))
        d2_post_med = float(rz.w_quantiles(quad, w_sp, qs=(0.50,))["p50"])
        p_d2_gt_chi2_95 = float(np.sum(w_sp[quad > 7.8147279]))  # chi2_{3,0.95}
        # Prior-predictive (given non-GMST) Mahalanobis D^2 of the non-GMST posterior mean
        r_mean_ng = np.sum(w_ng[:, None] * R3, axis=0)
        d2_ng_mean = float(r_mean_ng @ invS_sp @ r_mean_ng)
        if spec_name == "Had5_CMIP6_EBM3":
            lnZ_primary = lnZ
        evidence_table[spec_name] = {
            "ESS": ess_sp,
            "lnZ_gmst_given_nonGMST": lnZ,
            "post_mean_D2": d2_post_mean,
            "post_median_D2": d2_post_med,
            "P_post_D2_gt_chi2_3_95": p_d2_gt_chi2_95,
            "nonGMST_mean_resid_D2": d2_ng_mean,
            "sigma_level_K": spec_obj["matrix"]["sigma_level_K"],
            "d32_K": spec_obj["matrix"]["diff_sd_21_32_31_K"][1],
        }

    for spec_name, ev in evidence_table.items():
        ev["delta_lnZ_vs_primary"] = float(ev["lnZ_gmst_given_nonGMST"] - lnZ_primary)
        ev["bayes_factor_vs_primary"] = float(np.exp(ev["delta_lnZ_vs_primary"]))
        print(f"  {spec_name:20s} | lnZ={ev['lnZ_gmst_given_nonGMST']:+6.3f} (dlnZ={ev['delta_lnZ_vs_primary']:+6.3f}, BF={ev['bayes_factor_vs_primary']:5.2f}) "
              f"| post_E[D2]={ev['post_mean_D2']:.2f} (med={ev['post_median_D2']:.2f}, >7.81:{ev['P_post_D2_gt_chi2_3_95']*100:4.1f}%) "
              f"| ESS={ev['ESS']:.0f}")

    # =========================================================================
    # MODULE 5: Exact Self-Normalized Importance-Sampling SEs & Paired-Diff SEs
    # =========================================================================
    print("\n--- Module 5: Analytical Importance-Sampling SEs & Paired-Difference SEs ---")
    key_specs_mc = [
        "Had5_CMIP6_EBM3", "IGCC_CMIP6_EBM3", "Had5_MAR2_MLE",
        "Had5_AR1_MLE", "Had5_AR1_std", "diag_orig",
        "fixed_marg_rho05", "fixed_marg_rho08", "diag_plus_sb007",
    ]
    # Precompute binary indicator arrays on primary seed=20261225
    I_alr15 = (T25 > 1.5).astype(float)
    I_d_pk15 = (np.max(p0_d_Tfut[:, :50], axis=1) > 1.5).astype(float)
    I_d_m20_15 = (np.mean(p0_d_Tfut[:, :20], axis=1) > 1.5).astype(float)
    I_d_new_m20 = ((T25 <= 1.5) & (np.mean(p0_d_Tfut[:, :20], axis=1) > 1.5)).astype(float)
    I_h_pk15 = (np.max(p0_h_Tfut[:, :50], axis=1) > 1.5).astype(float)
    I_h_m20_15 = (np.mean(p0_h_Tfut[:, :20], axis=1) > 1.5).astype(float)
    I_h_new_m20 = ((T25 <= 1.5) & (np.mean(p0_h_Tfut[:, :20], axis=1) > 1.5)).astype(float)
    I_d_pk20 = (np.max(p0_d_Tfut[:, :50], axis=1) > 2.0).astype(float)
    I_h_pk20 = (np.max(p0_h_Tfut[:, :50], axis=1) > 2.0).astype(float)
    indicators = {
        "P_alr_15": I_alr15,
        "P0_drop_pk15": I_d_pk15,
        "P0_drop_m20_15": I_d_m20_15,
        "P0_drop_new_m20_15": I_d_new_m20,
        "P0_hold_pk15": I_h_pk15,
        "P0_hold_m20_15": I_h_m20_15,
        "P0_hold_new_m20_15": I_h_new_m20,
        "P0_drop_pk20": I_d_pk20,
        "P0_hold_pk20": I_h_pk20,
    }
    is_se_results = {}
    w_by_spec = {}
    for sp in key_specs_mc:
        S_sp = np.asarray(G["covariance_specifications"][sp]["matrix"]["cov_K2"], dtype=float)
        w_sp, _ = weights_from_cov(R3, S_sp, ll_non_gmst)
        w_by_spec[sp] = w_sp
        row = {"ESS": float(1.0 / np.sum(w_sp * w_sp))}
        for mk, arr in indicators.items():
            p = float(np.sum(w_sp * arr))
            # Exact delta-method variance for self-normalized IS: sum_i w_i^2 (f_i - p)^2
            se = float(np.sqrt(np.sum((w_sp ** 2) * ((arr - p) ** 2))))
            row[mk] = {"est": p, "se_is": se}
        is_se_results[sp] = row
        print(f"  {sp:18s} | alr15={row['P_alr_15']['est']*100:5.1f}+/-{row['P_alr_15']['se_is']*100:4.2f}% "
              f"| D_m20={row['P0_drop_m20_15']['est']*100:5.1f}+/-{row['P0_drop_m20_15']['se_is']*100:4.2f}% "
              f"(new {row['P0_drop_new_m20_15']['est']*100:4.1f}+/-{row['P0_drop_new_m20_15']['se_is']*100:4.2f}%) "
              f"| H_m20={row['P0_hold_m20_15']['est']*100:5.1f}+/-{row['P0_hold_m20_15']['se_is']*100:4.2f}% "
              f"(new {row['P0_hold_new_m20_15']['est']*100:4.1f}+/-{row['P0_hold_new_m20_15']['se_is']*100:4.2f}%)")

    # Paired common-random-numbers difference SE vs primary Had5_CMIP6_EBM3
    w_p = w_by_spec["Had5_CMIP6_EBM3"]
    paired_diff_se = {}
    for sp in key_specs_mc:
        if sp == "Had5_CMIP6_EBM3":
            continue
        w_s = w_by_spec[sp]
        drow = {}
        for mk in ["P_alr_15", "P0_drop_m20_15", "P0_drop_new_m20_15", "P0_hold_m20_15", "P0_hold_new_m20_15"]:
            arr = indicators[mk]
            p_p = float(np.sum(w_p * arr))
            p_s = float(np.sum(w_s * arr))
            # Delta-method paired difference variance on shared sample
            g = w_s * (arr - p_s) - w_p * (arr - p_p)
            se_d = float(np.sqrt(np.sum(g * g)))
            diff = p_s - p_p
            drow[mk] = {"diff_vs_primary": diff, "se_paired": se_d, "z_score": float(diff / max(se_d, 1e-12))}
        paired_diff_se[sp] = drow
        print(f"  Diff {sp:16s} - prim | alr15={drow['P_alr_15']['diff_vs_primary']*100:+5.1f}+/-{drow['P_alr_15']['se_paired']*100:4.2f}% (z={drow['P_alr_15']['z_score']:+5.1f}) "
              f"| D_m20={drow['P0_drop_m20_15']['diff_vs_primary']*100:+5.1f}+/-{drow['P0_drop_m20_15']['se_paired']*100:4.2f}% (z={drow['P0_drop_m20_15']['z_score']:+5.1f})")

    # Free primary 200k arrays before independent-seed replication to keep peak RAM low
    del res_p0, res_p0_h, prior, hc, R_windows, p0_d_Tfut, p0_h_Tfut, M3, R3, ll_non_gmst, w_by_spec, indicators

    # =========================================================================
    # MODULE 6: Independent Full-Resolution Replication (N=200,000, seed=20261226)
    # =========================================================================
    print(f"\n--- Module 6: Independent N=200,000 Replication (seed=20261226, elapsed {time.time()-t0:.1f}s) ---")
    prior2 = rz.sample_prior(200_000, inp["cmip6_2layer_fits"], seed=20261226)
    res2_d = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior2, substeps=2)
    res2_h = rs.run_post2025_coupled(
        years, em_p0, hal_p0, lu_p0, con_p0, inp, prior2, res2_d["hist_cache"],
        sol_fut=sol_25, vol_fut=vol_25, substeps=2
    )
    R3_2 = np.column_stack([
        res2_d["T_1951_1980"] - 0.258,
        res2_d["T_1995_2014"] - 0.838,
        res2_d["T_2016_2025"] - 1.256,
    ])
    ll_ng2 = non_gmst_c2_loglik(res2_d, prior2)
    indep_seed_rep = {}
    for sp in key_specs_mc:
        S_sp = np.asarray(G["covariance_specifications"][sp]["matrix"]["cov_K2"], dtype=float)
        w2, _ = weights_from_cov(R3_2, S_sp, ll_ng2)
        d2 = summarize_from_weights(w2, prior2, res2_d["aer_2025"], res2_d["T_2025"], res2_d["T_fut_rel"], res2_h["T_fut_rel"])
        # Compare against seed=20261225
        ref_r = is_se_results[sp]
        d2["diff_vs_seed20261225_pp"] = {
            "P_alr_15": float((d2["P_alr_15"] - ref_r["P_alr_15"]["est"]) * 100.0),
            "P0_drop_m20_15": float((d2["P0_drop_m20_15"] - ref_r["P0_drop_m20_15"]["est"]) * 100.0),
            "P0_drop_new_m20_15": float((d2["P0_drop_new_m20_15"] - ref_r["P0_drop_new_m20_15"]["est"]) * 100.0),
            "P0_hold_m20_15": float((d2["P0_hold_m20_15"] - ref_r["P0_hold_m20_15"]["est"]) * 100.0),
            "P0_hold_new_m20_15": float((d2["P0_hold_new_m20_15"] - ref_r["P0_hold_new_m20_15"]["est"]) * 100.0),
        }
        indep_seed_rep[sp] = d2
        dd = d2["diff_vs_seed20261225_pp"]
        print(f"  Rep2 {sp:18s}: ESS={d2['ESS']:5.0f}, aer={d2['ERF_aer_p50']:.3f}, "
              f"alr15={d2['P_alr_15']*100:5.1f}% ({dd['P_alr_15']:+4.1f}pp), "
              f"D_m20={d2['P0_drop_m20_15']*100:5.1f}% ({dd['P0_drop_m20_15']:+4.1f}pp, new {d2['P0_drop_new_m20_15']*100:4.1f}%), "
              f"H_m20={d2['P0_hold_m20_15']*100:5.1f}% ({dd['P0_hold_m20_15']:+4.1f}pp, new {d2['P0_hold_new_m20_15']*100:4.1f}%)")

    out = {
        "runtime_sec": float(time.time() - t0),
        "N": 200_000,
        "dt_yr": 0.5,
        "verification": {
            "max_w3_resid_diff": max_w3_resid_diff,
            "max_weight_diff_vs_run_aerosol_nz": max_w_diff,
            "ESS_primary": ess_ref,
        },
        "module1_cmip6_40_models_distribution": cmip_40_dist,
        "module1_cmip6_40_models_individual": cmip_per_model,
        "module1_extra_obs_iv_variants": extra_cov_variants,
        "module2_multi_window_sensitivity": multi_window_results,
        "module2_basis_invariance": basis_invariance,
        "module3_hadcrut5_200_mixture_and_targets": mixture_and_target,
        "module4_marginal_evidence_and_chi2": {
            "non_gmst_C2_ESS": ess_ng,
            "primary_spec": "Had5_CMIP6_EBM3",
            "specs": evidence_table,
        },
        "module5_importance_sampling_SEs": {
            "per_spec": is_se_results,
            "paired_diff_vs_primary": paired_diff_se,
        },
        "module6_independent_seed_20261226_replication": indep_seed_rep,
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved {OUT_JSON} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
