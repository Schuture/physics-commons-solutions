#!/usr/bin/env python3
"""
Standalone full-record 1850-2025 Posterior Predictive Check (PPC), IGCC 2025
warming-rate benchmark, and IGCC-1.37C-anchored covariance-invariance check
for PC-001250 (N=200,000, dt=0.5 yr, seed=20261225).

Three independent checks:
  1. Posterior 2016-2025 (10-yr) and 2006-2025 (20-yr) forced warming rates
     (OLS slope in K/decade, plus anthropogenic-only 2016-2025 rate) across
     key GMST covariance specifications, benchmarked directly against IGCC 2025
     Table 5's assessed 0.27 [0.2-0.4] C/decade (2016-2025).
  2. Out-of-sample full-record Posterior Predictive Check (PPC) across all
     176 annual IGCC 2025 GMST observations (1850-2025) and 17 non-overlapping
     decades (1856-2025 rel. 1850-1900): evaluates 90% predictive interval
     coverage, RMS residual, and 17-decade Mahalanobis chi^2_17 (D^2 / 17)
     under CMIP6 EBM3, Ribes MAR(2), AR(1) MLE, and canonical AR(1) IV models.
  3. IGCC-2025 human-induced-anchored (1.37 C -> dT > 0.13 K) exceedance across
     all 17 covariance specifications (drop, hold-nat, and anthropogenic-only)
     from gmst_covariance_outputs.json.
  4. 40-model CMIP6 17-decade out-of-sample scoring and Bayesian Model
     Averaging (BMA): scores each individual CMIP6 IV model on the 17-decade
     (1856-2025) IGCC record (D^2, chi^2_17 p-value, logS17) and computes the
     exact BMA-weighted posterior over all 40 CMIP6 IV models.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 -u run_historical_ppc_check.py
"""
import json
import os
import sys
import time
import numpy as np
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_aerosol_nz as rz
import run_gmst_covariance_extensions as rext

DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "historical_ppc_outputs.json")


def ols_slope_per_decade(Y_2d):
    """Exact vectorized OLS slope (K/decade) along axis=1 for shape (N, M)."""
    M = Y_2d.shape[1]
    t = np.arange(M, dtype=float)
    tc = t - t.mean()
    denom = float(np.sum(tc ** 2))
    return 10.0 * (Y_2d @ tc) / denom


def main():
    t0 = time.time()
    print("=== PC-001250 Full 1850-2025 Historical PPC & Warming-Rate Benchmark ===")
    inp = json.load(open(os.path.join(DATA_DIR, "igcc2025_fair_inputs.json")))
    G = json.load(open(os.path.join(HERE, "gmst_covariance_outputs.json")))
    years, base_em = rz.build_emissions_arrays(inp, end_yr=2120)
    prior = rz.sample_prior(200_000, inp["cmip6_2layer_fits"], seed=20261225)
    igcc_176 = np.asarray(inp["gmst_K"], dtype=float)
    igcc_base = float(np.mean(igcc_176[0:51]))  # 1850..1900
    igcc_rel = igcc_176 - igcc_base

    # Simulate P0_zero_all with full 1750-2025 history
    em_p0, hal_p0, lu_p0, con_p0 = rz.make_pathway_emissions(years, base_em, inp, "P0_zero_all")
    res_p0 = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, substeps=2, save_hist=True)
    T_176 = res_p0["T_hist"][:, 100:276]  # 1850..2025 (N, 176)
    T_base_51 = np.mean(T_176[:, 0:51], axis=1, keepdims=True)
    T_rel_176 = T_176 - T_base_51  # exact anomalies rel. 1850-1900
    print(f"Simulated 1850-2025 history ({time.time()-t0:.1f}s)")

    # Extract warming rates (K/decade) BEFORE freeing T_hist
    # Indices in 1850..2025: 2016 is 166, 2025 is 175; 2006 is 156
    slope_1625 = ols_slope_per_decade(T_rel_176[:, 166:176])  # 2016-2025 (10 yr)
    slope_1524 = ols_slope_per_decade(T_rel_176[:, 165:175])  # 2015-2024 (10 yr)
    slope_0625 = ols_slope_per_decade(T_rel_176[:, 156:176])  # 2006-2025 (20 yr)
    obs_slope_1625 = float(ols_slope_per_decade(igcc_rel[None, 166:176])[0])
    obs_slope_0625 = float(ols_slope_per_decade(igcc_rel[None, 156:176])[0])

    # Build 17 non-overlapping decades 1856-1865 .. 2016-2025 rel. 1850-1900
    dec_windows = [(1856 + 10 * k, 1865 + 10 * k) for k in range(17)]
    W17 = rext.build_window_operator(dec_windows)
    M_dec17 = T_176 @ W17.T       # (N, 17)
    y_dec17 = W17 @ igcc_176      # (17,)

    # Compute primary C2 posterior mean and forced covariance on 176 yrs and 17 decades
    w_prim, ess_prim = rz.compute_weights(res_p0, prior, mode="C2_IGCC2025_full")
    mu_176 = np.sum(w_prim[:, None] * T_rel_176, axis=0)
    var_forced_176 = np.sum(w_prim[:, None] * ((T_rel_176 - mu_176[None, :]) ** 2), axis=0)

    mu_dec17 = np.sum(w_prim[:, None] * M_dec17, axis=0)
    diff_dec17 = M_dec17 - mu_dec17[None, :]
    S_forced_dec17 = (diff_dec17.T * w_prim[None, :]) @ diff_dec17  # (17, 17)

    # Free huge 176-yr array now
    del T_176, T_rel_176, M_dec17, diff_dec17
    res_p0["T_hist"] = None

    # 1. Also compute anthropogenic-only 2016-2025 warming rate (solar=volcanic=0)
    inp_anth = json.loads(json.dumps(inp))
    inp_anth["erf_best"]["solar"] = [0.0] * len(inp["erf_best"]["solar"])
    inp_anth["erf_best"]["volcanic"] = [0.0] * len(inp["erf_best"]["volcanic"])
    res_anth = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp_anth, prior, substeps=2, save_hist=True)
    Ta_176 = res_anth["T_hist"][:, 100:276]
    Ta_rel_176 = Ta_176 - np.mean(Ta_176[:, 0:51], axis=1, keepdims=True)
    slope_anth_1625 = ols_slope_per_decade(Ta_rel_176[:, 166:176])
    slope_anth_0625 = ols_slope_per_decade(Ta_rel_176[:, 156:176])
    Ta_dec1625 = np.mean(Ta_rel_176[:, 166:176], axis=1)
    Ta_2025 = Ta_rel_176[:, 175]
    del Ta_176, Ta_rel_176, res_anth
    print(f"Simulated anthro-only history ({time.time()-t0:.1f}s)")

    # =========================================================================
    # CHECK 1: Posterior 2016-2025 & 2006-2025 Warming Rates vs IGCC 2025 (0.27 [0.2-0.4] C/dec)
    # =========================================================================
    print("\n--- Check 1: Posterior Warming Rates vs IGCC 2025 (0.27 [0.2-0.4] C/decade) ---")
    R3 = np.column_stack([
        res_p0["T_1951_1980"] - 0.258,
        res_p0["T_1995_2014"] - 0.838,
        res_p0["T_2016_2025"] - 1.256,
    ])
    ll_ng = rext.non_gmst_c2_loglik(res_p0, prior)
    rate_specs = [
        "Had5_CMIP6_EBM3", "IGCC_CMIP6_EBM3", "Had5_MAR2_MLE",
        "Had5_AR1_MLE", "Had5_AR1_std", "diag_orig",
        "fixed_marg_rho05", "fixed_marg_rho08", "diag_plus_sb007",
    ]
    warming_rates = {
        "igcc2025_observed_ols_2016_2025_K_per_dec": obs_slope_1625,
        "igcc2025_observed_ols_2006_2025_K_per_dec": obs_slope_0625,
        "igcc2025_assessed_human_rate_2016_2025_K_per_dec": {"best": 0.27, "range": [0.20, 0.40]},
        "by_covariance_spec": {},
    }
    for sp in rate_specs:
        S_sp = np.asarray(G["covariance_specifications"][sp]["matrix"]["cov_K2"], dtype=float)
        w_sp, _ = rext.weights_from_cov(R3, S_sp, ll_ng)
        r_all_1625 = rz.w_quantiles(slope_1625, w_sp)
        r_all_0625 = rz.w_quantiles(slope_0625, w_sp)
        r_anth_1625 = rz.w_quantiles(slope_anth_1625, w_sp)
        r_anth_0625 = rz.w_quantiles(slope_anth_0625, w_sp)
        ta25_q = rz.w_quantiles(Ta_2025, w_sp)
        ta1625_q = rz.w_quantiles(Ta_dec1625, w_sp)
        warming_rates["by_covariance_spec"][sp] = {
            "all_forcing_slope_2016_2025": r_all_1625,
            "all_forcing_slope_2006_2025": r_all_0625,
            "anthro_only_slope_2016_2025": r_anth_1625,
            "anthro_only_slope_2006_2025": r_anth_0625,
            "anthro_only_T_2025": ta25_q,
            "anthro_only_T_2016_2025": ta1625_q,
        }
        print(f"  {sp:18s} | anthro 16-25: {r_anth_1625['p50']:.3f} [{r_anth_1625['p05']:.3f},{r_anth_1625['p95']:.3f}] K/dec "
              f"| anthro 06-25: {r_anth_0625['p50']:.3f} | all 16-25: {r_all_1625['p50']:.3f} "
              f"| Ta_2025={ta25_q['p50']:.3f} C, Ta_1625={ta1625_q['p50']:.3f} C")

    # =========================================================================
    # CHECK 2: Full 1850-2025 Annual & 1856-2025 17-Decade Posterior Predictive Check
    # =========================================================================
    print("\n--- Check 2: Out-of-Sample Full-Record 1850-2025 Annual & 17-Decade PPC ---")
    comp176 = rext.load_full_176_components(DATA_DIR)
    # Build 176x176 rebaselining operator B: x_rel[t] = x[t] - mean(x[0:51])
    B176 = np.eye(176)
    B176[:, 0:51] -= 1.0 / 51.0
    S_obs_176_rel = B176 @ comp176["S_meas_176"] @ B176.T
    S_obs_dec17 = W17 @ comp176["S_meas_176"] @ W17.T

    lags = np.abs(np.arange(176)[:, None] - np.arange(176)[None, :])
    mar2_fp = G["components"]["mar2_mle_fixed_point"]
    ar1_fp = G["components"]["ar1_mle_fixed_point"]
    C_iv_models_176 = {
        "CMIP6_EBM3_mean": comp176["C_iv_avg_mean_176"],
        "Ribes_MAR2_MLE": (mar2_fp["sigma_fast_K"] ** 2) * (mar2_fp["alpha_fast"] ** lags)
                         + (mar2_fp["sigma_slow_K"] ** 2) * (mar2_fp["alpha_slow"] ** lags),
        "AR1_MLE": (ar1_fp["sigma_K"] ** 2) * (ar1_fp["phi"] ** lags),
        "AR1_canonical_0p10_0p60": (0.10 ** 2) * (0.60 ** lags),
    }

    r_176 = igcc_rel - mu_176
    r_dec17 = y_dec17 - mu_dec17
    ppc_results = {
        "n_years": 176,
        "n_decades": 17,
        "decadal_windows": dec_windows,
        "annual_rms_resid_1850_2025_K": float(np.sqrt(np.mean(r_176 ** 2))),
        "decadal_rms_resid_1856_2025_K": float(np.sqrt(np.mean(r_dec17 ** 2))),
        "by_iv_model": {},
    }
    for iv_name, C_iv_176 in C_iv_models_176.items():
        # Annual 1850-2025 marginal 90% predictive coverage (var_forced + var_obs_rel + var_iv_rel)
        S_iv_176_rel = B176 @ C_iv_176 @ B176.T
        sd_ann_pred = np.sqrt(var_forced_176 + np.diag(S_obs_176_rel) + np.diag(S_iv_176_rel))
        z_ann = np.abs(r_176) / sd_ann_pred
        cov90_ann = float(np.mean(z_ann <= rz.Z95))
        cov68_ann = float(np.mean(z_ann <= 1.0))

        # 17-decade full joint covariance PPC: S_forced_dec17 + S_obs_dec17 + W17 @ C_iv @ W17.T
        S_dec17_tot = S_forced_dec17 + S_obs_dec17 + W17 @ C_iv_176 @ W17.T
        sd_dec17_pred = np.sqrt(np.diag(S_dec17_tot))
        z_dec17 = np.abs(r_dec17) / sd_dec17_pred
        cov90_dec17 = float(np.mean(z_dec17 <= rz.Z95))
        cov68_dec17 = float(np.mean(z_dec17 <= 1.0))
        d2_17 = float(r_dec17 @ np.linalg.inv(S_dec17_tot) @ r_dec17)
        pval_17 = float(chi2.sf(d2_17, df=17))
        # Normalized 17-decade log-likelihood (out-of-sample predictive score!)
        sign, logdet17 = np.linalg.slogdet(2.0 * np.pi * S_dec17_tot)
        assert sign > 0
        logp_dec17 = float(-0.5 * (logdet17 + d2_17))
        ppc_results["by_iv_model"][iv_name] = {
            "annual_176yr_cov90": cov90_ann,
            "annual_176yr_cov68": cov68_ann,
            "decadal_17_cov90": cov90_dec17,
            "decadal_17_cov68": cov68_dec17,
            "decadal_17_chi2_D2": d2_17,
            "decadal_17_D2_per_dof": d2_17 / 17.0,
            "decadal_17_chi2_pval": pval_17,
            "decadal_17_log_pred_score": logp_dec17,
        }
        print(f"  {iv_name:24s} | 176yr cov90={cov90_ann*100:5.1f}% (68%:{cov68_ann*100:4.1f}%) "
              f"| 17-dec cov90={cov90_dec17*100:5.1f}% (68%:{cov68_dec17*100:4.1f}%) "
              f"| D2/17={d2_17/17.0:.2f} (D2={d2_17:5.1f}, p={pval_17:.3f}) | logS17={logp_dec17:+6.2f}")

    # =========================================================================
    # CHECK 3: IGCC 1.37 C Human-Induced Anchored Exceedance Across All 17 Specs
    # =========================================================================
    print("\n--- Check 3: IGCC 1.37 C Anchored (dT > 0.13 K) Across All 17 Specs ---")
    doc8 = [
        "Had5_CMIP6_EBM3", "Had5_CMIP6_EBM3_med", "IGCC_CMIP6_EBM3",
        "Had5_MAR2_MLE", "IGCC_MAR2_MLE",
        "Had5_AR1_MLE", "IGCC_AR1_MLE", "Had5_AR1_std",
    ]
    cs = G["covariance_specifications"]
    igcc_anchored = {}
    for sp, d in cs.items():
        igcc_anchored[sp] = {
            "P0_drop_pk_gt0p13": d["P0_drop"]["pure_dT_above_1p37"]["P_dT_pk50_gt0p13"],
            "P0_drop_m20_gt0p13": d["P0_drop"]["pure_dT_above_1p37"]["P_dT_m20_gt0p13"],
            "P0_hold_pk_gt0p13": d["P0_hold"]["pure_dT_above_1p37"]["P_dT_pk50_gt0p13"],
            "P0_hold_m20_gt0p13": d["P0_hold"]["pure_dT_above_1p37"]["P_dT_m20_gt0p13"],
            "P0_anthro_pk_gt0p13": d["P0_anthro_only"]["pure_dT_above_1p37"]["P_dT_pk50_gt0p13"],
            "P0_anthro_m20_gt0p13": d["P0_anthro_only"]["pure_dT_above_1p37"]["P_dT_m20_gt0p13"],
        }
    for label, ks in [("doc8", doc8), ("all17", list(cs.keys()))]:
        print(f"  [{label}] P0_drop >0.13 pk / m20: "
              f"{min(igcc_anchored[k]['P0_drop_pk_gt0p13'] for k in ks)*100:.1f}-{max(igcc_anchored[k]['P0_drop_pk_gt0p13'] for k in ks)*100:.1f}% / "
              f"{min(igcc_anchored[k]['P0_drop_m20_gt0p13'] for k in ks)*100:.1f}-{max(igcc_anchored[k]['P0_drop_m20_gt0p13'] for k in ks)*100:.1f}% | "
              f"P0_hold: {min(igcc_anchored[k]['P0_hold_pk_gt0p13'] for k in ks)*100:.1f}-{max(igcc_anchored[k]['P0_hold_pk_gt0p13'] for k in ks)*100:.1f}% / "
              f"{min(igcc_anchored[k]['P0_hold_m20_gt0p13'] for k in ks)*100:.1f}-{max(igcc_anchored[k]['P0_hold_m20_gt0p13'] for k in ks)*100:.1f}% | "
              f"P0_anthro: {min(igcc_anchored[k]['P0_anthro_pk_gt0p13'] for k in ks)*100:.1f}-{max(igcc_anchored[k]['P0_anthro_pk_gt0p13'] for k in ks)*100:.1f}% / "
              f"{min(igcc_anchored[k]['P0_anthro_m20_gt0p13'] for k in ks)*100:.1f}-{max(igcc_anchored[k]['P0_anthro_m20_gt0p13'] for k in ks)*100:.1f}%")

    # =========================================================================
    # CHECK 4: 40-Model CMIP6 17-Decade Out-of-Sample Scoring & BMA
    # =========================================================================
    print("\n--- Check 4: 40-Model CMIP6 17-Decade PPC & Bayesian Model Averaging ---")
    E_ext = json.load(open(os.path.join(HERE, "gmst_covariance_extensions.json")))
    ind40 = E_ext["module1_cmip6_40_models_individual"]
    cmip40_17dec = {}
    logS_vec = []
    model_names = comp176["models"]
    for m_name, C_iv_m in zip(model_names, comp176["C_iv_avg_list"]):
        S_m17 = S_forced_dec17 + S_obs_dec17 + W17 @ C_iv_m @ W17.T
        d2_m = float(r_dec17 @ np.linalg.inv(S_m17) @ r_dec17)
        pval_m = float(chi2.sf(d2_m, df=17))
        sign, ld_m = np.linalg.slogdet(2.0 * np.pi * S_m17)
        assert sign > 0
        logS_m = float(-0.5 * (ld_m + d2_m))
        logS_vec.append(logS_m)
        cmip40_17dec[m_name] = {
            "ann_iv_sd_K": ind40[m_name]["ann_iv_sd_K"],
            "d32_K": ind40[m_name]["d32_K"],
            "decadal_17_chi2_D2": d2_m,
            "decadal_17_chi2_pval": pval_m,
            "decadal_17_log_pred_score": logS_m,
            "P_alr_15": ind40[m_name]["P_alr_15"],
            "P0_drop_m20_15": ind40[m_name]["P0_drop_m20_15"],
            "P0_drop_new_m20_15": ind40[m_name]["P0_drop_new_m20_15"],
            "P0_hold_m20_15": ind40[m_name]["P0_hold_m20_15"],
            "P0_hold_new_m20_15": ind40[m_name]["P0_hold_new_m20_15"],
            "ERF_aer_p50": ind40[m_name]["ERF_aer_p50"],
        }
    logS_arr = np.asarray(logS_vec, dtype=float)
    w_bma = np.exp(logS_arr - np.max(logS_arr))
    w_bma /= np.sum(w_bma)
    ess_bma = float(1.0 / np.sum(w_bma ** 2))
    for m_name, wb in zip(model_names, w_bma):
        cmip40_17dec[m_name]["bma_weight"] = float(wb)

    bma_summary = {"bma_effective_n_models": ess_bma}
    for mk in [
        "ann_iv_sd_K", "d32_K", "ERF_aer_p50", "P_alr_15",
        "P0_drop_m20_15", "P0_drop_new_m20_15", "P0_hold_m20_15", "P0_hold_new_m20_15",
    ]:
        vals = np.array([cmip40_17dec[m][mk] for m in model_names], dtype=float)
        bma_summary[mk] = {
            "unweighted_mean": float(np.mean(vals)),
            "bma_mean": float(np.sum(w_bma * vals)),
            "bma_p16": rz.w_quantiles(vals, w_bma, qs=(0.16,))["p16"],
            "bma_p50": rz.w_quantiles(vals, w_bma, qs=(0.50,))["p50"],
            "bma_p84": rz.w_quantiles(vals, w_bma, qs=(0.84,))["p84"],
        }
    n_rej_005 = int(sum(1 for m in model_names if cmip40_17dec[m]["decadal_17_chi2_pval"] < 0.05))
    bma_summary["n_models_rejected_p_lt_0p05"] = n_rej_005
    bma_summary["worst_3_by_logS17"] = sorted(
        [(m, cmip40_17dec[m]["d32_K"], cmip40_17dec[m]["decadal_17_chi2_D2"],
          cmip40_17dec[m]["decadal_17_chi2_pval"], cmip40_17dec[m]["decadal_17_log_pred_score"],
          cmip40_17dec[m]["bma_weight"]) for m in model_names],
        key=lambda t: t[4]
    )[:3]
    bma_summary["best_3_by_logS17"] = sorted(
        [(m, cmip40_17dec[m]["d32_K"], cmip40_17dec[m]["decadal_17_chi2_D2"],
          cmip40_17dec[m]["decadal_17_chi2_pval"], cmip40_17dec[m]["decadal_17_log_pred_score"],
          cmip40_17dec[m]["bma_weight"]) for m in model_names],
        key=lambda t: t[4], reverse=True
    )[:3]
    print(f"  BMA effective N models = {ess_bma:.1f}/40 (rejected p<0.05: {n_rej_005}/40)")
    print(f"  BMA ERF_aer: {bma_summary['ERF_aer_p50']['bma_mean']:.3f} | d32: {bma_summary['d32_K']['bma_mean']:.3f} K (16-84% [{bma_summary['d32_K']['bma_p16']:.3f},{bma_summary['d32_K']['bma_p84']:.3f}])")
    print(f"  BMA Alr>1.5: {bma_summary['P_alr_15']['bma_mean']*100:.1f}% (16-84% [{bma_summary['P_alr_15']['bma_p16']*100:.1f},{bma_summary['P_alr_15']['bma_p84']*100:.1f}]%)")
    print(f"  BMA P0_drop m20: {bma_summary['P0_drop_m20_15']['bma_mean']*100:.1f}% (new {bma_summary['P0_drop_new_m20_15']['bma_mean']*100:.1f}%) | "
          f"P0_hold m20: {bma_summary['P0_hold_m20_15']['bma_mean']*100:.1f}% (new {bma_summary['P0_hold_new_m20_15']['bma_mean']*100:.1f}%)")
    print("  Worst 3 models by 17-dec logS17:", [(t[0], round(t[1],3), round(t[2],1), round(t[3],4), round(t[4],2), round(t[5],4)) for t in bma_summary["worst_3_by_logS17"]])
    print("  Best  3 models by 17-dec logS17:", [(t[0], round(t[1],3), round(t[2],1), round(t[3],4), round(t[4],2), round(t[5],4)) for t in bma_summary["best_3_by_logS17"]])

    out = {
        "runtime_sec": float(time.time() - t0),
        "N": 200_000,
        "dt_yr": 0.5,
        "ESS_primary": ess_prim,
        "check1_warming_rates": warming_rates,
        "check2_full_record_1850_2025_ppc": ppc_results,
        "check3_igcc_1p37_anchored_across_17_specs": igcc_anchored,
        "check4_cmip6_40_model_17dec_bma": {
            "summary": bma_summary,
            "per_model": cmip40_17dec,
        },
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved {OUT_JSON} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
