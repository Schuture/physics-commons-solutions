#!/usr/bin/env python3
"""
Standalone sanity & convergence checks printed during reproduce.sh:
  1. Exact EPM Eshelby kernel & force-balance spatial autocorrelation values
  2. Exact EPM PF_corr_2ax_S summary (16 cutoff-converged & 21 fixed-truncation ensembles)
  3. Exact glass dgam & ftol convergence table (paired same-seed diffs)
  4. Exact glass FSS summary table (N=1024, 2048, 4096)
  5. Exact glass preload-adjusted gam_pk + sig0/G0 & phi_eff partial correlations
  6. Exact EPM tested summary-feature CV bounds vs independent post-yield replay & min_line identity
"""
import os, sys
import numpy as np
import pandas as pd
from scipy import stats
from pf_corr_theory import eshelby_and_autocorr

def main(epm_dir, glass_dir, res_dir):
    print("=== [Check 1] EPM Eshelby kernel & force-balance autocorrelation ===")
    for N in [128, 256, 512]:
        E1d, C1d, vf = eshelby_and_autocorr(N)
        print(f"  N={N:3d}: E(0,0)={E1d[0]:.5f} E(0,1)={E1d[1]:.5f} var_fac={vf:.5f} "
              f"C(0,1)={C1d[1]:.5f} C(0,2)={C1d[2]:.5f} C(0,3)={C1d[3]:.5f}")

    print("\n=== [Check 2] EPM PF_corr_2ax_S summary (16 l0<=0.075 & all 21 Gaussian ensembles) ===")
    adf = pd.read_csv(os.path.join(res_dir, "epm_ablation_metrics.csv"))
    print("  -- Cutoff-converged (l0 <= 0.075, 16 ensembles) --")
    print(adf[adf["l0"] <= 0.075].groupby("model")[["ks", "w1", "nll", "crps"]].mean().sort_values("ks").to_string())
    print("  -- All 21 brittle Gaussian ensembles (fixed M=8, N_ev=24) --")
    print(adf.groupby("model")[["ks", "w1", "nll", "crps"]].mean().sort_values("ks").to_string())

    print("\n=== [Check 3] Glass dgam / ftol convergence (same 6 seeds, N=1024, Tini=0.035) ===")
    base_f = os.path.join(glass_dir, "glass_N1024_T0.035_summary.csv")
    dg_f = os.path.join(glass_dir, "conv_N1024_T0.035_dg2e4_summary.csv")
    ft_f = os.path.join(glass_dir, "conv_N1024_T0.035_ft1e10_summary.csv")
    if all(os.path.exists(p) for p in [base_f, dg_f, ft_f]):
        b = pd.read_csv(base_f).head(6).reset_index(drop=True)
        d = pd.read_csv(dg_f).reset_index(drop=True)
        t = pd.read_csv(ft_f).reset_index(drop=True)
        for label, o in [("dg=2e-4 vs 5e-4", d), ("ftol=1e-10 vs 1e-8", t)]:
            dpk = (o["gam_peak"] - b["gam_peak"]).values
            dd05 = (o["gam_drop05"] - b["gam_drop05"]).values
            df_ = (o["gam_f"] - b["gam_f"]).values
            dg0 = (o["G0"] - b["G0"]).values
            print(f"  {label:18s}: |dg_pk| med={np.median(np.abs(dpk)):.5f} max={np.max(np.abs(dpk)):.5f}; "
                  f"|dg_d05| med={np.median(np.abs(dd05)):.5f}; |dg_f| med={np.median(np.abs(df_)):.5f}; "
                  f"|dG0| max={np.max(np.abs(dg0)):.2e}")

    print("\n=== [Check 4] Glass summary & FSS ===")
    ss_f = os.path.join(res_dir, "glass_summary_stats.csv")
    if os.path.exists(ss_f):
        ss = pd.read_csv(ss_f)
        cols = ["tag", "N", "L", "Tini", "n", "e0_mean", "G0_mean", "gam_f_mean", "gam_f_std",
                "gam_pk_mean", "gam_pk_std", "dsig_f_mean", "gam_first_mean", "kap2_first_med", "kap2_drop_med"]
        cols = [c for c in cols if c in ss.columns]
        print(ss[cols].sort_values(["N", "Tini"]).to_string(index=False))

    print("\n=== [Check 5] Glass preload-corrected & phi_eff-controlled correlations (N=1024) ===")
    for T in ["0.035", "0.055", "0.075", "0.100"]:
        mp = os.path.join(res_dir, f"glass_N1024_T{T}_merged.csv")
        if not os.path.exists(mp): continue
        df = pd.read_csv(mp)
        gpk_c = df["gam_peak"] + df["sig0"] / df["G0"]
        r_sig0 = stats.spearmanr(df["sig0"], df["gam_peak"]).statistic
        r_phi_pk = stats.spearmanr(df["phi_eff"], df["gam_peak"]).statistic if "phi_eff" in df else np.nan
        r_lam1 = stats.spearmanr(df["lam_1"], gpk_c, nan_policy="omit").statistic if "lam_1" in df else np.nan
        r_gfld = stats.spearmanr(df["gam_fold_min"], gpk_c, nan_policy="omit").statistic if "gam_fold_min" in df else np.nan
        r_pat = stats.spearmanr(df["pat_min"], gpk_c, nan_policy="omit").statistic if "pat_min" in df else np.nan
        r_e0 = stats.spearmanr(df["e0"], gpk_c, nan_policy="omit").statistic
        r_g1 = stats.spearmanr(df["gam_first_ev"], gpk_c, nan_policy="omit").statistic
        print(f"  T={T}: rho(sig0,gpk)={r_sig0:+.3f} rho(phi,gpk)={r_phi_pk:+.3f} | "
              f"preload-corr gpk+s0/G0: e0={r_e0:+.3f} lam1={r_lam1:+.3f} gfold={r_gfld:+.3f} pat_min={r_pat:+.3f} g1st={r_g1:+.3f}")

    print("\n=== [Check 6] EPM N=128 Gaussian: tested CV models vs independent post-yield replay ===")
    fdf = pd.read_csv(os.path.join(res_dir, "epm_forecast_deep.csv"))
    g128 = fdf[(fdf["N"] == 128) & (fdf["dist"] == "Gauss") & (fdf["l0"] >= 0.075)]
    top5 = g128.sort_values("r2", ascending=False).head(5)
    print("  Top-5 tested CV models in Gaussian N=128 (l0=0.075..0.150):")
    print(top5[["l0", "model", "n", "r2", "r2_lo", "r2_hi", "rho"]].to_string(index=False))
    print(f"  Count with r2_lo > 0 among all {len(g128)} (l0, model) pairs: {(g128['r2_lo'] > 0).sum()}")
    df125 = pd.read_csv(os.path.join(epm_dir, "epm_N128_G_l0.125_summary.csv"))
    max_ml_diff = float(np.max(np.abs(df125["min_line_mean"] - df125["gap_mean"])))
    print(f"  Force-balance zero-mode identity at N=128 l0=0.125: max|min_line_mean - gap_mean| = {max_ml_diff:.2e}")
    from analyze_epm_deep import cv_forecast_full
    df125["gam_f_corr"] = df125["gam_f"] - (df125["gap_mean"] - 1.0)
    r_ml_corr = cv_forecast_full(df125, ["min_line_mean"], "gam_f_corr")["r2"]
    print(f"  Zero-mode-corrected gam_f - (gap_mean - 1) CV R^2 for min_line at l0=0.125: {r_ml_corr:+.4f}")
    rep_f = os.path.join(res_dir, "epm_replay_forecast.csv")
    if os.path.exists(rep_f):
        rdf = pd.read_csv(rep_f)
        print("  Independent post-yield replay (parameter-free forecast of original gam_f):")
        cols = ["dist", "N", "l0", "n", "max_orig_check_diff", "r2_rerun", "r2_rerun_lo", "r2_rerun_hi",
                "r_pearson", "r2_bayes_est", "r2_det0", "best_overall_r2"]
        print(rdf[cols].to_string(index=False))
    nuc_f = os.path.join(res_dir, "epm_unloaded_nuclei_forecast.csv")
    if os.path.exists(nuc_f):
        ndf = pd.read_csv(nuc_f)
        print("  Unloaded static Eshelby-nucleus 5-fold CV (zero pre-failure rearrangements):")
        print(ndf[ndf["model"].isin(["g1d_k4", "g2d_span"])][["l0", "model", "r2", "r2_lo", "r2_hi", "rho", "bias_raw"]].to_string(index=False))
    lw_f = os.path.join(res_dir, "epm_replay_lw_sweep.csv")
    if os.path.exists(lw_f):
        lwdf = pd.read_csv(lw_f)
        print("  Post-yield noise amplitude lw sweep (N=128, Gaussian):")
        print(lwdf[["l0", "lw", "r2_rerun", "r2_rerun_lo", "r2_rerun_hi", "r_pearson", "r2_bayes_est"]].to_string(index=False))

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
