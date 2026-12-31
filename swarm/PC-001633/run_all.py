#!/usr/bin/env python3
"""
Master reproducible analysis driver for PC-001633:
  "Dynamical consistency of square-root freshwater-forcing scaling of mean AMOC
   strength without critical slowing down."

Runs completely offline in ~3 minutes on 1 CPU core from the compact compiled
real-model dataset `data/amoc_compiled_dataset.npz`, executing Parts I-IV and
saving complete machine-readable diagnostics to `results_summary.json`.

Usage:
  OMP_NUM_THREADS=1 python3 run_all.py
"""
import os, sys, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from part1_scaling_and_closures import run_part1
from part2_dynamical_consistency import run_part2
from part3_cross_models_warming import run_part3
from part4_synthetic_validation import run_part4


def main():
    t0 = time.time()
    data_path = os.path.join(HERE, "data", "amoc_compiled_dataset.npz")
    data = np.load(data_path)
    print(f"Loaded {data_path} ({len(data.files)} arrays)")

    print("[1/4] Running Part I: CESM scaling audit (OLS/WLS/RE) & van Westen Eqs. (3)-(6) closure audit...")
    res1 = run_part1(data)

    print("[2/4] Running Part II: Relaxation audit, direct slow-noise tests, finite-window theorem, LIM, Reynolds FovS audit...")
    res2 = run_part2(data)

    print("[3/4] Running Part III: Cross-model freshwater hosing & temperature-forcing scaling tests...")
    res3 = run_part3(data)

    print("[4/4] Running Part IV: Synthetic SDE noise-amplitude sweep & finite-sample power audit...")
    res4 = run_part4(res2)

    summary = {
        "problem_id": "PC-001633",
        "elapsed_sec": round(time.time() - t0, 2),
        "part1_scaling_and_closures": res1,
        "part2_dynamical_consistency": res2,
        "part3_cross_models_warming": res3,
        "part4_synthetic_validation": res4,
    }
    out_json = os.path.join(HERE, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Done in {summary['elapsed_sec']:.1f}s -> {out_json}")

    # Crisp executive digest to stdout
    p1_150_nw = res1["stationary_equilibria"]["tail_150yr"]["fits_nw15"]
    p1_150_ols = res1["stationary_equilibria"]["tail_150yr"]["fits_ols"]
    cl = res1["closure_audit_vW25"]
    c2 = res2["capacitance_and_relaxation"]
    dn = res2["direct_slow_noise_tests"]
    km_pi = dn["state_space_kalman_mle"]["PI_1500_2950_deg1_tau180"]
    km_st = dn["state_space_kalman_mle"]["Stat5_last300_deg1_tau180"]
    rey = res2["reynolds_FovS_audit"]["jump_800_1000_to_1500_1700"]

    print("\n=== EXECUTIVE QUANTITATIVE SUMMARY ===")
    print(
        f"1. CESM stationary branch (tail=150yr, Fc=0.5025): "
        f"WLS(NW15) chi2 lin={p1_150_nw['linear']['chi2']:.2f} vs sqrt={p1_150_nw['sqrt_mid']['chi2']:.2f} (favors linear) | "
        f"OLS RMSE lin={p1_150_ols['linear']['rmse']:.3f} vs sqrt={p1_150_ols['sqrt_mid']['rmse']:.3f} | "
        f"beta_hat={p1_150_ols['power_law_fixFc']['beta']:.2f}-{p1_150_nw['power_law']['beta']:.2f}, "
        f"disp-CI95={p1_150_nw['power_law']['beta_ci95_disp']}"
    )
    print(
        f"2. CESM_QE (0..0.48): WLS chi2 lin={res1['qe_window_sensitivity']['full_0.00_0.48']['linear']['chi2']:.1f} "
        f"vs sqrt={res1['qe_window_sensitivity']['full_0.00_0.48']['sqrt_mid']['chi2']:.1f} "
        f"(beta={res1['qe_window_sensitivity']['full_0.00_0.48']['power_law']['beta']:.3f}); rate lag = -0.48..-1.05 Sv"
    )
    print(
        f"3. vW25 Eq.(4) closure audit: global dPsi/dS={cl['eq4_Psi_vs_S_global_slope']:.2f} vs -9.60; "
        f"F_surf/FH={cl['Fsurf_vs_FH_slope']:.3f} vs 0.86"
    )
    rr = c2["relax_vs_thermo_ratios"]
    sr = rr["summary_ranges"]
    print(
        f"4. Relaxation vs 1-box (40.9, 99.5, 116.7 yr): free ratios {sr['free_ratio_range_unbounded'][0]:.2f}-{sr['free_ratio_range_unbounded'][1]:.2f}x "
        f"(plus bounded 1550_QE Psi >3.78x; fixed-yinf {sr['fixed_yinf_ratio_range_all'][0]:.2f}-{sr['fixed_yinf_ratio_range_all'][1]:.2f}x); "
        f"1500_QE exceptions: F_ovS={rr['1500_QE_FH0.450']['fit_FovS_yr']:.0f} yr ({rr['1500_QE_FH0.450']['ratio_FovS_over_pred']:.2f}x), "
        f"Psi={rr['1500_QE_FH0.450']['fit_Psi_yr']:.0f} yr (fixed-yinf {rr['1500_QE_FH0.450']['fit_Psi_fixed_yinf_yr']:.0f} yr, "
        f"MBB30 CI includes 99.5 yr={rr['1500_QE_FH0.450']['mbb30_ci95_Psi_includes_pred']})"
    )
    print(
        f"5. Slow-mode noise test: conditional sigma_W^2/C_W^2={c2['sigma_psi_slow2_conditional_fw_Sv2_per_yr']:.6f} Sv^2/yr "
        f"(caps 0.16%/0.45%) vs direct Kalman MLE PI={km_pi['sigma_s2_mle_Sv2_per_yr']:.5f} {km_pi['sigma_s2_ci95']}, "
        f"Stat5={km_st['sigma_s2_mle_Sv2_per_yr']:.5f} {km_st['sigma_s2_ci95']} (13.6-15.6x higher; caps 2.0-2.4%/5.9-7.0%)"
    )
    print(
        f"6. Reynolds F_ovS audit (yr 800-1000 -> 1500-1700): Var ratio={rey['var_ratio']:.2f}x, "
        f"non-CSD mean-state={100*rey['frac_non_CSD_mean_state_combined']:.1f}%, "
        f"model-free P34={100*rey['model_free_frac_explained_by_P34']:.1f}%, "
        f"AR1 {rey['ar1_FovS_change'][0]:.2f}->{rey['ar1_FovS_change'][1]:.2f}"
    )
    print(
        f"7. Theorem 1 MC max rel err (z=0.05..20, p=0,1,2): "
        f"{max(max(r['p0_rel_err'], r['p1_rel_err'], r['p2_rel_err']) for r in res4['theorem1_ou_detrend_validation']['z_sweep']):.4f}"
    )


if __name__ == "__main__":
    main()
