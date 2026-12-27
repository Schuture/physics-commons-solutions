#!/usr/bin/env python3
"""
Master reproducible analysis driver for PC-001633:
  "Dynamical consistency of square-root freshwater-forcing scaling of mean AMOC
   strength without critical slowing down."

Runs completely offline in ~15-25 seconds on 1 CPU core from the compact compiled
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

    print("[1/4] Running Part I: CESM scaling audit & van Westen Eqs. (3)-(6) closure audit...")
    res1 = run_part1(data)

    print("[2/4] Running Part II: Dynamical consistency, capacitance, finite-window theorem, LIM, Reynolds FovS audit...")
    res2 = run_part2(data)

    print("[3/4] Running Part III: Cross-model freshwater hosing & temperature-forcing scaling tests...")
    res3 = run_part3(data)

    print("[4/4] Running Part IV: Synthetic SDE validation & finite-sample power audit...")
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

    # Print crisp executive digest to stdout
    p1_150 = res1["stationary_equilibria"]["tail_150yr"]["fits_nw15"]
    p1_mbb = res1["stationary_mbb_sensitivity"]["b_20yr"]
    cl = res1["closure_audit_vW25"]
    c2 = res2["capacitance_and_relaxation"]
    rey = res2["reynolds_FovS_audit"]["jump_800_1000_to_1500_1700"]
    print("\n=== EXECUTIVE QUANTITATIVE SUMMARY ===")
    print(f"1. CESM stationary branch (tail=150yr): RMSE lin={p1_150['linear']['rmse']:.3f}, sqrt_mid={p1_150['sqrt_mid']['rmse']:.3f}, PL={p1_150['power_law']['rmse']:.3f} (beta={p1_150['power_law']['beta']:.3f}, disp-CI95={p1_150['power_law']['beta_ci95_disp']}, MBB20 beta={p1_mbb['beta_median']:.3f} {p1_mbb['beta_ci95']})")
    print(f"2. CESM_QE (0..0.48): RMSE lin={res1['qe_window_sensitivity']['full_0.00_0.48']['linear']['rmse']:.3f} vs sqrt_mid={res1['qe_window_sensitivity']['full_0.00_0.48']['sqrt_mid']['rmse']:.3f} (beta={res1['qe_window_sensitivity']['full_0.00_0.48']['power_law']['beta']:.3f}); rate lag = -0.5..-1.05 Sv")
    print(f"3. vW25 Eq.(4) closure audit: global dPsi/dS = {cl['eq4_Psi_vs_S_global_slope']:.2f} vs assumed -9.60; local slopes = {cl['eq4_local_slopes']}; F_surf/FH = {cl['Fsurf_vs_FH_slope']:.3f} vs 0.86")
    print(f"4. Capacitance & slow diffusion: C_W = {c2['C_W_all_yr']:.2f} yr, sigma_W^2 = {c2['sigma_W2_Sv2_yr']:.5f} Sv^2*yr -> sigma_Psi_slow^2 = {c2['sigma_psi_slow2_Sv2_per_yr']:.6f} Sv^2/yr")
    print(f"   L=70y lin-detrend cap = {c2['finite_window_csd_budget']['L_70yr']['tau_inf']['pct_of_var_fast_p1']:.2f}% of Var_fast; L=200y cap = {c2['finite_window_csd_budget']['L_200yr']['tau_inf']['pct_of_var_fast_p1']:.2f}% of Var_fast; tau_detect = {c2['tau_detect_yr']:.0f} yr (dF_detect = {c2['dF_detect_Sv']:.5f} Sv)")
    print(f"5. Reynolds F_ovS audit (yr 800-1000 -> 1500-1700): Var ratio = {rey['var_ratio']:.2f}x, non-CSD mean-state (dP+cov) = {100*rey['frac_non_CSD_mean_state_combined']:.1f}%, pure dS = {100*rey['frac_pure_dS']:.1f}%, AR1 {rey['ar1_FovS_change'][0]:.2f}->{rey['ar1_FovS_change'][1]:.2f}")
    print(f"6. Synthetic OU Theorem 1 max rel err (z=0.05..20, p=0,1,2): {max(max(r['p0_rel_err'], r['p1_rel_err'], r['p2_rel_err']) for r in res4['theorem1_ou_detrend_validation']['z_sweep']):.4f}")


if __name__ == "__main__":
    main()
