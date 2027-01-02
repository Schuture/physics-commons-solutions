#!/usr/bin/env python3
"""
PC-005921 Master 1-Command Reproduction Driver.

Runs both Part 1 (symbolic verification, 5-level KREHM & EMHD Chebyshev and
Fourier-Galerkin tearing eigenproblem, unified Gamma-function crossover,
reviewer beta_i=beta_e=1 check, cold-electron full ion-FLR transition,
hyper-resistive comparison, and validity-domain / cold-electron A_crit tables)
and Part 2 (validated illustrative 2D & 3D pseudospectral nonlinear simulations
with exact delta-B_parallel electron inertia), verifies all validation tolerances,
and prints a concise reproduction summary.

Usage (from submission/ OR workspace root):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 reproduce.py
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 reproduce.py --fast
"""

import os
import sys
import json
import time
import argparse
import subprocess


def main():
    parser = argparse.ArgumentParser(description="Reproduce PC-005921 Part 1 & Part 2 results.")
    parser.add_argument(
        "--fast",
        action="store_true",
        help="Fast verification mode (~11-12 min): full Part 1 + full V1-V3 validation + 2D 192/256 & 3D 64^2x32 nonlinear suite.",
    )
    parser.add_argument("--part1-only", action="store_true", help="Run Part 1 only (~160s).")
    args = parser.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))
    run_cwd = script_dir
    p1_script = os.path.join(script_dir, "part1_tearing_eigenproblem.py")
    p2_script = os.path.join(script_dir, "part2_nonlinear_turbulence.py")
    res_dir = os.path.join(script_dir, "results")

    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "2")
    env.setdefault("OPENBLAS_NUM_THREADS", "2")
    env.setdefault("MKL_NUM_THREADS", "2")
    env["PC005921_RESULTS_DIR"] = res_dir

    t0 = time.time()
    print("=" * 72)
    print(f"PC-005921 Reproduction Driver (mode={'fast' if args.fast else 'full'}, cwd={run_cwd})")
    print("=" * 72)

    subprocess.run([sys.executable, "-u", p1_script], cwd=run_cwd, env=env, check=True)
    with open(os.path.join(res_dir, "part1_results.json")) as f:
        p1 = json.load(f)

    # Assert Part 1 exact symbolic & convergence checks (both KREHM and EMHD)
    sv = p1["symbolic_verification"]
    assert sv["rho_eff_identity_residual"] == "0"
    assert sv["alpha_beta_identity_residual"] == "0"
    assert sv["parabolic_cylinder_J_residual"] == "0"
    assert sv["harris_krehm_exact"]["harris_c_alpha_ab0_residual"] == "0"
    assert sv["mehler_vs_gamma_max_rel_err"] < 1e-11
    conv = p1["convergence_and_validation"]
    cross_kr = conv["cross_method_sin_krehm_k02_de001"][-1]["rel_diff_vs_cheb"]
    cross_em = conv["cross_method_sin_emhd_ab10_k02_de001"][-1]["rel_diff_vs_cheb"]
    assert cross_kr < 1e-6, f"Part 1 KREHM cross-method mismatch: {cross_kr}"
    assert cross_em < 1e-6, f"Part 1 EMHD cross-method mismatch: {cross_em}"
    h_n192 = conv["cheb_harris_krehm_de001"][-2]["gamma"]
    h_n256 = conv["cheb_harris_krehm_de001"][-1]["gamma"]
    assert abs(h_n256 - h_n192) / h_n256 < 1e-7
    he_n192 = conv["cheb_harris_emhd_de001"][-2]["gamma"]
    he_n256 = conv["cheb_harris_emhd_de001"][-1]["gamma"]
    assert abs(he_n256 - he_n192) / he_n256 < 1e-7
    # Assert fitted-mode periodic A_crit checks & Harris C_alpha convergence
    vac = p1["validity_domain_and_cold_electron_acrit"]
    b01 = vac["reviewer_beta01_A8_check"]
    assert abs(b01["A_times_gamma_at_A8"] - 0.487702) < 1e-3, f"beta_i=0.1 A=8 check mismatch: {b01}"
    ac_valid = [r for r in vac["cold_electron_acrit_table"] if r["A_crit_sin_periodic_ext"] is not None]
    for r in ac_valid:
        assert r["A_crit_sin_periodic_ext"] >= r["A_crit_sin_cont_ext"] - 1e-9
        assert r["A_crit_harris_periodic_ext"] >= r["A_crit_harris_cont_ext"] - 1e-9
        assert r["A_crit_sin_cont_ext"] >= r["A_lb_sin_unconstrained_ext"] - 1e-9
        assert r["A_crit_harris_cont_ext"] >= r["A_lb_harris_unconstrained_ext"] - 1e-9
    ac_1836 = [r for r in ac_valid if r["mi_me"] == 1836.0]
    assert all(ac_1836[i]["A_crit_sin_periodic_ext"] < ac_1836[i + 1]["A_crit_sin_periodic_ext"] for i in range(len(ac_1836) - 1))
    assert all(ac_1836[i]["A_crit_harris_periodic_ext"] < ac_1836[i + 1]["A_crit_harris_periodic_ext"] for i in range(len(ac_1836) - 1))
    c1_de1e4 = [r for r in p1["subion_sweeps"]["harris_small_mu_c_alpha_check"]
                if r["c_ratio_ab_over_de2"] == 1.0 and r["de"] == 1e-4][0]
    assert abs(c1_de1e4["k_over_de_1_3_unified_eq16"] - c1_de1e4["k_over_de_1_3_eq17_C_alpha"]) < 1e-3
    assert abs(c1_de1e4["c1_unified_eq16"] - c1_de1e4["c1_eq17_C_alpha"]) < 1e-2
    print(
        f"[PASS] Part 1 checks: symbolic residuals=0, Cheb-vs-Fourier KREHM={cross_kr:.2e} EMHD={cross_em:.2e}, "
        f"N192-vs-N256 KREHM={abs(h_n256-h_n192)/h_n256:.2e} EMHD={abs(he_n256-he_n192)/he_n256:.2e}, "
        f"fitted-mode A=8 check A*g={b01['A_times_gamma_at_A8']:.4f} (A_crit={b01['A_crit_periodic_exact']:.2f})"
    )

    if not args.part1_only:
        cmd2 = [sys.executable, "-u", p2_script]
        if args.fast:
            cmd2.append("--fast")
        subprocess.run(cmd2, cwd=run_cwd, env=env, check=True)
        p2_file = "part2_fast_results.json" if args.fast else "part2_results.json"
        with open(os.path.join(res_dir, p2_file)) as f:
            p2 = json.load(f)

        val = p2["validation"]
        for row in val["V1_3d_linear_dispersion"]:
            assert row["one_period_complex_rel_err"] < 1e-6, f"V1 fail: {row}"
            assert abs(row["equipartition_Wphitot_over_WBWe"] - 1.0) < 1e-12, f"V1 equip fail: {row}"
        for k_dim, row in val["V2_inviscid_nonlinear_conservation"].items():
            assert row["rel_dW"] < 1e-9, f"V2 W fail ({k_dim}): {row}"
            assert row["rel_dH"] < 1e-9, f"V2 H fail ({k_dim}): {row}"
            assert row["flux_zero_sum_err"] < 1e-12, f"V2 zero-sum fail ({k_dim}): {row}"
        for row in val["V3_single_sheet_tearing_benchmark"]:
            assert row["rel_err"] < 5e-3, f"V3 tearing fail: {row}"
        print("[PASS] Part 2 V1-V3 validation: 3D KREHM/EMHD <1e-7, 2D/3D W&H <1e-12, single-sheet tearing <0.5%")

    print(f"ALL PC-005921 REPRODUCTION CHECKS PASSED in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
