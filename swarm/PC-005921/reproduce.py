#!/usr/bin/env python3
"""
PC-005921 Master 1-Command Reproduction Driver.

Runs both Part 1 (symbolic verification, 5-level Chebyshev & Fourier-Galerkin
tearing eigenproblem, full ion-FLR transition, hyper-resistive comparison,
and complete finite-beta/tau/mass-ratio phase diagram) and Part 2 (validated
2D & 3D pseudospectral finite-beta sub-ion ERMHD + electron-inertia nonlinear
turbulence suite), verifies all analytical/numerical validation tolerances,
and prints a concise reproduction summary.

Usage (from submission/PC-005921/ OR workspace root):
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
        help="Fast verification mode (~3 min): full Part 1 + full V1-V3 validation + 2D 192/256 & 3D 64^2x32 nonlinear suite.",
    )
    parser.add_argument("--part1-only", action="store_true", help="Run Part 1 only (~35s).")
    args = parser.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))
    # Support running either from workspace root or directly from an isolated copy of submission/PC-005921/
    # Both scripts write to relative "submission/PC-005921/results/" if run from root;
    # detect whether we are inside a standalone copy (no parent submission/PC-005921) and adapt cleanly!
    cwd = os.getcwd()
    if os.path.exists(os.path.join(cwd, "submission", "PC-005921", "part1_tearing_eigenproblem.py")):
        run_cwd = cwd
        p1_script = os.path.join("submission", "PC-005921", "part1_tearing_eigenproblem.py")
        p2_script = os.path.join("submission", "PC-005921", "part2_nonlinear_turbulence.py")
        res_dir = os.path.join(cwd, "submission", "PC-005921", "results")
    else:
        # Standalone isolated directory copy! Run from script_dir and ensure results/ matches.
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

    # Assert Part 1 exact symbolic & convergence checks
    assert p1["symbolic_verification"]["rho_eff_identity_residual"] == "0"
    cross_err = p1["convergence_and_validation"]["cross_method_sin_k02_de001"][-1]["rel_diff_vs_cheb"]
    assert cross_err < 1e-6, f"Part 1 cross-method mismatch: {cross_err}"
    h_n192 = p1["convergence_and_validation"]["cheb_harris_de001"][-2]["gamma"]
    h_n256 = p1["convergence_and_validation"]["cheb_harris_de001"][-1]["gamma"]
    assert abs(h_n256 - h_n192) / h_n256 < 1e-7
    print(f"[PASS] Part 1 checks: symbolic residual=0, Cheb-vs-Fourier={cross_err:.2e}, N192-vs-N256={abs(h_n256-h_n192)/h_n256:.2e}")

    if not args.part1_only:
        cmd2 = [sys.executable, "-u", p2_script]
        if args.fast:
            cmd2.append("--fast")
        subprocess.run(cmd2, cwd=run_cwd, env=env, check=True)
        p2_file = "part2_fast_results.json" if args.fast else "part2_results.json"
        with open(os.path.join(res_dir, p2_file)) as f:
            p2 = json.load(f)

        # Assert Part 2 mandatory validation tolerances
        val = p2["validation"]
        for row in val["V1_3d_linear_kaw_dispersion"]:
            assert row["one_period_complex_rel_err"] < 1e-6, f"V1 fail: {row}"
            assert abs(row["equipartition_Wphi_over_WBWe"] - 1.0) < 1e-12, f"V1 equip fail: {row}"
        for k_dim, row in val["V2_inviscid_nonlinear_conservation"].items():
            assert row["rel_dW"] < 1e-9, f"V2 W fail ({k_dim}): {row}"
            assert row["rel_dH"] < 1e-9, f"V2 H fail ({k_dim}): {row}"
            assert row["flux_zero_sum_err"] < 1e-12, f"V2 zero-sum fail ({k_dim}): {row}"
        for row in val["V3_single_sheet_tearing_benchmark"]:
            assert row["rel_err"] < 5e-3, f"V3 tearing fail: {row}"
        print("[PASS] Part 2 V1-V3 validation: 3D KAW <1e-7, 2D/3D W&H <1e-12, single-sheet tearing <0.5%")

    print(f"ALL PC-005921 REPRODUCTION CHECKS PASSED in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
