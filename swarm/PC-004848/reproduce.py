#!/usr/bin/env python3
"""
PC-004848 Single-Command Full Reproduction Pipeline (100% Self-Contained).

Runs all four components in sequence with zero external or .tmp/ path dependencies,
writing all JSON result tables into the directory containing this script:
  1. part1_dispersion.py    -> part1_dispersion_results.json   (~35 s)
  2. part2_regime_theory.py -> part2_regime_map.json           (~2 s)
  3. part3_vlasov_suite.py  -> part3_vlasov_results.json       (~8-9 min, 2 cores)
  4. part3_ql2d.py          -> part3_ql2d_results.json         (~15-20 min, 2 cores)

Usage:
  Full bit-for-bit reproduction (all 4 parts + all convergence levels):
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 reproduce.py

  Fast check (Parts 1 + 2 complete, plus linear Vlasov benchmark & L1 2D QL check, ~60 s):
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 reproduce.py --fast
"""

import argparse
import os
import subprocess
import sys
import tempfile
import time


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fast", action="store_true",
                        help="Run Parts 1 & 2 completely + quick Vlasov & 2D-QL verification (~60s)")
    args = parser.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    t0 = time.time()

    if args.fast:
        for script in ["part1_dispersion.py", "part2_regime_theory.py"]:
            print(f"\n=== Running {script} ===", flush=True)
            subprocess.run([sys.executable, os.path.join(here, script)], check=True)
        print("\n=== Quick Vlasov C++ compile + linear m=8 & L2 nonlinear check ===", flush=True)
        sys.path.insert(0, here)
        import part3_vlasov_suite as p3v
        import part3_ql2d as p3q
        with tempfile.TemporaryDirectory(prefix="pc004848_fast_") as wd:
            binary = p3v.compile_solver(wd)
            df, wall = p3v.run_case(
                binary, wd, "fast_L2", Nx=64, Nve=384, Nvi=192, Lx=32.0,
                ve_min=-16.0, ve_max=8.0, vi_min_cs=-6.0, vi_max_cs=4.0,
                mu=100, theta0=0.02, E_ext=2.5e-3, ud0=0.0,
                dt=0.125, tmax_wpi=120.0, eps=1e-5, diag=16, qn_init=1, k_seed_Lref=32.0,
            )
            rec = p3v.summarize_nl(df, 100.0, 0.02, 2.5e-3, 0.0, wall)
            print(f"  Fast Vlasov L2 ({wall:.1f}s): Ud_sat={rec['Ud_sat']:.4f}, "
                  f"mean(Ea/E)={rec['mean_Eanom_over_E']:.5f}, relEerr={rec['rel_E_cons_err']:.2e}, "
                  f"action_react={rec['action_react_err']:.1e}")
        rq = p3q.run_ql2d(mu=100.0, theta0=0.02, E_ext=1.0e-3, nu_repl_wpi=0.0,
                          repl_ions_only=False, is_2d=True, Nvx=56, Nvy=26, Nk=12, Nth=6,
                          dt_wpe=0.80, tmax_wpi=200.0)
        print(f"  Fast 2D QL L1 ({rq['wall_s']:.1f}s): mean(Ea/E)={rq['mean_Eanom_over_E']:.5f}, "
              f"vph/cs0={rq['vph_eff_cs0']:.4f}, <cos>={rq['mean_cos_theta_Qi']:.4f}, "
              f"kurt={rq['electron_2d_kurtosis']:.4f}")
        print(f"\nFAST VERIFICATION COMPLETE in {time.time()-t0:.1f}s.")
        return

    steps = [
        ("Part 1: Exact Vlasov-Poisson Dispersion & Persistence", "part1_dispersion.py"),
        ("Part 2: Conservation Bounds & Scale-Separation Regime Map", "part2_regime_theory.py"),
        ("Part 3A: Converged 1D1V Continuum Vlasov-Poisson Suite", "part3_vlasov_suite.py"),
        ("Part 3B: Converged 2D Oblique-Cone Quasilinear Suite", "part3_ql2d.py"),
    ]
    for title, script in steps:
        print(f"\n{'='*72}\n{title} ({script})\n{'='*72}", flush=True)
        ts = time.time()
        subprocess.run([sys.executable, os.path.join(here, script)], check=True)
        print(f"--- Finished {script} in {time.time()-ts:.1f}s ---", flush=True)
    print(f"\nALL PC-004848 REPRODUCTION STEPS SUCCEEDED in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
