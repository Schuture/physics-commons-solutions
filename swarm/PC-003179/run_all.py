#!/usr/bin/env python3
"""
Master reproducibility driver for PC-003179:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 run_all.py

Runs all 4 pipeline modules in order and verifies all outputs & benchmarks.
Total runtime: ~75 seconds on 1 CPU core.
"""

import time
import theorem1_variational_bounds as mod1
import bhmf_catalog_and_benchmarks as mod2
import discrete_spectrum_cw_audit as mod3
import extra_checks_and_plots as mod4


def main():
    t0 = time.time()
    print(">>> [1/4] Theorem 1: Variational Merger-Accretion-GR-Loss & Soltan Bounds")
    mod1.run()
    print(f"    completed in {time.time() - t0:.1f}s\n")

    t1 = time.time()
    print(">>> [2/4] Local BHMF Catalog & Literature Benchmarks")
    mod2.run()
    print(f"    completed in {time.time() - t1:.1f}s\n")

    t2 = time.time()
    print(">>> [3/4] Exact Compound-Poisson Free-Spectrum + CNM + CW + 2D Joint Audit")
    mod3.run()
    print(f"    completed in {time.time() - t2:.1f}s\n")

    t3 = time.time()
    print(">>> [4/4] Coupled Spin-Soltan-Bellman Synthesis, Fixed-A Ridge & Summary Figure")
    mod4.run()
    print(f"    completed in {time.time() - t3:.1f}s\n")

    print(f"ALL PC-003179 PIPELINE STEPS COMPLETED SUCCESSFULLY in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
