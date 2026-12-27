"""Single-command deterministic reproduction driver for PC-004797:
Physical Origin of the Compact TeV Halos around Middle-Aged Pulsars (Geminga & Monogem).

Usage (<=2 cores, single-threaded BLAS/Numba):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 submission/PC-004797/run_all.py

Runs all three coupled quantitative modules, all limiting-case verifications,
and all 4-level resolution convergence tables, saving complete machine-readable
results to submission/PC-004797/results_summary.json.
"""

import json
import os
import sys
import time
from pathlib import Path

# Ensure submission/PC-004797 is on sys.path regardless of CWD
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import module1_aniso_ballistic as m1
import module2_self_generated as m2
import module3_snr_and_compare as m3


def main():
    t0 = time.time()
    print("=" * 78)
    print("PC-004797 REPRODUCTION SUITE: GEMINGA & MONOGEM COMPACT TeV HALOS")
    print("=" * 78)

    ver1 = m1.run_module1_verifications()
    rec1 = m1.analyze_isotropic_ballistic_recchia()
    ani1 = m1.analyze_anisotropic_joint()
    res2 = m2.run_module2_suite()
    res3 = m3.run_module3_suite()

    # Unified quantitative model-comparison summary (11 HAWC 2024 data points per pulsar:
    # 3 energy bands in Table 5 + 4 quadrant D_0 and 4 quadrant eta in Table 6)
    summary = {
        "runtime_seconds": round(time.time() - t0, 2),
        "module1": {
            "verifications": ver1,
            "isotropic_ballistic_recchia": rec1,
            "anisotropic_joint": ani1,
        },
        "module2_self_generated": res2,
        "module3_snr_boris": res3,
    }

    out_path = HERE / "results_summary.json"
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)

    print("\n" + "=" * 78)
    print(f"ALL 3 MODULES COMPLETE in {summary['runtime_seconds']:.1f} s -> {out_path}")
    print("=" * 78)


if __name__ == "__main__":
    main()
