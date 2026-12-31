"""Master reproduction script for PC-001999 (Bulava-Hansen pi-pi scattering spectral reconstruction).

Usage (1 CPU core):
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
  python3 run_all.py
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run_step(script: str) -> None:
    env = dict(os.environ)
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env[k] = "1"
    print(f"\n>>> Running {script} ...", flush=True)
    subprocess.run([sys.executable, str(HERE / script)], env=env, check=True)


def main() -> None:
    run_step("pipi_fv_model.py")
    run_step("hlt_solver.py")
    run_step("run_double_limit.py")
    run_step("run_hlt_study.py")
    run_step("run_pade_extension.py")
    run_step("run_wide_eps_pade.py")
    run_step("run_comparison_and_separation.py")
    run_step("run_robustness_checks.py")
    run_step("run_yf_full_study.py")
    print("\nAll PC-001999 computations and self-tests completed cleanly.")


if __name__ == "__main__":
    main()
