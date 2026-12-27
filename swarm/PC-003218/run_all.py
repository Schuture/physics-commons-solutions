"""
Single-command deterministic offline reproduction driver for PC-003218:
  1. Verifies cached offline hadronic CRDB v4.2 datasets (fetch_data.py)
  2. Runs nuclear transport unit tests & joint B/C + 3He/4He + C/O + O calibration (nuclear_transport.py)
  3. Runs Part I: M3 analytical identifiability bounds, Tomassetti (2015) benchmark, and M0/M3a..M3d fits (part1_m3_populations.py)
  4. Runs Part II: Hanusch+19 saddle-point theorem, M1 ionization test, M2 fine-tuning bounds, M1/M2 fits,
     +-15% cross-section bracket, Voyager 1 check, and N_R/N_M convergence tables (part2_m1_m2_mechanisms.py)

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-003218/run_all.py
"""
import os
import sys
import time
import subprocess

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")


def main():
    t0 = time.time()
    steps = [
        ("Data integrity check (offline)", [sys.executable, "submission/PC-003218/fetch_data.py"]),
        ("Nuclear transport calibration & unit tests", [sys.executable, "submission/PC-003218/nuclear_transport.py"]),
        ("Part I: M3 analytical bounds & population superpositions", [sys.executable, "submission/PC-003218/part1_m3_populations.py"]),
        ("Part II: M1 & M2 mechanisms, systematics & convergence", [sys.executable, "submission/PC-003218/part2_m1_m2_mechanisms.py"]),
        ("Part III: Observational summary, differential XS bracket & fitted-model convergence", [sys.executable, "submission/PC-003218/part3_diagnostics.py"]),
    ]
    for label, cmd in steps:
        ts = time.time()
        print(f"\n==================== {label} ====================", flush=True)
        res = subprocess.run(cmd, check=True)
        print(f"--- Finished {label} in {time.time() - ts:.1f}s (exit={res.returncode}) ---", flush=True)
    print(f"\nALL PC-003218 COMPUTATIONS COMPLETED IN {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
