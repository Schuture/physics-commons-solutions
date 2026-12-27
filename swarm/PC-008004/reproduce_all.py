#!/usr/bin/env python3
"""
Master reproduction script for PC-008004 (Sr2RuO4 short-range Coulomb pairing).
Runs unit/benchmark verification, Experiment 1 (on-site + k-SOC INS-constrained scan),
Experiment 2 (nonlocal V_NN, V_NNN + k-SOC + Knight shift + pressure splitting),
and Experiment 3 (full convergence & quasi-3D checks) on <= 3 CPU cores.

Usage:
  OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 NUMBA_NUM_THREADS=3 python3 reproduce_all.py
"""
import os, sys, subprocess, time
os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")
os.environ.setdefault("NUMBA_NUM_THREADS", "3")

HERE = os.path.dirname(os.path.abspath(__file__))

def run_step(script):
    print(f"\n==================== Running {script} ====================", flush=True)
    t0 = time.time()
    subprocess.run([sys.executable, os.path.join(HERE, script)], check=True, env=os.environ)
    print(f"==================== Finished {script} in {time.time()-t0:.1f}s ====================", flush=True)

if __name__ == "__main__":
    t_start = time.time()
    for s in ["verify_unit_benchmarks.py", "exp1_onsite_scan.py", "exp2_nonlocal_scan.py", "exp3_convergence.py", "exp4_revision_crossings.py"]:
        run_step(s)
    print(f"\nALL PC-008004 EXPERIMENTS REPRODUCED IN {time.time()-t_start:.1f}s TOTAL.")
