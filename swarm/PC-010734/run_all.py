"""Reproducible end-to-end runner for PC-010734.

Runs all four verification and proof scripts sequentially on 1 CPU core
(OMP/OPENBLAS/MKL_NUM_THREADS=1, <1 GB RAM):
  1. ds4_wfcs.py                  -> wfcs_verification.json
  2. audit_2609_28639.py          -> audit_2609_28639_results.json
  3. test_nogo_and_diffops.py     -> nogo_scalar_results.json
  4. test_scalar_diffops_full.py  -> nogo_scalar_diffops_full.json
  5. test_graviton_nogo.py        -> nogo_graviton_results.json
"""
import os, subprocess, sys, time

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "ds4_wfcs.py",
    "audit_2609_28639.py",
    "test_nogo_and_diffops.py",
    "test_scalar_diffops_full.py",
    "test_graviton_nogo.py",
]

t0 = time.time()
for sc in SCRIPTS:
    path = os.path.join(HERE, sc)
    print(f"\n>>> RUNNING {sc} <<<", flush=True)
    ts = time.time()
    proc = subprocess.run([sys.executable, path], check=True)
    print(f">>> {sc} DONE in {time.time()-ts:.1f}s (rc={proc.returncode}) <<<", flush=True)
print(f"\nALL 5 SCRIPTS PASSED in {time.time()-t0:.1f}s total.")
