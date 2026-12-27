"""
Offline master reproduction script for PC-000097 (Kinematically Coherent Satellite Planes
around the Milky Way and Andromeda).

Runs cleanly from ANY working directory on <= 2 CPU cores using only the bundled compact
datasets in submission/PC-000097/data/ (no network access required):
  1. plane_metrics.py       — self-tests (5 Gyr NFW energy conservation & convergence, ToI, poles)
  2. part1_m31_dr4_gpoa.py  — Dec 2026 Gaia DR4 M31 systemic PM audit + VLBA M33 + FIRE-2 mock M31
  3. part2_fire2_lifetimes.py — 14 FIRE-2 hydro + 7 matched DMO + 3 fine-cadence Kumar+25 test
  4. part3_mw_vpos_lmc.py   — LVDB v1.1.3 6D MW VPOS LMC-conditioned audit + live MW+LMC lifetimes
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

import sys
import time
import subprocess

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def run_step(script_name):
    path = os.path.join(SCRIPT_DIR, script_name)
    print(f"\n{'='*78}\nRUNNING {script_name}\n{'='*78}", flush=True)
    t0 = time.time()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "2"
    env["OPENBLAS_NUM_THREADS"] = "2"
    env["NUMBA_NUM_THREADS"] = "2"
    res = subprocess.run([sys.executable, path], env=env, check=True)
    print(f"[OK] {script_name} completed in {time.time() - t0:.1f}s (exit={res.returncode})", flush=True)


def main():
    t_all = time.time()
    for s in [
        "plane_metrics.py",
        "part1_m31_dr4_gpoa.py",
        "part2_fire2_lifetimes.py",
        "part3_mw_vpos_lmc.py",
    ]:
        run_step(s)
    print(f"\nALL PC-000097 PIPELINE STEPS COMPLETED CLEANLY in {time.time() - t_all:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
