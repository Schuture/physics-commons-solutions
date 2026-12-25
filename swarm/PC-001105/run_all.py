#!/usr/bin/env python3
"""
End-to-end reproducible runner for all PC-001105 verification scripts.
Runs every script in submission/PC-001105/ with OMP_NUM_THREADS=1 and verifies
exit code 0 on all 9 scripts.
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "monoclinic_cohom.py",
    "analyze_nonsoh.py",
    "full_check_1_to_15.py",
    "verify_wyckoff_and_cyclic.py",
    "solve_20_cyclic.py",
    "solve_d2_and_bieberbach.py",
    "solve_all_d2.py",
    "verify_all_42_master.py",
    "verify_extras.py",
]

def main():
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    t0 = time.time()
    for idx, s in enumerate(SCRIPTS, 1):
        path = os.path.join(HERE, s)
        print(f"\n{'='*72}\n[{idx}/{len(SCRIPTS)}] Running {s}\n{'='*72}", flush=True)
        ts = time.time()
        res = subprocess.run([sys.executable, path], env=env, cwd=HERE)
        dt = time.time() - ts
        if res.returncode != 0:
            print(f"\nFAILED: {s} exited with code {res.returncode} after {dt:.1f}s")
            sys.exit(res.returncode)
        print(f"[OK] {s} completed in {dt:.1f}s", flush=True)
    print(f"\n{'='*72}\nALL {len(SCRIPTS)} SCRIPTS PASSED in {time.time() - t0:.1f}s\n{'='*72}")

if __name__ == "__main__":
    main()
