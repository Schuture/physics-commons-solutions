"""Single reproduction entry point for PC-003873.

Usage:
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 submission/PC-003873/run_all.py
"""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "01_theory_and_limiting_cases.py",
    "02_amoc_amazon.py",
    "03_gis_wais_amoc.py",
    "04_bidirectional_gis_amoc.py",
    "make_figures.py",
]


def main() -> None:
    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "1")
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    env.setdefault("MKL_NUM_THREADS", "1")
    for s in SCRIPTS:
        path = os.path.join(HERE, s)
        if not os.path.exists(path):
            print(f"[SKIP] {s} not found")
            continue
        print(f"\n==================== {s} ====================", flush=True)
        res = subprocess.run([sys.executable, path], env=env)
        if res.returncode != 0:
            raise SystemExit(res.returncode)
    print("\nAll modules finished successfully.")


if __name__ == "__main__":
    main()
