#!/usr/bin/env python3
"""Reproduce all analytical verifications, model-discrimination tables,
bootstrap CIs, discriminability bounds, and diagnostic figures for PC-014272.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 submission/PC-014272/reproduce.py
Pass --reextract to also re-extract the CSVs from Bos et al. (2025)
arXiv:2508.15349v1 source PDFs in .tmp/pc014272/src_2508.15349/.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def run(script):
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    print(f"=== Running {script} ===")
    subprocess.run([sys.executable, os.path.join(HERE, script)], cwd=HERE, env=env, check=True)


def main():
    if "--reextract" in sys.argv:
        run("extract_and_audit.py")
    run("theory_verify.py")
    run("model_discrimination.py")
    run("extra_checks.py")
    run("make_figures.py")
    print("All PC-014272 outputs reproduced successfully.")


if __name__ == "__main__":
    main()
