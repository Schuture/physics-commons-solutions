#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$PWD/.tmp/PC-016208"
mkdir -p "$TMPDIR"
python3 submission/PC-016208/download_sxs.py
python3 submission/PC-016208/sxs_rpdmb.py
python3 submission/PC-016208/run_experiments.py --stage all
python3 submission/PC-016208/make_figures.py
