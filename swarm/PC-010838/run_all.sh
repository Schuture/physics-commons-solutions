#!/usr/bin/env bash
# Reproducible 1-core pipeline for PC-010838.
# Usage:
#   bash submission/PC-010838/run_all.sh          # full pipeline incl. ~61 min Exp 1-4 benchmark suite
#   bash submission/PC-010838/run_all.sh --fast   # theorems + exact Thm 2 + cortical analysis + figures (~5 min)
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export PYTHONPATH="submission/PC-010838${PYTHONPATH:+:$PYTHONPATH}"

FAST=0
if [[ "${1:-}" == "--fast" ]]; then
  FAST=1
fi

python3 submission/PC-010838/verify_theorem2_exact.py
python3 submission/PC-010838/verify_theorems.py
if [[ "$FAST" -eq 0 ]]; then
  python3 submission/PC-010838/run_benchmarks.py
fi
python3 submission/PC-010838/analyze_cortical.py
python3 submission/PC-010838/make_figures.py
echo "PC-010838 pipeline complete."
