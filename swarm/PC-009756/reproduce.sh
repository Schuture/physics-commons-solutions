#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

mkdir -p results figs

echo "[1/4] Analyzing 2D lattice EPM forecasting & distribution theories..."
python3 analyze_epm_deep.py epm_data results
python3 pf_corr_theory.py epm_data results

echo "[2/4] Analyzing 2D swap-equilibrated soft-disk glass..."
python3 analyze_glass.py glass_data results

echo "[3/4] Running EPM & glass sanity / convergence checks..."
python3 verify_checks.py epm_data glass_data results

echo "[4/4] Generating figures..."
python3 make_figures.py epm_data results glass_data results figs

echo "DONE: all results and figures reproduced in $ROOT/results and $ROOT/figs"
