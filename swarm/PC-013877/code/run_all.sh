#!/usr/bin/env bash
set -euo pipefail
# Reproduce all PC-013877 results and figures from compact verified datasets in submission/PC-013877/data/.
# Core budget: max 2 CPU cores.
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export NUMBA_NUM_THREADS=2

cd "$(dirname "$0")/../../.."
python3 submission/PC-013877/code/run_benchmark.py
python3 submission/PC-013877/code/run_identifiability.py
python3 submission/PC-013877/code/run_at2017gfo.py
python3 submission/PC-013877/code/run_extras.py
python3 submission/PC-013877/code/make_figures.py
echo "All PC-013877 results and figures reproduced."
