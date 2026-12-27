#!/usr/bin/env bash
set -euo pipefail
# Reproduce all PC-013877 results and figures from compact verified datasets in data/.
# Core budget: max 2 CPU cores.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
python3 code/run_benchmark.py
python3 code/run_identifiability.py
python3 code/run_at2017gfo.py
python3 code/run_extras.py
python3 code/make_figures.py
echo "All PC-013877 results and figures reproduced."
