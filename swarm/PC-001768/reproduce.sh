#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2
export NUMBA_NUM_THREADS=2

python3 run_exp1_benchmarks.py
python3 run_exp2_overlap_map.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_exp3_coupling.py
python3 run_exp4_convergence.py
python3 make_figures.py
