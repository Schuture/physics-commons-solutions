#!/bin/sh
# Recompute from the bundled data. One process at a time, one numerical thread.
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
python3 chameleon_bounds.py
python3 symmetron_bounds.py
python3 benchmark_checks.py
python3 verify.py
python3 make_plots.py
