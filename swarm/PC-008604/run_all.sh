#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

DIR="$(cd "$(dirname "$0")" && pwd)"
python3 -u "$DIR/verify_solver.py"
python3 -u "$DIR/run_mechanism_sweep.py" --part 0
python3 -u "$DIR/run_lbl_hbl_sweep.py"
python3 -u "$DIR/run_mechanism_sweep.py" --merge
python3 -u "$DIR/population_analysis.py"
python3 -u "$DIR/make_plots.py"
python3 -u "$DIR/verify_addendum.py"
