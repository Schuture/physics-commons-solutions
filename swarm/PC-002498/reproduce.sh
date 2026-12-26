#!/bin/sh
# Rebuild the tables from the archived block data, without rerunning Lanczos.
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
python3 analyze_final.py 'data/pilot/sq_L*.dat' 'data/prod/sq_L*.dat' \
    --cyl 'data/pilot/cyl_L*.dat' --met 'data/pilot/met_L*.dat' \
    --json data/summary_final.json --csv data/estimator_comparison.csv \
    > data/summary_final.txt
python3 sensitivity.py > data/sensitivity.txt
python3 verify_fits.py
