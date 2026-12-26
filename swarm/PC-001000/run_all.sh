#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
cd "$(dirname "$0")"
python3 -u src/age_distributions.py
python3 -u src/run_fits.py
python3 -u src/age_comparison.py
python3 -u src/extra_diagnostics.py
python3 -u src/refine_1d_480.py
python3 -u src/make_figures.py
echo "ALL PC-001000 OUTPUTS REPRODUCED."
