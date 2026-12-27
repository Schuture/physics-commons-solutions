#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python3 "$DIR/bmo_core_model.py" --validation-and-maps-only
python3 "$DIR/run_ensembles_fast.py"
python3 "$DIR/extra_checks.py"
python3 "$DIR/make_figures.py"
