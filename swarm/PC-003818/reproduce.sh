#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"
python3 run_all.py --partB-only
python3 extra_checks.py
python3 run_all.py --partA-only
python3 spline_check.py
python3 zero_mode_check.py
python3 plot_spline.py
python3 verify_tables.py
