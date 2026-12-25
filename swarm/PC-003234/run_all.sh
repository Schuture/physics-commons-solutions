#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

DATA_DIR="${1:-.tmp/PC-003234}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

python3 "$SCRIPT_DIR/fetch_data.py" --data-dir "$DATA_DIR"
python3 "$SCRIPT_DIR/theory_analysis.py"
python3 "$SCRIPT_DIR/analyze_roskilde.py" --data-dir "$DATA_DIR"
python3 "$SCRIPT_DIR/shear_compliance_test.py" --data-dir "$DATA_DIR"
python3 "$SCRIPT_DIR/make_figures.py" --data-dir "$DATA_DIR"
python3 "$SCRIPT_DIR/fig5_and_checks.py" --data-dir "$DATA_DIR"
