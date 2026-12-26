#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

DATA_DIR="${1:-.tmp/PC-003234}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

mkdir -p "$DATA_DIR"
export MPLCONFIGDIR="$DATA_DIR/mplconfig"

python3 "$SCRIPT_DIR/fetch_data.py" --data-dir "$DATA_DIR"
python3 "$SCRIPT_DIR/theory_analysis.py"
python3 "$SCRIPT_DIR/analyze_roskilde.py" --data-dir "$DATA_DIR"
python3 "$SCRIPT_DIR/frequency_audit.py" --data-dir "$DATA_DIR"
python3 "$SCRIPT_DIR/reference_fits.py" --data-dir "$DATA_DIR"
python3 "$SCRIPT_DIR/shear_compliance_test.py" --data-dir "$DATA_DIR"
python3 "$SCRIPT_DIR/make_figures.py" --data-dir "$DATA_DIR"
python3 "$SCRIPT_DIR/fig5_and_checks.py" --data-dir "$DATA_DIR"
python3 "$SCRIPT_DIR/verify_revision.py"
