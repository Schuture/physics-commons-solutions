#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2
python3 "${SCRIPT_DIR}/code/05_analyze_eei_gap.py"
python3 "${SCRIPT_DIR}/code/06_make_figures.py"
echo "PC-014658 offline reproduction complete."
