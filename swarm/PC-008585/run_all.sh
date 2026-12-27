#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
export NUMBA_NUM_THREADS="${NUMBA_NUM_THREADS:-2}"
python3 -u "${SCRIPT_DIR}/src/stage1_rel_losscone.py"
python3 -u "${SCRIPT_DIR}/src/stage2_hills_scaling.py"
python3 -u "${SCRIPT_DIR}/src/stage3_intrinsic_rates.py"
python3 -u "${SCRIPT_DIR}/src/extra_checks.py"
python3 -u "${SCRIPT_DIR}/src/make_figures.py"
