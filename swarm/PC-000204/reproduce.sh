#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "${TMPDIR:-$PWD/.tmp}"
export TMPDIR="${TMPDIR:-$PWD/.tmp}"

# Stage 1 (~12 min on 1 CPU core) requires energylevels.h5 from arXiv:2610.23332v2
# ancillary files (https://arxiv.org/src/2610.23332v2/anc/energylevels.h5); set
# ENERGYLEVELS_H5 or place it at data/energylevels.h5.
# Skip Stage 1 if stage1_pwqc_results.json is already present and RUN_STAGE1!=1.
if [ "${RUN_STAGE1:-0}" = "1" ] || [ ! -f "$SCRIPT_DIR/data/stage1_pwqc_results.json" ]; then
  python3 -u "$SCRIPT_DIR/stage1_basc_pwqc.py"
fi

python3 -u "$SCRIPT_DIR/stage2_eft_trajectory.py"
python3 -u "$SCRIPT_DIR/stage3_stm_3n.py"
python3 -u "$SCRIPT_DIR/stage3_yamaguchi_crosscheck.py"
python3 -u "$SCRIPT_DIR/stage4_plots_and_summary.py"
