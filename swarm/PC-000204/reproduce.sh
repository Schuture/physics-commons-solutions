#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
mkdir -p .tmp/PC-000204
export TMPDIR="$PWD/.tmp/PC-000204"

# Stage 1 (~12 min on 1 CPU core) requires .tmp/PC-000204/papers/energylevels.h5
# from arXiv:2610.23332v2 ancillary files (https://arxiv.org/src/2610.23332v2/anc/energylevels.h5).
# Skip Stage 1 if stage1_pwqc_results.json is already present and RUN_STAGE1!=1.
if [ "${RUN_STAGE1:-0}" = "1" ] || [ ! -f submission/PC-000204/data/stage1_pwqc_results.json ]; then
  python3 -u submission/PC-000204/stage1_basc_pwqc.py
fi

python3 -u submission/PC-000204/stage2_eft_trajectory.py
python3 -u submission/PC-000204/stage3_stm_3n.py
python3 -u submission/PC-000204/stage3_yamaguchi_crosscheck.py
python3 -u submission/PC-000204/stage4_plots_and_summary.py
