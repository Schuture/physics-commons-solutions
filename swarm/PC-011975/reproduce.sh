#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
HERE="$(cd "$(dirname "$0")" && pwd)"
export TMPDIR="${HERE}/../../.tmp/PC-011975"
mkdir -p "${TMPDIR}"

python3 -u "${HERE}/lisa_model.py"
python3 -u "${HERE}/run_experiments.py" --part expC
python3 -u "${HERE}/run_experiments.py" --part expD
python3 -u "${HERE}/run_experiments.py" --part expA
python3 -u "${HERE}/run_experiments.py" --part expB
python3 -u "${HERE}/fix_convergence.py"
python3 -u "${HERE}/plot_results.py"
