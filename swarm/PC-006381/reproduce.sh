#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
REPO_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
export TMPDIR="$REPO_ROOT/.tmp/PC-006381"
mkdir -p "$TMPDIR"
cd "$REPO_ROOT/submission/PC-006381"

python3 nucleon_inputs.py
python3 racah_2bc.py
python3 m1_rpa.py
python3 compute_K_coefficients.py
