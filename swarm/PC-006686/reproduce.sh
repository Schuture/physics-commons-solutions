#!/usr/bin/env bash
set -euo pipefail

# Single-core, <= 3 GB RAM reproducible pipeline for PC-006686
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export TMPDIR="${TMPDIR:-${SCRIPT_DIR}/.tmp}"
mkdir -p "${TMPDIR}" "${SCRIPT_DIR}/data"

echo "=== PC-006686: Running verification suite (verify_all.py) ==="
python3 -u "${SCRIPT_DIR}/verify_all.py"

echo "=== PC-006686: Running independent on-shell 3-body unitarity suite (verify_onshell_unitarity.py) ==="
python3 -u "${SCRIPT_DIR}/verify_onshell_unitarity.py"

echo "=== PC-006686: Running production benchmarks & ablations (run_benchmarks.py) ==="
python3 -u "${SCRIPT_DIR}/run_benchmarks.py"

echo "=== PC-006686: Done. Outputs in ${SCRIPT_DIR}/data/ ==="
