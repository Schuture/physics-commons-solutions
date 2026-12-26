#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export TMPDIR="${ROOT}/.tmp/PC-003731"
mkdir -p "${TMPDIR}" "${ROOT}/submission/PC-003731/data"

cd "${ROOT}/submission/PC-003731"
python3 -u skyrme.py
python3 -u run_stage1_etf.py
python3 -u run_stage2_bloch.py
python3 -u run_inverted_phases.py
python3 -u run_supplements.py
python3 -u run_convergence.py
python3 -u run_fine_transitions.py
