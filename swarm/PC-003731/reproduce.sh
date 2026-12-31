#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "${SCRIPT_DIR}/data"

cd "${SCRIPT_DIR}"
python3 -u skyrme.py
python3 -u run_stage1_etf.py
python3 -u run_stage2_bloch.py
python3 -u run_inverted_phases.py
python3 -u run_supplements.py
python3 -u run_convergence.py
python3 -u run_fine_transitions.py
python3 -u run_revision_checks.py
python3 -u run_ratp_checks.py
