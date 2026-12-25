#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
export TMPDIR="${ROOT}/.tmp"
mkdir -p "${TMPDIR}/PC-011132"
export PYTHONPATH="${ROOT}/submission/PC-011132"

python3 "${ROOT}/submission/PC-011132/verify_il_algebra.py" > "${ROOT}/submission/PC-011132/data/il_algebra.json"
python3 "${ROOT}/submission/PC-011132/solve_wte2_thermopower.py" > "${TMPDIR}/PC-011132/solve.log"
python3 "${ROOT}/submission/PC-011132/extra_checks.py" > "${TMPDIR}/PC-011132/extra.log"
python3 "${ROOT}/submission/PC-011132/quick_verifications.py" > "${TMPDIR}/PC-011132/quick.log"
echo "PC-011132 reproduction complete."
