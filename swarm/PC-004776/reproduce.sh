#!/usr/bin/env bash
set -euo pipefail

# Enforce single-core execution and local TMPDIR
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export TRANSPORT_WORKERS="${TRANSPORT_WORKERS:-1}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export TMPDIR="${TMPDIR:-$HERE/.tmp}"
mkdir -p "$TMPDIR"

cd "$HERE"
python3 -u verify_identities.py
python3 -u benchmarks.py
python3 -u uncertainty_budget.py
python3 -u transport_1d.py "$@"
