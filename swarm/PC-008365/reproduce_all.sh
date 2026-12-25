#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export TMPDIR="${ROOT_DIR}/.tmp/PC-008365"
mkdir -p "${TMPDIR}"

echo "[1/2] Running exact identities, convergence tables, and [WY25]/[WY26] benchmarks..."
python3 -u "${ROOT_DIR}/submission/PC-008365/run_benchmarks_and_convergence.py"

echo "[2/2] Running independently constrained trajectories, Shapley decomposition, and Hund SBMF baseline..."
python3 -u "${ROOT_DIR}/submission/PC-008365/run_trajectories.py"

echo "Done. Results written to submission/PC-008365/{benchmarks_convergence,trajectories_results}.json"
