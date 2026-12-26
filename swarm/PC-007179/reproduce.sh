#!/usr/bin/env bash
set -euo pipefail

# Single-core, <=3 GB RAM reproducible pipeline for PC-007179
# (Core polarization and the xenon-129 Schiff-moment coefficients)
REPO_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$REPO_ROOT"

mkdir -p .tmp/PC-007179 submission/PC-007179/data
export TMPDIR="$REPO_ROOT/.tmp/PC-007179"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export PYTHONPATH="$REPO_ROOT/submission/PC-007179"

# Pass --force to ignore checkpoints in submission/PC-007179/data/
if [[ "${1:-}" == "--force" ]]; then
  export XE129_FORCE_RERUN=1
fi

echo "[1/2] Running xe129_analysis.py (5 Skyrme forces, sensitivity, convergence, 199Hg control)..."
python3 -u submission/PC-007179/xe129_analysis.py | tee .tmp/PC-007179/xe129_analysis.log

echo "[2/2] Running run_benchmarks_json.py (unit checks, 6D quadrature, Ward identity, 208Pb ISGDR, Ban 2010 Table I)..."
python3 -u submission/PC-007179/run_benchmarks_json.py | tee .tmp/PC-007179/benchmarks.log

echo "Done. Outputs:"
ls -lh submission/PC-007179/data/xe129_results.json submission/PC-007179/data/benchmarks.json
