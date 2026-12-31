#!/usr/bin/env bash
# Full offline deterministic reproduction of all results for PC-002199.
# Usage:
#   bash reproduce.sh          # Full reproduction (~90 min on 1 core)
#   bash reproduce.sh --quick  # Benchmarks + Analytical Theory + Figures (~2 min on 1 core)
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

echo "=== 1. Analytical Theory (SymPy + Exact 2D Biharmonic Propagator) ==="
python3 -u "$DIR/analytical_theory.py"

echo "=== 2. Solver Verification Benchmarks (SolKz, SolCx, Blankenbach 1a) ==="
python3 -u "$DIR/validate_benchmarks.py"

echo "=== 2B. Fast Linear Stokes & Saved-Snapshot Centerline Diagnostics ==="
python3 -u "$DIR/run_suites.py" --suite fast_diagnostics

if [[ "${1:-}" != "--quick" ]]; then
  echo "=== 3. Running All Simulation Suites & Revision Controls ==="
  python3 -u "$DIR/run_suites.py" --suite suite1
  python3 -u "$DIR/run_suites.py" --suite suite2
  python3 -u "$DIR/run_suites.py" --suite suite3
  python3 -u "$DIR/run_suites.py" --suite suite4
  python3 -u "$DIR/run_suites.py" --suite convergence
  python3 -u "$DIR/run_suites.py" --suite revision_checks
fi

echo "=== 4. Generating Publication Figures ==="
python3 -u "$DIR/make_figures.py"
echo "=== PC-002199 reproduction complete ==="
