#!/usr/bin/env bash
# Full offline deterministic reproduction of all results for PC-002199.
# Usage:
#   bash submission/PC-002199/reproduce.sh          # Full reproduction (~40-50 min on 3 cores, ~70 min on 1 core)
#   bash submission/PC-002199/reproduce.sh --quick  # Benchmarks + Analytical Theory + Figures (~2 min on 1 core)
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

if [[ "${1:-}" != "--quick" ]]; then
  echo "=== 3. Running All 5 Geodynamic Simulation Suites ==="
  python3 -u "$DIR/run_suites.py" --suite suite1
  python3 -u "$DIR/run_suites.py" --suite suite2
  python3 -u "$DIR/run_suites.py" --suite suite3
  python3 -u "$DIR/run_suites.py" --suite suite4
  python3 -u "$DIR/run_suites.py" --suite convergence
fi

echo "=== 4. Generating Publication Figures ==="
python3 -u "$DIR/make_figures.py"
echo "=== PC-002199 reproduction complete ==="
