#!/usr/bin/env bash
# Fast end-to-end verification & reproduction script for PC-004134 (~60 s on 1 core).
# 1. Runs exact SymPy symbolic verification of Theorems 1, 2, and 3.
# 2. Compiles glass_engine.cpp (-O3) and runs exact unit tests (NVE, finite-diff shear vs Hessian,
#    NL energy_only exactness, NPT pressure, harmonic limit, IPL Born identity).
# 3. Recomputes all thermodynamic integration, like-for-like NVT vs NPT chi-square tests,
#    IPL12 P=42 vs P=84 scaling control, equilibration audits, 4-term elasticity decompositions,
#    elasticity-definition sensitivity, path-independence checks, Theorem 2 gap tests,
#    and spectral audits from data/ (merged from data/indep_runs/ via merge_runs.py) into master_results.json.
# 4. Prints convergence tables (N=256..2000, dt, ftol, cutoff/smoothing) from data/conv/.
# Full simulation provenance commands are in run_production.sh.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

echo "=== [1/4] Symbolic verification of Theorems 1, 2, 3 (SymPy) ==="
python3 verify_theorems.py

echo "=== [2/4] Compile glass_engine.cpp and run C++ unit tests ==="
g++ -O3 -march=native -std=c++17 glass_engine.cpp -llapack -lblas -lm -o glass_engine_bin
./glass_engine_bin unit_test
rm -f glass_engine_bin

echo "=== [3/4] Master thermodynamic integration, like-for-like tests, IPL12 control & equilibration audit ==="
python3 analyze_all.py data master_results.json

echo "=== [4/4] Convergence tables (N=256..2000, dt, ftol, cutoff/smoothing) ==="
python3 print_convergence.py data

echo "=== ALL PC-004134 REPRODUCTION CHECKS PASSED ==="
