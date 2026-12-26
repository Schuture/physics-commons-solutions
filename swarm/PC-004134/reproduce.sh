#!/usr/bin/env bash
# Fast end-to-end verification & reproduction script for PC-004134 (~90 s on 1 core).
# 1. Runs exact SymPy symbolic verification of Theorems 1, 2, and 3.
# 2. Compiles glass_engine.cpp (-O3) and runs exact unit tests (NVE, finite-diff shear vs Hessian, NPT, IPL identity).
# 3. Recomputes all thermodynamic integration, coupling ratios (R_ln, K_G for both s_c_harm and
#    state-function-consistent s_c), 4-term elasticity decompositions, elasticity-definition sensitivity
#    (G_IS vs G_SF vs G_pl_acf vs G_fluct), path-independence checks, Roskilde-isomorph gap tests,
#    spectral audits, and convergence tables from submission/PC-004134/data/.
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

echo "=== [3/4] Master thermodynamic integration, coupling ratios, & theorem tests ==="
python3 analyze_all.py data master_results.json

echo "=== [4/4] Convergence tables (N=256..2000, dt, ftol, cutoff/smoothing) ==="
python3 print_convergence.py data

echo "=== ALL PC-004134 REPRODUCTION CHECKS PASSED ==="
