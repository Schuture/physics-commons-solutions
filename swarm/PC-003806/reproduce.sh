#!/usr/bin/env bash
# End-to-end reproduction script for PC-003806
# Tested cleanly from source on 2 CPU cores (respects OMP_NUM_THREADS).
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"

echo "=== Compiling C++/OpenMP solvers (using atomic_rates.hpp) ==="
test -f atomic_rates.hpp || { echo "ERROR: atomic_rates.hpp missing!"; exit 1; }
g++ -O3 -fopenmp -std=c++17 -o fp2d_solver fp2d_solver.cpp
g++ -O3 -fopenmp -std=c++17 -o mcrt2d mcrt2d.cpp
g++ -O3 -fopenmp -std=c++17 -o rhd2d rhd2d.cpp

if [[ "${1:-}" == "--check-build" ]]; then
    echo "=== Quick smoke test (--check-build) ==="
    ./fp2d_solver --mode sphere --Nr 32 --Nx 64 --R 1e15 --Rs_frac 0.015625 --nHI 1e10 --T 1000 --p_d 0 --recoil 0
    ./mcrt2d --mode sphere --N 200 --tau0 1e3 --T 1000 --xc 0 --recoil 0
    ./rhd2d --mode spitzer --Nr 40 --Nt 4 --t_end_kyr 10.0 --spitzer_n0 1e4 --Q_lyc 1e49
    echo "=== Build & smoke test PASSED ==="
    exit 0
fi

echo "=== Stage 2A: 1D benchmarks, 2D MCRT kinematics, grid-converged 2D FP grids & convergence ==="
python3 run_2a_grid.py
python3 fix_2a_warns.py

echo "=== Stage 2B: Spitzer D-type convergence & 2D RHD trapped-HII suite (n_env=1e12) ==="
python3 run_2b_rhd.py

echo "=== Stage 2B (continued): Extended 0.50 kyr & 72x28 n_env=3e11, 1e11 suite ==="
python3 run_2b_nenv.py

echo "=== Generating figures ==="
python3 make_figures.py
echo "=== Done ==="
