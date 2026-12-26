#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$DIR"
python3 build_equilibrium.py
g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Wno-unused-variable -Wno-unused-parameter alpha_tq.cpp -o alpha_tq
./alpha_tq --eq iter_eq.bin --topo global --dB 3e-3 --tTQ 1.5e-3 --test_limits
./alpha_tq --eq iter_eq.bin --topo core   --dB 3e-3 --tTQ 1.5e-3 --test_limits
python3 run_suite.py
python3 analyze.py
