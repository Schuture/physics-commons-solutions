#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"

mkdir -p .tmp/PC-002132 submission/PC-002132/data submission/PC-002132/figures
g++ -O3 -march=native -std=c++17 -Wall submission/PC-002132/brunel_sim.cpp -o .tmp/PC-002132/brunel_sim

python3 submission/PC-002132/burst_theory.py
python3 submission/PC-002132/run_experiments.py --stage theory
python3 submission/PC-002132/run_experiments.py --stage map
python3 submission/PC-002132/run_experiments.py --stage fss
python3 submission/PC-002132/run_deep_dive.py
python3 submission/PC-002132/make_figures.py
python3 submission/PC-002132/summarize_all.py
