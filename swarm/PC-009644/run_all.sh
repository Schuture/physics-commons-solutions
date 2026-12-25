#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP_DIR="${1:-.tmp/PC-009644}"
mkdir -p "$TMP_DIR" "$SCRIPT_DIR/results" "$SCRIPT_DIR/figures"

echo "[1/7] Compiling C++ simulators (single-threaded, -O3)..."
g++ -O3 -std=c++17 -march=native "$SCRIPT_DIR/sim_branching.cpp" -o "$TMP_DIR/sim_branching"
g++ -O3 -std=c++17 -march=native "$SCRIPT_DIR/sim_lif2d.cpp" -o "$TMP_DIR/sim_lif2d"

echo "[2/7] Running Parts A, B, C (2D spatial branching network)..."
python3 -u "$SCRIPT_DIR/run_experiments.py" --part all

echo "[3/7] Running Part D (2D spatial E/I LIF cross-model suite)..."
LIF_CONFIGS='[["poisson_null",0.0,4.0,620.0,0.5,100000,60,30.0],["subcrit_g6.0",0.5,6.0,660.0,0.5,100000,60,30.0],["bal_g4.0",0.5,4.0,600.0,0.5,100000,60,30.0],["exc_g3.5",0.5,3.5,580.0,0.5,100000,60,30.0],["exc_g3.0",0.5,3.0,555.0,0.5,100000,60,30.0],["strong_g3.5",0.8,3.5,550.0,0.5,100000,60,30.0],["bal_g4.0_dt025",0.5,4.0,600.0,0.25,60000,0,30.0]]' \
python3 -u "$SCRIPT_DIR/run_lif2d.py"

echo "[4/7] Running Part E (high-SNR perturbation + Theorem 2B causal cross-covariance)..."
python3 -u "$SCRIPT_DIR/run_partE_followup.py"

echo "[5/7] Running Part F (Theorem 2B boundary limits & LIF breaking case)..."
python3 -u "$SCRIPT_DIR/test_thm2b_limits.py"

echo "[6/7] Generating figures..."
python3 "$SCRIPT_DIR/make_figures.py"

echo "[7/7] Running quantitative verification summary..."
python3 "$SCRIPT_DIR/verify_claims.py"
echo "Done."
