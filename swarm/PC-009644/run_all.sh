#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP_DIR="${1:-.tmp/PC-009644}"
mkdir -p "$TMP_DIR" "$SCRIPT_DIR/results" "$SCRIPT_DIR/figures"

export PC_WORK="$(cd "$TMP_DIR" && pwd)"
export MPLCONFIGDIR="${MPLCONFIGDIR:-$PC_WORK/mpl}"
export PYTHONDONTWRITEBYTECODE=1

echo "[1/7] Compiling C++ simulators (single-threaded, -O3)..."
g++ -O3 -std=c++17 -march=native "$SCRIPT_DIR/sim_branching.cpp" -o "$TMP_DIR/sim_branching"
g++ -O3 -std=c++17 -march=native "$SCRIPT_DIR/sim_lif2d.cpp" -o "$TMP_DIR/sim_lif2d"

echo "[2/7] Running Parts A, B, C (2D spatial branching network)..."
python3 -u "$SCRIPT_DIR/run_experiments.py" --part all

echo "[3/7] Running Part D (2D spatial E/I LIF cross-model suite)..."
python3 -u "$SCRIPT_DIR/run_lif2d.py"

echo "[4/7] Running Part E (high-SNR perturbation + Theorem 2B causal cross-covariance)..."
python3 -u "$SCRIPT_DIR/run_partE_followup.py"

echo "[5/7] Running Part F (Theorem 2B boundary limits & LIF breaking case)..."
python3 -u "$SCRIPT_DIR/test_thm2b_limits.py"

echo "[6/7] Generating figures..."
python3 "$SCRIPT_DIR/make_figures.py"

echo "[7/7] Running quantitative verification summary..."
python3 "$SCRIPT_DIR/recompute_dcc.py" --export
python3 "$SCRIPT_DIR/test_revision.py"
python3 "$SCRIPT_DIR/verify_claims.py"
echo "Done."
