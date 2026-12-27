#!/usr/bin/env bash
# Reproduce all numerical and symbolic results for PC-000546
# Strict single-core execution (OMP/OPENBLAS/MKL_NUM_THREADS=1).
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

mkdir -p "$DIR/data"

echo "[1/3] Running Part I: Symbolic & Numerical Theorems 1-3 + 4th-Order Nonlocal PB..."
python3 "$DIR/theorems_and_continuum.py" "$DIR/data/part1_theorems.json"

echo "[2/3] Compiling & Running Part II: Model A (Microscopic 3-Site Solvent + Ions)..."
g++ -O3 -std=c++17 "$DIR/model_a_microscopic.cpp" -o "$DIR/model_a_microscopic_bin"
"$DIR/model_a_microscopic_bin" "$DIR/data/part2_model_a.json"
rm -f "$DIR/model_a_microscopic_bin"

echo "[3/3] Compiling & Running Part III: Model B (Lorentzian Nonlocal-MGRFT)..."
g++ -O3 -std=c++17 "$DIR/model_b_nonlocal_mgrft.cpp" -o "$DIR/model_b_nonlocal_mgrft_bin"
"$DIR/model_b_nonlocal_mgrft_bin" "$DIR/data/part3_model_b.json"
rm -f "$DIR/model_b_nonlocal_mgrft_bin"

echo "All PC-000546 results reproduced cleanly in $DIR/data/."
