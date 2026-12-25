#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$DIR/../.." && pwd)"
BUILD_DIR="$REPO_ROOT/.tmp/PC-002131"
mkdir -p "$BUILD_DIR" "$DIR/data" "$DIR/figures"
g++ -O3 -std=c++17 "$DIR/sim_avalanche.cpp" -o "$BUILD_DIR/sim_avalanche"
"$BUILD_DIR/sim_avalanche" "$DIR/data"
python3 "$DIR/analyze.py" "$DIR/data" "$DIR/figures"
