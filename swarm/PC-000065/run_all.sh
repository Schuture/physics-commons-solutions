#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

echo "=== [1/4] Building qke_1d (C++17 + OpenMP, max 3 threads) ==="
make all

echo "=== [2/4] Self-testing exact conservation bounds & closures ==="
python3 bounds_and_closures.py

echo "=== [3/4] Running QKE suite (Stages A, B, C, D) ==="
python3 -u run_suite.py --stage all --skip-existing

echo "=== [4/4] Generating figures & bifurcation scan ==="
python3 -u make_figures.py

echo "=== DONE: PC-000065 outputs written to submission/PC-000065/results/ and figures/ ==="
