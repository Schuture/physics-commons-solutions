#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export TMPDIR="${PWD}/.tmp/PC-005350"
mkdir -p "${TMPDIR}"

echo "[1/5] NN self-tests"
python3 -u submission/PC-005350/nn_eft.py

echo "[2/5] Reference Long-Yang DWPT calibration & soft-cutoff matching -> data/nn_results.json"
python3 -u submission/PC-005350/run_nn_matching.py

echo "[3/5] Follow-up NN diagnostics (N=128 deuteron, N3LO Q^4 ablation, Valderrama diagnostic) -> data/nn_extras.json"
python3 -u submission/PC-005350/run_nn_extras.py

echo "[4/5] Compile & self-test antisymmetrized Jacobi-HO NCSM solver"
g++ -O3 -std=c++17 submission/PC-005350/triton_ncsm.cpp -o "${TMPDIR}/triton_ncsm" -llapack -lblas -lm
"${TMPDIR}/triton_ncsm" --test

echo "[5/5] Full ab initio 3H/3He + 3N force + Faddeev cross-check -> data/triton_results.json (~30 min on 1 core; supports --resume)"
python3 -u submission/PC-005350/run_triton_benchmark.py
echo "Done."
