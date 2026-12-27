#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

echo "=== Compiling solvers ==="
gcc -O3 -Wall dmft_steady_v2.c -lm -o dmft_steady_v2
gcc -O3 -march=native -Wall dmft_fast_v2.c -lm -o dmft_fast_v2
gcc -O3 -Wall dmft_finite_t.c -lm -o dmft_finite_t

echo "=== Running unit tests (OU3 algebra, adjoint FD, LLN kurtosis) ==="
python3 test_units.py

echo "=== Running exact hard-sphere RS state-following check ==="
python3 qs_compare.py | tail -n 12

echo "=== Running exact dilute spot-check (dmft_steady_v2 phi=0.1, v0=1.0, RF) ==="
./dmft_steady_v2 0 0.1 1.0 10.0 0.05 15000 15 0.6 2e-4 42 - - 1 0 0

echo "=== Analyzing packaged data_v2/ logs (converged & multi-seed uncertainty) ==="
diff -u data_v2/analysis_summary.txt <(python3 analyze.py data_v2/block1.log data_v2/block2.log data_v2/block3.log data_v2/continued.log) && echo "[PASS] analysis_summary.txt byte-identical"
diff -u data_v2/uncertainty_summary.txt <(python3 analyze_uncertainty.py data_v2) && echo "[PASS] uncertainty_summary.txt byte-identical"

echo "=== Regenerating figures ==="
DATA_DIR=data_v2 FIG_DIR=figs python3 make_figs.py
echo "=== DONE ==="
