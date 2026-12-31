#!/usr/bin/env bash
set -euo pipefail
# reproduce.sh — Compile solvers, run unit/conservation tests, and regenerate
# all PC-001643 summary tables, JSON metrics, and figures from included CSV/bin data.
# Single-core execution (~2.5 min total).

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"

echo "=== 1. Compiling C/FFTW3 solvers ==="
CC="${CC:-gcc}"
FFTW_FLAGS="-L/lib/x86_64-linux-gnu -l:libfftw3.so.3 -lm"
$CC -O3 -march=native thin_layer.c    $FFTW_FLAGS -o thin_layer
$CC -O3 -march=native thin_layer_3d.c $FFTW_FLAGS -o thin_layer_3d
$CC -O3 -march=native spde_mn.c       $FFTW_FLAGS -o spde_mn

echo "=== 2. Running solver unit & conservation tests ==="
./thin_layer --test
./thin_layer_3d --test

echo "=== 3. Regenerating summary tables, JSON metrics, and figures ==="
python3 build_results.py

echo "=== DONE ==="
echo "Note: To rerun raw production DNS/SPDE sweeps from scratch, see CLI commands in solution.md."
