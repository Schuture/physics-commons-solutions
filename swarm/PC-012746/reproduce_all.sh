#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR=.tmp
mkdir -p "$TMPDIR"
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
echo "=== [1/4] Validation & analytical limits ==="
timeout 600 python3 -u "$DIR/run_validation.py"
echo "=== [2/4] Operando & solar transient protocols (P1-P5) ==="
timeout 900 python3 -u "$DIR/run_transients.py"
echo "=== [3/4] Onset map, sensitivity, & convergence (+1 refinement beyond) ==="
timeout 900 python3 -u "$DIR/run_onset_conv.py"
echo "=== [4/4] Diagnostic figures ==="
timeout 120 python3 -u "$DIR/make_figures.py"
echo "=== ALL DONE ==="
