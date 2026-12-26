#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE="$SCRIPT_DIR/code"

echo "=== [1/4] Compile libstokes_slab.so (1 core, OpenBLAS single-thread) ==="
gcc -O3 -Wall -Wextra -shared -fPIC "$CODE/stokes_slab.c" -lopenblas -lm -o "$CODE/libstokes_slab.so"

echo "=== [2/4] Analytical Stokes + thermal diffusion verification benchmarks ==="
python3 "$CODE/verify_benchmarks.py"

echo "=== [3/4] Analytical 2-layer lubrication theory ==="
python3 "$CODE/theory_balance.py"

echo "=== [4/4] Recompute analysis_summary.json and figures from archived JSON/NPZ data ==="
python3 "$CODE/analyze_and_plot.py"

# Note: To reproduce individual simulation runs from scratch (~20-60 s each base,
# ~2-10 min fine/finest; full 300+ run sweep ~2.5 h on 1 core), invoke:
#   python3 code/run_suite.py <p1_main|p1b_bisect|p2_cont|p3_2pl_coup|p4_switch_decomp|p5_conv>
#   python3 code/run_fine_confirm.py <core1|core2>
echo "=== DONE ==="
