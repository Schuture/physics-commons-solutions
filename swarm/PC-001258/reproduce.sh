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

# Note: To reproduce individual simulation runs from scratch (respecting 1-thread BLAS per worker), invoke:
#   python3 code/run_suite.py <p1_main|p1b_bisect|p5_conv|all_base> --workers 2
#   python3 code/run_fine_confirm.py <bisect_fine_5|finest|bisect_finest_5|bisect_ultra_box|confirm_surgical|confirm_finest_surgical|drift_control_hc50|all> --workers 2
echo "=== DONE ==="
