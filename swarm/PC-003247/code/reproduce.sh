#!/usr/bin/env bash
# Self-contained reproduction script for PC-003247.
# Usage:
#   bash submission/PC-003247/code/reproduce.sh quick   # ~30-60s: compile all C++, verify high-d MCT + Parseval + re-analyze saved finite-d data + regenerate figures
#   bash submission/PC-003247/code/reproduce.sh full    # full regeneration including d->inf DMFT and finite-d Brownian dynamics runs
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

MODE="${1:-quick}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/../../.." && pwd)"
SUB_DIR="$ROOT_DIR/submission/PC-003247"
CODE_DIR="$SUB_DIR/code"
DATA_DIR="$SUB_DIR/data"
BUILD_DIR="$ROOT_DIR/.tmp/PC-003247/build"
mkdir -p "$BUILD_DIR"

echo "=== [1/4] Compiling C++17 solvers (dmft_inf_d, mct_large_d_scaling, bd_anatomy_nd) ==="
g++ -O3 -std=c++17 "$CODE_DIR/dmft_inf_d.cpp" -o "$BUILD_DIR/dmft_inf_d"
g++ -O3 -std=c++17 "$CODE_DIR/mct_large_d_scaling.cpp" -o "$BUILD_DIR/mct_large_d_scaling"
g++ -O3 -std=c++17 "$CODE_DIR/bd_anatomy_nd.cpp" -o "$BUILD_DIR/bd_anatomy_nd"

echo "=== [2/4] Running exact-angle high-d MCT scaling + No-Arrest Theorem verification ==="
if [ "$MODE" = "quick" ]; then
    # Run into build dir so saved data files remain untouched unless full mode is requested
    "$BUILD_DIR/mct_large_d_scaling" --quick "$BUILD_DIR"
else
    "$BUILD_DIR/mct_large_d_scaling" "$DATA_DIR"
fi

echo "=== [3/4] Exact d->inf DMFT anatomy & finite-d Brownian dynamics ==="
if [ "$MODE" = "full" ]; then
    "$BUILD_DIR/dmft_inf_d" "$DATA_DIR/dmft_inf_d_anatomy.csv"
    # Example representative finite-d production commands (full 23-run sweep documented in solution.md Sec. 5)
    "$BUILD_DIR/bd_anatomy_nd" 3 512 0.4974 1.0 2e-5 wca 6  10000 60 200 20 15000 42  "$DATA_DIR/d3_pihl_bench"
    "$BUILD_DIR/bd_anatomy_nd" 3 512 0.4683 1.0 5e-6 wca 18 12000 60 200 18 35000 301 "$DATA_DIR/H3_wca18_N512"
    "$BUILD_DIR/bd_anatomy_nd" 4 512 0.3242 1.0 5e-6 wca 18 12000 60 200 18 25000 401 "$DATA_DIR/H4_wca18_N512"
    "$BUILD_DIR/bd_anatomy_nd" 5 512 0.2208 1.0 5e-6 wca 18 12000 60 200 18 20000 501 "$DATA_DIR/H5_wca18_N512"
    "$BUILD_DIR/bd_anatomy_nd" 6 512 0.1476 1.0 5e-6 wca 18 12000 60 200 18 16000 601 "$DATA_DIR/H6_wca18_N512"
    "$BUILD_DIR/bd_anatomy_nd" 3 512 0.4754 1.0 1e-5 hs  0  12000 60 200 18 20000 311 "$DATA_DIR/HS3_N512"
    "$BUILD_DIR/bd_anatomy_nd" 4 512 0.3308 1.0 1e-5 hs  0  12000 60 200 18 15000 411 "$DATA_DIR/HS4_N512"
    "$BUILD_DIR/bd_anatomy_nd" 5 512 0.2264 1.0 1e-5 hs  0  12000 60 200 18 12000 511 "$DATA_DIR/HS5_N512"
    "$BUILD_DIR/bd_anatomy_nd" 6 512 0.1521 1.0 1e-5 hs  0  12000 60 200 18 10000 611 "$DATA_DIR/HS6_N512"
else
    echo "Quick mode: running a short d=3 Brownian smoke test (N=128) + re-analyzing saved representative prefixes..."
    "$BUILD_DIR/bd_anatomy_nd" 3 128 0.4683 1.0 5e-6 wca 18 500 10 20 2 500 99 "$BUILD_DIR/smoke_d3"
    python3 "$CODE_DIR/analyze_nd_anatomy.py" "$BUILD_DIR/smoke_d3"
    for p in d3_pihl_bench H3_wca18_N512 H4_wca18_N512 H5_wca18_N512 H6_wca18_N512 HS3_N512 HS6_N512; do
        python3 "$CODE_DIR/analyze_nd_anatomy.py" "$DATA_DIR/$p"
    done
fi

echo "=== [4/4] Regenerating publication figures ==="
python3 "$CODE_DIR/make_figures.py"
echo "=== Reproduction ($MODE) completed successfully ==="
