#!/usr/bin/env bash
# Self-contained reproduction script for PC-003247.
# Usage:
#   bash code/reproduce.sh quick   # ~60s: compile all C++, verify high-d MCT + re-analyze saved data + regenerate figures
#   bash code/reproduce.sh full    # full regeneration including d->inf DMFT, high-d MCT, and multi-seed finite-d BD replicates
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

MODE="${1:-quick}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SUB_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
CODE_DIR="$SUB_DIR/code"
DATA_DIR="$SUB_DIR/data"
BUILD_DIR="${TMPDIR:-$SUB_DIR/.build}/pc003247_build"
mkdir -p "$BUILD_DIR"

echo "=== [1/4] Compiling C++17 solvers (dmft_inf_d, mct_large_d_scaling, bd_anatomy_nd) ==="
g++ -O3 -std=c++17 "$CODE_DIR/dmft_inf_d.cpp" -o "$BUILD_DIR/dmft_inf_d"
g++ -O3 -std=c++17 "$CODE_DIR/mct_large_d_scaling.cpp" -o "$BUILD_DIR/mct_large_d_scaling"
g++ -O3 -std=c++17 "$CODE_DIR/bd_anatomy_nd.cpp" -o "$BUILD_DIR/bd_anatomy_nd"

echo "=== [2/4] Running exact-angle high-d MCT scaling + No-Arrest Theorem verification ==="
if [ "$MODE" = "quick" ]; then
    "$BUILD_DIR/mct_large_d_scaling" --quick "$BUILD_DIR"
else
    "$BUILD_DIR/mct_large_d_scaling" "$DATA_DIR"
fi

echo "=== [3/4] Exact d->inf DMFT anatomy & finite-d Brownian dynamics ==="
if [ "$MODE" = "full" ]; then
    "$BUILD_DIR/dmft_inf_d" "$DATA_DIR/dmft_inf_d_anatomy.csv"
    python3 "$CODE_DIR/check_equilibration.py" --workers 2
    python3 "$CODE_DIR/run_replicates.py" --batch all --workers 2
    python3 "$CODE_DIR/rerun_refs.py"
else
    echo "Quick mode: running a short d=3 Brownian smoke test (N=128) + re-aggregating replicates and saved representative prefixes..."
    "$BUILD_DIR/bd_anatomy_nd" 3 128 0.4683 1.0 5e-6 wca 18 500 10 20 2 500 99 "$BUILD_DIR/smoke_d3" 0 32 500
    python3 "$CODE_DIR/analyze_nd_anatomy.py" "$BUILD_DIR/smoke_d3"
    for p in d3_pihl_bench H3_wca18_N512 H4_wca18_N512 H5_wca18_N512 H6_wca18_N512 HS3_N512 HS6_N512; do
        python3 "$CODE_DIR/analyze_nd_anatomy.py" "$DATA_DIR/$p"
    done
    python3 "$CODE_DIR/run_replicates.py" --batch aggregate
fi

echo "=== [4/4] Verifying Table 5 DMFT products, 1D contact-layer check, and regenerating figures ==="
python3 "$CODE_DIR/check_contact_layer.py"
python3 "$CODE_DIR/make_figures.py"
echo "=== Reproduction ($MODE) completed successfully ==="
