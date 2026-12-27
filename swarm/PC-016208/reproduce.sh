#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="${TMPDIR:-$PWD/.tmp/PC-016208}"
export SXS_DATA_DIR="${SXS_DATA_DIR:-$PWD/.tmp/PC-016208/sxs_data}"
mkdir -p "$TMPDIR"
python3 "$SCRIPT_DIR/download_sxs.py"
python3 "$SCRIPT_DIR/sxs_rpdmb.py"
python3 "$SCRIPT_DIR/run_experiments.py" --stage all
python3 "$SCRIPT_DIR/make_figures.py"
