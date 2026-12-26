#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
OUT_DIR="$ROOT/submission/PC-001513"
ANG_DIR="${ANGAVE_DIR:-$OUT_DIR/data_angave}"

python3 -u "$OUT_DIR/physics_bg.py"
python3 -u "$OUT_DIR/analyze_pc001513.py" --angave-dir "$ANG_DIR" --out-dir "$OUT_DIR"
