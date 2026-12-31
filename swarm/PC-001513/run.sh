#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

OUT_DIR="$(cd "$(dirname "$0")" && pwd)"
ANG_DIR="${ANGAVE_DIR:-$OUT_DIR/data_angave}"
WORKERS="${WORKERS:-2}"

python3 -u "$OUT_DIR/physics_bg.py"
python3 -u "$OUT_DIR/analyze_pc001513.py" --angave-dir "$ANG_DIR" --out-dir "$OUT_DIR" --workers "$WORKERS"
python3 -u "$OUT_DIR/audit_wmin_extra.py" --angave-dir "$ANG_DIR" --out-dir "$OUT_DIR" --workers "$WORKERS"
