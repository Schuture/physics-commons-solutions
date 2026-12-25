#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
OUT_DIR="${OUT_DIR:-$DIR/data}"
TMPDIR="${TMPDIR:-$OUT_DIR/_work}"
mkdir -p "$OUT_DIR" "$TMPDIR"
export TMPDIR

echo "[1/3] Compiling mol_flip_mc.c (C99, -O3 -Wall -Wextra)..."
gcc -O3 -Wall -Wextra -std=c99 -o "$DIR/mol_flip_mc" "$DIR/mol_flip_mc.c" -lm

echo "[2/3] Running exact transition-matrix CCF & 9D/12D Jacobian checks..."
python3 "$DIR/db_check.py"

if [[ "${1:-}" == "--smoke" ]]; then
  echo "[3/3] Running smoke suite (run_all.py --smoke)..."
  python3 "$DIR/run_all.py" --smoke --out_dir "$OUT_DIR"
else
  echo "[3/3] Running full benchmark suite + analysis..."
  python3 "$DIR/run_all.py" --out_dir "$OUT_DIR"
  python3 "$DIR/analyze.py"
fi
