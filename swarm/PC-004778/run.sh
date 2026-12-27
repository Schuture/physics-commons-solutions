#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
OUT_DIR="${OUT_DIR:-$SCRIPT_DIR}"
DATA_DIR="${DATA_DIR:-${TMPDIR:-$SCRIPT_DIR/.cache}/pc004778/princeton}"

python3 "$SCRIPT_DIR/fetch_data.py" --data-dir "$DATA_DIR" --manifest "$OUT_DIR/data_manifest.json"
python3 "$SCRIPT_DIR/weak_rates.py"
python3 "$SCRIPT_DIR/analyze_pc004778.py" --data-dir "$DATA_DIR" --out-dir "$OUT_DIR" --n-boot 400
