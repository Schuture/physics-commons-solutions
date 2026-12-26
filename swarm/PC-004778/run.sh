#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
DATA_DIR="${DATA_DIR:-$ROOT/.tmp/pc004778/princeton}"
OUT_DIR="$ROOT/submission/PC-004778"

python3 "$OUT_DIR/fetch_data.py" --data-dir "$DATA_DIR" --manifest "$OUT_DIR/data_manifest.json"
python3 "$OUT_DIR/weak_rates.py"
python3 "$OUT_DIR/analyze_pc004778.py" --data-dir "$DATA_DIR" --out-dir "$OUT_DIR" --n-boot 400
