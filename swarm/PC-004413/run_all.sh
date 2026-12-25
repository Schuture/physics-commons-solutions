#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
OUT_DIR="${OUT_DIR:-$DIR/data}"
mkdir -p "$OUT_DIR"

if [[ "${1:-}" == "--smoke" ]]; then
  echo "[1/3] Pastur exact analytic + transition-line unit test..."
  python3 "$DIR/pastur_exact.py"
  echo "[2/3] Theory checks (Sturm-Liouville + universal scaling PDE, smoke)..."
  python3 "$DIR/theory_checks.py" --smoke --out "$OUT_DIR/smoke_theory.json"
  echo "[3/3] KHGPS fRSB Parisi PDE (alpha=0, J=0.40, beta=100, smoke)..."
  python3 "$DIR/khgps_solver.py" --smoke --out "$OUT_DIR/smoke_khgps.json"
  echo "SMOKE_OK"
else
  echo "[1/2] Pastur exact analytic + transition-line check..."
  python3 "$DIR/pastur_exact.py"
  echo "[2/2] Full theory checks (Sturm-Liouville + 3-level scaling PDE convergence)..."
  python3 "$DIR/theory_checks.py" --out "$OUT_DIR/exact_theory_checks.json"
  echo "To reproduce a production fRSB point, e.g.:"
  echo "  python3 $DIR/khgps_solver.py --alpha 0.0 --J 0.40 --h 0.20 --beta 100 --n_u 361 --k_levels 32"
fi
