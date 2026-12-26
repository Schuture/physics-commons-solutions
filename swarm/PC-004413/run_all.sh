#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 NUMBA_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
OUT_DIR="${OUT_DIR:-$DIR/checks}"
mkdir -p "$OUT_DIR"

case "${1:-}" in
  --profiles)
    echo "Recomputing finite-temperature profiles (slow, serial)"
    shift
    exec python3 "$DIR/finite_checks.py" --rerun --dir "$OUT_DIR/profiles" "$@"
    ;;
  --replay)
    shift
    exec python3 "$DIR/finite_checks.py" --replay "$@"
    ;;
  --smoke|"") ;;
  *) echo "Usage: bash run_all.sh [--smoke|--replay|--profiles [--jit] [--case NAME]]" >&2; exit 2 ;;
esac

echo "Historical comparisons from the supplied run summaries"
python3 "$DIR/review_checks.py" --out "$OUT_DIR/review_comparison.json"
echo "Regression windows and final residuals from the saved additional profiles"
python3 "$DIR/finite_checks.py"
echo "Synthetic densities for the Pastur solver"
python3 "$DIR/pastur_exact.py"

if [[ "${1:-}" == "--smoke" ]]; then
  echo "Small Sturm-Liouville and reduced-equation checks"
  python3 "$DIR/theory_checks.py" --smoke --out "$OUT_DIR/smoke_theory.json"
  echo "Small coupled PDE run at alpha=0, J=0.40 and B=100"
  python3 "$DIR/khgps_solver.py" --smoke --out "$OUT_DIR/smoke_khgps.json"
  echo "SMOKE_OK"
else
  echo "Sturm-Liouville and reduced-equation checks on the original grids"
  python3 "$DIR/theory_checks.py" --out "$OUT_DIR/exact_theory_checks.json"
fi
