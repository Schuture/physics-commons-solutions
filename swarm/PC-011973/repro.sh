#!/usr/bin/env bash
# From the directory containing this script or its parent.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"
mkdir -p ../.tmp data/results
export TMPDIR
TMPDIR="$(mktemp -d "$ROOT/../.tmp/pc011973.XXXXXXXX")"
trap 'rm -rf -- "$TMPDIR"' EXIT
case "${1:-all}" in
  all)
    gcc -O3 -march=native -ffp-contract=off -Wall -Wextra -o "$TMPDIR/rwz_hyp" rwz_hyp.c -lm
    python3 -u generate_waveforms.py
    python3 -u source_checks.py
    ;;
  --analysis) ;;  # Read the supplied A6 waveforms and source controls.
  --verify) python3 verify.py; exit ;;
  *) echo "Usage: bash repro.sh [--analysis|--verify]" >&2; exit 2 ;;
esac
python3 -u analyze_measurability.py
python3 -u spectroscopy.py
python3 -u refinement.py
python3 -u review_controls.py
python3 -u diagnostics.py
python3 -u exact_bayes.py
python3 verify.py
