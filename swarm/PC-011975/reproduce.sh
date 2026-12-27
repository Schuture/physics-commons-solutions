#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"
export TMPDIR="${TMPDIR:-$HERE/.tmp}"
export MPLCONFIGDIR="$TMPDIR/pc011975-mpl" NUMBA_CACHE_DIR="$TMPDIR/pc011975-numba"
mkdir -p "$TMPDIR" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR"
case "${1:-review}" in
  review)
    python3 -u experiment_c.py --verbose
    python3 -u relocation.py --amps 8
    python3 -u gr_continuation.py
    python3 -u alt_gr.py
    python3 -u confirm_starts.py
    python3 -u old_psd_check.py
    ;;
  all)
    python3 -u lisa_model.py
    python3 -u run_experiments.py --part all
    python3 -u fix_convergence.py
    python3 -u gr_continuation.py
    python3 -u alt_gr.py
    python3 -u confirm_starts.py
    python3 -u old_psd_check.py
    ;;
  verify) ;;
  figures)
    python3 -u plot_results.py
    exit 0
    ;;
  *)
    echo 'Usage: bash reproduce.sh [review|all|verify|figures]' >&2
    exit 2
    ;;
esac
python3 -u verify.py
python3 -u plot_results.py
