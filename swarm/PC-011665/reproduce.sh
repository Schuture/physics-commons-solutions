#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
cd "$(cd "$(dirname "$0")" && pwd)"
case "${1:-}" in
    --check)
        python3 -u selection_audit.py --check
        python3 -u verify.py
        exit 0 ;;
    --primary)
        exec python3 -u review_checks.py --primary ;;
    --with-mc)
        # Fit from the saved histograms by default. Generation is optional.
        python3 -u pythia_migrate.py ;;
    "") ;;
    *) echo "Usage: bash reproduce.sh [--check|--primary|--with-mc]" >&2; exit 2 ;;
esac
python3 -u selection_audit.py
python3 -u thrust_theory.py
python3 -u run_fits.py
python3 -u run_extra_checks.py
python3 -u review_checks.py
python3 -u render_tables.py
python3 -u verify.py
