#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
here="$(cd -- "$(dirname -- "$0")" && pwd)"
cd -- "$here"
case "${1:---full}" in
  --full)
    python3 nec_cgc_parton.py
    python3 angle_audit.py
    python3 pythia_nec_study.py
    python3 octet_replicas.py
    ;;
  --from-grid)
    python3 nec_cgc_parton.py --from-grid
    python3 angle_audit.py
    ;;
  --analysis) ;;
  --verify) exec python3 verify.py ;;
  *) printf '%s\n' "usage: bash run_all.sh [--full|--from-grid|--analysis|--verify]" >&2; exit 2 ;;
esac
python3 qs_identifiability.py
python3 tables.py
python3 plot_profiles.py
python3 verify.py
