#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONUSERBASE="${PYTHONUSERBASE:-$PWD/.local}"
python3 submission/PC-011337/nec_cgc_parton.py
python3 submission/PC-011337/pythia_nec_study.py
python3 submission/PC-011337/qs_identifiability.py
