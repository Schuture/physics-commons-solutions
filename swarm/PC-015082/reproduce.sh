#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 color_algebra_lo_seaquark.py
python3 qgg_4d_qcd_check.py
python3 qgg_semihard_fierz_virtual.py
python3 mv_lattice_gram.py
python3 qgg_p2_closure_proof.py
