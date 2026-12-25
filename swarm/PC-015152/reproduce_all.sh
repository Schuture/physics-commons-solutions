#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR=.tmp
mkdir -p "$TMPDIR"
python3 submission/PC-015152/module1_bulk_dipolar_and_meissner.py
python3 submission/PC-015152/module2_gl_domain_walls.py
python3 submission/PC-015152/module3_muon_self_supercurrent.py
python3 submission/PC-015152/module4_field_dist_and_musr.py
