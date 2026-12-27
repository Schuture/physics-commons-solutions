#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="${TMPDIR:-.tmp}"
mkdir -p "$TMPDIR"
python3 "$SCRIPT_DIR/module1_bulk_dipolar_and_meissner.py"
python3 "$SCRIPT_DIR/module2_gl_domain_walls.py"
python3 "$SCRIPT_DIR/module3_muon_self_supercurrent.py"
python3 "$SCRIPT_DIR/module4_field_dist_and_musr.py"
