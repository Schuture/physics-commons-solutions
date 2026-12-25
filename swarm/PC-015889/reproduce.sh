#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$DIR/../.." && pwd)"
cd "$REPO"
python3 "$DIR/partA_verify_mmp.py"
python3 "$DIR/partA_cutkosky_check.py"
python3 "$DIR/partA_regulators.py"
python3 "$DIR/partA_extra.py"
python3 "$DIR/partB_quark_jet.py"
python3 "$DIR/partC_qcd_evolution.py"
