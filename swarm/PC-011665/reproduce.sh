#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$DIR/../.." && pwd)"
export PYTHONUSERBASE="${PYTHONUSERBASE:-$REPO/.local}"
cd "$REPO"
python3 -u "$DIR/pythia_migrate.py" --hepdata "$DIR/data/thrust_hepdata.json" --out "$DIR/data/pythia_migrations.json"
python3 -u "$DIR/thrust_theory.py"
python3 -u "$DIR/run_fits.py"
python3 -u "$DIR/run_extra_checks.py"
