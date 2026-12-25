#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
# All data (thrust_hepdata.json, weinzierl_thrust.json) are bundled offline in data/.
# Runtime on 1 CPU core: run_analysis.py ~74 min, delta_checks.py ~3 min.
python3 -u "$DIR/run_analysis.py"
python3 -u "$DIR/delta_checks.py"
