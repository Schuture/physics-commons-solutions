#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python3 "$HERE/scripts/analyze_pc013839.py"
python3 "$HERE/scripts/pc013839_boot.py"
python3 "$HERE/scripts/make_figs_pc013839.py"
echo "PC-013839 offline reproduction complete."
