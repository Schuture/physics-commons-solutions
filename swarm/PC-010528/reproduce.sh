#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python3 "$HERE/scripts/analyze_myers_kernels.py"
python3 "$HERE/scripts/analyze_pc010528.py"
python3 "$HERE/scripts/diag_pc010528_extra.py"
python3 "$HERE/scripts/verify_shift_and_iv.py"
python3 "$HERE/scripts/analyze_second_records_and_artifacts.py"
python3 "$HERE/scripts/analyze_regimes_atsr_and_20cr.py"
python3 "$HERE/scripts/make_figs_pc010528.py"
echo "PC-010528 offline reproduction complete."
