#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=3
export NUMBA_NUM_THREADS=3
python3 -u work/PC-008585/src/stage1_rel_losscone.py
python3 -u work/PC-008585/src/stage2_hills_scaling.py
python3 -u work/PC-008585/src/stage3_intrinsic_rates.py
python3 -u work/PC-008585/src/extra_checks.py
python3 -u work/PC-008585/src/make_figures.py
