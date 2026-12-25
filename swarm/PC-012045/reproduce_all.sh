#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR=.tmp
mkdir -p "$TMPDIR/PC-012045"
python3 submission/PC-012045/models.py
python3 submission/PC-012045/fock.py
python3 submission/PC-012045/lowdin_dp.py
python3 submission/PC-012045/verify_limits.py
python3 submission/PC-012045/run_risb_study.py
python3 submission/PC-012045/fix_risb_pd.py
python3 submission/PC-012045/run_ed_study.py
python3 submission/PC-012045/save_fig2_sigma.py
# Optional (~60 min full suite of all 8 ED6 + 4 ED8 checkpoints):
# python3 submission/PC-012045/run_ed_final.py
python3 submission/PC-012045/make_plots.py
