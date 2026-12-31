#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2
python3 -u ce_operator_solver.py
python3 -u -c "import run_experiments as r; r.exp1_coulomb_benchmark(); r.exp2_mirror_komarov(); r.exp3_hwi_and_gap(); r.exp4_choudhury_bott()"
python3 -u run_exp5_and_eta.py
python3 -u exp5b_mirror_gap.py
python3 -u linear_hwi_stability.py
python3 -u verify_s_xi_2d.py
python3 -u make_figures.py
