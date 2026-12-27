#!/usr/bin/env bash
# Run from any directory. Standard output is the complete comparison log.
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 - <<'PY'
import sys
import numpy as np
import scipy
import sympy as sp
print("Python",sys.version.split()[0],"NumPy",np.__version__,"SciPy",scipy.__version__,"SymPy",sp.__version__)
PY
for test in test_inversion test_bounds test_chain test_dhh test_slopes test_anchor test_long test_memory test_resampling test_patch test_log test_cluster test_bulk test_transport test_sun test_bins test_grad test_geometry test_stability test_formal test_rank test_threshold test_resonance test_localtail test_cut test_chart test_parity test_maximal test_pair test_pair_limit test_monodromy test_plateau test_matching test_front test_double test_partial test_noise test_bootstrap test_dephase test_osc test_quench test_entropy test_diagonal test_sparse test_boost test_boost_decay test_weak test_dspec test_dosc test_table test_probe test_window test_scattered test_polymer test_periodic test_linear test_moments test_halfline test_heaps test_hybrid test_counting test_twists test_finite test_density
do
  printf "\n%s.py\n" "$test"
  python3 "$test.py"
done
printf "\nAll checks passed.\n"
