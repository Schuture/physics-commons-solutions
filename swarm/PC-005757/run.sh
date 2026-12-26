#!/bin/sh
# Regenerate the numerical records from the supplied data, then check them.
set -eu
cd "$(dirname "$0")"

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE

python3 code/verify_wick_signs.py
python3 code/hlbl_pi0_kernel.py
python3 code/verify_pheno_and_systematics.py
python3 code/validate_revision.py
