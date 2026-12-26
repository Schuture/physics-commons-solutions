#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p output
for test in rings diamond auxiliary bethe stress local_fields two_rings convex twist sectors chords circumference fk long_torus wave plane_spectrum thermal line filter information entropy_gradient dilation sum_rule shift_charge rigid width width_trace scales modular slices current duality cauchy localization higher_spin fusion multiscale hierarchy edge seam annulus variance chart capacity gaussian stiffness spin_windows link_bound boost triplet; do
    python3 "tests/$test.py" | tee "output/$test.txt"
done
