#!/usr/bin/env bash
# Self-contained 1-core reproduction script for PC-009257 (~25 s, offline).
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

echo "=== 1. Extended MTT-KL-CL analytical model verification & sweeps ==="
python3 code/analytical_model.py > outputs/analytical_verification.log
tail -n 20 outputs/analytical_verification.log

echo "=== 2. Compile 3D Boussinesq LES solver & run Poisson unit test ==="
gcc -O3 -march=native -fopenmp -Wall -Wextra -Wno-unused-parameter \
    code/plume_les_fast.c -l:libfftw3.so.3 -lm -o code/plume_les_fast
./code/plume_les_fast --nx 32 --ny 24 --nz 48 --threads 1 --unit_test 1

echo "=== 3. Recompute all LES tables & figures from data/runs/ ==="
python3 code/make_final_analysis.py data/runs outputs
mv -f outputs/fig1_theory_scaling.png outputs/fig2_les_results.png figures/
ls -lh outputs/ figures/
echo "=== DONE (reproduce.sh exit 0) ==="
