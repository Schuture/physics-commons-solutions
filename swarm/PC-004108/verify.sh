#!/usr/bin/env bash
# Rebuild, exercise the simulation paths, and check the saved production data.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
bash build.sh
build/test_limits | tee build/test_limits.log
bash run_quantum_suite.sh --smoke > build/smoke.log
python3 -B verify.py build/test_limits.log build/smoke/q_r5.json
python3 -B summarize_all.py build/smoke --suite smoke --write build/smoke_summary.json > build/smoke_summary.txt
python3 -B summarize_all.py runs --suite production --check summary.json
python3 -B lattice_fit.py runs --verify lattice_fits.json
python3 -B tables.py
python3 -B plot_blocks.py --check
