#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
python3 ref_benchmarks.py
python3 dcs_spherical.py --selftest
python3 run_spherical_experiments.py
python3 dcs_h2_prolate.py --selftest
python3 run_h2_experiments.py
python3 run_extra_checks.py
python3 dcs_cusp_and_proof_checks.py
python3 run_be_li_clean.py
