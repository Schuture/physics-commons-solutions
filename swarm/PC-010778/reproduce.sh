#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
cd "$(dirname "$0")/../.."
python3 submission/PC-010778/extract_data.py
python3 submission/PC-010778/extract_mukund_details.py
python3 submission/PC-010778/analysis_aging_vs_delayed.py
python3 submission/PC-010778/analysis_mle_discriminability.py
