#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 submission/PC-009079/schwinger_exact.py
python3 submission/PC-009079/thooft_jmx_sumrule.py
python3 submission/PC-009079/thooft_heavylight_cascade.py
