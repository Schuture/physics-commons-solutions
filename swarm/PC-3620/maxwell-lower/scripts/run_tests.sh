#!/bin/bash
# From the repository root, run bash submission/scripts/run_tests.sh
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p output
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for path in scripts/test_*.py; do
    echo "Running $path"
    python3 "$path" | tee "output/$(basename "$path" .py).txt"
done
