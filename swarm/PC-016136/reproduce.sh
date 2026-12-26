#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
SUB="$ROOT/submission/PC-016136"
TMP="$ROOT/.tmp/PC-016136"
export TMPDIR="$TMP"
mkdir -p "$TMP"

echo "1. Compiling glass_heat.cpp and running self-tests..."
g++ -O3 -march=native -std=c++17 "$SUB/glass_heat.cpp" -o "$TMP/glass_heat" -lm
"$TMP/glass_heat" test

echo "2. Verifying exact Crofton-KJMA theory & PMC5073287 generalized-VFT table..."
python3 "$SUB/kjma_theory.py"

if [ -d "$TMP/prod" ] && [ -d "$TMP/phase0" ]; then
  echo "3. Rebuilding summary tables from cached raw simulation outputs..."
  python3 "$SUB/build_tables.py"
else
  echo "3. Raw simulation cache not present in $TMP/{phase0,prod}; see solution.md Sec. 3-4."
  echo "   To regenerate from scratch, run \$TMP/{phase0_eq.py,run_stageA1.py,run_stageA2_B.py}."
fi
