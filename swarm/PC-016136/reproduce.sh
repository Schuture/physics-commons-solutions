#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
SUB="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SUB/.." && pwd)"
TMP="${GLASS_HEAT_TMP:-$ROOT/.tmp/PC-016136}"
export TMPDIR="$TMP"
mkdir -p "$TMP"

echo "1. Compiling glass_heat.cpp and running self-tests..."
g++ -O3 -march=native -std=c++17 -Wall -Wextra "$SUB/glass_heat.cpp" -o "$TMP/glass_heat" -lm
"$TMP/glass_heat" test

echo "2. Verifying exact Crofton-KJMA theory & PMC5073287 generalized-VFT table..."
python3 "$SUB/kjma_theory.py"

echo "3. Reproducing 2D Debye-Porod (p=1.5, +Var(b)) & OZ (p=1.0) S4(q) fit sensitivity..."
python3 "$SUB/fit_s4_sensitivity.py"

if [ "${RUN_REVISION_MD:-0}" = "1" ]; then
  echo "4. Running matched-xl pocket-spacing and multi-seed N=16384 MD suite..."
  python3 "$SUB/run_revision_checks.py"
else
  echo "4. Summary data already present in $SUB/data/."
  echo "   To regenerate matched-xl pocket-spacing & multi-seed N=16384 MD runs (~50 min on 2 cores):"
  echo "     RUN_REVISION_MD=1 bash $SUB/reproduce.sh"
fi
