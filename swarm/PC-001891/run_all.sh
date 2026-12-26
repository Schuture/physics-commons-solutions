#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "=== 1. Compile C++ Monte Carlo codes ==="
g++ -O3 -march=native -std=c++17 "$DIR/coulomb_mc.cpp" -o "$DIR/coulomb_mc"
g++ -O3 -march=native -std=c++17 "$DIR/potts3d.cpp" -o "$DIR/potts3d"

echo "=== 2. Level 1, distributed-size FLD mosaic and independent checks ==="
python3 "$DIR/level1_fld_mosaic.py"
python3 "$DIR/verify_level1.py"

echo "=== 3. Level 2, spherical and Brazovskii calculations ==="
python3 "$DIR/level2_spherical.py"

echo "=== 4. Analyze summarized Monte Carlo dataset (151 runs) ==="
python3 "$DIR/analyze_all.py"

if [[ "${1:-}" == "--smoke" ]]; then
  echo "=== Short tests of lap, ewald and potts3d ==="
  smoke=$(mktemp -d "$DIR/smoke.XXXXXXXX")
  trap 'rm -rf -- "$smoke"' EXIT
  "$DIR/coulomb_mc" 2 12 0.02 3.15 1000 1500 4 302 lap swap "$smoke/lap.json"
  "$DIR/coulomb_mc" 2 12 0.02 3.15 1000 1500 4 401 ewald swap "$smoke/ewald.json"
  "$DIR/potts3d" 16 1.88 1500 2500 4 201 "$smoke/potts.json"
fi

echo "=== Done ==="
