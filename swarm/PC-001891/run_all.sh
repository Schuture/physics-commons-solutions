#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "=== 1. Compile C++ Monte Carlo codes (check build & self-test) ==="
g++ -O3 -march=native -std=c++17 "$DIR/coulomb_mc.cpp" -o "$DIR/coulomb_mc"
g++ -O3 -march=native -std=c++17 "$DIR/potts3d.cpp" -o "$DIR/potts3d"

echo "=== 2. Level 1: Phenomenological 3D TKV FLD mosaic theory ==="
python3 "$DIR/level1_fld_mosaic.py"

echo "=== 3. Level 2: Exact 3D Coulomb-frustrated spherical & Brazovskii theory ==="
python3 "$DIR/level2_spherical.py"

echo "=== 4. Analyze summarized Monte Carlo dataset (151 runs) ==="
python3 "$DIR/analyze_all.py"

if [[ "${1:-}" == "--smoke" ]]; then
  echo "=== Smoke MC run (q=2 L=12 Q=0.02 T=3.15 lap & ewald, ~5s) ==="
  mkdir -p "$DIR/smoke_tmp"
  "$DIR/coulomb_mc" 2 12 0.02 3.15 1000 1500 4 302 lap swap "$DIR/smoke_tmp/lap.json"
  "$DIR/coulomb_mc" 2 12 0.02 3.15 1000 1500 4 401 ewald swap "$DIR/smoke_tmp/ewald.json"
  "$DIR/potts3d" 16 1.88 1500 2500 4 201 "$DIR/smoke_tmp/potts.json"
  rm -rf "$DIR/smoke_tmp"
fi

echo "=== Done ==="
