#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

ROOT="$(cd "$(dirname "$0")" && pwd)"

echo "=== 1. Analytical theory (SymPy symbolic checks + quadrature) ==="
python3 "$ROOT/code/analytical_theory.py"

echo "=== 2. 2D/2.5D Stokes solver benchmarks (plug flow, Blankenbach 1a, layered Couette) ==="
python3 "$ROOT/code/stokes2d.py" --benchmark
python3 "$ROOT/code/stokes_2p5d_richter.py" --benchmark

echo "=== 3. 3D lubrication solver benchmarks (Huppert 1982 ODE/FV, Robin decay) ==="
python3 "$ROOT/code/lubrication3d.py" --benchmark

echo "=== 4. Global swell catalog (Hoggard 2020 Table 2 + King & Adam 2014 Table 3) ==="
python3 "$ROOT/code/build_catalog.py" --outdir "$ROOT/data"

if [[ "${1:-}" == "--full" ]]; then
  echo "=== FULL MODE: re-running 2D Stokes suites (patch, conv, basal-BC, sponge) & 3D lubrication ==="
  python3 -u "$ROOT/code/stokes_patch2d.py" --mode all --outdir "$ROOT/data"
  python3 -u "$ROOT/code/stokes_sponge_test.py"
  python3 -u "$ROOT/code/stokes_2p5d_richter.py" --run --outdir "$ROOT/data"
  python3 -u "$ROOT/code/lubrication3d.py" --long --long-div --conv --age-curves --outdir "$ROOT/data"
fi

echo "=== 5. Unified predictive model (consistent Ra_d(eta_a) & SSC-mapping comparison) & figures ==="
python3 "$ROOT/code/synthesis_model.py" --datadir "$ROOT/data"
python3 "$ROOT/code/make_figures.py" --datadir "$ROOT/data" --outdir "$ROOT/figures"
echo "Done. Outputs in $ROOT/data and $ROOT/figures."
