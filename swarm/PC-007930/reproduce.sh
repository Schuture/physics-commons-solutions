#!/usr/bin/env bash
# Reproduce PC-007930 results.
# Default (fast, ~18 s, 1 core): compiles epm2d.c & glass2d.c, checks exact kernel & gradients,
#   re-runs key EPM benchmark points (matching 02_tau_sb / 03 / 03b bit-for-bit),
#   and re-runs analyze_epm.py and analyze_glass.py on the packaged data.
# With --all (~65 min, 1 core): regenerates raw EPM and glass2d datasets into work/PC-007930/.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD="${PC007930_TMP:-$HERE/../../.tmp/pc007930_repro}"
mkdir -p "$BUILD"

if [[ "${1:-}" == "--all" ]]; then
  cd "$HERE/../.."
  bash "$HERE/run_epm_prod.sh"
  bash "$HERE/finish_epm_prod.sh"
  bash "$HERE/run_glass2d_part1.sh"
  bash "$HERE/run_glass2d_part2.sh"
  echo "Raw datasets regenerated in work/PC-007930/{epm_data,glass_data}/."
  echo "Re-analyzing packaged submission datasets:"
  python3 "$HERE/analyze_epm.py"
  python3 "$HERE/analyze_glass.py"
  exit 0
fi

echo "[1/4] Compile epm2d.c and glass2d.c"
gcc -O3 -march=native "$HERE/epm2d.c" -lm -o "$BUILD/epm2d"
gcc -O3 -march=native "$HERE/glass2d.c" -lm -o "$BUILD/glass2d"

echo "[2/4] Exact operator & gradient checks"
"$BUILD/epm2d" mode=kernel_test L=64
"$BUILD/epm2d" mode=kernel_test L=128
"$BUILD/glass2d" mode=check_grad seed=42

echo "[3/4] Re-run spot-check EPM points (must match packaged epm_data/ bit-for-bit)"
"$BUILD/epm2d" mode=tau_sb L=64 R=0.08 T=0 dt=0.05 nruns=60 seed=201 gmax=1.1
"$BUILD/epm2d" mode=dyn L=64 R=0.08 T=0 gdot=1e-3 alpha=1.5 dt=0.1 nruns=40 seed=301 gmax=1.15 nbins=600
"$BUILD/epm2d" mode=dyn L=64 R=0.08 T=1e-2 gdot=1e-3 alpha=1.5 dt=0.1 nruns=40 seed=301 gmax=0.98 nbins=600
"$BUILD/epm2d" mode=dyn L=128 R=0.08 T=0 gdot=3e-2 alpha=1.5 dt=0.1 nruns=24 seed=301 gmax=1.25 nbins=600

echo "[4/4] Re-run Python analysis on packaged data"
python3 "$HERE/analyze_epm.py"
python3 "$HERE/analyze_glass.py"
echo "REPRODUCE OK"
