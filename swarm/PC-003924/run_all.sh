#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD="${TMPDIR_OUT:-$(mktemp -d)}"
cleanup() { if [[ -z "${TMPDIR_OUT:-}" ]]; then rm -rf "$BUILD"; fi; }
trap cleanup EXIT

echo "[1/5] Compiling C++ engines (single-threaded, -O3 -march=native)..."
g++ -O3 -march=native -std=c++17 "$DIR/sim_epm2d.cpp" -o "$BUILD/sim_epm2d"
g++ -O3 -march=native -std=c++17 "$DIR/sim_epm2d_diag.cpp" -o "$BUILD/sim_epm2d_diag"
g++ -O3 -march=native -std=c++17 "$DIR/sim_md2d.cpp" -o "$BUILD/sim_md2d"

echo "[2/5] Running exact O(N^2) MD energy/force/swap selftest..."
"$BUILD/sim_md2d" --selftest

if [[ "${1:-}" == "--full" ]]; then
  echo "[FULL] Regenerating EPM2D sweep (L=32,64; tensor & scalar)..."
  mkdir -p "$DIR/data/epm" "$DIR/data/md"
  for T in 0.050 0.040 0.030 0.022 0.017 0.014; do
    "$BUILD/sim_epm2d" tensor 64 "$T" 204800 30 101 \
      "$DIR/data/epm/ten_L64_T${T}.csv" "$DIR/data/epm/ten_L64_T${T}_dist.csv" \
      "$DIR/data/epm/ten_L64_T${T}_hist.csv" "$DIR/data/epm/ten_L64_T${T}_px.csv"
  done
  for T in 0.040 0.030 0.022 0.017; do
    "$BUILD/sim_epm2d" scalar 64 "$T" 204800 30 202 \
      "$DIR/data/epm/sca_L64_T${T}.csv" "$DIR/data/epm/sca_L64_T${T}_dist.csv" \
      "$DIR/data/epm/sca_L64_T${T}_hist.csv" "$DIR/data/epm/sca_L64_T${T}_px.csv"
  done
  for T in 0.030 0.017; do
    "$BUILD/sim_epm2d" tensor 32 "$T" 51200 40 505 \
      "$DIR/data/epm/ten_L32_T${T}.csv" "$DIR/data/epm/ten_L32_T${T}_dist.csv" \
      "$DIR/data/epm/ten_L32_T${T}_hist.csv" "$DIR/data/epm/ten_L32_T${T}_px.csv"
  done
  echo "[FULL] Regenerating supplementary EPM avalanche/pooled-ell_exp diagnostics (L=64, 128)..."
  mkdir -p "$DIR/data/epm_diag"
  "$BUILD/sim_epm2d_diag" 64 0.017 204800 30 701 \
    "$DIR/data/epm_diag/diag_L64_T0.017_ts.csv" "$DIR/data/epm_diag/diag_L64_T0.017_dist.csv" \
    "$DIR/data/epm_diag/diag_L64_T0.017_aval.csv"
  "$BUILD/sim_epm2d_diag" 128 0.022 327680 12 702 \
    "$DIR/data/epm_diag/diag_L128_T0.022_ts.csv" "$DIR/data/epm_diag/diag_L128_T0.022_dist.csv" \
    "$DIR/data/epm_diag/diag_L128_T0.022_aval.csv"
  "$BUILD/sim_epm2d_diag" 128 0.017 327680 15 703 \
    "$DIR/data/epm_diag/diag_L128_T0.017_ts.csv" "$DIR/data/epm_diag/diag_L128_T0.017_dist.csv" \
    "$DIR/data/epm_diag/diag_L128_T0.017_aval.csv"
  echo "[FULL] Regenerating 2D polydisperse soft-sphere MD sweep..."
  "$BUILD/sim_md2d" 2000 0.150 200 1000 10 1001 "$DIR/data/md/md_N2000_T0.150.csv" 100
  "$BUILD/sim_md2d" 2000 0.125 1000 20000 3 1002 "$DIR/data/md/md_N2000_T0.125.csv" 500
  "$BUILD/sim_md2d" 4000 0.125 1000 10000 2 1003 "$DIR/data/md/md_N4000_T0.125.csv" 500
  "$BUILD/sim_md2d" 2000 0.115 2000 30000 2 1004 "$DIR/data/md/md_N2000_T0.115.csv" 1000
  "$BUILD/sim_md2d" 4000 0.115 2000 40000 2 2001 "$DIR/data/md/md_N4000_T0.115.csv" 1000
  "$BUILD/sim_md2d" 2000 0.110 3000 60000 2 2002 "$DIR/data/md/md_N2000_T0.110.csv" 1500
fi

echo "[3/5] Running exact distinguishability analysis (Theorem 1)..."
python3 "$DIR/distinguishability.py"

echo "[4/5] Running stereology (Theorem 2) and Boolean merging control..."
python3 "$DIR/sim_boolean_control.py"

echo "[5/5] Running unified statistical analysis and figure generation..."
python3 "$DIR/analyze_all.py"
python3 "$DIR/verify_claims.py"
echo "Done. Summary: $DIR/data/results_summary.json | Figures: $DIR/figures/"
