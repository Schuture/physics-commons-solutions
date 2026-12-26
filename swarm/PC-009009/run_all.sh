#!/usr/bin/env bash
set -euo pipefail
# Master reproducible pipeline for PC-009009 (max 2 CPU cores)
ROOT="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$ROOT/../.." && pwd)"
DATA="$ROOT/data"
FIGS="$ROOT/figures"
TMP="$REPO_ROOT/.tmp/pc009009"

mkdir -p "$DATA" "$FIGS" "$TMP"

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

echo "=== [1/6] Compile halo_mc & selftest ==="
g++ -O3 -std=c++17 -pthread "$ROOT/src/halo_mc.cpp" -o "$ROOT/halo_mc"
"$ROOT/halo_mc" selftest

echo "=== [2/6] E2 clustered (2604.19316 Eq. 86 extended) ==="
python3 "$ROOT/src/e2_clustered.py" --out "$DATA"

echo "=== [3/6] E3 clustered (PC-012772 read-only kernels) ==="
python3 "$ROOT/src/e3_clustered.py" --out "$DATA"

echo "=== [4/6] Late captures R_L2 & R_L3 (PS/ST + NFW + iso) ==="
python3 "$ROOT/src/late_captures.py" --out "$DATA"

echo "=== [5/6] Halo grid & Mode A (Stasenko) + Mode B (Aljaf+Cholis / mixed CDM MC) ==="
python3 "$ROOT/src/build_halo_grid.py" --out_dir "$TMP"
python3 "$ROOT/src/run_halo_experiments.py" --out "$DATA"

echo "=== [6/6] Unify R(z), SGWB Omega_gw(nu), LVK check & figures ==="
python3 "$ROOT/src/sgwb_and_unify.py" --data "$DATA"
python3 "$ROOT/src/make_plots.py" --data "$DATA" --figs "$FIGS"

echo "=== PC-009009 pipeline finished cleanly ==="
