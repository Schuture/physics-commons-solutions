#!/usr/bin/env bash
# Reproducibility script for PC-004644 ("Microscopic link between local rearrangement barriers,
# glass excitations and liquid fragility").
# Usage:
#   bash reproduce.sh quick   # Compile C++ engine, run exact derivative/Hessian/Voronoi
#                             # unit tests + fast spot-check (~45s on 1 core), and
#                             # refit/regenerate summary tables & figures from saved data/.
#   bash reproduce.sh full    # Full recomputation of all pillars, convergence & extended runs.
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

MODE="${1:-quick}"
SUB="$(cd "$(dirname "$0")" && pwd)"
TMP="${TMPDIR:-.tmp}/PC-004644/repro"
mkdir -p "$TMP"

echo "=== [1/3] Compiling C++17 glass_engine ==="
g++ -O3 -march=native -std=c++17 -Wall -Wextra -Wno-unused-variable -Wno-unused-parameter \
    "$SUB/glass_engine.cpp" -o "$TMP/glass_engine" -llapack -lopenblas -lm

echo "=== [2/3] Running exact derivative / Hessian / Cholesky / Voronoi unit tests (all 7 potentials) ==="
"$TMP/glass_engine" test_derivs

if [ "$MODE" = "quick" ]; then
    echo "=== [3/3] Quick spot-check (IPL12 m=2 vs m=inf VDoS & certified index-1 ASEER at N=200, T=0.14) ==="
    for M in ipl12_m2 ipl12_minf; do
        "$TMP/glass_engine" equil_md "$M" 200 1.0 0.14 0.005 1200 10000 4 7.0 "$TMP/${M}_q" 101
        "$TMP/glass_engine" vdos_dipole "$M" 200 1.0 "$TMP/${M}_q" 4 "$TMP/${M}_q_vdos"
        "$TMP/glass_engine" aseer "$M" 200 1.0 "$TMP/${M}_q" 1 25 80.0 0.08 9 1e-9 "$TMP/${M}_q_aseer.csv"
    done
    echo "=== Re-running master analysis, reheating refits, predicted-vs-measured table & figure regeneration ==="
    python3 "$SUB/analyze_all.py" --from-saved
    echo "=== QUICK REPRODUCTION PASSED ==="
else
    echo "=== [3/3] Launching full production workers 1..6 sequentially (or run in parallel) ==="
    mkdir -p "${TMPDIR:-.tmp}/PC-004644"
    cp "$TMP/glass_engine" "${TMPDIR:-.tmp}/PC-004644/glass_engine_v2"
    export PC004644_BIN="${TMPDIR:-.tmp}/PC-004644/glass_engine_v2"
    for W in 1 2 3 4 5 6; do
        python3 "$SUB/run_production.py" --worker "$W"
    done
    python3 "$SUB/analyze_all.py"
    echo "=== FULL REPRODUCTION PASSED ==="
fi
