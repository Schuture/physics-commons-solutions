#!/usr/bin/env bash
# Reproducible end-to-end build, benchmark, and analysis script for PC-006002.
# Usage:
#   bash submission/PC-006002/reproduce.sh quick   # ~4-5 min verification of EOS, CM onset, LS/MC/CM clones & UM
#   bash submission/PC-006002/reproduce.sh full    # Full multi-N (128..2048), 3-scheme, UM, inflight, convergence suite
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

MODE="${1:-quick}"
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$DIR/../.." && pwd)"
TMP="$ROOT/.tmp/PC-006002/repro_$MODE"
BIN="$TMP/hs_gardner"
OUT="$TMP/data"
mkdir -p "$OUT"

echo "=== Compiling hs_gardner.cpp ==="
g++ -O3 -march=native -std=c++17 "$DIR/hs_gardner.cpp" -o "$BIN"

echo "=== 1. Equilibrium BMCSL EOS validation ==="
"$BIN" bench_eos 256 42 | tee "$OUT/bench_eos.csv"

if [ "$MODE" = "quick" ]; then
    echo "=== 2. Quick Charbonneau-Morse onset check (N=128) ==="
    "$BIN" bench_cm 128 2 0.90 2.0 7001 0.30,0.50,0.56 > "$OUT/bench_cm_onset_N128.csv"
    echo "=== 3. Quick 3-scheme thermal clone probing + decompression (N=128) ==="
    "$BIN" probe_thermal LS 128 0.30 3 6 0.10 0 512 1 0 1001 "$OUT/LS_N128"
    "$BIN" probe_thermal MC 128 0.30 3 6 0.50 6 512 1 0 6001 "$OUT/MC_N128"
    "$BIN" probe_thermal CM 128 0.30 3 6 0.90 2.0 512 1 0 8001 "$OUT/CM_N128"
    echo "=== 4. Quick Ultrametricity (Nc=24) & Inflight Branching (N=128) ==="
    "$BIN" probe_thermal LS 128 0.30 2 24 0.10 0 512 0 1 9001 "$OUT/UM_LS_N128"
    "$BIN" inflight LS 128 0.30 3 6 0.10 0 0.05 9301 "$OUT/IF_LS_N128.csv"
    python3 "$DIR/analyze.py" "$OUT" "$TMP/out"
else
    echo "=== Full production reproduction (see solution.md for exact parameters & seeds) ==="
    "$BIN" bench_cm 128 4 0.90 2.0 7001 0.15,0.30,0.45,0.50,0.54,0.56 > "$OUT/bench_cm_onset_N128.csv"
    "$BIN" bench_cm 128 3 0.85 2.0 7101 0.30 > "$OUT/bench_cm_a085.csv"
    "$BIN" bench_cm 128 3 0.95 2.0 7201 0.30 > "$OUT/bench_cm_a095.csv"
    "$BIN" bench_cm 128 3 0.90 1.0 7301 0.30 > "$OUT/bench_cm_t1.csv"
    "$BIN" bench_cm 128 3 0.90 4.0 7401 0.30 > "$OUT/bench_cm_t4.csv"
    "$BIN" probe_thermal LS 128 0.30 16 8 0.10 0 512 1 0 1001 "$OUT/LS_N128"
    "$BIN" probe_thermal LS 256 0.30 9 8 0.10 0 512 1 0 2001 "$OUT/LS_N256"
    "$BIN" probe_thermal LS 512 0.30 6 6 0.10 0 512 1 0 3001 "$OUT/LS_N512"
    "$BIN" probe_thermal LS 1024 0.30 4 6 0.10 0 512 1 0 4001 "$OUT/LS_N1024"
    "$BIN" probe_thermal LS 2048 0.30 2 6 0.10 0 512 1 0 5001 "$OUT/LS_N2048"
    "$BIN" probe_thermal MC 128 0.30 12 8 0.50 6 512 1 0 6001 "$OUT/MC_N128"
    "$BIN" probe_thermal MC 256 0.30 2 8 0.50 6 512 1 0 6101 "$OUT/MC_N256"
    "$BIN" probe_thermal MC 512 0.30 2 6 0.50 6 512 1 0 6201 "$OUT/MC_N512"
    "$BIN" probe_thermal CM 128 0.30 8 6 0.90 2.0 512 1 0 8001 "$OUT/CM_N128"
    "$BIN" probe_thermal CM 256 0.30 5 6 0.90 2.0 512 1 0 8101 "$OUT/CM_N256"
    "$BIN" probe_thermal CM 512 0.30 3 6 0.90 2.0 512 1 0 8201 "$OUT/CM_N512"
    "$BIN" probe_thermal LS 256 0.30 6 24 0.10 0 512 0 1 9001 "$OUT/UM_LS_N256"
    "$BIN" probe_thermal LS 512 0.30 3 24 0.10 0 512 0 1 9051 "$OUT/UM_LS_N512"
    "$BIN" probe_thermal MC 256 0.30 4 24 0.50 6 512 0 1 9101 "$OUT/UM_MC_N256"
    "$BIN" probe_thermal CM 128 0.30 5 24 0.90 2.0 512 0 1 9251 "$OUT/UM_CM_N128"
    "$BIN" inflight LS 128 0.30 8 6 0.10 0 0.05 9301 "$OUT/IF_LS_N128.csv"
    "$BIN" inflight LS 256 0.30 6 6 0.10 0 0.05 9311 "$OUT/IF_LS_N256.csv"
    "$BIN" inflight LS 512 0.30 4 6 0.10 0 0.05 9321 "$OUT/IF_LS_N512.csv"
    "$BIN" probe_thermal LS 128 0.30 5 6 0.03 0 512 1 0 9601 "$OUT/CONV_LS_g003"
    "$BIN" probe_thermal LS 128 0.30 5 6 0.30 0 512 1 0 9611 "$OUT/CONV_LS_g030"
    python3 "$DIR/analyze.py" "$OUT" "$TMP/out"
    python3 "$DIR/make_figures.py" "$OUT" "$TMP/out"
fi
echo "=== Reproduction ($MODE) finished cleanly ==="
