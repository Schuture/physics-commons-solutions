#!/usr/bin/env bash
# Reproducible build, analysis, benchmark, and simulation script for PC-006002.
# Reference environment for bit-identical replay of LS_N128_r1, bench_eos, and bench_cm:
#   g++ 11.4.0 -O3 -march=native -std=c++17 on x86_64 AMD EPYC 7302 (AVX2 + FMA).
# Note: Hard-sphere EDMD is exponentially chaotic; compiling on a different CPU ISA or
# without FMA (-O3) yields an independent statistical realization that matches within
# the independent-seed replicate spread reported in summary_replicates.csv.
#
# Usage:
#   bash reproduce.sh analyze  # ~3-4 min: recompute all summary tables & figures from included data/
#   bash reproduce.sh quick    # ~4-5 min: compile + EOS, CM onset, small 3-scheme check
#   bash reproduce.sh full     # Full multi-N, 3-scheme, independent-seed replicate production suite
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

MODE="${1:-analyze}"
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [ "$MODE" = "analyze" ]; then
    echo "=== Recomputing tables and figures from included per-sample data/ ==="
    python3 "$DIR/analyze.py" "$DIR/data" "$DIR"
    python3 "$DIR/make_figures.py" "$DIR/data" "$DIR"
    echo "=== Analysis reproduction finished cleanly ==="
    exit 0
fi

TMP="${TMPDIR:-$DIR/.repro_tmp}/repro_$MODE"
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
    python3 "$DIR/make_figures.py" "$OUT" "$TMP/out"
else
    echo "=== Full production reproduction (exact seeds matching data/) ==="
    "$BIN" bench_cm 128 4 0.90 2.0 7001 0.15,0.30,0.45,0.50,0.54,0.56 > "$OUT/bench_cm_onset_N128.csv"
    "$BIN" bench_cm 128 3 0.85 2.0 7101 0.30 > "$OUT/bench_cm_a085.csv"
    "$BIN" bench_cm 128 3 0.95 2.0 7201 0.30 > "$OUT/bench_cm_a095.csv"
    "$BIN" bench_cm 128 3 0.90 1.0 7301 0.30 > "$OUT/bench_cm_t1.csv"
    "$BIN" bench_cm 128 3 0.90 4.0 7401 0.30 > "$OUT/bench_cm_t4.csv"

    # LS independent-seed replicates (N=128..1024; plus N=2048 2-sample check)
    "$BIN" probe_thermal LS 128 0.30 16 8 0.10 0 512 1 0 1001 "$OUT/LS_N128_r1"
    "$BIN" probe_thermal LS 128 0.30 16 8 0.10 0 512 0 0 1101 "$OUT/LS_N128_r2"
    "$BIN" probe_thermal LS 128 0.30 16 8 0.10 0 512 0 0 1201 "$OUT/LS_N128_r3"
    "$BIN" probe_thermal LS 256 0.30 5 6 0.10 0 512 1 0 2001 "$OUT/LS_N256_r1"
    "$BIN" probe_thermal LS 256 0.30 5 6 0.10 0 512 0 0 2101 "$OUT/LS_N256_r2"
    "$BIN" probe_thermal LS 256 0.30 5 6 0.10 0 512 0 0 2201 "$OUT/LS_N256_r3"
    "$BIN" probe_thermal LS 512 0.30 3 6 0.10 0 512 1 0 3001 "$OUT/LS_N512_r1"
    "$BIN" probe_thermal LS 512 0.30 3 6 0.10 0 512 0 0 3101 "$OUT/LS_N512_r2"
    "$BIN" probe_thermal LS 512 0.30 3 6 0.10 0 512 0 0 3201 "$OUT/LS_N512_r3"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 512 1 0 4001 "$OUT/LS_N1024_r1"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 512 0 0 4101 "$OUT/LS_N1024_r2"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 512 0 0 4201 "$OUT/LS_N1024_r3"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 512 0 0 4301 "$OUT/LS_N1024_r4"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 512 0 0 4401 "$OUT/LS_N1024_r5"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 512 0 0 4501 "$OUT/LS_N1024_r6"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 512 0 0 4601 "$OUT/LS_N1024_r7"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 512 0 0 4701 "$OUT/LS_N1024_r8"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 512 0 0 4801 "$OUT/LS_N1024_r9"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 512 0 0 4901 "$OUT/LS_N1024_r10"
    "$BIN" probe_thermal LS 2048 0.30 2 6 0.10 0 512 1 0 5001 "$OUT/LS_N2048"

    # MC matched-pressure ensembles
    "$BIN" probe_thermal MC 128 0.30 6 6 0.50 6 512 1 0 6001 "$OUT/MC_N128"
    "$BIN" probe_thermal MC 256 0.30 5 6 0.50 6 512 1 0 6101 "$OUT/MC_N256"
    "$BIN" probe_thermal MC 512 0.30 3 6 0.50 6 512 1 0 6201 "$OUT/MC_N512_r1"

    # CM matched-pressure ensembles
    "$BIN" probe_thermal CM 128 0.30 8 6 0.90 2.0 512 1 0 8001 "$OUT/CM_N128"
    "$BIN" probe_thermal CM 256 0.30 6 6 0.90 2.0 512 1 0 8101 "$OUT/CM_N256"
    "$BIN" probe_thermal CM 512 0.30 3 6 0.90 2.0 512 1 0 8201 "$OUT/CM_N512_r1"
    "$BIN" probe_thermal CM 512 0.30 3 6 0.90 2.0 512 0 0 8251 "$OUT/CM_N512_r2"

    # Ultrametricity star-null & in-flight branching & LS rate convergence
    "$BIN" probe_thermal LS 128 0.30 4 24 0.10 0 512 0 1 9401 "$OUT/UMSTAR_LS_N128"
    "$BIN" probe_thermal MC 128 0.30 3 24 0.50 6 512 0 1 9451 "$OUT/UMSTAR_MC_N128"
    "$BIN" inflight LS 128 0.30 8 6 0.10 0 0.05 9301 "$OUT/IF_LS_N128.csv"
    "$BIN" inflight LS 256 0.30 6 6 0.10 0 0.05 9311 "$OUT/IF_LS_N256.csv"
    "$BIN" inflight LS 512 0.30 4 6 0.10 0 0.05 9321 "$OUT/IF_LS_N512.csv"
    "$BIN" probe_thermal LS 128 0.30 5 6 0.03 0 512 1 0 9601 "$OUT/CONV_LS_g003"
    "$BIN" probe_thermal LS 128 0.30 5 6 0.30 0 512 1 0 9611 "$OUT/CONV_LS_g030"

    # Paired waiting-time convergence check to cw=1024 (exact seeds matching cw<=512)
    "$BIN" probe_thermal LS 128 0.30 16 8 0.10 0 1024 0 0 1001 "$OUT/CONV_CW1024_LS_N128_r1"
    "$BIN" probe_thermal LS 512 0.30 3 6 0.10 0 1024 0 0 3001 "$OUT/CONV_CW1024_LS_N512_r1"
    "$BIN" probe_thermal LS 512 0.30 3 6 0.10 0 1024 0 0 3101 "$OUT/CONV_CW1024_LS_N512_r2"
    "$BIN" probe_thermal LS 512 0.30 3 6 0.10 0 1024 0 0 3201 "$OUT/CONV_CW1024_LS_N512_r3"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 1024 0 0 4001 "$OUT/CONV_CW1024_LS_N1024_r1"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 1024 0 0 4101 "$OUT/CONV_CW1024_LS_N1024_r2"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 1024 0 0 4201 "$OUT/CONV_CW1024_LS_N1024_r3"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 1024 0 0 4301 "$OUT/CONV_CW1024_LS_N1024_r4"
    "$BIN" probe_thermal LS 1024 0.30 2 6 0.10 0 1024 0 0 4401 "$OUT/CONV_CW1024_LS_N1024_r5"

    python3 "$DIR/analyze.py" "$OUT" "$TMP/out"
    python3 "$DIR/make_figures.py" "$OUT" "$TMP/out"
fi
echo "=== Reproduction ($MODE) finished cleanly ==="
