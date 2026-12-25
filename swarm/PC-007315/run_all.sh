#!/usr/bin/env bash
# Reproduce all analytical checks, exact balance checks, 1RSB thresholds,
# simulations, and bootstrap analyses for PC-007315.
# Total runtime: ~25 min on 1 CPU core (<100 MB RAM).
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"

BIN=".tmp/PC-007315/bin"
OUT=".tmp/PC-007315/prod"
SUM="submission/PC-007315/data"
mkdir -p "$BIN" "$OUT" "$SUM"

echo "=== [1] Exact transition-matrix balance & Theorem 1 / Prop 2 checks ==="
python3 submission/PC-007315/verify_balance.py
python3 submission/PC-007315/verify_theorem1.py

echo "=== [2] Nishimori m=1 1RSB dynamic thresholds ==="
python3 submission/PC-007315/compute_thresholds.py

echo "=== [3] Compile C++17 simulators ==="
g++ -O3 -std=c++17 submission/PC-007315/xorsat_sim.cpp -o "$BIN/xorsat_sim"
g++ -O3 -std=c++17 submission/PC-007315/coloring_sim.cpp -o "$BIN/coloring_sim"

XS="$BIN/xorsat_sim"
CS="$BIN/coloring_sim"

echo "=== [4] (3,3)-regular 3-XORSAT T=0.30 N=1500 ==="
$XS 1500 3 0.30 100 5000 clause3     1.0 20 1001 "$OUT/x30_1500_clause3.dump"     > "$SUM/x30_1500_clause3.dat"
$XS 1500 3 0.30 150 7000 glauber     0.0 20 1001 "$OUT/x30_1500_glauber.dump"     > "$SUM/x30_1500_glauber.dat"
$XS 1500 3 0.30 100 7000 ichiki      1.0 20 1001 "$OUT/x30_1500_ichiki.dump"      > "$SUM/x30_1500_ichiki.dat"
$XS 1500 3 0.30 150 2500 clause2     1.0 20 1001 "$OUT/x30_1500_clause2.dump"     > "$SUM/x30_1500_clause2.dat"
$XS 1500 3 0.30 150 1200 block_cl    1.0 20 1001 "$OUT/x30_1500_block_cl.dump"    > "$SUM/x30_1500_block_cl.dat"
$XS 1500 3 0.30 150 1000 block_cl_ST 1.0 20 1001 "$OUT/x30_1500_block_cl_ST.dump" > "$SUM/x30_1500_block_cl_ST.dat"
$XS 1500 3 0.30 150  800 block2cl    1.0 20 1001 "$OUT/x30_1500_block2cl.dump"    > "$SUM/x30_1500_block2cl.dat"

echo "=== [5] (3,3)-regular 3-XORSAT T=0.30 FSS (N=500, 4500, 12000) ==="
$XS   500 3 0.30 200 6000 glauber     0.0 20 2001 "$OUT/x30_500_glauber.dump"      > "$SUM/x30_500_glauber.dat"
$XS   500 3 0.30 200  800 block2cl    1.0 20 2001 "$OUT/x30_500_block2cl.dump"     > "$SUM/x30_500_block2cl.dat"
$XS  4500 3 0.30  60 6000 glauber     0.0 20 3001 "$OUT/x30_4500_glauber.dump"     > "$SUM/x30_4500_glauber.dat"
$XS  4500 3 0.30  80 1000 block_cl_ST 1.0 20 3001 "$OUT/x30_4500_block_cl_ST.dump" > "$SUM/x30_4500_block_cl_ST.dat"
$XS  4500 3 0.30  80  800 block2cl    1.0 20 3001 "$OUT/x30_4500_block2cl.dump"    > "$SUM/x30_4500_block2cl.dat"
$XS 12000 3 0.30  15 6000 glauber     0.0 20 4001 "$OUT/x30_12000_glauber.dump"    > "$SUM/x30_12000_glauber.dat"
$XS 12000 3 0.30  30 1000 block_cl_ST 1.0 20 4001 "$OUT/x30_12000_block_cl_ST.dump" > "$SUM/x30_12000_block_cl_ST.dat"
$XS 12000 3 0.30  30  800 block2cl    1.0 20 4001 "$OUT/x30_12000_block2cl.dump"   > "$SUM/x30_12000_block2cl.dat"

echo "=== [6] (3,3)-regular 3-XORSAT T=0.28 N=1500 ==="
$XS 1500 3 0.28 60 10000 glauber     0.0 20 5001 "$OUT/x28_1500_glauber.dump"     > "$SUM/x28_1500_glauber.dat"
$XS 1500 3 0.28 60  4000 block_cl    1.0 20 5001 "$OUT/x28_1500_block_cl.dump"    > "$SUM/x28_1500_block_cl.dat"
$XS 1500 3 0.28 60  3000 block_cl_ST 1.0 20 5001 "$OUT/x28_1500_block_cl_ST.dump" > "$SUM/x28_1500_block_cl_ST.dat"
$XS 1500 3 0.28 60  2500 block2cl    1.0 20 5001 "$OUT/x28_1500_block2cl.dump"    > "$SUM/x28_1500_block2cl.dat"

echo "=== [7] ER q=4 coloring (T=0 c=8.0, 8.4; T=0.30 c=10.0) ==="
$CS 2000 4  8.0 0.00 60 2000 glauber     0.0 6001 "$OUT/c80_2000_glauber.dump"     > "$SUM/c80_2000_glauber.dat"
$CS 2000 4  8.0 0.00 60 3000 edge_hb     1.0 6001 "$OUT/c80_2000_edge_hb.dump"     > "$SUM/c80_2000_edge_hb.dat"
$CS 2000 4  8.0 0.00 60 3000 kempe_small 6.0 6001 "$OUT/c80_2000_kempe_small.dump" > "$SUM/c80_2000_kempe_small.dat"
$CS 2000 4  8.0 0.00 60 4000 kempe       1.0 6001 "$OUT/c80_2000_kempe.dump"       > "$SUM/c80_2000_kempe.dat"
$CS 4000 4  8.0 0.00 30 2000 glauber     0.0 7001 "$OUT/c80_4000_glauber.dump"     > "$SUM/c80_4000_glauber.dat"
$CS 4000 4  8.0 0.00 30 3000 kempe_small 6.0 7001 "$OUT/c80_4000_kempe_small.dump" > "$SUM/c80_4000_kempe_small.dat"
$CS 4000 4  8.0 0.00 30 4000 kempe       1.0 7001 "$OUT/c80_4000_kempe.dump"       > "$SUM/c80_4000_kempe.dat"
$CS 2000 4  8.4 0.00 40 2000 glauber     0.0 8001 "$OUT/c84_2000_glauber.dump"     > "$SUM/c84_2000_glauber.dat"
$CS 2000 4  8.4 0.00 40 4000 kempe_small 6.0 8001 "$OUT/c84_2000_kempe_small.dump" > "$SUM/c84_2000_kempe_small.dat"
$CS 2000 4  8.4 0.00 40 4000 kempe       1.0 8001 "$OUT/c84_2000_kempe.dump"       > "$SUM/c84_2000_kempe.dat"
$CS 2000 4 10.0 0.30 50 1500 glauber     0.0 9001 "$OUT/c100_2000_glauber.dump"    > "$SUM/c100_2000_glauber.dat"
$CS 2000 4 10.0 0.30 50 1500 edge_hb     1.0 9001 "$OUT/c100_2000_edge_hb.dump"    > "$SUM/c100_2000_edge_hb.dat"
$CS 2000 4 10.0 0.30 50 1500 kempe       2.0 9001 "$OUT/c100_2000_kempe.dump"      > "$SUM/c100_2000_kempe.dat"

echo "=== [8] Bootstrap & clock-mismatch analysis ==="
python3 submission/PC-007315/analyze.py "$OUT" "$SUM/summary.json"
echo "ALL DONE."
