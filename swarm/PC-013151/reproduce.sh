#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
TMP="$ROOT/.tmp/PC-013151"
mkdir -p "$TMP/cfgs"
export TMPDIR="$TMP"

echo "=== 1. Build va_max and other_protocols ==="
g++ -O3 -std=c++17 -march=native -DUSE_LAPACK -o "$TMP/va_max" submission/PC-013151/va_max.cpp -llapack -lblas -lm
g++ -O3 -std=c++17 -march=native -o "$TMP/other_protocols" submission/PC-013151/other_protocols.cpp -lm

echo "=== 2. Analytical & QP validation ==="
python3 submission/PC-013151/test_rlg_qp.py
python3 submission/PC-013151/test_validation.py

echo "=== 3. Polish check (LS & EP residual gaps to exact jamming at N=64) ==="
python3 submission/PC-013151/polish_check.py

echo "=== 4. Merge data & regenerate summary tables + plots ==="
python3 submission/PC-013151/merge_data.py
python3 submission/PC-013151/analyze.py

echo "=== Note: To regenerate individual shards from scratch (single-threaded), e.g.: ==="
echo "  python3 submission/PC-013151/shard_va.py va --N 64 --s1 1 --s2 120 --csv submission/PC-013151/data/sh_va64_repro.csv --tag va64"
echo "  python3 submission/PC-013151/finish_va_stalls.py --N 128 --seeds 5,6,7,11,14,16,18,19,23,25,26 --csv submission/PC-013151/data/sh_va128b_repro.csv --tag fin128"
echo "  python3 submission/PC-013151/shard_cal_tmo.py --N 128 --s1 1 --s2 32 --rcut 1.7 --tmo 90 --csv submission/PC-013151/data/sh_op128_repro.csv --tag c128_17"
