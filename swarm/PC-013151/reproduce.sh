#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
SUB_DIR="$(cd "$(dirname "$0")" && pwd)"
TMP="${TMPDIR:-$SUB_DIR/../.tmp}"
mkdir -p "$TMP/bin" "$TMP/cfgs"
export TMPDIR="$TMP"
export VA_BIN="$TMP/bin/va_max"
export OP_BIN="$TMP/bin/other_protocols"
export LERNER_BIN="$TMP/bin/lerner_ed"

echo "=== 1. Build va_max, lerner_ed, and other_protocols ==="
g++ -O3 -std=c++17 -march=native -Wall -Wextra -DUSE_LAPACK -o "$VA_BIN" "$SUB_DIR/va_max.cpp" -llapack -lblas -lm
g++ -O3 -std=c++17 -march=native -Wall -Wextra -o "$LERNER_BIN" "$SUB_DIR/lerner_ed.cpp" -lm
g++ -O3 -std=c++17 -march=native -Wall -Wextra -o "$OP_BIN" "$SUB_DIR/other_protocols.cpp" -lm

echo "=== 2. Analytical & QP validation ==="
python3 "$SUB_DIR/test_rlg_qp.py"
python3 "$SUB_DIR/test_validation.py"

echo "=== 3. Polish check (LS & EP residual gaps to exact jamming at N=64) ==="
python3 "$SUB_DIR/polish_check.py"

echo "=== 4. Merge data & regenerate summary tables + plots ==="
python3 "$SUB_DIR/merge_data.py"
python3 "$SUB_DIR/analyze.py"

echo "=== Note: To regenerate individual shards from scratch (single-threaded, zero LP hops), e.g.: ==="
echo "  python3 $SUB_DIR/shard_va.py va --N 64 --s1 1 --s2 120 --csv $SUB_DIR/data/sh_va64_repro.csv --tag va64"
echo "  python3 $SUB_DIR/shard_cal_tmo.py --N 128 --s1 1 --s2 32 --rcut 1.7 --tmo 90 --csv $SUB_DIR/data/sh_op128_repro.csv --tag c128_17"
echo "  python3 $SUB_DIR/run_lerner_ed.py --out $SUB_DIR/data/sh_lerner_repro.csv"
