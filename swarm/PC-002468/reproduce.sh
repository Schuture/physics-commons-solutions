#!/usr/bin/env bash
# Reproduce all PC-002468 computations using <= 1 CPU thread per process.
# Run from workspace root: bash submission/PC-002468/reproduce.sh
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
TMP=.tmp/PC-002468
SUB=submission/PC-002468
mkdir -p "$TMP/runs"

gcc -O3 -march=native -shared -fPIC "$SUB/brxn_fast.c" -lm -o "$TMP/libbrxn_fast.so"
gcc -O3 -march=native -ffast-math -shared -fPIC "$SUB/brxn_opt.c" -lm -o "$TMP/libbrxn_opt.so"

python3 "$SUB/exp1_validate.py"
python3 "$SUB/exp2_damping_scaling.py" --part Ia --out "$TMP/exp2_Ia.json"
python3 "$SUB/exp2_damping_scaling.py" --part Ia_big --out "$TMP/exp2_Ia_big.json"
python3 "$SUB/exp2_damping_scaling.py" --part Ib --out "$TMP/exp2_Ib.json"
python3 "$SUB/exp2_damping_scaling.py" --part Ic --out "$TMP/exp2_Ic.json"
python3 "$SUB/exp2_damping_scaling.py" --part Id --out "$TMP/exp2_Id.json"
python3 "$SUB/exp2_damping_scaling.py" --part check_both_vs_one --out "$TMP/exp2_both_vs_one.json"
python3 "$SUB/exp2_linear_sin.py"
python3 "$SUB/exp3_evolutions.py" KT_base_N64 Ia_Nk16 Ia_Nk32 Ia_Nk64 Ia_Nk128 Ia_Nk256 \
    BKT_N64 BKT_graded_N64 BKT_graded_N128 BKT_k16 BKT_k32 BKT_k64 \
    PR_Nk0_s0 PR_Nk16_s0 PR_Nk32_s0 PR_Nk64_s0 PR_Nk128_s0 \
    RW_Nk16_s0 RW_Nk16_s1 RW_Nk32_s0 RW_Nk32_s1 RW_Nk64_s0 RW_Nk64_s1 RW_Nk128_s0 \
    --out-dir "$TMP/runs"
python3 "$SUB/check_2608_rigorous.py"
python3 "$SUB/exp4_audit_2608.py"
python3 "$SUB/exp5_extra_checks.py"
python3 "$SUB/analyze_all.py"
