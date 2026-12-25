#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
BIN=./work/PC-004108/free_energy
OUT=work/PC-004108

echo "===== SUITE A: Quantum (P=8) ranking, OPLS-AA (qH=0.060), T=50 K, P_ext=0 ====="
for spec in "fm3m 2" "fm3c 1" "hcp 2" "bcc 2"; do
  set -- $spec; p=$1; r=$2
  $BIN --proto $p --qH 0.06 --rc 10.5 --T 50.0 --P 8 --rep $r --vpm 48.5 \
       --nlam 10 --npt_eq 120 --npt_prod 200 --ti_eq 100 --ti_blocks 16 --ti_bs 20 --seed 301 \
       --hist $OUT/hist_50K_P8_${p}.dat --out $OUT/fe_50K_P8_${p}.json \
       | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
done
for spec in "csp_opls06_50K_st.json 0 st_r0" "csp_opls06_50K_q.json 0 q_r0" "csp_opls06_50K_q.json 5 q_r5"; do
  set -- $spec; jf=$1; rk=$2; tag=$3
  $BIN --json $OUT/$jf --rank $rk --qH 0.06 --rc 10.5 --T 50.0 --P 8 \
       --nlam 10 --npt_eq 120 --npt_prod 200 --ti_eq 100 --ti_blocks 16 --ti_bs 20 --seed 301 \
       --hist $OUT/hist_50K_P8_${tag}.dat --out $OUT/fe_50K_P8_${tag}.json \
       | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
done

echo "===== SUITE A2: Exact nuclear-spin-symmetrized CH4 (spin=1, 5A+3T+2E) at 50 K, P=8 ====="
for spec in "fm3m 2" "hcp 2"; do
  set -- $spec; p=$1; r=$2
  $BIN --proto $p --qH 0.06 --rc 10.5 --T 50.0 --P 8 --rep $r --vpm 48.5 --spin 1 \
       --nlam 10 --npt_eq 100 --npt_prod 160 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 302 \
       --out $OUT/fe_50K_P8_spin1_${p}.json \
       | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
done

echo "===== SUITE B: OPLS-AA-oct (qH=0.143) Phase I/II at T=10 K & T=30 K (P=1 vs P=8) ====="
for spec in "fm3m 2 1" "fm3c 1 1" "hcp 2 1" "pa3 2 1" "fm3m 2 8" "fm3c 1 8" "hcp 2 8"; do
  set -- $spec; p=$1; r=$2; P=$3
  $BIN --proto $p --qH 0.143 --rc 10.5 --T 10.0 --P $P --rep $r --vpm 46.5 \
       --nlam 10 --npt_eq 100 --npt_prod 160 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 401 \
       --hist $OUT/hist_10K_oct_P${P}_${p}.dat --out $OUT/fe_10K_oct_P${P}_${p}.json \
       | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
done
for spec in "fm3m 2 8" "fm3c 1 8" "hcp 2 8"; do
  set -- $spec; p=$1; r=$2; P=$3
  $BIN --proto $p --qH 0.143 --rc 10.5 --T 30.0 --P $P --rep $r --vpm 47.0 \
       --nlam 10 --npt_eq 100 --npt_prod 160 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 402 \
       --hist $OUT/hist_30K_oct_P${P}_${p}.dat --out $OUT/fe_30K_oct_P${P}_${p}.json \
       | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
done
echo "===== SUITE B2: Discovered qH=0.143 T=10 K #1 (FCC Fmmm) vs #2 vs k_rot cross-check ====="
$BIN --json $OUT/csp_oct143_10K_q.json --rank 0 --qH 0.143 --rc 10.5 --T 10.0 --P 8 \
     --nlam 10 --npt_eq 100 --npt_prod 160 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 403 \
     --hist $OUT/hist_10K_oct_P8_r0.dat --out $OUT/fe_10K_oct_P8_r0.json \
     | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
$BIN --proto fm3c --qH 0.143 --rc 10.5 --T 10.0 --P 8 --rep 1 --vpm 46.5 --krot 60.0 \
     --nlam 10 --npt_eq 80 --npt_prod 120 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 404 \
     --out $OUT/fe_10K_oct_P8_fm3c_krot60.json \
     | grep -E "FREE_ENERGY|NPT:|Ref rot|SUMMARY|<L>="

echo "===== SUITE C: Convergence Tables (OPLS-AA qH=0.060, T=50 K, fm3m) ====="
echo "--- C1: Trotter P convergence (P=1,2,4,8,12,16) ---"
for P in 1 2 4 12 16; do
  $BIN --proto fm3m --qH 0.06 --rc 10.5 --T 50.0 --P $P --rep 2 --vpm 48.5 \
       --nlam 10 --npt_eq 100 --npt_prod 160 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 501 \
       --out $OUT/conv_P${P}_fm3m.json | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
done
echo "--- C2: Supercell N convergence (N=32,108,256 at P=1; N=32,108 at P=4) ---"
for r in 3 4; do
  $BIN --proto fm3m --qH 0.06 --rc 10.5 --T 50.0 --P 1 --rep $r --vpm 46.0 \
       --nlam 10 --npt_eq 150 --npt_prod 240 --ti_eq 100 --ti_blocks 16 --ti_bs 20 --seed 502 \
       --out $OUT/conv_N_rep${r}_P1_fm3m.json | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
done
$BIN --proto fm3m --qH 0.06 --rc 10.5 --T 50.0 --P 4 --rep 2 --vpm 48.0 \
     --nlam 10 --npt_eq 100 --npt_prod 160 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 502 \
     --out $OUT/conv_N_rep2_P4_fm3m.json | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
$BIN --proto fm3m --qH 0.06 --rc 10.5 --T 50.0 --P 4 --rep 3 --vpm 48.0 \
     --nlam 10 --npt_eq 100 --npt_prod 160 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 502 \
     --out $OUT/conv_N_rep3_P4_fm3m.json | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="

echo "--- C3: Cutoff rc convergence (8.5, 10.5, 12.0, 14.0 A at P=1 N=108; 8.5, 12.0 at P=4 N=32) ---"
for rc in 8.5 10.5 12.0 14.0; do
  $BIN --proto fm3m --qH 0.06 --rc $rc --T 50.0 --P 1 --rep 3 --vpm 46.0 \
       --nlam 10 --npt_eq 120 --npt_prod 180 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 503 \
       --out $OUT/conv_rc${rc}_P1_fm3m.json | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
done
for rc in 8.5 12.0; do
  $BIN --proto fm3m --qH 0.06 --rc $rc --T 50.0 --P 4 --rep 2 --vpm 48.0 \
       --nlam 10 --npt_eq 100 --npt_prod 160 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 503 \
       --out $OUT/conv_rc${rc}_P4_fm3m.json | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
done

echo "--- C4: TI quadrature n_lam convergence (6, 10, 16) & kE invariance (400, 700, 1200) at P=4 N=32 ---"
for nl in 6 16; do
  $BIN --proto fm3m --qH 0.06 --rc 10.5 --T 50.0 --P 4 --rep 2 --vpm 48.0 \
       --nlam $nl --npt_eq 80 --npt_prod 120 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 504 \
       --out $OUT/conv_nlam${nl}_P4_fm3m.json | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
done
for ke in 400 1200; do
  $BIN --proto fm3m --qH 0.06 --rc 10.5 --T 50.0 --P 4 --rep 2 --vpm 48.0 --kE $ke \
       --nlam 10 --npt_eq 80 --npt_prod 120 --ti_eq 80 --ti_blocks 16 --ti_bs 16 --seed 505 \
       --out $OUT/conv_kE${ke}_P4_fm3m.json | grep -E "FREE_ENERGY|NPT:|SUMMARY|<L>="
done

echo "===== ALL SUITES COMPLETE ====="
date
