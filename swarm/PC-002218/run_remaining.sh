#!/usr/bin/env bash
# Historical examples only. These commands differ from some archived runs.
# See README.md for reproduction from deposited data and the new controls.
# Use serial execution and the revised umbrella implementation by default.
set -euo pipefail
export TMPDIR=$PWD/.tmp/lj-spinodal OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
BIN=.tmp/lj-spinodal/lj_spinodal

# --- BATCH 4: Shooting cross-checks (Committor + FFS) ---
mkdir -p .tmp/lj-spinodal/b4
echo "=== BATCH 4a: Committor shooting on saved configurations (T=0.65, 0.58, 0.46) ==="
for T in 0.65 0.58 0.46; do
  for idx in 0 1 2 3 4; do
    cfg=".tmp/lj-spinodal/b1/ts_T${T}_${idx}.cfg"
    if [ -f "$cfg" ]; then echo "$T $cfg"; fi
  done
done | xargs -r -n 2 -P 1 bash -c '
  T=$1; cfg=$2
  .tmp/lj-spinodal/lj_spinodal --mode committor --pot ljts --rc 2.5 --T $T --P 5.68 \
    --tauT 0.2 --tauP 0.5 --betaT 0.02 --prod_steps 8000 --sample_every 20 \
    --n_shots 20 --n_liq_thresh 10 --n_xtal_thresh 90 --n_b 10 --c_th 0.5 \
    --init_cfg $cfg --seed 12001
' _ | tee .tmp/lj-spinodal/b4/committor.txt

echo "=== BATCH 4b: Direct Forward Flux Sampling (T=0.65 and T=0.58, N=1000) ==="
$BIN --mode ffs --pot ljts --rc 2.5 --N 1000 --T 0.65 --T_eq 3.0 --P 5.68 \
  --rho_init 1.00 --tauT 0.2 --tauP 0.5 --betaT 0.02 --eq_steps 800 --quench_t 800 \
  --prod_steps 30000 --sample_every 20 --n_liq_thresh 10 --ffs_lams "16,28,42,58,76,96" \
  --ffs_n0 40 --ffs_M 50 --n_b 10 --c_th 0.5 --seed 13001 > .tmp/lj-spinodal/b4/ffs_T0.65.txt
$BIN --mode ffs --pot ljts --rc 2.5 --N 1000 --T 0.58 --T_eq 3.0 --P 5.68 \
  --rho_init 1.00 --tauT 0.2 --tauP 0.5 --betaT 0.02 --eq_steps 800 --quench_t 800 \
  --prod_steps 24000 --sample_every 20 --n_liq_thresh 10 --ffs_lams "16,28,42,58,76,96" \
  --ffs_n0 40 --ffs_M 50 --n_b 10 --c_th 0.5 --seed 13002 > .tmp/lj-spinodal/b4/ffs_T0.58.txt
cat .tmp/lj-spinodal/b4/ffs_T0.65.txt .tmp/lj-spinodal/b4/ffs_T0.58.txt

# --- BATCH 3b: Multi-OP Direct US + Finite-Size US (T=0.58, soft k_bias) ---
mkdir -p .tmp/lj-spinodal/b3b
run_us_op() {
  local label=$1 N=$2 op=$3 k=$4 dv=$5
  shift 5
  local prev=""
  for op0 in "$@"; do
    local init_arg=""
    if [ -n "$prev" ]; then init_arg="--init_cfg $prev"; fi
    local out=".tmp/lj-spinodal/b3b/us_${label}_op0_${op0}_k_${k}.csv"
    local cfg=".tmp/lj-spinodal/b3b/cfg_${label}_${op0}.cfg"
    $BIN --mode us --pot ljts --rc 2.5 --N $N --T 0.58 --T_eq 3.0 --P 5.68 \
      --rho_init 1.01 --tauT 0.2 --tauP 0.5 --betaT 0.02 --eq_steps 1000 --quench_t 800 \
      --bias_op $op --k_bias $k --op0 $op0 --hmc_steps 15 --vol_every 1 --dv_max $dv \
      --us_eq 350 --us_prod 1200 --sample_every 2 --n_b 10 --c_th 0.5 \
      $init_arg --save_cfg $cfg --out $out --seed 14001
    prev=$cfg
  done
}
echo "=== BATCH 3b: Direct Multi-OP US (Q6, nmax_q6bar, u) + N=500/2000 US at T=0.58 ==="
run_us_op "N500_nmax" 500 nmax 0.06 0.008 0 10 20 32 45 60
run_us_op "N1000_nqb" 1000 nmax_q6bar 0.06 0.006 0 12 24 36 50 64
run_us_op "N1000_Q6" 1000 Q6 1500 0.006 0.035 0.06 0.085 0.11
run_us_op "N1000_u" 1000 u 1500 0.006 -5.92 -5.96 -6.00 -6.04 -6.08
run_us_op "N2000_nmax" 2000 nmax 0.06 0.004 0 12 24 38 52 68
# Slab checks for LJFS rc=2.5 and LJTS rc=3.5.
(
  $BIN --mode fcc_eos --pot ljfs --rc 2.5 --N 500 --T 0.90 --P 5.68 --rho_init 1.00 --eq_steps 2000 --prod_steps 6000 --sample_every 50 --betaT 0.03 > .tmp/lj-spinodal/b5_fcc_ljfs.out
  RHO_FS=$(awk '{for(i=1;i<=NF;i++) if($i~/^rho=/){split($i,a,"="); print a[2]}}' .tmp/lj-spinodal/b5_fcc_ljfs.out)
  $BIN --mode coexist --pot ljfs --rc 2.5 --cx_nx 6 --cx_ny 6 --cx_nz_sol 8 --cx_nz_liq 8 --T 1.25 --P 5.68 --rho_init $RHO_FS --thermo nve --baro crescale --tauP 2.0 --betaT 0.05 --prod_steps 18000 --sample_every 500 > .tmp/lj-spinodal/b5_cx_ljfs.csv
  $BIN --mode fcc_eos --pot ljts --rc 3.5 --N 500 --T 1.12 --P 5.68 --rho_init 1.00 --eq_steps 2000 --prod_steps 6000 --sample_every 50 --betaT 0.03 > .tmp/lj-spinodal/b5_fcc_rc35.out
  RHO_35=$(awk '{for(i=1;i<=NF;i++) if($i~/^rho=/){split($i,a,"="); print a[2]}}' .tmp/lj-spinodal/b5_fcc_rc35.out)
  $BIN --mode coexist --pot ljts --rc 3.5 --cx_nx 6 --cx_ny 6 --cx_nz_sol 8 --cx_nz_liq 8 --T 1.50 --P 5.68 --rho_init $RHO_35 --thermo nve --baro crescale --tauP 2.0 --betaT 0.05 --prod_steps 18000 --sample_every 500 > .tmp/lj-spinodal/b5_cx_rc35.csv
)
echo "=== BATCH 4 & 3b DONE ==="
