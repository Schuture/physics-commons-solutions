#!/usr/bin/env bash
# Historical examples only. These commands differ from some archived runs.
# See README.md for reproduction from deposited data and the new controls.
# Use serial execution and the revised umbrella implementation by default.
set -euo pipefail
export TMPDIR=$PWD/.tmp/lj-spinodal OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
BIN=.tmp/lj-spinodal/lj_spinodal
mkdir -p .tmp/lj-spinodal/b5

echo "=== 5a: Timestep, Thermostat/Barostat, Quench Protocol, Cutoff Criteria (T=0.58, N=1000, P=5.68) ==="
cat <<'EOF' > .tmp/lj-spinodal/b5_jobs.txt
dt0025 --pot ljts --rc 2.5 --N 1000 --T 0.58 --P 5.68 --dt 0.0025 --tauT 0.2 --tauP 0.5 --betaT 0.02 --thermo csvr --baro crescale --quench_t 0 --prod_steps 24000 --sample_every 40 --n_b 10 --c_th 0.5 --r_nn 1.40 --nseeds 12
berendsen --pot ljts --rc 2.5 --N 1000 --T 0.58 --P 5.68 --dt 0.005 --tauT 0.2 --tauP 0.5 --betaT 0.02 --thermo berendsen --baro berendsen --quench_t 0 --prod_steps 12000 --sample_every 20 --n_b 10 --c_th 0.5 --r_nn 1.40 --nseeds 12
slowcoup --pot ljts --rc 2.5 --N 1000 --T 0.58 --P 5.68 --dt 0.005 --tauT 1.0 --tauP 3.0 --betaT 0.02 --thermo csvr --baro crescale --quench_t 0 --prod_steps 12000 --sample_every 20 --n_b 10 --c_th 0.5 --r_nn 1.40 --nseeds 12
prerelax058 --pot ljts --rc 2.5 --N 1000 --T 0.58 --P 5.68 --dt 0.005 --tauT 0.2 --tauP 0.5 --betaT 0.02 --thermo csvr --baro crescale --quench_t 1000 --prod_steps 12000 --sample_every 20 --n_b 10 --c_th 0.5 --r_nn 1.40 --nseeds 12
prerelax046 --pot ljts --rc 2.5 --N 1000 --T 0.46 --P 5.68 --dt 0.005 --tauT 0.2 --tauP 0.5 --betaT 0.02 --thermo csvr --baro crescale --quench_t 1000 --prod_steps 14000 --sample_every 20 --n_b 10 --c_th 0.5 --r_nn 1.40 --nseeds 12
rnn135 --pot ljts --rc 2.5 --N 1000 --T 0.58 --P 5.68 --dt 0.005 --tauT 0.2 --tauP 0.5 --betaT 0.02 --thermo csvr --baro crescale --quench_t 0 --prod_steps 12000 --sample_every 20 --n_b 10 --c_th 0.5 --r_nn 1.35 --nseeds 10
rnn150 --pot ljts --rc 2.5 --N 1000 --T 0.58 --P 5.68 --dt 0.005 --tauT 0.2 --tauP 0.5 --betaT 0.02 --thermo csvr --baro crescale --quench_t 0 --prod_steps 12000 --sample_every 20 --n_b 10 --c_th 0.5 --r_nn 1.50 --nseeds 10
cth060_nb7 --pot ljts --rc 2.5 --N 1000 --T 0.58 --P 5.68 --dt 0.005 --tauT 0.2 --tauP 0.5 --betaT 0.02 --thermo csvr --baro crescale --quench_t 0 --prod_steps 12000 --sample_every 20 --n_b 7 --c_th 0.60 --r_nn 1.40 --nseeds 10
nb11 --pot ljts --rc 2.5 --N 1000 --T 0.58 --P 5.68 --dt 0.005 --tauT 0.2 --tauP 0.5 --betaT 0.02 --thermo csvr --baro crescale --quench_t 0 --prod_steps 14000 --sample_every 20 --n_b 11 --c_th 0.50 --r_nn 1.40 --nseeds 10
EOF
xargs -L 1 -P 1 bash -c '
  tag=$1; shift
  .tmp/lj-spinodal/lj_spinodal --mode mfpt --T_eq 3.0 --rho_init 1.00 --eq_steps 1000 --n_thresh 100 --k_fs 7.0 \
    "$@" --out .tmp/lj-spinodal/b5/mfpt_${tag}.csv --seed 15001
' _ < .tmp/lj-spinodal/b5_jobs.txt

echo "=== 5b: P*=0.0 (Tm=0.620) tau_alpha + MFPT at T=0.38, 0.34, 0.30 ==="
for T in 0.42 0.36 0.31; do
  $BIN --mode liq_eq --pot ljts --rc 2.5 --N 1000 --T $T --T_eq 2.5 --P 0.0 \
    --rho_init 0.90 --tauT 0.2 --tauP 0.5 --betaT 0.04 --eq_steps 1000 --quench_t 1000 \
    --prod_steps 8000 --sample_every 10 --n_thresh 100 --q6_thresh 0.20 --k_fs 6.8 --n_b 10 --c_th 0.5 --seed 16001
done > .tmp/lj-spinodal/b5/liq_eq_p0.txt
(
  for T in 0.38 0.34 0.30; do
    $BIN --mode mfpt --pot ljts --rc 2.5 --N 1000 --T $T --T_eq 2.5 --P 0.0 \
      --rho_init 0.90 --tauT 0.2 --tauP 0.5 --betaT 0.04 --eq_steps 1000 --quench_t 0 \
      --prod_steps 16000 --sample_every 20 --nseeds 10 --n_thresh 100 --k_fs 6.8 --n_b 10 --c_th 0.5 \
      --out .tmp/lj-spinodal/b5/mfpt_p0_T${T}.csv --seed 16101
  done
)
cat .tmp/lj-spinodal/b5/liq_eq_p0.txt

echo "=== 5c: Potential truncation MFPT (illustrative temperatures, see slab caveats) ==="
TM_FS=$(python3 -c "import pandas as pd; d=pd.read_csv('.tmp/lj-spinodal/b5_cx_ljfs.csv', comment='#'); print(f\"{d[d.step>=9000]['T_inst'].mean():.3f}\")")
TM_35=$(python3 -c "import pandas as pd; d=pd.read_csv('.tmp/lj-spinodal/b5_cx_rc35.csv', comment='#'); print(f\"{d[d.step>=9000]['T_inst'].mean():.3f}\")")
T_FS=$(python3 -c "print(f'{0.548*$TM_FS:.3f}')")
T_35=$(python3 -c "print(f'{0.548*$TM_35:.3f}')")
echo "LJFS Tm=$TM_FS -> T=$T_FS | LJTS rc=3.5 Tm=$TM_35 -> T=$T_35"
$BIN --mode mfpt --pot ljfs --rc 2.5 --N 1000 --T $T_FS --T_eq 3.0 --P 5.68 \
  --rho_init 1.00 --tauT 0.2 --tauP 0.5 --betaT 0.02 --eq_steps 1000 --quench_t 0 \
  --prod_steps 14000 --sample_every 20 --nseeds 10 --n_thresh 100 --k_fs 7.0 --n_b 10 --c_th 0.5 \
  --out .tmp/lj-spinodal/b5/mfpt_ljfs_rc25.csv --seed 17001
$BIN --mode mfpt --pot ljts --rc 3.5 --N 1000 --T $T_35 --T_eq 3.0 --P 5.68 \
  --rho_init 1.00 --tauT 0.2 --tauP 0.5 --betaT 0.02 --eq_steps 1000 --quench_t 0 \
  --prod_steps 14000 --sample_every 20 --nseeds 10 --n_thresh 100 --k_fs 7.0 --n_b 10 --c_th 0.5 \
  --out .tmp/lj-spinodal/b5/mfpt_ljts_rc35.csv --seed 17002

echo "=== 5d: Bracketed NPzT coexistence cross-check at P*=5.68 and P*=0.0 ==="
$BIN --mode coexist --pot ljts --rc 2.5 --cx_nx 6 --cx_ny 6 --cx_nz_sol 8 --cx_nz_liq 8 --T 1.03 --P 5.68 --rho_init 1.0016 --thermo csvr --tauT 0.5 --baro crescale --tauP 2.0 --betaT 0.05 --prod_steps 12000 --sample_every 500 > .tmp/lj-spinodal/b5/cx_p568_103.csv
$BIN --mode coexist --pot ljts --rc 2.5 --cx_nx 6 --cx_ny 6 --cx_nz_sol 8 --cx_nz_liq 8 --T 1.09 --P 5.68 --rho_init 1.0016 --thermo csvr --tauT 0.5 --baro crescale --tauP 2.0 --betaT 0.05 --prod_steps 12000 --sample_every 500 > .tmp/lj-spinodal/b5/cx_p568_109.csv
$BIN --mode coexist --pot ljts --rc 2.5 --cx_nx 6 --cx_ny 6 --cx_nz_sol 8 --cx_nz_liq 8 --T 0.59 --P 0.0 --rho_init 0.9453 --thermo csvr --tauT 0.5 --baro crescale --tauP 2.0 --betaT 0.08 --prod_steps 12000 --sample_every 500 > .tmp/lj-spinodal/b5/cx_p0_059.csv
$BIN --mode coexist --pot ljts --rc 2.5 --cx_nx 6 --cx_ny 6 --cx_nz_sol 8 --cx_nz_liq 8 --T 0.65 --P 0.0 --rho_init 0.9453 --thermo csvr --tauT 0.5 --baro crescale --tauP 2.0 --betaT 0.08 --prod_steps 12000 --sample_every 500 > .tmp/lj-spinodal/b5/cx_p0_065.csv
echo "=== BATCH 5 ALL DONE ==="
