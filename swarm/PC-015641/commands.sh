#!/usr/bin/env bash
# Exact commands to compile su2higgs_v6.cpp and reproduce all archived runs in data/.
# Run from inside this submission/ directory.
set -euo pipefail

g++ -O3 -std=c++17 -march=native -fopenmp su2higgs_v6.cpp -o su2higgs_v6
g++ -O3 -std=c++17 -march=native -fopenmp su2higgs.cpp -o su2higgs

P="--betaG 8.0 --betaH 0.3450806 --betaR 0.00027240 --nor 1 --nhiggs 1 --threads 1"

# 1. Exact 3D-DFT N_cov / log_Geff unit checks (full & partial coverage 0 < N_cov < V) and L=6 reweighting proof
OMP_NUM_THREADS=1 ./su2higgs_v6 --task cov_unit --L 6 --mode raw --eecfg data/val_L6_part.cfg
OMP_NUM_THREADS=1 ./su2higgs_v6 --task cov_unit --L 6 --mode raw --eecfg data/val_L6_part.cfg --initr 0.84 --seed 77
OMP_NUM_THREADS=1 ./su2higgs_v6 --task cov_unit --L 16 --mode raw --eecfg data/eer_L16_val.cfg --initr 0.91 --seed 88
OMP_NUM_THREADS=1 ./su2higgs_v6 --task cov_unit --L 24 --mode raw --eecfg data/eeloc4_L24_fc.cfg --seedbub 5.5 --initr 1.70 --seed 99
for tag in can part full; do
  seed=104
  [ "$tag" = "part" ] && seed=105
  [ "$tag" = "full" ] && seed=105
  OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 6 --mode raw --betaG 8.0 --betaH 0.340 --betaR 0.0003 \
    --eecfg data/val_L6_${tag}.cfg --therm 1000 --sweeps 60000 --meas 2 --nor 1 --nhiggs 2 \
    --nshifts 4 --nswaps 4 --covevery 2 --seed ${seed} --out data/val_L6_${tag}.csv | tee data/val_L6_${tag}.log
done

# 2. Five headline EE-loc4 scaling runs (L = 24, 32, 40, 48, 60)
#    Fixed local windows r=[1.5,2.5], [2.8,3.8], [4.2,5.2], [5.5,6.8], identical W_loc_entry_0..3.txt
#    and identical eta = (0.0, -35.5742, -73.4322, -85.2265), common global ceiling M_max = 24,000.
OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 24 --mode raw $P --eecfg data/eeloc4_L24_gold.cfg \
  --therm 400 --sweeps 20000 --meas 2 --nshifts 4 --nswaps 10 --passive 20 --covevery 10 \
  --rhoS 3.08 --Mlo 600 --Mhi 16000 --seed 601 --out data/eeloc4_L24_gold.csv | tee data/eeloc4_L24_gold.log

OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 32 --mode raw $P --eecfg data/eeloc4_L32_gold.cfg \
  --therm 400 --sweeps 15000 --meas 2 --nshifts 4 --nswaps 10 --passive 20 --covevery 20 \
  --rhoS 3.08 --Mlo 600 --Mhi 16000 --seed 602 --out data/eeloc4_L32_gold.csv | tee data/eeloc4_L32_gold.log

OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 40 --mode raw $P --eecfg data/eeloc4_L40_prod.cfg \
  --therm 400 --sweeps 12000 --meas 2 --nshifts 4 --nswaps 10 --passive 20 --covevery 40 \
  --rhoS 3.08 --Mlo 600 --Mhi 16000 --seed 603 --out data/eeloc4_L40_prod.csv | tee data/eeloc4_L40_prod.log

OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 48 --mode raw $P --eecfg data/eeloc4_L48_prod.cfg \
  --therm 400 --sweeps 15000 --meas 2 --nshifts 4 --nswaps 10 --passive 20 --covevery 50 \
  --rhoS 3.08 --Mlo 600 --Mhi 16000 --seed 604 --out data/eeloc4_L48_prod.csv | tee data/eeloc4_L48_prod.log

OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 60 --mode raw $P --eecfg data/eeloc4_L60_prod.cfg \
  --therm 300 --sweeps 9000 --meas 2 --nshifts 4 --nswaps 10 --passive 40 --covevery 100 \
  --rhoS 3.08 --Mlo 600 --Mhi 16000 --seed 605 --out data/eeloc4_L60_prod.csv | tee data/eeloc4_L60_prod.log

# 3. L = 24 comparison runs (global with aux coverage, low-k Q_{k1}, and full-core EE-loc4 with exact N_cov & G_eff)
OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 24 --mode raw $P --eecfg data/gl_L24_exact.cfg \
  --auxeecfg data/eeloc4_L24_fc.cfg --therm 500 --sweeps 25000 --meas 2 --nshifts 1 --nswaps 0 \
  --passive 20 --covevery 2 --rhoS 3.08 --Mlo 600 --Mhi 16000 --seed 401 \
  --out data/gl_L24_exact.csv | tee data/gl_L24_exact.log

OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 24 --mode lowk $P --eecfg data/lk_L24_q80.cfg \
  --therm 500 --sweeps 25000 --meas 2 --nshifts 0 --nswaps 0 --passive 20 \
  --rhoS 3.08 --Mlo 600 --Mhi 16000 --seed 402 --out data/lk_L24_q80.csv | tee data/lk_L24_q80.log

OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 24 --mode lowk $P --eecfg data/lk_L24_q135.cfg \
  --auxeecfg data/eeloc4_L24_flat3.cfg --therm 500 --sweeps 25000 --meas 2 --nshifts 0 --nswaps 0 \
  --passive 20 --covevery 2 --rhoS 3.08 --Mlo 600 --Mhi 16000 --seed 502 --out data/lk_L24_q135.csv | tee data/lk_L24_q135.log

OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 24 --mode raw $P --eecfg data/eeloc4_L24_flat3.cfg \
  --therm 500 --sweeps 30000 --meas 2 --nshifts 4 --nswaps 10 --passive 20 --covevery 2 \
  --rhoS 3.08 --Mlo 600 --Mhi 16000 --seed 501 --out data/eeloc4_L24_flat3.csv | tee data/eeloc4_L24_flat3.log

OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 24 --mode raw $P --eecfg data/eeloc4_L24_fc.cfg \
  --therm 500 --sweeps 25000 --meas 2 --nshifts 4 --nswaps 10 --passive 20 --covevery 2 \
  --rhoS 3.08 --Mlo 600 --Mhi 16000 --snap data/bub_loc4_L24_fc.txt --nsmooth 5 --critlo 4.38 --crithi 4.66 \
  --seed 505 --out data/eeloc4_L24_fc.csv | tee data/eeloc4_L24_fc.log

# 4. L = 16 coexistence global baseline & 19.3-e-fold partial-coverage canonical reweighting validation
OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 16 --mode raw $P --eecfg data/gl_L16.cfg \
  --therm 500 --sweeps 25000 --meas 2 --nshifts 1 --nswaps 0 --passive 20 \
  --rhoS 3.08 --Mlo 600 --Mhi 16000 --seed 403 --out data/gl_L16.csv | tee data/gl_L16.log

OMP_NUM_THREADS=1 ./su2higgs_v6 --task ee_run --L 16 --mode raw $P --eecfg data/eer_L16_val.cfg \
  --pgtherm 30 --initr 1.4 --therm 500 --sweeps 50000 --meas 2 --nshifts 4 --nswaps 10 \
  --covevery 2 --rhoS 3.08 --rtlo 3.2 --rthi 7.0 --seed 750 --out data/eer_L16_val.csv | tee data/eer_L16_val.log

# 5. Rebuild scaling_results.json and fig1..fig5 from data/
python3 build_summary_and_plots.py
