#!/usr/bin/env bash
# Reproducible runner for PC-009531.
# Default (fast, ~35s single-threaded): compile C simulators, rerun exact theory,
# exact O(K^2) two-tip DP comparison, and full analysis/figure generation on saved CSVs.
# Pass `--all` to also regenerate all EPM and atomistic CSVs from scratch (~75 min, 1 core).
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

cd "$(dirname "$0")"
gcc -O3 -Wall epm_sim.c -lm -o epm_sim
gcc -O3 -Wall atomistic_aqs.c -lm -o atomistic_aqs

if [[ "${1:-}" == "--all" ]]; then
  mkdir -p data atomistic
  # Experiment A: Mode-II cohesive vs finite-drop vs single-pass
  ./epm_sim expA 256 picard 1.0 cohesive 1 3.0 1.0 0.0 4,8,16,32,64,96 data/expA_coh_L256_w1.csv
  ./epm_sim expA 512 picard 1.0 cohesive 1 3.0 1.0 0.0 4,8,16,32,64,96,128,192 data/expA_coh_L512_w1.csv
  ./epm_sim expA 1024 picard 1.0 cohesive 1 3.0 1.0 0.0 16,32,64,128,192,256 data/expA_coh_L1024_w1.csv
  ./epm_sim expA 512 continuum 1.0 cohesive 1 3.0 1.0 0.0 4,8,16,32,64,96,128,192 data/expA_coh_L512_cont_w1.csv
  ./epm_sim expA 512 picard 0.5 cohesive 1 3.0 1.0 0.0 16,32,64,128 data/expA_coh_L512_beta05.csv
  ./epm_sim expA 512 picard 1.0 cohesive 3 3.0 1.0 0.0 4,8,16,32,64,96,128 data/expA_coh_L512_w3.csv
  ./epm_sim expA 512 picard 1.0 cohesive 5 3.0 1.0 0.0 8,16,32,64,96,128 data/expA_coh_L512_w5.csv
  ./epm_sim expA 512 picard 1.0 single_pass 1 3.0 1.0 1.0 4,8,16,32,64,96,128 data/expA_sp_L512_w1.csv
  ./epm_sim expA 256 picard 1.0 finite_drop 1 3.0 1.0 0.0 4,8,16,32,64,96 data/expA_fd_L256_w1.csv
  ./epm_sim expA 512 picard 1.0 finite_drop 1 3.0 1.0 0.0 4,8,16,32,64,96,128 data/expA_fd_L512_w1.csv
  ./epm_sim expA 1024 picard 1.0 finite_drop 1 3.0 1.0 0.0 16,32,64,128,192,256 data/expA_fd_L1024_w1.csv
  ./epm_sim expA 512 picard 1.0 finite_drop 1 6.0 1.0 0.0 4,8,16,32,64,96,128,192 data/expA_fd_m6_L512.csv
  ./epm_sim expA 1024 picard 1.0 finite_drop 1 6.0 1.0 0.0 16,32,64,128,192,256 data/expA_fd_m6_L1024.csv
  ./epm_sim expA 512 picard 1.0 cohesive 1 6.0 0.5 0.0 4,8,16,32,64,96,128,192 data/expA_coh_m6_L512.csv
  ./epm_sim expA 1024 picard 1.0 cohesive 1 6.0 0.5 0.0 16,32,64,128,192,256 data/expA_coh_m6_L1024.csv
  # Experiment B: arrest-length distributions & runaway probabilities
  ./epm_sim expB 512 picard 1.0 uniform 1.0 0.5 0.42,0.48,0.54,0.60,0.66,0.72,0.78,0.85 1 16 1000 stress 1d_straight 101 data/expB_uni_1ds_L512_tr.csv
  ./epm_sim expB 512 picard 1.0 uniform 1.0 0.5 0.42,0.48,0.54,0.60,0.66,0.72,0.78,0.85 1 16 1000 stress 1d_skip 101 data/expB_uni_1dsk_L512_tr.csv
  ./epm_sim expB 256 picard 1.0 uniform 1.0 0.5 0.42,0.48,0.54,0.60,0.66,0.72,0.78,0.85 1 16 150 stress 2d_cohesive 101 data/expB_uni_2dcoh_L256_tr.csv
  ./epm_sim expB 512 picard 1.0 uniform 1.0 0.5 0.42,0.48,0.54,0.60,0.66,0.72,0.78,0.85 1 16 80 stress 2d_cohesive 102 data/expB_uni_2dcoh_L512_tr.csv
  ./epm_sim expB 512 picard 1.0 uniform 1.0 0.5 0.42,0.48,0.54,0.60,0.66,0.72,0.78,0.85 1 16 1000 strain 1d_straight 103 data/expB_uni_1ds_L512_strain.csv
  ./epm_sim expB 512 continuum 1.0 uniform 1.0 0.5 0.42,0.48,0.54,0.60,0.66,0.72,0.78,0.85 1 16 1000 stress 1d_straight 101 data/expB_uni_1ds_L512_cont.csv
  ./epm_sim expB 1024 picard 1.0 uniform 1.0 0.5 0.42,0.48,0.54,0.60,0.66,0.72,0.78,0.85 1 16 500 stress 1d_straight 104 data/expB_uni_1ds_L1024_tr.csv
  ./epm_sim expB 512 picard 1.0 gaussian 1.0 0.3 0.40,0.48,0.54,0.60,0.66,0.72,0.80 1 16 1000 stress 1d_straight 201 data/expB_gau03_1ds_L512.csv
  ./epm_sim expB 256 picard 1.0 gaussian 1.0 0.3 0.40,0.48,0.54,0.60,0.66,0.72,0.80 1 16 150 stress 2d_cohesive 201 data/expB_gau03_2dcoh_L256.csv
  ./epm_sim expB 512 picard 1.0 gaussian 1.0 0.1 0.45,0.50,0.54,0.57,0.60,0.63,0.67 1 16 1000 stress 1d_straight 202 data/expB_gau01_1ds_L512.csv
  ./epm_sim expB 256 picard 1.0 gaussian 1.0 0.1 0.45,0.50,0.54,0.57,0.60,0.63,0.67 1 16 150 stress 2d_cohesive 202 data/expB_gau01_2dcoh_L256.csv
  ./epm_sim expB 512 picard 1.0 weibull 1.0 1.5 0.40,0.55,0.70,0.85,1.00,1.20 1 16 1000 stress 1d_straight 301 data/expB_wb15_1ds_L512.csv
  ./epm_sim expB 512 picard 1.0 weibull 1.0 2.0 0.40,0.50,0.60,0.70,0.80,0.90 1 16 1000 stress 1d_straight 302 data/expB_wb20_1ds_L512.csv
  ./epm_sim expB 512 picard 1.0 weibull 1.0 4.0 0.40,0.48,0.56,0.64,0.72,0.80 1 16 1000 stress 1d_straight 303 data/expB_wb40_1ds_L512.csv
  ./epm_sim expB 128 picard 1.0 weibull 1.0 1.5 0.40,0.55,0.70 1 16 200 stress 2d_cohesive 811 data/expB_wb15_2dcoh_L128.csv
  ./epm_sim expB 256 picard 1.0 weibull 1.0 1.5 0.40,0.55,0.70,0.85,1.00,1.20 1 16 150 stress 2d_cohesive 301 data/expB_wb15_2dcoh_L256.csv
  ./epm_sim expB 512 picard 1.0 weibull 1.0 1.5 0.40,0.55,0.70 1 16 60 stress 2d_cohesive 812 data/expB_wb15_2dcoh_L512.csv
  ./epm_sim expB 256 picard 1.0 uniform 1.0 0.5 0.70,0.85,1.00,1.15,1.30 3 16 400 stress 1d_straight 801 data/expB_uni_w3_1ds_L256.csv
  ./epm_sim expB 256 picard 1.0 uniform 1.0 0.5 0.70,0.85,1.00,1.15,1.30 3 16 100 stress 2d_cohesive 801 data/expB_uni_w3_2dcoh_L256.csv
  ./epm_sim expB 256 continuum 1.0 uniform 1.0 0.5 0.48,0.54,0.60,0.66,0.72 1 16 100 stress 2d_cohesive 802 data/expB_uni_cont_2dcoh_L256.csv
  ./epm_sim expB 256 picard 0.5 uniform 1.0 0.5 0.48,0.54,0.60,0.66,0.72 1 16 100 stress 2d_cohesive 803 data/expB_uni_b05_2dcoh_L256.csv
  ./epm_sim expB 256 picard 1.0 uniform 1.0 0.5 0.42,0.54,0.66,0.78,0.90 1 16 100 stress 2d_epm 821 data/expB_uni_2depm_L256.csv
  ./epm_sim expB 256 picard 1.0 weibull 1.0 1.5 0.40,0.55,0.70,0.85,1.00 1 16 80 stress 2d_epm 822 data/expB_wb15_2depm_L256.csv
  for L in 128 256 512 1024; do
    ./epm_sim expB $L picard 1.0 lomax 0.5 1.5 0.8 1 16 1000 stress 1d_straight 401 data/expB_lmx15_L${L}.csv
    ./epm_sim expB $L picard 1.0 lomax 0.5 2.0 0.8 1 16 1000 stress 1d_straight 402 data/expB_lmx20_L${L}.csv
    ./epm_sim expB $L picard 1.0 lomax 0.5 3.0 0.8 1 16 1000 stress 1d_straight 403 data/expB_lmx30_L${L}.csv
  done
  ./epm_sim expB 2048 picard 1.0 lomax 0.5 1.5 0.8 1 16 500 stress 1d_straight 410 data/expB_lmx15_L2048.csv
  ./epm_sim expB 2048 picard 1.0 lomax 0.5 2.0 0.8 1 16 500 stress 1d_straight 410 data/expB_lmx20_L2048.csv
  ./epm_sim expB 2048 picard 1.0 lomax 0.5 3.0 0.8 1 16 500 stress 1d_straight 410 data/expB_lmx30_L2048.csv
  # Experiment C: unconstrained 2D strain-controlled AQS
  ./epm_sim expC 128 picard 1.0 gauss_pf 0.05 0 1 30 0.0 501 data/expC_g005_s0_L128_ev.csv data/expC_g005_s0_L128_cv.csv
  ./epm_sim expC 128 picard 1.0 gauss_pf 0.05 16 1 30 0.0 502 data/expC_g005_s16_L128_ev.csv data/expC_g005_s16_L128_cv.csv
  ./epm_sim expC 128 picard 1.0 gauss_pf 0.20 0 1 30 0.0 503 data/expC_g020_s0_L128_ev.csv data/expC_g020_s0_L128_cv.csv
  ./epm_sim expC 128 picard 1.0 gauss_pf 0.20 16 1 30 0.0 504 data/expC_g020_s16_L128_ev.csv data/expC_g020_s16_L128_cv.csv
  ./epm_sim expC 128 picard 1.0 gauss_pf 0.25 0 1 30 0.0 505 data/expC_g025_s0_L128_ev.csv data/expC_g025_s0_L128_cv.csv
  ./epm_sim expC 128 picard 1.0 gauss_pf 0.20 0 1 30 0.001 503 data/expC_g020_s0_L128_dg1e3_ev.csv data/expC_g020_s0_L128_dg1e3_cv.csv
  ./epm_sim expC 128 continuum 1.0 gauss_pf 0.20 0 1 20 0.0 503 data/expC_g020_s0_L128_cont_ev.csv data/expC_g020_s0_L128_cont_cv.csv
  ./epm_sim expC 256 picard 1.0 gauss_pf 0.05 16 1 10 0.0 512 data/expC_g005_s16_L256_ev.csv data/expC_g005_s16_L256_cv.csv
  ./epm_sim expC 256 picard 1.0 gauss_pf 0.20 0 1 10 0.0 513 data/expC_g020_s0_L256_ev.csv data/expC_g020_s0_L256_cv.csv
  ./epm_sim expC 128 picard 1.0 rejuv_seed 3.0 8 1 20 0.0 601 data/expC_rej30_s8_L128_ev.csv data/expC_rej30_s8_L128_cv.csv
  ./epm_sim expC 128 picard 1.0 rejuv_seed 3.0 16 1 20 0.0 602 data/expC_rej30_s16_L128_ev.csv data/expC_rej30_s16_L128_cv.csv
  ./epm_sim expC 128 picard 1.0 rejuv_seed 3.0 32 1 20 0.0 603 data/expC_rej30_s32_L128_ev.csv data/expC_rej30_s32_L128_cv.csv
  ./epm_sim expC 256 picard 1.0 rejuv_seed 3.0 16 1 10 0.0 612 data/expC_rej30_s16_L256_ev.csv data/expC_rej30_s16_L256_cv.csv
  ./epm_sim expC 256 picard 1.0 rejuv_seed 3.0 32 1 10 0.0 613 data/expC_rej30_s32_L256_ev.csv data/expC_rej30_s32_L256_cv.csv
  ./epm_sim expC 256 picard 1.0 rejuv_seed 3.0 64 1 10 0.0 614 data/expC_rej30_s64_L256_ev.csv data/expC_rej30_s64_L256_cv.csv
  ./epm_sim expC 128 picard 1.0 weibull_pf 0.25 0 1 25 0.0 701 data/expC_wb025_s0_L128_ev.csv data/expC_wb025_s0_L128_cv.csv
  ./epm_sim expC 128 picard 1.0 weibull_pf 0.50 0 1 25 0.0 702 data/expC_wb050_s0_L128_ev.csv data/expC_wb050_s0_L128_cv.csv
  # Experiment D: 2D atomistic soft-disk glass
  for seed in 1001 1002 1003 1004 1005; do
    ./atomistic_aqs 1600 0.060 16.0 6.0 800 0.001 0.11 $seed atomistic/w1600_s${seed}
  done
  for seed in 2001 2002 2003 2004 2005; do
    ./atomistic_aqs 1600 0.250 16.0 6.0 400 0.001 0.11 $seed atomistic/p1600_s${seed}
  done
  ./atomistic_aqs 1600 0.060 16.0 6.0 800 0.0005 0.10 1001 atomistic/w1600_dg5e4_s1001
  for seed in 3001 3002; do
    ./atomistic_aqs 3600 0.060 24.0 6.0 800 0.001 0.11 $seed atomistic/w3600_s${seed}
  done
  for seed in 4001 4002; do
    ./atomistic_aqs 3600 0.250 24.0 6.0 400 0.001 0.11 $seed atomistic/p3600_s${seed}
  done
fi

python3 theory_check.py .
python3 exact_two_tip_dp.py .
python3 analyze_all.py .
echo "Done reproducing PC-009531."
