#!/bin/bash
# Reproducible end-to-end build, validation, analytical verification, and DNS campaign for PC-001748.
# Includes the exact closed k_parallel field-line energy budget (T_FL^tot = T_FL^quad + T_FL^lin + T_FL^geom
# with F_FL, D_FL, dE_FL/dt, and mode-by-mode residual res_FL) in both Hall-MHD and FLR-MHD/RMHD.
set -e
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p .tmp/PC-001748
FLR=.tmp/PC-001748/flrmhd_solver
HALL=.tmp/PC-001748/hallmhd_solver
OUT=.tmp/PC-001748

echo "=== 1. Compile C + FFTW3 + OpenMP solvers ==="
gcc -O3 -march=native -fopenmp "$SCRIPT_DIR/flrmhd_solver.c" \
    /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 \
    /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o "$FLR"
gcc -O3 -march=native -fopenmp "$SCRIPT_DIR/hallmhd_solver.c" \
    /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 \
    /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o "$HALL"

echo "=== 2. Analytical symbolic proofs, coronal/wind reach bounds & independent Python checks ==="
OMP_NUM_THREADS=1 python3 "$SCRIPT_DIR/analytical_bounds.py"
OMP_NUM_THREADS=1 python3 "$SCRIPT_DIR/verify_independent.py"

echo "=== 3. C-solver limiting-case validation (linear dispersion, inviscid E/H, 1D wave null) ==="
$FLR  -N 16 -Nz 16 -rhoi 0.4  -tau 0.5 -nup 0 -nuz 0 -force 0 -init 1 -dt 0.01  -steps 100 -diag 50  -fl 0 -out $OUT/val_wave
$FLR  -N 32 -Nz 32 -rhoi 0.25 -tau 0.5 -nup 0 -nuz 0 -force 0 -init 0 -sigma 0.7 -dt 0.002 -steps 500 -diag 250 -fl 0 -out $OUT/val_inv
$FLR  -N 32 -Nz 32 -rhoi 0.0           -nup 0 -nuz 0 -force 0 -init 2 -dt 0.005 -steps 100 -diag 50  -fl 0 -out $OUT/val_1d
$HALL -N 16        -di 0.4             -nu  0        -force 0 -init 1 -dt 0.01  -steps 100 -diag 50  -fl 0 -out $OUT/hval_wave
$HALL -N 32        -di 0.25            -nu  0        -force 0 -init 0 -sigma 0.7 -dt 0.002 -steps 300 -diag 150 -fl 0 -out $OUT/hval_inv
$HALL -N 32        -di 0.4             -nu  0        -force 0 -init 2 -dt 0.005 -steps 100 -diag 50  -fl 0 -out $OUT/hval_1d

echo "=== 4. Suite 1 & 2: RMHD & FLR-MHD sweeps, nu_6z sweep, instability discriminator (closed k_par budget) ==="
$FLR -N 64 -Nz 64 -rhoi 0.0   -nup 2e-7 -nuz 5e-7 -eps 1.0 -E0 2.5 -sigma 0.0  -dt 0.004  -steps 1800 -diag 60 -fl 30 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flbudget 1 -kcut 8.0 -save $OUT/rmhd_sat_s00_64.bin -out $OUT/rmhd_sat_s00_64
$FLR -N 64 -Nz 64 -rhoi 0.0   -nup 2e-7 -nuz 0.0  -eps 1.0 -E0 2.5 -sigma 0.0  -dt 0.004  -steps 1800 -diag 60 -fl 30 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flbudget 1 -kcut 8.0 -save $OUT/rmhd_sat_nuz0_64.bin -out $OUT/rmhd_sat_nuz0_64
$FLR -N 64 -Nz 64 -rhoi 0.0   -nup 2e-7 -nuz 5e-7 -eps 1.0 -E0 5.0 -sigma 0.9  -dt 0.003  -steps 2800 -diag 70 -fl 40 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flbudget 1 -kcut 8.0 -save $OUT/rmhd_sat_s90_64.bin -out $OUT/rmhd_sat_s90_64
$FLR -N 64 -Nz 64 -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-7 -eps 1.0 -E0 2.5 -sigma 0.0  -dt 0.004  -steps 1800 -diag 60 -fl 30 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flbudget 1 -kcut 8.0 -out $OUT/flr_sat_s00_64
$FLR -N 64 -Nz 64 -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-7 -eps 1.0 -E0 3.0 -sigma 0.5  -dt 0.004  -steps 2000 -diag 60 -fl 30 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flbudget 1 -kcut 8.0 -out $OUT/flr_sat_s50_64
$FLR -N 64 -Nz 64 -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-7 -eps 1.0 -E0 4.5 -sigma 0.8  -dt 0.003  -steps 2500 -diag 70 -fl 40 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flbudget 1 -kcut 8.0 -out $OUT/flr_sat_s80_64
$FLR -N 64 -Nz 64 -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-7 -eps 1.0 -E0 5.5 -sigma 0.9  -dt 0.003  -steps 3000 -diag 75 -fl 50 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flbudget 1 -kcut 8.0 -save $OUT/flr_sat_s90_64.bin -out $OUT/flr_sat_s90_64
$FLR -N 64 -Nz 64 -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-7 -eps 1.0 -E0 6.0 -sigma 0.95 -dt 0.0025 -steps 3000 -diag 75 -fl 50 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flbudget 1 -kcut 8.0 -out $OUT/flr_sat_s95_64
$FLR -N 64 -Nz 64 -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-7 -eps 1.0 -E0 2.0 -sigma 0.9  -force 2 -kinst 7 -dt 0.004 -steps 1500 -diag 50 -fl 10 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flbudget 1 -kcut 8.0 -save $OUT/flr_inst_64.bin -out $OUT/flr_inst_64
$FLR -N 64 -Nz 128 -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-6 -eps 1.0 -sigma 0.9 -dt 0.003  -steps 1200 -diag 60 -fl 0 -kcut 8.0 -load $OUT/flr_sat_s90_64.bin -out $OUT/flr_nuz_hi
$FLR -N 64 -Nz 128 -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-8 -eps 1.0 -sigma 0.9 -dt 0.0025 -steps 1200 -diag 60 -fl 0 -kcut 8.0 -load $OUT/flr_sat_s90_64.bin -out $OUT/flr_nuz_lo
$FLR -N 64 -Nz 128 -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 0.0  -eps 1.0 -sigma 0.9 -dt 0.0025 -steps 1200 -diag 60 -fl 0 -kcut 8.0 -load $OUT/flr_sat_s90_64.bin -out $OUT/flr_nuz_0

echo "=== 5. FLR-MHD & RMHD exact matched-window convergence (64^3 -> 64^3 dt/2 -> 96^3 -> 128^3 -> 192^3) ==="
$FLR -N 64  -Nz 64  -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-7 -eps 1.0 -sigma 0.9 -dt 0.002  -steps 60  -diag 2  -fl 0 -kcut 8.0 -load $OUT/flr_sat_s90_64.bin -out $OUT/flr_conv_64_dt1
$FLR -N 64  -Nz 64  -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-7 -eps 1.0 -sigma 0.9 -dt 0.001  -steps 120 -diag 4  -fl 0 -kcut 8.0 -load $OUT/flr_sat_s90_64.bin -out $OUT/flr_conv_64_dt2
$FLR -N 96  -Nz 96  -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-7 -eps 1.0 -sigma 0.9 -dt 0.0008 -steps 150 -diag 5  -fl 0 -kcut 8.0 -load $OUT/flr_sat_s90_64.bin -out $OUT/flr_conv_96
$FLR -N 128 -Nz 128 -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-7 -eps 1.0 -sigma 0.9 -dt 0.0004 -steps 300 -diag 10 -fl 0 -kcut 8.0 -load $OUT/flr_sat_s90_64.bin -out $OUT/flr_conv_128
$FLR -N 192 -Nz 192 -rhoi 0.125 -tau 0.5 -nup 2e-7 -nuz 5e-7 -eps 1.0 -sigma 0.9 -dt 0.0002 -steps 60  -diag 20 -fl 0 -kcut 8.0 -load $OUT/flr_sat_s90_64.bin -out $OUT/flr_conv_192
$FLR -N 128 -Nz 64  -rhoi 0.0            -nup 2e-7 -nuz 5e-7 -eps 1.0 -sigma 0.9 -dt 0.0015 -steps 200 -diag 20 -fl 0 -kcut 8.0 -load $OUT/rmhd_sat_s90_64.bin -out $OUT/rmhd_sat_s90_128

echo "=== 6. Suite 3: Matched 3D Incompressible Hall-MHD vs Pure 3D MHD (di=0) with exact closed k_par budget ==="
# Matched-saturation balanced (sigma=0.0, t=0..8, closed budget over t=4..8, dT=0.125)
$HALL -N 64 -di 0.0  -kzdi 7 -nu 2e-7 -eps 0.25 -E0 0.6 -sigma 0.0 -dt 0.005 -steps 1600 -diag 50 -fl 25 -flmode 2 -flup 2 -fln0 16 -flM 4 -flord 3 -flliouv 1 -flbudget 1 -kcut 6.67 -save $OUT/hall_di0_s00_64_t8.bin -out $OUT/hall_di0_s00_64_sat
$HALL -N 64 -di 0.15 -kzdi 7 -nu 2e-7 -eps 0.25 -E0 0.6 -sigma 0.0 -dt 0.005 -steps 1600 -diag 50 -fl 25 -flmode 2 -flup 2 -fln0 16 -flM 4 -flord 3 -flliouv 1 -flbudget 1 -kcut 6.67 -save $OUT/hall_s00_64_t8.bin     -out $OUT/hall_s00_64_sat
# Matched moderate imbalance (sigma=0.5, t=0..8, closed budget over t=4..8, dT=0.125)
$HALL -N 64 -di 0.0  -kzdi 7 -nu 2e-7 -eps 0.25 -E0 0.7 -sigma 0.5 -dt 0.005 -steps 1600 -diag 50 -fl 25 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flliouv 1 -flbudget 1 -kcut 6.67 -save $OUT/hall_di0_s50_64_t8.bin -out $OUT/hall_di0_s50_64_sat
$HALL -N 64 -di 0.15 -kzdi 7 -nu 2e-7 -eps 0.25 -E0 0.7 -sigma 0.5 -dt 0.005 -steps 1600 -diag 50 -fl 25 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flliouv 1 -flbudget 1 -kcut 6.67 -save $OUT/hall_s50_64_t8.bin     -out $OUT/hall_s50_64_sat
# Matched strong imbalance (sigma=0.9, identical IC E0=0.9, t=0..6 and continuation t=6..12, dT=0.10)
$HALL -N 64 -di 0.0  -kzdi 7 -nu 2e-7 -eps 0.25 -E0 0.9 -sigma 0.9 -dt 0.005 -steps 1200 -diag 50 -fl 20 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flliouv 1 -flbudget 1 -kcut 6.67 -save $OUT/hall_di0_s90_64_t6.bin -out $OUT/hall_di0_s90_64
$HALL -N 64 -di 0.15 -kzdi 7 -nu 2e-7 -eps 0.25 -E0 0.9 -sigma 0.9 -dt 0.005 -steps 1200 -diag 50 -fl 20 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flliouv 1 -flbudget 1 -kcut 6.67 -save $OUT/hall_s90_64.bin        -out $OUT/hall_s90_64
$HALL -N 64 -di 0.0  -kzdi 7 -nu 2e-7 -eps 0.25         -sigma 0.9 -dt 0.004 -steps 1500 -diag 50 -fl 25 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flliouv 1 -flbudget 1 -kcut 6.67 -load $OUT/hall_di0_s90_64_t6.bin -save $OUT/hall_di0_s90_64_t12.bin -out $OUT/hall_di0_s90_64_cont
$HALL -N 64 -di 0.15 -kzdi 7 -nu 2e-7 -eps 0.25         -sigma 0.9 -dt 0.004 -steps 1500 -diag 50 -fl 25 -flmode 2 -flup 2 -fln0 12 -flM 4 -flord 3 -flliouv 1 -flbudget 1 -kcut 6.67 -load $OUT/hall_s90_64.bin        -save $OUT/hall_s90_64_t12.bin     -out $OUT/hall_s90_64_cont
# Short-time fixed-nu discretization convergence (64^3 -> 192^3)
$HALL -N 64  -di 0.15 -kzdi 7 -nu 2e-7 -eps 0.25 -sigma 0.9 -dt 0.004  -steps 60  -diag 10 -fl 0 -kcut 6.67 -load $OUT/hall_s90_64.bin -out $OUT/hall_conv_64_dt1
$HALL -N 64  -di 0.15 -kzdi 7 -nu 2e-7 -eps 0.25 -sigma 0.9 -dt 0.002  -steps 120 -diag 20 -fl 0 -kcut 6.67 -load $OUT/hall_s90_64.bin -out $OUT/hall_conv_64_dt2
$HALL -N 96  -di 0.15 -kzdi 7 -nu 2e-7 -eps 0.25 -sigma 0.9 -dt 0.002  -steps 120 -diag 20 -fl 0 -kcut 6.67 -load $OUT/hall_s90_64.bin -out $OUT/hall_conv_96
$HALL -N 128 -di 0.15 -kzdi 7 -nu 2e-7 -eps 0.25 -sigma 0.9 -dt 0.0016 -steps 150 -diag 25 -fl 0 -kcut 6.67 -load $OUT/hall_s90_64.bin -out $OUT/hall_conv_128
$HALL -N 192 -di 0.15 -kzdi 7 -nu 2e-7 -eps 0.25 -sigma 0.9 -dt 0.0008 -steps 50  -diag 25 -fl 0 -kcut 6.67 -load $OUT/hall_s90_64.bin -out $OUT/hall_conv_192

echo "=== 7. Post-process & generate all compact submission summary CSVs/JSON (including Table 6c closed-budget convergence) ==="
OMP_NUM_THREADS=2 python3 "$SCRIPT_DIR/analyze_campaign.py"
echo "ALL DONE!"
