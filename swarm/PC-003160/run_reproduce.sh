#!/usr/bin/env bash
# Reproducibility script for PC-003160 (Critical Balance in Inhomogeneous Solar-Wind Turbulence)
# Reproduces all three pillars:
#   Pillar A: Analytical Theorems 1-4 (SymPy/NumPy verification)
#   Pillar B: 3D EBM-RMHD (Suite A) + 3D Compressible EBM-MHD (Suite B) validation, convergence & regimes
#   Pillar C: Multi-Spacecraft NASA SPDF observational test (PSP, Solar Orbiter, Wind)
# Uses MAX 3 OpenMP threads with PASSIVE wait policy for optimal cluster throughput.
set -euo pipefail

export OMP_NUM_THREADS=3
export OMP_WAIT_POLICY=PASSIVE
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
mkdir -p .tmp/PC-003160

echo "=== [1/5] Pillar A: Analytical Theorems 1-4 ==="
OMP_NUM_THREADS=1 python3 submission/PC-003160/analytical_cb_theory.py

echo "=== [2/5] Compile & Validate 3D EBM-RMHD and Compressible EBM-MHD Solvers ==="
g++ -O3 -march=native -fopenmp -std=c++17 submission/PC-003160/ebm_rmhd.cpp -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o .tmp/PC-003160/ebm_rmhd
g++ -O3 -march=native -fopenmp -std=c++17 submission/PC-003160/ebm_mhd_cb.cpp -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o .tmp/PC-003160/ebm_mhd_cb

.tmp/PC-003160/ebm_rmhd --mode validate --threads 3
.tmp/PC-003160/ebm_mhd_cb --mode validate --threads 3

echo "=== [3/5] Pillar B Suite A: 3D EBM-RMHD Convergence & Physics Regimes ==="
RMHD=.tmp/PC-003160/ebm_rmhd
OUT=.tmp/PC-003160
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic imbalanced --sc0 0.90 --zamp 2.0 --vA0 3.0 --adot 0.3 --aend 5.0 --kp0 3.0 --kz0 2.0 --nup 10 --nuz 5 --cfl 0.45 --dtfac 1.0 --threads 3 --snapa 1.5,2.5,4.0,5.0 --out $OUT/rmhd_imb_64
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic imbalanced --sc0 0.90 --zamp 2.0 --vA0 3.0 --adot 0.3 --aend 5.0 --kp0 3.0 --kz0 2.0 --nup 10 --nuz 5 --cfl 0.45 --dtfac 0.5 --threads 3 --snapa 1.5,2.5,4.0,5.0 --out $OUT/rmhd_imb_64_dt2
$RMHD --Nx 128 --Ny 128 --Nz 64  --ic imbalanced --sc0 0.90 --zamp 2.0 --vA0 3.0 --adot 0.3 --aend 5.0 --kp0 3.0 --kz0 2.0 --nup 12 --nuz 5 --cfl 0.45 --dtfac 1.0 --threads 3 --snapa 1.5,2.5,4.0,5.0 --out $OUT/rmhd_imb_128x64
$RMHD --Nx 128 --Ny 128 --Nz 128 --ic imbalanced --sc0 0.90 --zamp 2.0 --vA0 3.0 --adot 0.3 --aend 1.5 --kp0 3.0 --kz0 2.0 --nup 12 --nuz 6 --cfl 0.45 --dtfac 1.0 --threads 3 --snapa 1.5 --out $OUT/rmhd_imb_128
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic balanced   --sc0 0.00 --zamp 2.0 --vA0 3.0 --adot 0.3 --aend 5.0 --kp0 3.0 --kz0 2.0 --nup 10 --nuz 5 --cfl 0.45 --threads 3 --snapa 1.5,2.5,4.0,5.0 --out $OUT/rmhd_bal_64
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic balanced   --sc0 0.00 --zamp 2.0 --vA0 3.0 --adot 0.0 --tend 3.5 --kp0 3.0 --kz0 2.0 --nup 10 --nuz 5 --cfl 0.45 --threads 3 --snapt 1.5,2.5,3.5 --out $OUT/rmhd_hom_bal_64
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic supercrit  --sc0 0.85 --zamp 2.5 --vA0 3.0 --adot 0.3 --aend 4.0 --kp0 3.0 --kz0 1.0 --nup 10 --nuz 5 --cfl 0.45 --threads 3 --snapa 1.2,2.0,3.0,4.0 --out $OUT/rmhd_supercrit_64
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic weak       --sc0 0.85 --zamp 0.6 --vA0 3.0 --adot 0.3 --aend 4.0 --kp0 2.5 --kz0 5.0 --nup 10 --nuz 5 --cfl 0.45 --threads 3 --snapa 1.5,2.5,4.0 --out $OUT/rmhd_weak_64
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic imbalanced --sc0 0.90 --zamp 0.5 --vA0 4.0 --adot 0.4 --aend 6.0 --kp0 3.0 --kz0 2.0 --nup 10 --nuz 5 --cfl 0.45 --threads 3 --snapa 1.5,3.0,4.5,6.0 --out $OUT/rmhd_exp_break_64
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic imbalanced --sc0 0.90 --zamp 0.5 --vA0 1.0 --adot 1.5 --aend 6.0 --kp0 3.0 --kz0 1.0 --nup 10 --nuz 5 --cfl 0.45 --threads 3 --snapa 1.5,3.0,4.5,6.0 --out $OUT/rmhd_exp_nonwkb_64

echo "=== [4/5] Pillar B Suite B: 3D Compressible EBM-MHD Convergence, Directional Stability & Mode Mixture ==="
CMHD=.tmp/PC-003160/ebm_mhd_cb
$CMHD --N 64  --ic cmhd_imb --dB 0.35 --sc0 0.85 --beta0 0.5 --adot 0.4 --aend 4.0 --nu4 6.0  --dtfac 1.0 --threads 3 --snapa 1.5,2.0,2.5,4.0 --out $OUT/cmhd_imb_64
$CMHD --N 64  --ic cmhd_imb --dB 0.35 --sc0 0.85 --beta0 0.5 --adot 0.4 --aend 4.0 --nu4 6.0  --dtfac 0.5 --threads 3 --snapa 1.5,2.0,2.5,4.0 --out $OUT/cmhd_imb_64_dt2
$CMHD --N 64  --ic cmhd_bal --dB 0.35 --sc0 0.00 --beta0 0.5 --adot 0.4 --aend 4.0 --nu4 6.0  --dtfac 1.0 --threads 3 --snapa 1.5,2.0,2.5,4.0 --out $OUT/cmhd_bal_64
$CMHD --N 96  --ic cmhd_imb --dB 0.35 --sc0 0.85 --beta0 0.5 --adot 0.4 --aend 3.0 --nu4 8.0  --dtfac 1.0 --threads 3 --snapa 1.5,2.0,2.5,3.0 --out $OUT/cmhd_imb_96
$CMHD --N 96  --ic cmhd_mix --dB 0.30 --sc0 0.85 --beta0 0.5 --qpar 0.22 --pbs 0.22 --adot 0.4 --aend 2.5 --nu4 8.0 --threads 3 --snapa 1.5,2.0,2.5 --out $OUT/cmhd_mix_96
$CMHD --N 128 --ic cmhd_imb --dB 0.35 --sc0 0.85 --beta0 0.5 --adot 0.4 --aend 1.5 --nu4 10.0 --dtfac 1.0 --threads 3 --snapa 1.5             --out $OUT/cmhd_imb_128

echo "=== [5/5] Pillar C & Aggregation ==="
OMP_NUM_THREADS=1 python3 submission/PC-003160/obs_cb_test.py
OMP_NUM_THREADS=1 python3 submission/PC-003160/analyze_pc003160.py
echo "=== PC-003160 FULL REPRODUCTION COMPLETE ==="
