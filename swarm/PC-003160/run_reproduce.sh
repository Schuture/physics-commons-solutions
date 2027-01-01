#!/usr/bin/env bash
# Reproducibility script for PC-003160 (Critical Balance in Inhomogeneous Solar-Wind Turbulence)
# Reproduces all three pillars within 2 CPU cores:
#   Pillar A: Exact wave-action EBM-RMHD identities, Wiener-Khinchin check & directional-stability MC
#   Pillar B: 3D EBM-RMHD (Suite A, including 128x128x64 -> 256x256x64 hyper-k^8 resolved inertial range
#             with exact Mallet+15 two-point tau_A^pm / tau_nl^pm / chi^pm distributions)
#             + 3D Compressible EBM-MHD (Suite B)
#   Pillar C: Multi-Spacecraft observational test (Solar Orbiter via ESA SOAR; PSP & Wind via AMDA HAPI)
set -euo pipefail

export OMP_NUM_THREADS=2
export OMP_WAIT_POLICY=PASSIVE
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$ROOT"
mkdir -p .tmp/runs

echo "=== [1/5] Pillar A: Analytical Identities, Wiener-Khinchin Check & Directional-Stability MC ==="
OMP_NUM_THREADS=1 python3 "$SCRIPT_DIR/analytical_cb_theory.py"

echo "=== [2/5] Compile & Validate 3D EBM-RMHD and Compressible EBM-MHD Solvers ==="
g++ -O3 -march=native -fopenmp -std=c++17 "$SCRIPT_DIR/ebm_rmhd.cpp" -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o .tmp/runs/ebm_rmhd
g++ -O3 -march=native -fopenmp -std=c++17 "$SCRIPT_DIR/ebm_mhd_cb.cpp" -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o .tmp/runs/ebm_mhd_cb

.tmp/runs/ebm_rmhd --mode validate --threads 2
.tmp/runs/ebm_mhd_cb --mode validate --threads 2

echo "=== [3/5] Pillar B Suite A: 3D EBM-RMHD Resolved Hyper-k^8 Runs & Regime Matrix ==="
RMHD=.tmp/runs/ebm_rmhd
OUT=.tmp/runs

# High-resolution resolved inertial-range hyper-k^8 runs (with Mallet+15 & separate tau_A/tau_nl PDFs)
$RMHD --Nx 128 --Ny 128 --Nz 64  --ic imbalanced --sc0 0.90 --zamp 2.5 --vA0 3.0 --adot 0.3 --aend 4.0 --kp0 2.0 --kz0 1.5 --nup 10 --nuz 5 --hyperp 8 --cfl 0.50 --threads 2 --save-ckpt $OUT/ckpt_128x64_a1p8.bin --save-a 1.8 --snapa 1.8,3.0,4.0 --out $OUT/rmhd_imb_128x64_p8
$RMHD --Nx 128 --Ny 128 --Nz 128 --ic imbalanced --sc0 0.90 --zamp 2.5 --vA0 3.0 --adot 0.3 --aend 4.0 --kp0 2.0 --kz0 1.5 --nup 10 --nuz 5 --hyperp 8 --cfl 0.50 --threads 2 --load-ckpt $OUT/ckpt_128x64_a1p8.bin --snapa 4.0 --out $OUT/rmhd_imb_128x128_p8
$RMHD --Nx 256 --Ny 256 --Nz 64  --ic imbalanced --sc0 0.90 --zamp 2.5 --vA0 3.0 --adot 0.3 --aend 4.0 --kp0 2.0 --kz0 1.5 --nup 14 --nuz 5 --hyperp 8 --cfl 0.55 --threads 2 --load-ckpt $OUT/ckpt_128x64_a1p8.bin --snapa 2.5,3.2,4.0 --out $OUT/rmhd_imb_256x64_p8
$RMHD --Nx 128 --Ny 128 --Nz 64 --ic balanced   --sc0 0.00 --zamp 2.5 --vA0 3.0 --adot 0.0 --tend 3.5 --kp0 2.0 --kz0 1.5 --nup 10 --nuz 5 --hyperp 8 --cfl 0.50 --threads 2 --snapt 2.5,3.5 --out $OUT/rmhd_hom_bal_128x64_p8
$RMHD --Nx 64  --Ny 64  --Nz 64 --ic supercrit  --sc0 0.85 --zamp 2.5 --vA0 3.0 --adot 0.3 --aend 4.0 --kp0 3.0 --kz0 1.0 --nup 10 --nuz 5 --hyperp 8 --cfl 0.45 --threads 2 --snapa 1.2,2.0,4.0 --out $OUT/rmhd_supercrit_64_p8

# Legacy Round-1 convergence & regime matrix (hyper-k^6)
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic imbalanced --sc0 0.90 --zamp 2.0 --vA0 3.0 --adot 0.3 --aend 5.0 --kp0 3.0 --kz0 2.0 --nup 10 --nuz 5 --hyperp 6 --m15 0 --cfl 0.45 --dtfac 1.0 --threads 2 --snapa 1.5,2.5,4.0,5.0 --out $OUT/rmhd_imb_64
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic imbalanced --sc0 0.90 --zamp 2.0 --vA0 3.0 --adot 0.3 --aend 5.0 --kp0 3.0 --kz0 2.0 --nup 10 --nuz 5 --hyperp 6 --m15 0 --cfl 0.45 --dtfac 0.5 --threads 2 --snapa 1.5,2.5,4.0,5.0 --out $OUT/rmhd_imb_64_dt2
$RMHD --Nx 128 --Ny 128 --Nz 64  --ic imbalanced --sc0 0.90 --zamp 2.0 --vA0 3.0 --adot 0.3 --aend 5.0 --kp0 3.0 --kz0 2.0 --nup 12 --nuz 5 --hyperp 6 --m15 0 --cfl 0.45 --dtfac 1.0 --threads 2 --snapa 1.5,2.5,4.0,5.0 --out $OUT/rmhd_imb_128x64
$RMHD --Nx 128 --Ny 128 --Nz 128 --ic imbalanced --sc0 0.90 --zamp 2.0 --vA0 3.0 --adot 0.3 --aend 1.5 --kp0 3.0 --kz0 2.0 --nup 12 --nuz 6 --hyperp 6 --m15 0 --cfl 0.45 --dtfac 1.0 --threads 2 --snapa 1.5 --out $OUT/rmhd_imb_128
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic balanced   --sc0 0.00 --zamp 2.0 --vA0 3.0 --adot 0.3 --aend 5.0 --kp0 3.0 --kz0 2.0 --nup 10 --nuz 5 --hyperp 6 --m15 0 --cfl 0.45 --threads 2 --snapa 1.5,2.5,4.0,5.0 --out $OUT/rmhd_bal_64
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic balanced   --sc0 0.00 --zamp 2.0 --vA0 3.0 --adot 0.0 --tend 3.5 --kp0 3.0 --kz0 2.0 --nup 10 --nuz 5 --hyperp 6 --m15 0 --cfl 0.45 --threads 2 --snapt 1.5,2.5,3.5 --out $OUT/rmhd_hom_bal_64
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic weak       --sc0 0.85 --zamp 0.6 --vA0 3.0 --adot 0.3 --aend 4.0 --kp0 2.5 --kz0 5.0 --nup 10 --nuz 5 --hyperp 6 --m15 0 --cfl 0.45 --threads 2 --snapa 1.5,2.5,4.0 --out $OUT/rmhd_weak_64
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic imbalanced --sc0 0.90 --zamp 0.5 --vA0 4.0 --adot 0.4 --aend 6.0 --kp0 3.0 --kz0 2.0 --nup 10 --nuz 5 --hyperp 6 --m15 0 --cfl 0.45 --threads 2 --snapa 1.5,3.0,4.5,6.0 --out $OUT/rmhd_exp_break_64
$RMHD --Nx 64  --Ny 64  --Nz 64  --ic imbalanced --sc0 0.90 --zamp 0.5 --vA0 1.0 --adot 1.5 --aend 6.0 --kp0 3.0 --kz0 1.0 --nup 10 --nuz 5 --hyperp 6 --m15 0 --cfl 0.45 --threads 2 --snapa 1.5,3.0,4.5,6.0 --out $OUT/rmhd_exp_nonwkb_64

echo "=== [4/5] Pillar B Suite B: 3D Compressible EBM-MHD Convergence, Directional Stability & Mode Mixture ==="
CMHD=.tmp/runs/ebm_mhd_cb
$CMHD --N 64  --ic cmhd_imb --dB 0.35 --sc0 0.85 --beta0 0.5 --adot 0.4 --aend 4.0 --nu4 6.0  --dtfac 1.0 --threads 2 --snapa 1.5,2.0,2.5,4.0 --out $OUT/cmhd_imb_64
$CMHD --N 64  --ic cmhd_imb --dB 0.35 --sc0 0.85 --beta0 0.5 --adot 0.4 --aend 4.0 --nu4 6.0  --dtfac 0.5 --threads 2 --snapa 1.5,2.0,2.5,4.0 --out $OUT/cmhd_imb_64_dt2
$CMHD --N 64  --ic cmhd_bal --dB 0.35 --sc0 0.00 --beta0 0.5 --adot 0.4 --aend 4.0 --nu4 6.0  --dtfac 1.0 --threads 2 --snapa 1.5,2.0,2.5,4.0 --out $OUT/cmhd_bal_64
$CMHD --N 96  --ic cmhd_imb --dB 0.35 --sc0 0.85 --beta0 0.5 --adot 0.4 --aend 3.0 --nu4 8.0  --dtfac 1.0 --threads 2 --snapa 1.5,2.0,2.5,3.0 --out $OUT/cmhd_imb_96
$CMHD --N 96  --ic cmhd_mix --dB 0.30 --sc0 0.85 --beta0 0.5 --qpar 0.22 --pbs 0.22 --adot 0.4 --aend 2.5 --nu4 8.0 --threads 2 --snapa 1.5,2.0,2.5 --out $OUT/cmhd_mix_96
$CMHD --N 128 --ic cmhd_imb --dB 0.35 --sc0 0.85 --beta0 0.5 --adot 0.4 --aend 1.5 --nu4 10.0 --dtfac 1.0 --threads 2 --snapa 1.5             --out $OUT/cmhd_imb_128

echo "=== [5/5] Pillar C & Aggregation ==="
OMP_NUM_THREADS=1 python3 "$SCRIPT_DIR/obs_cb_test.py"
OMP_NUM_THREADS=1 python3 "$SCRIPT_DIR/analyze_pc003160.py"
echo "=== PC-003160 FULL REPRODUCTION COMPLETE ==="
