#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$DIR"
BASE="$DIR/../.tmp/pc005927/exp3_2d"
mkdir -p "$BASE"

# All 2D3V production runs use order=2 (TSC quadratic B-spline) + exact Esirkepov current
# deposition to avoid CIC numerical heating (validated: Gauss error ~3e-15, dE/E < 3e-4!).

echo "=== EXP3-AB: 2D3V clean pre-magnetized B_e ablation (order=2 TSC, ppc=48, mi/me=25, M_i=3, L=40=8 di) ==="
for b in 0 3e-3 1e-2 3e-2; do
  ./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.15 --shear_mode 0 \
    --beta_e_seed $b --k_seed_de 0.30 --seed_1d 0 --ppc 48 --order 2 --t_end 600 --diag_dt 15 --spec_dt 30 \
    --out "$BASE/ab2d_m25_b$b" > "$BASE/ab2d_m25_b$b.log"
  echo "done ab2d b=$b"
done

echo "=== EXP3-S: 2D3V shear e-i S0 (M_i) scan (order=2 TSC, mi/me=25, L/di=8, 48x48, dx=0.833, ppc=48, t_vthi/L=1.0) ==="
for S in 0.25 0.5 1.0 2.0; do
  ./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 $S \
    --ppc 48 --order 2 --t_end 800 --diag_dt 16 --spec_dt 40 --dump_fields 1 \
    --out "$BASE/ei2d_m25_Ldi8_S$S" > "$BASE/ei2d_m25_Ldi8_S$S.log"
  echo "done ei2d S0=$S"
done

echo "=== EXP3-L: 2D3V shear e-i L/di scan (order=2 TSC, mi/me=25, S0=0.5, dx=0.833, ppc=48, t_vthi/L=1.0) ==="
# Ldi=8 already done above (ei2d_m25_Ldi8_S0.5)
./pic2d_fast --Nx 72 --Ny 72 --Lx 60 --Ly 60 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 \
  --ppc 32 --order 2 --t_end 1200 --diag_dt 24 --spec_dt 60 \
  --out "$BASE/ei2d_m25_Ldi12_S0.5" > "$BASE/ei2d_m25_Ldi12_S0.5.log"
echo "done ei2d Ldi=12"
./pic2d_fast --Nx 96 --Ny 96 --Lx 80 --Ly 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 \
  --ppc 32 --order 2 --t_end 1600 --diag_dt 32 --spec_dt 80 \
  --out "$BASE/ei2d_m25_Ldi16_S0.5" > "$BASE/ei2d_m25_Ldi16_S0.5.log"
echo "done ei2d Ldi=16"

echo "=== EXP3-ABL: 2D3V shear-driven ablation (damp_B_until, beta_e_seed, nu_e_iso) at mi/me=25, L/di=8, S0=1.0 ==="
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 1.0 \
  --damp_B_until 150 --ppc 48 --order 2 --t_end 800 --diag_dt 16 --spec_dt 40 \
  --out "$BASE/ei2d_abl_damp150" > "$BASE/ei2d_abl_damp150.log"
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 1.0 \
  --beta_e_seed 0.02 --k_seed_de 0.30 --ppc 48 --order 2 --t_end 800 --diag_dt 16 --spec_dt 40 \
  --out "$BASE/ei2d_abl_seed0.02" > "$BASE/ei2d_abl_seed0.02.log"
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 1.0 \
  --nu_e_iso 0.05 --ppc 48 --order 2 --t_end 800 --diag_dt 16 --spec_dt 40 \
  --out "$BASE/ei2d_abl_nu0.05" > "$BASE/ei2d_abl_nu0.05.log"
echo "done ei2d shear ablations"

echo "=== EXP4-CONV: 2D3V convergence table (baseline: 48x48, ppc=48, dt_fac=0.45, order=2, L/di=8, S0=1.0, mi/me=25) ==="
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --S0 1.0 --ppc 24 --order 2 --t_end 800 --diag_dt 16 --spec_dt 80 --out "$BASE/conv_ppc24" > "$BASE/conv_ppc24.log"
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --S0 1.0 --ppc 96 --order 2 --t_end 800 --diag_dt 16 --spec_dt 80 --out "$BASE/conv_ppc96" > "$BASE/conv_ppc96.log"
./pic2d_fast --Nx 64 --Ny 64 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --S0 1.0 --ppc 48 --order 2 --t_end 800 --diag_dt 16 --spec_dt 80 --out "$BASE/conv_Nx64" > "$BASE/conv_Nx64.log"
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --S0 1.0 --ppc 48 --dt_fac 0.225 --order 2 --t_end 800 --diag_dt 16 --spec_dt 80 --out "$BASE/conv_dt_half" > "$BASE/conv_dt_half.log"
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --S0 1.0 --ppc 48 --order 1 --t_end 800 --diag_dt 16 --spec_dt 80 --out "$BASE/conv_CIC" > "$BASE/conv_CIC.log"
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --S0 1.0 --ppc 48 --order 2 --smooth 1 --t_end 800 --diag_dt 16 --spec_dt 80 --out "$BASE/conv_smooth1" > "$BASE/conv_smooth1.log"
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --S0 1.0 --ppc 48 --order 2 --seed 99991 --t_end 800 --diag_dt 16 --spec_dt 80 --out "$BASE/conv_seed2" > "$BASE/conv_seed2.log"
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --S0 1.0 --ppc 48 --order 2 --seed 424242 --t_end 800 --diag_dt 16 --spec_dt 80 --out "$BASE/conv_seed3" > "$BASE/conv_seed3.log"
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --shear_mode 0 --ppc 48 --order 2 --t_end 400 --diag_dt 20 --spec_dt 100 --out "$BASE/conv_noise" > "$BASE/conv_noise.log"
# Fixed-S0 relativistic check (vthe=0.15 vs 0.25, note t_end scales as 1/vthe!)
./pic2d_fast --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.15 --S0 1.0 --ppc 48 --order 2 --t_end 1333 --diag_dt 26 --spec_dt 80 --out "$BASE/conv_vthe0.15" > "$BASE/conv_vthe0.15.log"
echo "ALL EXP3+4 DONE"
