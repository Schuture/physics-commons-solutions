#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$DIR"
BASE="$DIR/../.tmp/pc005927/exp1_ext"
mkdir -p "$BASE"

echo "=== EXP1-EXT: Long-time (t_end=2000) true bounce-trapping saturation for b=0..1e-2 and k_seed=1.2 ==="
for b in 0 1e-4 3e-4 1e-3 3e-3 1e-2; do
  ./pic2d_fast --Nx 128 --Ny 1 --Lx 64 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.15 --shear_mode 0 \
    --beta_e_seed $b --k_seed_de 0.30 --ppc 512 --order 2 --t_end 2000 --diag_dt 20 --spec_dt 50 \
    --out "$BASE/1d_m25_b$b" > "$BASE/1d_m25_b$b.log"
  echo "done ext b=$b"
done
# Pure electron-scale seed (k_seed_de = 1.20 => k_seed*d_i = 6.0 > k_crit*d_i = 3.0)
for b in 3e-3 1e-2 3e-2; do
  ./pic2d_fast --Nx 128 --Ny 1 --Lx 64 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.15 --shear_mode 0 \
    --beta_e_seed $b --k_seed_de 1.20 --ppc 512 --order 2 --t_end 2000 --diag_dt 20 --spec_dt 50 \
    --out "$BASE/1d_m25_ks1.2_b$b" > "$BASE/1d_m25_ks1.2_b$b.log"
  echo "done ext ks=1.2 b=$b"
done
# Also test pure electron-scale seed with mi/me=25, M_i=3 at t_end=2000 and k_seed=0.60 (marginal!)
./pic2d_fast --Nx 128 --Ny 1 --Lx 64 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.15 --shear_mode 0 \
  --beta_e_seed 1e-2 --k_seed_de 0.60 --ppc 512 --order 2 --t_end 2000 --diag_dt 20 --spec_dt 50 \
  --out "$BASE/1d_m25_ks0.6_b1e-2" > "$BASE/1d_m25_ks0.6_b1e-2.log"
echo "ALL EXP1-EXT DONE"
