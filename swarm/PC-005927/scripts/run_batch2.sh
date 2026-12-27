#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$DIR"
BASE="$DIR/../.tmp/pc005927/exp2_1d"
mkdir -p "$BASE"

echo "=== EXP2-PAIR: Zhou22 pair-plasma benchmark (mi/me=1, vthe=0.25, dx=0.5, ppc=512, order=2) ==="
for L in 32 64 128 256; do
  Nx=$((L * 2))
  tend=$((L * 6))
  if [ "$tend" -lt 320 ]; then tend=320; fi
  ./pic2d_fast --Nx $Nx --Ny 1 --Lx $L --mi_me 1 --vthe 0.25 --Ti_Te 1.0 --S0 0.2 \
    --ppc 512 --order 2 --t_end $tend --diag_dt 4 --spec_dt 20 \
    --out "$BASE/pair_S0.2_L$L" > "$BASE/pair_S0.2_L$L.log"
  echo "done pair L=$L"
done
for S in 0.1 0.4 0.8; do
  ./pic2d_fast --Nx 128 --Ny 1 --Lx 64 --mi_me 1 --vthe 0.25 --Ti_Te 1.0 --S0 $S \
    --ppc 512 --order 2 --t_end 420 --diag_dt 4 --spec_dt 20 \
    --out "$BASE/pair_S${S}_L64" > "$BASE/pair_S${S}_L64.log"
  echo "done pair S0=$S"
done

echo "=== EXP2-L: 1D3V shear e-i L/di scan (mi/me=25, S0=0.5, dx=0.625, order=2, t_vthi/L=1.0) ==="
for Ldi in 8 16 32 64; do
  Lx=$((Ldi * 5))
  Nx=$((Ldi * 8)) # dx = 5/8 = 0.625 d_e
  tend=$((Ldi * 100)) # vthi = 0.05 => Lx / vthi = 100 * Ldi
  dt_d=$((tend / 100))
  dt_s=$((tend / 25))
  ppc=256; [ "$Ldi" -eq 64 ] && ppc=128
  ./pic2d_fast --Nx $Nx --Ny 1 --Lx $Lx --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 \
    --ppc $ppc --order 2 --t_end $tend --diag_dt $dt_d --spec_dt $dt_s \
    --out "$BASE/ei1d_m25_S0.5_Ldi$Ldi" > "$BASE/ei1d_m25_S0.5_Ldi$Ldi.log"
  echo "done ei1d Ldi=$Ldi"
done

echo "=== EXP2-S: 1D3V shear e-i S0 (M_i) scan (mi/me=25, L/di=16, dx=0.625, ppc=256, order=2) ==="
for S in 0.15 0.25 0.35 0.75 1.0 1.5; do
  ./pic2d_fast --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 $S \
    --ppc 256 --order 2 --t_end 1600 --diag_dt 16 --spec_dt 64 \
    --out "$BASE/ei1d_m25_S${S}_Ldi16" > "$BASE/ei1d_m25_S${S}_Ldi16.log"
  echo "done ei1d S0=$S"
done

echo "=== EXP2-MU: 1D3V mass-ratio scan at FIXED L/di=16 and FIXED a0_hat_i=24.674 (M_i^sat=3.93) ==="
for mu in 16 25 64 100; do
  read Nx Lx tend a0 dtd dts <<< $(python3 -c "
import math
mu=$mu; Ldi=16.0; di=math.sqrt(mu); Lx=Ldi*di; dx=0.75
Nx=int(round(Lx/dx)); Nx=max(64, int(2**round(math.log2(Nx))))
vthi=0.25/di; tend=Lx/vthi # t*vthi/L = 1.0
a0=24.674011 * vthi*vthi / Lx
print(Nx, f'{Lx:.4f}', f'{tend:.2f}', f'{a0:.8e}', f'{tend/100:.2f}', f'{tend/25:.2f}')
")
  ppc=256; [ "$mu" -eq 100 ] && ppc=128
  ./pic2d_fast --Nx $Nx --Ny 1 --Lx $Lx --mi_me $mu --vthe 0.25 --Ti_Te 1.0 --a0 $a0 \
    --ppc $ppc --order 2 --t_end $tend --diag_dt $dtd --spec_dt $dts \
    --out "$BASE/ei1d_mu${mu}_Ldi16" > "$BASE/ei1d_mu${mu}_Ldi16.log"
  echo "done ei1d mu=$mu (Nx=$Nx, Lx=$Lx, tend=$tend)"
done

echo "=== EXP2-MU1836: 1D3V realistic mass ratio mi/me=1836, Ti/Te=25 (ae81a5 regime, L/di=12) ==="
read Nx Lx tend a0 dtd dts <<< $(python3 -c "
import math
mu=1836.0; TiTe=25.0; di=math.sqrt(mu); Lx=12.0*di
Nx=512
vthe=0.25; vthi=vthe*math.sqrt(TiTe/mu)
tend=0.8*Lx/vthi
a0=24.674011 * vthi*vthi / Lx
print(Nx, f'{Lx:.4f}', f'{tend:.2f}', f'{a0:.8e}', f'{tend/100:.2f}', f'{tend/25:.2f}')
")
./pic2d_fast --Nx $Nx --Ny 1 --Lx $Lx --mi_me 1836 --vthe 0.25 --Ti_Te 25.0 --a0 $a0 \
  --ppc 128 --order 1 --t_end $tend --diag_dt $dtd --spec_dt $dts \
  --out "$BASE/ei1d_mu1836_Ldi12" > "$BASE/ei1d_mu1836_Ldi12.log"
echo "done ei1d mu=1836"

echo "=== EXP2-ABL: 1D3V shear-driven ablation (damp_B_until, nu_e_iso, beta_e_seed) at mi/me=25, L/di=16, S0=0.5 ==="
./pic2d_fast --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 \
  --damp_B_until 260 --ppc 256 --order 2 --t_end 1600 --diag_dt 16 --spec_dt 64 \
  --out "$BASE/ei1d_abl_damp260" > "$BASE/ei1d_abl_damp260.log"
./pic2d_fast --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 \
  --nu_e_iso 0.03 --ppc 256 --order 2 --t_end 1600 --diag_dt 16 --spec_dt 64 \
  --out "$BASE/ei1d_abl_nu0.03" > "$BASE/ei1d_abl_nu0.03.log"
./pic2d_fast --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 \
  --beta_e_seed 0.02 --k_seed_de 0.30 --ppc 256 --order 2 --t_end 1600 --diag_dt 16 --spec_dt 64 \
  --out "$BASE/ei1d_abl_seed0.02" > "$BASE/ei1d_abl_seed0.02.log"
echo "ALL EXP2 DONE"
