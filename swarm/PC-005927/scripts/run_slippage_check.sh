#!/usr/bin/env bash
# Reproduce time-resolved m=1 electron-slippage drive-strength and scale-separation checks
# for PC-005927 (2 cores max: two 1-thread workers in parallel; ~11 min wall time):
#   1) 1D3V S0 scan (S0 = 0.05..1.5, L/di=16, mi/me=25, vthe=0.25) with exact tau=0.10,0.25,0.50,0.75,1.00 sampling
#   2) 1D3V L/di time-resolved check (L/di = 8, 16, 32 at S0=0.5, mi/me=25, vthe=0.25)
#   3) 1D3V mass-ratio time-resolved check (mi/me = 16, 25, 64, 100 at L/di=16, a0_hat_i=24.674)
#   4) 1D3V non-relativistic S0 check (S0 = 0.15..0.75, L/di=8, mi/me=25, vthe=0.08)
#   5) 2D3V S0 scan (S0 = 0.25..2.0, L/di=8, mi/me=25, vthe=0.25) with exact tau=0.10,0.25,0.50,0.75,1.00 sampling
#   6) 2D3V non-relativistic S0 check (S0 = 0.25, 0.5, 1.0, L/di=8, mi/me=25, vthe=0.125, 40x40, ppc=32)
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

DIR="$(cd "$(dirname "$0")/.." && pwd)"
BASE="${1:-$DIR/../.tmp/rev2_slip}"
BIN="$DIR/pic2d_fast"
D1="$BASE/1d_s0"
DL="$BASE/1d_L"
DM="$BASE/1d_mu"
DN="$BASE/1d_nonrel"
D2="$BASE/2d_s0"
D2N="$BASE/2d_nonrel"
mkdir -p "$D1" "$DL" "$DM" "$DN" "$D2" "$D2N"

if [[ ! -x "$BIN" ]]; then
  g++ -O3 -march=native -fopenmp -std=c++17 "$DIR/pic2d_fast.cpp" -o "$BIN"
fi

echo "=== Running time-resolved m=1 slippage diagnostics into $BASE ==="
(
  for S in 0.05 0.15 0.35 0.75 1.5; do
    "$BIN" --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 "$S" \
      --ppc 256 --order 2 --t_end 1600 --diag_dt 20 --spec_dt 40 \
      --out "$D1/s$S" > "$D1/s$S.log" 2>&1
    echo "done 1D S0=$S"
  done
  "$BIN" --Nx 64 --Ny 1 --Lx 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 \
    --ppc 256 --order 2 --t_end 800 --diag_dt 20 --spec_dt 40 \
    --out "$DL/Ldi8" > "$DL/Ldi8.log" 2>&1
  echo "done 1D Ldi=8"
  for S in 0.15 0.35 0.75; do
    "$BIN" --Nx 64 --Ny 1 --Lx 40 --mi_me 25 --vthe 0.08 --Ti_Te 1.0 --S0 "$S" \
      --ppc 256 --order 2 --t_end 2500 --diag_dt 25 --spec_dt 125 \
      --out "$DN/s$S" > "$DN/s$S.log" 2>&1
    echo "done nonrel 1D S0=$S"
  done
  for S in 0.25 1.0; do
    "$BIN" --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 "$S" \
      --ppc 48 --order 2 --t_end 800 --diag_dt 20 --spec_dt 40 \
      --out "$D2/s$S" > "$D2/s$S.log" 2>&1
    echo "done 2D S0=$S"
  done
  for mu in 16 100; do
    read Nx Lx tend a0 dtd dts <<< $(python3 -c "
import math
mu=$mu; Ldi=16.0; di=math.sqrt(mu); Lx=Ldi*di; dx=0.75
Nx=int(round(Lx/dx)); Nx=max(64, int(2**round(math.log2(Nx))))
vthi=0.25/di; tend=Lx/vthi; a0=24.674011*vthi*vthi/Lx
print(Nx, f'{Lx:.4f}', f'{tend:.2f}', f'{a0:.8e}', f'{tend/40:.4f}', f'{tend/20:.4f}')
")
    ppc=256; [ "$mu" -eq 100 ] && ppc=128
    "$BIN" --Nx "$Nx" --Ny 1 --Lx "$Lx" --mi_me "$mu" --vthe 0.25 --Ti_Te 1.0 --a0 "$a0" \
      --ppc "$ppc" --order 2 --t_end "$tend" --diag_dt "$dtd" --spec_dt "$dts" \
      --out "$DM/mu$mu" > "$DM/mu$mu.log" 2>&1
    echo "done 1D mu=$mu"
  done
  for S in 0.25 1.0; do
    "$BIN" --Nx 40 --Ny 40 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.125 --Ti_Te 1.0 --S0 "$S" \
      --ppc 32 --order 2 --t_end 1600 --diag_dt 40 --spec_dt 80 \
      --out "$D2N/s$S" > "$D2N/s$S.log" 2>&1
    echo "done 2D nonrel S0=$S"
  done
) &
P1=$!

(
  for S in 0.10 0.25 0.5 1.0; do
    "$BIN" --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 "$S" \
      --ppc 256 --order 2 --t_end 1600 --diag_dt 20 --spec_dt 40 \
      --out "$D1/s$S" > "$D1/s$S.log" 2>&1
    echo "done 1D S0=$S"
  done
  "$BIN" --Nx 256 --Ny 1 --Lx 160 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 \
    --ppc 256 --order 2 --t_end 3200 --diag_dt 40 --spec_dt 80 \
    --out "$DL/Ldi32" > "$DL/Ldi32.log" 2>&1
  echo "done 1D Ldi=32"
  for S in 0.25 0.50; do
    "$BIN" --Nx 64 --Ny 1 --Lx 40 --mi_me 25 --vthe 0.08 --Ti_Te 1.0 --S0 "$S" \
      --ppc 256 --order 2 --t_end 2500 --diag_dt 25 --spec_dt 125 \
      --out "$DN/s$S" > "$DN/s$S.log" 2>&1
    echo "done nonrel 1D S0=$S"
  done
  for S in 0.5 2.0; do
    "$BIN" --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 "$S" \
      --ppc 48 --order 2 --t_end 800 --diag_dt 20 --spec_dt 40 \
      --out "$D2/s$S" > "$D2/s$S.log" 2>&1
    echo "done 2D S0=$S"
  done
  for mu in 25 64; do
    read Nx Lx tend a0 dtd dts <<< $(python3 -c "
import math
mu=$mu; Ldi=16.0; di=math.sqrt(mu); Lx=Ldi*di; dx=0.75
Nx=int(round(Lx/dx)); Nx=max(64, int(2**round(math.log2(Nx))))
vthi=0.25/di; tend=Lx/vthi; a0=24.674011*vthi*vthi/Lx
print(Nx, f'{Lx:.4f}', f'{tend:.2f}', f'{a0:.8e}', f'{tend/40:.4f}', f'{tend/20:.4f}')
")
    "$BIN" --Nx "$Nx" --Ny 1 --Lx "$Lx" --mi_me "$mu" --vthe 0.25 --Ti_Te 1.0 --a0 "$a0" \
      --ppc 256 --order 2 --t_end "$tend" --diag_dt "$dtd" --spec_dt "$dts" \
      --out "$DM/mu$mu" > "$DM/mu$mu.log" 2>&1
    echo "done 1D mu=$mu"
  done
  "$BIN" --Nx 40 --Ny 40 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.125 --Ti_Te 1.0 --S0 0.5 \
    --ppc 32 --order 2 --t_end 1600 --diag_dt 40 --spec_dt 80 \
    --out "$D2N/s0.5" > "$D2N/s0.5.log" 2>&1
  echo "done 2D nonrel S0=0.5"
) &
P2=$!

wait $P1 $P2
echo "ALL SLIPPAGE CHECK RUNS DONE"
