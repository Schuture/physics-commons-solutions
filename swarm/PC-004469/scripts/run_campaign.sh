#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
BASE="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${BASE}/gardner_sim"
OUT="${BASE}/data"
mkdir -p "${OUT}"

echo "=== [A3] IPL12 Tg=0.070 N=2000 ==="
$BIN run --model IPL12 --N 2000 --rho 1.0 --Tg 0.070 --Ns 16 --Nc 6 --eq 800 --harv 400 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.001,0.0001 --twlist 20,40 --stepwise --out ${OUT}/fss_ipl_Tg0070_N2000

echo "=== [A4] IPL12 Tg=0.070 N=4000 ==="
$BIN run --model IPL12 --N 4000 --rho 1.0 --Tg 0.070 --Ns 12 --Nc 6 --eq 550 --harv 250 --tincage 20 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.001,0.0001 --twlist 20,30 --stepwise --out ${OUT}/fss_ipl_Tg0070_N4000

echo "=== [A5] IPL12 Tg=0.070 N=8000 (beyond-size convergence check) ==="
$BIN run --model IPL12 --N 8000 --rho 1.0 --Tg 0.070 --Ns 8 --Nc 5 --eq 400 --harv 180 --tincage 20 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.0001 --twlist 20,30 --stepwise --out ${OUT}/fss_ipl_Tg0070_N8000

echo "=== [B1] Positive Control: WCA near jamming phi=0.85 Tg=0.0353 (N=500, 1000, 2000) ==="
$BIN run --model WCA --N 500 --phi 0.85 --Tg 0.0353 --Ns 16 --Nc 6 --eq 1400 --harv 700 --tincage 30 --taumsd 20 --dt 0.01 --dteq 0.003 --tauT 1.0 --Tlist 0.001 --twlist 20,100,300,800 --out ${OUT}/ctrl_wca085_N500
$BIN run --model WCA --N 1000 --phi 0.85 --Tg 0.0353 --Ns 10 --Nc 6 --eq 1000 --harv 500 --tincage 30 --taumsd 20 --dt 0.01 --dteq 0.003 --tauT 1.0 --Tlist 0.001 --twlist 20,100,300,800 --dump_raw --out ${OUT}/ctrl_wca085_N1000
$BIN run --model WCA --N 2000 --phi 0.85 --Tg 0.0353 --Ns 8 --Nc 6 --eq 700 --harv 350 --tincage 25 --taumsd 15 --dt 0.01 --dteq 0.003 --tauT 1.0 --Tlist 0.001 --twlist 20,100,300 --out ${OUT}/ctrl_wca085_N2000

echo "=== [B2] Dense WCA Control (away from jamming): phi=1.10 Tg=0.46 N=1000 ==="
$BIN run --model WCA --N 1000 --phi 1.10 --Tg 0.46 --Ns 12 --Nc 6 --eq 800 --harv 400 --tincage 15 --taumsd 12 --dt 0.004 --dteq 0.002 --tauT 1.0 --Tlist 0.05,0.0005 --twlist 20,40 --stepwise --out ${OUT}/ctrl_wca110_N1000

echo "=== [B3] Long-tw Aging Test: IPL12 Tg=0.070 N=1000 up to tw=1600 ==="
$BIN run --model IPL12 --N 1000 --rho 1.0 --Tg 0.070 --Ns 10 --Nc 6 --eq 1000 --harv 500 --tincage 25 --taumsd 20 --dt 0.01 --tauT 1.0 --Tlist 0.0001 --twlist 20,100,400,1600 --out ${OUT}/aging_ipl_Tg0070_T00001_N1000

echo "=== [B4] Deeper Annealing Path: IPL12 Tg=0.062 N=1000 ==="
$BIN run --model IPL12 --N 1000 --rho 1.0 --Tg 0.062 --Ns 16 --Nc 6 --eq 1600 --harv 800 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.001,0.0001 --twlist 20,40 --stepwise --out ${OUT}/deep_ipl_Tg0062_N1000

echo "=== [B5] Protocol / Timestep / Thermostat Convergence (IPL12 N=500 Tg=0.070) ==="
$BIN run --model IPL12 --N 500 --rho 1.0 --Tg 0.070 --Ns 16 --Nc 6 --eq 900 --harv 450 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.001,0.0001 --twlist 20,40 --out ${OUT}/conv_ipl_direct_N500
$BIN run --model IPL12 --N 500 --rho 1.0 --Tg 0.070 --Ns 16 --Nc 6 --eq 900 --harv 450 --tincage 25 --taumsd 15 --dt 0.005 --tauT 1.0 --Tlist 0.001,0.0001 --twlist 20,40 --stepwise --out ${OUT}/conv_ipl_dt0005_N500
$BIN run --model IPL12 --N 500 --rho 1.0 --Tg 0.070 --Ns 16 --Nc 6 --eq 900 --harv 450 --tincage 25 --taumsd 15 --dt 0.01 --tauT 10.0 --thermo berendsen --Tlist 0.001,0.0001 --twlist 40,100 --stepwise --out ${OUT}/conv_ipl_berendsen_N500

echo "=== FULL CAMPAIGN COMPLETE ==="
