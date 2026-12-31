#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-2}"
BASE="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${BASE}/gardner_sim"
OUT="${BASE}/data"
mkdir -p "${OUT}"

if [ ! -x "${BIN}" ]; then
  g++ -O3 -march=native -fno-math-errno -fno-trapping-math -fopenmp -std=c++17 "${BASE}/src/gardner_sim.cpp" -o "${BIN}"
fi

echo "=== [R1] Matched-Protocol IPL12 FSS (FIXED eq=1000, harv=400, tw=40, Tlist=0.03,0.001,0.0001, Nc=6) ==="
$BIN run --model IPL12 --N 500  --rho 1.0 --Tg 0.070 --Ns 20 --Nc 6 --eq 1000 --harv 400 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.001,0.0001 --twlist 20,40 --stepwise --out ${OUT}/fss_matched_ipl_Tg0070_N500
$BIN run --model IPL12 --N 1000 --rho 1.0 --Tg 0.070 --Ns 16 --Nc 6 --eq 1000 --harv 400 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.001,0.0001 --twlist 20,40 --stepwise --dump_raw --out ${OUT}/fss_matched_ipl_Tg0070_N1000
$BIN run --model IPL12 --N 2000 --rho 1.0 --Tg 0.070 --Ns 10 --Nc 6 --eq 1000 --harv 400 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.001,0.0001 --twlist 20,40 --stepwise --out ${OUT}/fss_matched_ipl_Tg0070_N2000
$BIN run --model IPL12 --N 4000 --rho 1.0 --Tg 0.070 --Ns 8  --Nc 6 --eq 1000 --harv 400 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.001,0.0001 --twlist 20,40 --stepwise --out ${OUT}/fss_matched_ipl_Tg0070_N4000
$BIN run --model IPL12 --N 8000 --rho 1.0 --Tg 0.070 --Ns 4  --Nc 6 --eq 1000 --harv 400 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.001,0.0001 --twlist 20,40 --stepwise --out ${OUT}/fss_matched_ipl_Tg0070_N8000

echo "=== [R2] Matched-Protocol Positive Control: WCA near jamming phi=0.85 Tg=0.0353 (FIXED eq=1000, harv=500, tw=300, Nc=6) ==="
$BIN run --model WCA --N 500  --phi 0.85 --Tg 0.0353 --Ns 12 --Nc 6 --eq 1000 --harv 500 --tincage 30 --taumsd 20 --dt 0.01 --dteq 0.003 --tauT 1.0 --Tlist 0.001 --twlist 20,100,300 --out ${OUT}/ctrl_wca085_matched_N500
$BIN run --model WCA --N 1000 --phi 0.85 --Tg 0.0353 --Ns 8  --Nc 6 --eq 1000 --harv 500 --tincage 30 --taumsd 20 --dt 0.01 --dteq 0.003 --tauT 1.0 --Tlist 0.001 --twlist 20,100,300 --dump_raw --out ${OUT}/ctrl_wca085_matched_N1000
$BIN run --model WCA --N 2000 --phi 0.85 --Tg 0.0353 --Ns 6  --Nc 6 --eq 1000 --harv 500 --tincage 30 --taumsd 20 --dt 0.01 --dteq 0.003 --tauT 1.0 --Tlist 0.001 --twlist 20,100,300 --out ${OUT}/ctrl_wca085_matched_N2000

echo "=== [R3] Matched Long-tw Aging & High-Nc Convergence Checks ==="
$BIN run --model IPL12 --N 1000 --rho 1.0 --Tg 0.070 --Ns 6 --Nc 6 --eq 1000 --harv 400 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.0001 --twlist 20,100,400 --out ${OUT}/aging_matched_ipl_Tg0070_N1000
$BIN run --model IPL12 --N 2000 --rho 1.0 --Tg 0.070 --Ns 8 --Nc 12 --eq 1000 --harv 400 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.001,0.0001 --twlist 20,40 --stepwise --out ${OUT}/fss_highNc_ipl_Tg0070_N2000

echo "=== [B2] Dense WCA Control (away from jamming): phi=1.10 Tg=0.46 N=1000 ==="
$BIN run --model WCA --N 1000 --phi 1.10 --Tg 0.46 --Ns 12 --Nc 6 --eq 800 --harv 400 --tincage 15 --taumsd 12 --dt 0.004 --dteq 0.002 --tauT 1.0 --Tlist 0.05,0.0005 --twlist 20,40 --stepwise --out ${OUT}/ctrl_wca110_N1000

echo "=== [B3] Long-tw Aging Test: IPL12 Tg=0.070 N=1000 up to tw=1600 ==="
$BIN run --model IPL12 --N 1000 --rho 1.0 --Tg 0.070 --Ns 10 --Nc 6 --eq 1000 --harv 500 --tincage 25 --taumsd 20 --dt 0.01 --tauT 1.0 --Tlist 0.0001 --twlist 20,100,400,1600 --out ${OUT}/aging_ipl_Tg0070_T00001_N1000

echo "=== [B4] Deeper Annealing Path: IPL12 Tg=0.062 N=1000 ==="
$BIN run --model IPL12 --N 1000 --rho 1.0 --Tg 0.062 --Ns 10 --Nc 6 --eq 1200 --harv 500 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.001,0.0001 --twlist 20,40 --stepwise --out ${OUT}/deep_matched_ipl_Tg0062_N1000
$BIN run --model IPL12 --N 1000 --rho 1.0 --Tg 0.062 --Ns 16 --Nc 6 --eq 1600 --harv 800 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.03,0.001,0.0001 --twlist 20,40 --stepwise --out ${OUT}/deep_ipl_Tg0062_N1000

echo "=== [B5] Protocol / Timestep / Thermostat Convergence (IPL12 N=500 Tg=0.070) ==="
$BIN run --model IPL12 --N 500 --rho 1.0 --Tg 0.070 --Ns 16 --Nc 6 --eq 900 --harv 450 --tincage 25 --taumsd 15 --dt 0.01 --tauT 1.0 --Tlist 0.001,0.0001 --twlist 20,40 --out ${OUT}/conv_ipl_direct_N500
$BIN run --model IPL12 --N 500 --rho 1.0 --Tg 0.070 --Ns 16 --Nc 6 --eq 900 --harv 450 --tincage 25 --taumsd 15 --dt 0.005 --tauT 1.0 --Tlist 0.001,0.0001 --twlist 20,40 --stepwise --out ${OUT}/conv_ipl_dt0005_N500
$BIN run --model IPL12 --N 500 --rho 1.0 --Tg 0.070 --Ns 16 --Nc 6 --eq 900 --harv 450 --tincage 25 --taumsd 15 --dt 0.01 --tauT 10.0 --thermo berendsen --Tlist 0.001,0.0001 --twlist 40,100 --stepwise --out ${OUT}/conv_ipl_berendsen_N500

echo "=== [B6] Force-Balance Audit, Correlated-Cluster Benchmark, and Master Analysis ==="
python3 "${BASE}/scripts/cluster_correlation_benchmark.py"
python3 "${BASE}/scripts/spectral_and_sensitivity_check.py"
python3 "${BASE}/scripts/analyze_all.py"
python3 "${BASE}/scripts/print_tables.py"

echo "=== FULL CAMPAIGN COMPLETE ==="
