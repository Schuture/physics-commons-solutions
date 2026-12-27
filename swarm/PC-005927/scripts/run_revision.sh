#!/usr/bin/env bash
# Reproduce all revision simulations for PC-005927 (2 cores max, two 1-thread workers in parallel):
#   1) 1D3V beam ablations + matched no-beam (u_beam_i=0) controls + b0 extended to t=4000
#   2) 1D3V no-shear control for beta_e_seed=0.02 shear ablation
#   3) 2D3V TSC beam ablations extended to t=2400 (b0 to t=4000) + matched no-beam control
#   4) Extended 1D3V (tau=2.5-3.0) and 2D3V (tau=2.0) shear-driven non-saturation checks
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

DIR="$(cd "$(dirname "$0")/.." && pwd)"
BASE="${1:-$DIR/../.tmp/rev}"
BIN="$DIR/pic2d_fast"
B1="$BASE/exp1_ext"
BS="$BASE/exp2_1d"
B2="$BASE/exp3_2d"
mkdir -p "$B1" "$BS" "$B2"

if [[ ! -x "$BIN" ]]; then
  g++ -O3 -march=native -fopenmp -std=c++17 "$DIR/pic2d_fast.cpp" -o "$BIN"
fi

echo "=== 1. 1D3V beam ablations + matched no-beam controls ==="
(
  $BIN --Nx 128 --Ny 1 --Lx 64 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.15 --shear_mode 0 \
    --beta_e_seed 0 --k_seed_de 0.30 --ppc 512 --order 2 --t_end 2000 --diag_dt 20 --spec_dt 50 \
    --out "$B1/1d_m25_b0" > "$B1/1d_m25_b0.log" 2>&1
  $BIN --Nx 128 --Ny 1 --Lx 64 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.15 --shear_mode 0 \
    --beta_e_seed 0 --k_seed_de 0.30 --ppc 512 --order 2 --t_end 4000 --diag_dt 25 --spec_dt 50 \
    --out "$B1/1d_m25_b0_t4000" > "$B1/1d_m25_b0_t4000.log" 2>&1
  for b in 1e-3 3e-3 1e-2; do
    $BIN --Nx 128 --Ny 1 --Lx 64 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.15 --shear_mode 0 \
      --beta_e_seed $b --k_seed_de 0.30 --ppc 512 --order 2 --t_end 2000 --diag_dt 20 --spec_dt 50 \
      --out "$B1/1d_m25_b$b" > "$B1/1d_m25_b$b.log" 2>&1
  done
) &
P1=$!
(
  for b in 0 1e-4 3e-4 1e-3 3e-3 1e-2; do
    $BIN --Nx 128 --Ny 1 --Lx 64 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.0 --shear_mode 0 \
      --beta_e_seed $b --k_seed_de 0.30 --ppc 512 --order 2 --t_end 2000 --diag_dt 20 --spec_dt 50 \
      --out "$B1/ctrl_1d_m25_b$b" > "$B1/ctrl_1d_m25_b$b.log" 2>&1
  done
  $BIN --Nx 128 --Ny 1 --Lx 64 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.0 --shear_mode 0 \
    --beta_e_seed 1e-2 --k_seed_de 0.60 --ppc 512 --order 2 --t_end 2000 --diag_dt 20 --spec_dt 50 \
    --out "$B1/ctrl_1d_m25_ks0.6_b1e-2" > "$B1/ctrl_1d_m25_ks0.6_b1e-2.log" 2>&1
  $BIN --Nx 128 --Ny 1 --Lx 64 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.0 --shear_mode 0 \
    --beta_e_seed 1e-2 --k_seed_de 1.20 --ppc 512 --order 2 --t_end 2000 --diag_dt 20 --spec_dt 50 \
    --out "$B1/ctrl_1d_m25_ks1.2_b1e-2" > "$B1/ctrl_1d_m25_ks1.2_b1e-2.log" 2>&1
  $BIN --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.0 --shear_mode 0 \
    --beta_e_seed 0.02 --k_seed_de 0.30 --ppc 256 --order 2 --t_end 1600 --diag_dt 16 --spec_dt 64 \
    --out "$B1/ctrl_1d_shear_seed0.02" > "$B1/ctrl_1d_shear_seed0.02.log" 2>&1
) &
P2=$!
wait $P1 $P2

echo "=== 2. 2D3V TSC beam ablations extended (t=2400, b0 to t=4000) + no-beam control ==="
(
  $BIN --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.15 --shear_mode 0 \
    --beta_e_seed 0 --k_seed_de 0.30 --seed_1d 0 --ppc 48 --order 2 --t_end 4000 --diag_dt 25 --spec_dt 50 \
    --out "$B2/ab2d_m25_b0_t4000" > "$B2/ab2d_m25_b0_t4000.log" 2>&1
  $BIN --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.15 --shear_mode 0 \
    --beta_e_seed 3e-3 --k_seed_de 0.30 --seed_1d 0 --ppc 48 --order 2 --t_end 2400 --diag_dt 20 --spec_dt 40 \
    --out "$B2/ab2d_m25_b3e-3" > "$B2/ab2d_m25_b3e-3.log" 2>&1
) &
P1=$!
(
  $BIN --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.15 --shear_mode 0 \
    --beta_e_seed 1e-2 --k_seed_de 0.30 --seed_1d 0 --ppc 48 --order 2 --t_end 2400 --diag_dt 20 --spec_dt 40 \
    --out "$B2/ab2d_m25_b1e-2" > "$B2/ab2d_m25_b1e-2.log" 2>&1
  $BIN --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.0 --shear_mode 0 \
    --beta_e_seed 1e-2 --k_seed_de 0.30 --seed_1d 0 --ppc 48 --order 2 --t_end 2400 --diag_dt 20 --spec_dt 40 \
    --out "$B2/ctrl2d_m25_b1e-2" > "$B2/ctrl2d_m25_b1e-2.log" 2>&1
) &
P2=$!
wait $P1 $P2

echo "=== 3. Extended shear-driven saturation checks (1D tau=2.5-3.0, 2D tau=2.0) ==="
(
  $BIN --Nx 64 --Ny 1 --Lx 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 \
    --ppc 256 --order 2 --t_end 2400 --diag_dt 16 --spec_dt 40 \
    --out "$BS/ei1d_m25_S0.5_Ldi8_tau3" > "$BS/ei1d_m25_S0.5_Ldi8_tau3.log" 2>&1
  $BIN --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 \
    --ppc 256 --order 2 --t_end 4800 --diag_dt 32 --spec_dt 80 \
    --out "$BS/ei1d_m25_S0.5_Ldi16_tau3" > "$BS/ei1d_m25_S0.5_Ldi16_tau3.log" 2>&1
  for S in 0.15 0.25 0.35 0.75 1.0 1.5; do
    $BIN --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 $S \
      --ppc 256 --order 2 --t_end 4000 --diag_dt 32 --spec_dt 80 \
      --out "$BS/ei1d_m25_S${S}_Ldi16_tau2.5" > "$BS/ei1d_m25_S${S}_Ldi16_tau2.5.log" 2>&1
  done
  $BIN --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 \
    --ppc 48 --order 2 --t_end 1600 --diag_dt 16 --spec_dt 40 --dump_fields 1 \
    --out "$B2/ei2d_m25_Ldi8_S0.5_tau2" > "$B2/ei2d_m25_Ldi8_S0.5_tau2.log" 2>&1
) &
P1=$!
(
  $BIN --Nx 48 --Ny 48 --Lx 40 --Ly 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 1.0 \
    --ppc 48 --order 2 --t_end 1600 --diag_dt 16 --spec_dt 40 --dump_fields 1 \
    --out "$B2/ei2d_m25_Ldi8_S1.0_tau2" > "$B2/ei2d_m25_Ldi8_S1.0_tau2.log" 2>&1
) &
P2=$!
wait $P1 $P2

echo "=== 4. Extra checks: finite-pulse 1D shear saturation + seed=99991 1D control check ==="
BP="$BASE/exp_pulse"; B2S="$BASE/exp_seed2"
mkdir -p "$BP" "$B2S"
(
  $BIN --Nx 64 --Ny 1 --Lx 40 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 --zero_force_after_t 400 \
    --ppc 256 --order 2 --t_end 1600 --diag_dt 16 --spec_dt 40 --out "$BP/pulse_1d_Ldi8_S0.5" > "$BP/pulse_1d_Ldi8_S0.5.log" 2>&1
  $BIN --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 --zero_force_after_t 800 \
    --ppc 256 --order 2 --t_end 3200 --diag_dt 32 --spec_dt 80 --out "$BP/pulse_1d_Ldi16_S0.5" > "$BP/pulse_1d_Ldi16_S0.5.log" 2>&1
  $BIN --Nx 256 --Ny 1 --Lx 160 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.5 --zero_force_after_t 1600 \
    --ppc 128 --order 2 --t_end 6400 --diag_dt 64 --spec_dt 160 --out "$BP/pulse_1d_Ldi32_S0.5" > "$BP/pulse_1d_Ldi32_S0.5.log" 2>&1
  $BIN --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 0.25 --zero_force_after_t 800 \
    --ppc 256 --order 2 --t_end 3200 --diag_dt 32 --spec_dt 80 --out "$BP/pulse_1d_Ldi16_S0.25" > "$BP/pulse_1d_Ldi16_S0.25.log" 2>&1
  $BIN --Nx 128 --Ny 1 --Lx 80 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --S0 1.0 --zero_force_after_t 800 \
    --ppc 256 --order 2 --t_end 3200 --diag_dt 32 --spec_dt 80 --out "$BP/pulse_1d_Ldi16_S1.0" > "$BP/pulse_1d_Ldi16_S1.0.log" 2>&1
) &
P1=$!
(
  for b in 3e-3 1e-2; do
    $BIN --Nx 128 --Ny 1 --Lx 64 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.15 --shear_mode 0 \
      --beta_e_seed $b --k_seed_de 0.30 --ppc 512 --order 2 --seed 99991 --t_end 1000 --diag_dt 20 --spec_dt 50 \
      --out "$B2S/1d_m25_b${b}_s2" > "$B2S/1d_m25_b${b}_s2.log" 2>&1
    $BIN --Nx 128 --Ny 1 --Lx 64 --mi_me 25 --vthe 0.25 --Ti_Te 1.0 --u_beam_i 0.0 --shear_mode 0 \
      --beta_e_seed $b --k_seed_de 0.30 --ppc 512 --order 2 --seed 99991 --t_end 1000 --diag_dt 20 --spec_dt 50 \
      --out "$B2S/ctrl_1d_m25_b${b}_s2" > "$B2S/ctrl_1d_m25_b${b}_s2.log" 2>&1
  done
) &
P2=$!
wait $P1 $P2
echo "ALL REVISION RUNS DONE"
