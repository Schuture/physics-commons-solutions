#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
BIN="${BIN:-./hd_shear}"
OUT="${OUT:-./runs}"
mkdir -p "$OUT"

run_one() {
  local camp="$1" N="$2" phi_g="$3" phi="$4" ns="$5" nc="$6" nsteps="$7" dg="$8" eq="$9" tw="${10}" samp="${11}" seed="${12}"
  local pfx="${OUT}/${camp}_N${N}_s${seed}"
  if [[ -f "${pfx}.sum" ]]; then
    echo "SKIP existing ${pfx}.sum"
    return 0
  fi
  echo "=== START ${camp} N=${N} phi_g=${phi_g} phi=${phi} ns=${ns} nc=${nc} nsteps=${nsteps} dg=${dg} eq=${eq} tw=${tw} samp=${samp} seed=${seed} at $(date) ==="
  "$BIN" --mode shear \
    --N "$N" --phi_g "$phi_g" --phi "$phi" \
    --eq_sweeps "$eq" --n_samples "$ns" --n_clones "$nc" \
    --n_steps "$nsteps" --dgamma "$dg" \
    --tw_sweeps "$tw" --samp_sweeps "$samp" --samp_every 25 \
    --dg_sub 0.002 --seed "$seed" --verbose \
    --out "${pfx}.sum" --out_samp "${pfx}.samp" \
    --out_pairs "${pfx}.pairs" --out_corr "${pfx}.corr" \
    --out_chist "${pfx}.chist"
  echo "=== DONE ${pfx} at $(date) ==="
}

# Campaign C: Second parent density phi_g=0.805 -> phi=0.818 (shallower annealing, yielding)
run_one C_0805_0818  64 0.805 0.818 14 6 18 0.008 40000 2500 1000 3001
run_one C_0805_0818 128 0.805 0.818 12 6 18 0.008 40000 2500 1000 3002
run_one C_0805_0818 256 0.805 0.818  8 6 18 0.008 40000 2500 1000 3003
run_one C_0805_0818 512 0.805 0.818  6 6 18 0.008 40000 2500 1000 3004

# Convergence suite at N=128, phi_g=0.820 -> phi=0.820
run_one CONV_tw1250        128 0.820 0.820 10 6 18 0.008  40000  1250  500 4001
run_one CONV_tw2500        128 0.820 0.820 10 6 18 0.008  40000  2500 1000 4001
run_one CONV_tw7500        128 0.820 0.820  8 6 18 0.008  40000  7500 3000 4001
run_one CONV_tw7500        128 0.820 0.820  8 6 18 0.008  40000  7500 3000 4002
run_one CONV_tw15000_s1000 128 0.820 0.820  8 6 18 0.008  40000 15000 1000 4001
run_one CONV_tw15000       128 0.820 0.820  5 5 18 0.008  40000 15000 6000 4001
run_one CONV_tw15000       128 0.820 0.820  7 5 18 0.008  40000 15000 6000 4002
run_one CONV_dg016         128 0.820 0.820 10 6  9 0.016  40000  2500 1000 4001
run_one CONV_dg004         128 0.820 0.820 10 6 36 0.004  40000  2500 1000 4001
run_one CONV_eq10k         128 0.820 0.820 10 6 18 0.008  10000  2500 1000 4001
run_one CONV_eq160k        128 0.820 0.820 10 6 18 0.008 160000  2500 1000 4001
run_one CONV_nc12          128 0.820 0.820  8 12 18 0.008 40000  2500 1000 4001

# Extended waiting-time x system-size suite: Campaign A (phi_g=0.820 -> phi=0.820)
run_one CONV_tw7500        256 0.820 0.820  8 6 18 0.008  40000  7500 3000 4201
run_one CONV_tw15000       256 0.820 0.820  6 5 18 0.008  40000 15000 6000 4202
run_one CONV_tw7500        512 0.820 0.820  5 5 18 0.008  40000  7500 3000 4301
run_one CONV_tw15000       512 0.820 0.820  4 4 18 0.008  40000 15000 6000 4302
run_one CONV_tw7500       1024 0.820 0.820  3 4 18 0.008  40000  7500 3000 4401

# Extended waiting-time x system-size suite: Campaign B (phi_g=0.820 -> phi=0.835)
run_one CONVB_tw1250       128 0.820 0.835 10 6 20 0.008  40000  1250  500 4101
run_one CONVB_tw7500       128 0.820 0.835 10 6 20 0.008  40000  7500 3000 4101
run_one CONVB_tw15000      128 0.820 0.835  8 5 20 0.008  40000 15000 6000 4101
run_one CONVB_tw7500       256 0.820 0.835  6 6 20 0.008  40000  7500 3000 4211
run_one CONVB_tw15000      256 0.820 0.835  5 5 20 0.008  40000 15000 6000 4212
run_one CONVB_tw7500       512 0.820 0.835  5 5 20 0.008  40000  7500 3000 4311
run_one CONVB_tw15000      512 0.820 0.835  4 4 20 0.008  40000 15000 6000 4312
run_one CONVB_tw7500      1024 0.820 0.835  3 4 20 0.008  40000  7500 3000 4411

# Reversibility checks (shear to gamma0, unload to 0)
echo "=== REVERSIBILITY A (0.820->0.820) ==="
"$BIN" --mode reversibility --N 128 --phi_g 0.820 --phi 0.820 --eq_sweeps 40000 --n_samples 6 --tw_sweeps 1500 --dgamma 0.008 --dg_sub 0.002 --rev_gammas 0.024,0.048,0.064,0.080,0.104,0.136 --seed 5001 > "${OUT}/rev_A_N128.dat"
echo "=== REVERSIBILITY B (0.820->0.835) ==="
"$BIN" --mode reversibility --N 128 --phi_g 0.820 --phi 0.835 --eq_sweeps 40000 --n_samples 6 --tw_sweeps 1500 --dgamma 0.008 --dg_sub 0.002 --rev_gammas 0.024,0.048,0.064,0.080,0.104,0.136 --seed 5002 > "${OUT}/rev_B_N128.dat"
echo "=== CAMPAIGN C + CONVERGENCE + REVERSIBILITY COMPLETE at $(date) ==="
