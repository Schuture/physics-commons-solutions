#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
BIN=./work/PC-003243/hd_shear
OUT=./work/PC-003243/runs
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

# Campaign A: phi_g=0.820 -> phi=0.820 (entropic yielding)
run_one A_0820_0820   64 0.820 0.820 20 8 18 0.008 40000 2500 1000 1001
run_one A_0820_0820  128 0.820 0.820 16 8 18 0.008 40000 2500 1000 1002
run_one A_0820_0820  256 0.820 0.820 12 6 18 0.008 40000 2500 1000 1003
run_one A_0820_0820  512 0.820 0.820 10 6 18 0.008 40000 2500 1000 1004
run_one A_0820_0820 1024 0.820 0.820  6 6 18 0.008 40000 2500 1000 1005
run_one A_0820_0820 2048 0.820 0.820  4 4 18 0.008 40000 2500 1000 1006
echo "=== CAMPAIGN A COMPLETE at $(date) ==="
