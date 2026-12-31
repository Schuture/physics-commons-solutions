#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
BIN="${BIN:-$DIR/wuyang5d}"
OUT="${OUT:-$DIR/data}"
mkdir -p "$OUT"
if [ ! -x "$BIN" ]; then
  gcc -O3 -fopenmp "$DIR/wuyang5d.c" -o "$BIN" -lm
fi

run() {
  local name="$1"; shift
  echo "[$(date -u +%H:%M:%S)] START $name"
  "$BIN" fission3d_rel "$@" > "$OUT/fiss_rel_${name}.csv"
  echo "[$(date -u +%H:%M:%S)] DONE  $name : $(head -n 1 "$OUT/fiss_rel_${name}.csv") | $(tail -n 1 "$OUT/fiss_rel_${name}.csv")"
}

# Relaxed-midpoint 3+1D dynamical fission threshold scan vs finite-ell static barrier
# beta=1.0, ell=6.0 (Nxy=36, Nh=12, a=0.5)
for vk in 0.25 0.30 0.325 0.35 0.40 0.50; do
  run "b1_l6_vk${vk}" 1.0 36 12 0.5 "$vk" 0.1 400 250
done
# Time-step and lattice-spacing convergence checks at beta=1.0, ell=6.0
run "b1_l6_vk0.35_dt005" 1.0 36 12 0.5      0.35 0.05 800 250
run "b1_l6_vk0.30_a033"  1.0 54 18 0.333333 0.30 0.1  600 350
run "b1_l6_vk0.35_a033"  1.0 54 18 0.333333 0.35 0.1  600 350

# beta=1.0, ell=8.0 (Nxy=40, Nh=16, a=0.5)
for vk in 0.35 0.375 0.40 0.45 0.50; do
  run "b1_l8_vk${vk}" 1.0 40 16 0.5 "$vk" 0.1 450 250
done

# beta=1.0, ell=12.0 (Nxy=48, Nh=24, a=0.5)
for vk in 0.40 0.425 0.45 0.50; do
  run "b1_l12_vk${vk}" 1.0 48 24 0.5 "$vk" 0.1 600 250
done

# BPS control: beta=0.0, ell=6.0 (Nxy=36, Nh=12, a=0.5)
for vk in 0.05 0.10 0.15 0.25; do
  run "b0_l6_vk${vk}" 0.0 36 12 0.5 "$vk" 0.1 520 250
done

echo "FISSION3D_REL COMPLETE"
