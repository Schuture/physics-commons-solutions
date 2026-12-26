#!/usr/bin/env bash
# Schur perturbation and conditional pressure bound, run after matrix.sh.
set -euo pipefail
mkdir -p .tmp/lean
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
mods=(SchurTransfer Displacement EntropyCost)
lean --version
bash submission/lean/run.sh "${mods[@]}"
for target in Block.triangular Block.comp_det Block.trace_sq Block.varied Block.left_update Block.right_update Block.comp_update Block.displacement Block.schur_displacement Cost.pressure_bound; do
  grep -Fqx "'Pressure.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{SchurTransfer,Displacement,EntropyCost}.log
done
echo 'Axiom checks passed.'
cd .tmp/lean
export LEAN_PATH="$PWD"
for p in "$MATH_PACKAGES"/*/.lake/build/lib/lean; do
  export LEAN_PATH="$LEAN_PATH:$p"
done
for m in "${mods[@]}"; do
  leanchecker -v "$m"
  echo "Replayed $m"
done
