#!/usr/bin/env bash
# Standalone check of (P31), requiring just Lean and mathlib.
set -euo pipefail
mkdir -p .tmp/lean
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
mods=(SchurUnitary ScalarLog LogDet)
lean --version
bash submission/lean/run.sh "${mods[@]}"
for target in schur_unitary scalar_perturb log_det_upper det_upper; do
  grep -Fqx "'Pressure.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{SchurUnitary,ScalarLog,LogDet}.log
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
