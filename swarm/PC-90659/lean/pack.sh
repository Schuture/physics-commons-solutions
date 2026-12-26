#!/usr/bin/env bash
# Local packing bound (P6b). Run after moment.sh for NormalForm.
set -euo pipefail
mkdir -p .tmp/lean
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
mods=(PackWeight)
lean --version
bash submission/lean/run.sh "${mods[@]}"
for target in local_packing; do
  grep -Fqx "'MatrixMoment.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/PackWeight.log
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
