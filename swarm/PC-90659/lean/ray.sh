#!/usr/bin/env bash
# Cancellation in the radial integral for (U35).
set -euo pipefail
mkdir -p .tmp/lean
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
mods=(RayGeometry RayCancel)
lean --version
bash submission/lean/run.sh "${mods[@]}"
for target in flat_cancel shift_cancellation; do
  grep -Fqx "'Jellium.Ray.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/RayCancel.log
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
