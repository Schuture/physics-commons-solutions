#!/usr/bin/env bash
# Standalone checks for the tensor groupings (P10) and (P11), Wick identities in D1 and P3, requiring just Lean and mathlib.
set -euo pipefail
mkdir -p .tmp/lean
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
mods=(Grouping PathTwo PathThree WickDiagonal WickRoots)
lean --version
bash submission/lean/run.sh "${mods[@]}"
for target in block_hs path2_bound path2_mixed path3_bound; do
  grep -Fqx "'Pressure.Paths.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{Grouping,PathTwo,PathThree}.log
done
for target in Data.adjacent Data.reference Data.corner_factor Data.corner_bound collapse product_collapse; do
  grep -Fqx "'Pressure.Wick.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{WickDiagonal,WickRoots}.log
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
