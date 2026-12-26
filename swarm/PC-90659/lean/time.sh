#!/usr/bin/env bash
# Standalone check of the discrete time sums, requiring just Lean and mathlib.
set -euo pipefail
mkdir -p .tmp/lean
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
mods=(Matsubara HighLoop BubbleUpper)
lean --version
bash submission/lean/run.sh "${mods[@]}"
for target in time_average bubble bubble_static double_average high_loop_sum high_loop_exp bubble_upper; do
  grep -Fqx "'Pressure.Time.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{Matsubara,HighLoop,BubbleUpper}.log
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
