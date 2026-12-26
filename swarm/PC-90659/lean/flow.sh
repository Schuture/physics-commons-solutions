#!/usr/bin/env bash
# Standalone checks of graph ranks and exponents (D4)-(D6), (W18) and W6, requiring just Lean and mathlib.
set -euo pipefail
mkdir -p .tmp/lean
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
mods=(FlowRank FlowCut FlowPower FlowMinority MinorityBands)
lean --version
bash submission/lean/run.sh "${mods[@]}"
for target in edge_rank deletion_bound open_word closed_word split_word two_circles broad_open broad_closed broad_prescribed broad_pair; do
  grep -Fqx "'Pressure.Flow.Graph.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{FlowRank,FlowCut,FlowPower,FlowMinority}.log
done
for target in monotonicity floor_identity wick_losses triangular hard_margins soft_margins; do
  grep -Fqx "'Pressure.Minority.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" .tmp/lean/MinorityBands.log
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
