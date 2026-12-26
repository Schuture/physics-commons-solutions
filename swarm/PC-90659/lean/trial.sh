#!/usr/bin/env bash
# Algebraic checks on (U3)-(U6), (U21)-(U22), (U38), (U40) and (S7).
set -euo pipefail
mkdir -p .tmp/lean
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
mods=(Squeeze Overlap Transition ExchangeSwap FourSectors PriceLimit)
lean --version
bash submission/lean/run.sh "${mods[@]}"
for target in riccati scalar_trace covariance anomalous_entry overlap_two transition_even swap_exchange crossing_bound signed_reduction price_obstruction tied_obstruction limit_equalities; do
  grep -Fqx "'Trial.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{Squeeze,Overlap,Transition,ExchangeSwap,FourSectors,PriceLimit}.log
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
