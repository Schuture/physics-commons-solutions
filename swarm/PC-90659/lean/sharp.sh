#!/usr/bin/env bash
# At the root after check_all.sh. Check the ring and insertion theorems
# and the conditional implication for the Hamiltonian, then replay them.
set -euo pipefail
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
sha256sum -c submission/lean/seed.sha256
for file in RingBound Jellium JelliumGMB Solution; do
    test -s ".tmp/lean/$file.olean"
done
cmp files/gmb/Solution.lean .tmp/lean/Solution.lean
cmp submission/lean/RingBound.lean .tmp/lean/RingBound.lean
mods=(SharpStatement RingMoment RingEdge RingPoint RingSharp InsertionMoment RadialInsertion Insertion SharpTransfer)
bash submission/lean/run.sh "${mods[@]}"
for target in Jellium.RingSharp.direct_ring_sharp Jellium.Insertion.insertion_estimate \
              Jellium.comparison_asymptotic Jellium.sharp_of_comparison; do
  grep -Fqx "'$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{RingSharp,Insertion,SharpTransfer}.log
done
echo 'Axiom checks passed. sharp_of_comparison is conditional.'
cd .tmp/lean
export LEAN_PATH="$PWD"
for p in "$MATH_PACKAGES"/*/.lake/build/lib/lean; do
  export LEAN_PATH="$LEAN_PATH:$p"
done
for m in "${mods[@]}"; do
  leanchecker -v "$m"
  echo "Replayed $m"
done

