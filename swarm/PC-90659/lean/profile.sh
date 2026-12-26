#!/usr/bin/env bash
# After sharp.sh. Check the actual angular formula (K), its weighted
# approximation and the asymptotic of the combined functional.
set -euo pipefail
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
sha256sum -c submission/lean/seed.sha256
for m in SharpTransfer RingSharp Insertion; do
  test -s ".tmp/lean/$m.olean"
  cmp "submission/lean/$m.lean" ".tmp/lean/$m.lean"
done
mods=(LongProfile SliceEdge SliceMajorant SliceProfile LogCoefficient)
bash submission/lean/run.sh "${mods[@]}"
for target in Insertion.combined_profile combined_energy_bound combined_energy_limit sharp_of_physical_bound; do
  grep -Fqx "'Jellium.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{SliceProfile,LogCoefficient}.log
done
echo 'Axiom checks passed. sharp_of_physical_bound assumes PhysicalComparison polarization.'
cd .tmp/lean
export LEAN_PATH="$PWD"
for p in "$MATH_PACKAGES"/*/.lake/build/lib/lean; do
  export LEAN_PATH="$LEAN_PATH:$p"
done
for m in "${mods[@]}"; do
  leanchecker -v "$m"
  echo "Replayed $m"
done
