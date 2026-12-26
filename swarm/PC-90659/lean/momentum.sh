#!/usr/bin/env bash
# After profile.sh. Check the combined six-dimensional polarization (F).
set -euo pipefail
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
sha256sum -c submission/lean/seed.sha256
for m in SliceProfile LogCoefficient; do
  test -s ".tmp/lean/$m.olean"
  cmp "submission/lean/$m.lean" ".tmp/lean/$m.lean"
done
mods=(Azimuth PolarSlice SignedPair MomentumPair MomentumLimit)
bash submission/lean/run.sh "${mods[@]}"
for target in Insertion.az_avg Insertion.signed_polar Insertion.cross_eq Insertion.row_integrable Insertion.momentum_eq momentum_real momentum_profile momentum_energy_bound momentum_energy_limit sharp_of_momentum_comparison; do
  grep -Fqx "'Jellium.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{Azimuth,PolarSlice,SignedPair,MomentumPair,MomentumLimit}.log
done
echo 'Axiom checks passed. sharp_of_momentum_comparison assumes PhysicalComparison momentumP.'
cd .tmp/lean
export LEAN_PATH="$PWD"
for p in "$MATH_PACKAGES"/*/.lake/build/lib/lean; do
  export LEAN_PATH="$LEAN_PATH:$p"
done
for m in "${mods[@]}"; do
  leanchecker -v "$m"
  echo "Replayed $m"
done
