#!/usr/bin/env bash
# After momentum.sh. Polarized endpoint and order of limits (S5)-(S6).
set -euo pipefail
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
sha256sum -c submission/lean/seed.sha256
for m in MomentumLimit; do
  test -s ".tmp/lean/$m.olean"
  cmp "submission/lean/$m.lean" ".tmp/lean/$m.lean"
done
mods=(OneSpin SpinJump)
bash submission/lean/run.sh "${mods[@]}"
for target in ring_scale ins_scale direct_limit direct_exclusion endpoint_bound endpoint_limit excludes_enhanced minority_limit direct_jump coefficient_jump differs cube_root; do
  grep -Fqx "'Jellium.OneSpin.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{OneSpin,SpinJump}.log
done
echo 'Axiom checks passed. Polarized comparison functional and coefficient jump.'
cd .tmp/lean
export LEAN_PATH="$PWD"
for p in "$MATH_PACKAGES"/*/.lake/build/lib/lean; do
  export LEAN_PATH="$LEAN_PATH:$p"
done
for m in "${mods[@]}"; do
  leanchecker -v "$m"
  echo "Replayed $m"
done
