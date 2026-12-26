#!/usr/bin/env bash
# Run after matrix.sh for the matrix helper lemmas.
set -euo pipefail
mkdir -p .tmp/lean
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
mods=(ReflectTrace ShiftedTrace IndependentTrace GaussianTransfer PolynomialShift)
lean --version
bash submission/lean/run.sh "${mods[@]}"
for target in cyclic_contractions shifted_trace skew_step avg_trace bounded_sequence translate_mean tilted_subgaussian polynomial_step subgaussian_of_polynomial; do
  grep -Fqx "'Pressure.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{ReflectTrace,ShiftedTrace,IndependentTrace,GaussianTransfer,PolynomialShift}.log
done
echo 'Axiom checks passed. subgaussian_of_polynomial assumes the one-step coefficient bounds.'
cd .tmp/lean
export LEAN_PATH="$PWD"
for p in "$MATH_PACKAGES"/*/.lake/build/lib/lean; do
  export LEAN_PATH="$LEAN_PATH:$p"
done
for m in "${mods[@]}"; do
  leanchecker -v "$m"
  echo "Replayed $m"
done
