#!/usr/bin/env bash
# Matrix Gaussian moment inequality (U12) from the Euclidean density.
set -euo pipefail
mkdir -p .tmp/lean
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
mods=(TraceYoung NormalForm GaussianMoment RectMoment)
lean --version
bash submission/lean/run.sh "${mods[@]}"
for target in compare young contraction_sum weighted ibp trace_ibp gaussian_moment rectangular; do
  grep -Fqx "'MatrixMoment.$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{TraceYoung,NormalForm,GaussianMoment,RectMoment}.log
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
