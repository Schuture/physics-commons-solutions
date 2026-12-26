#!/usr/bin/env bash
# Run after shift.sh for the finite trace lemmas.
set -euo pipefail
mkdir -p .tmp/lean
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
mods=(LaplaceKernel DampTransform CutTail FourierCut MaxWord MixedTrace SpinProduct)
lean --version
bash submission/lean/run.sh "${mods[@]}"
for target in SpinCut.{cauchy_average,ink_mass,damp_family,frame_sum,clipped_hat,gate_zero,gate_pos,gate_error,simultaneous,transform_strip,spin_cut} Pressure.{max_word,alt_trace,mixed_trace}; do
  grep -Fqx "'$target' depends on axioms: [propext, Classical.choice, Quot.sound]" \
    .tmp/lean/{LaplaceKernel,DampTransform,CutTail,FourierCut,MaxWord,MixedTrace,SpinProduct}.log
done
echo 'Axiom checks passed. spin_cut assumes integrability, a one-step sandwich, an even positive length, a frame and the scalar smallness inequality.'
cd .tmp/lean
export LEAN_PATH="$PWD"
for p in "$MATH_PACKAGES"/*/.lake/build/lib/lean; do
  export LEAN_PATH="$LEAN_PATH:$p"
done
for m in "${mods[@]}"; do
  leanchecker -v "$m"
  echo "Replayed $m"
done
