#!/usr/bin/env bash
# Run from the task root. No builds in shared trees.
set -euo pipefail
export TMPDIR="${PWD}/.tmp"
mkdir -p .tmp/lean
cp files/gmb/challenge/{Jellium,JelliumGMB}.lean files/gmb/Solution.lean .tmp/lean/
cd .tmp/lean
export LEAN_PATH="$PWD"
for p in "${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"/*/.lake/build/lib/lean; do export LEAN_PATH="$LEAN_PATH:$p"; done
lean --version
for p in Jellium JelliumGMB Solution; do
  echo "Building $p"
  lean -j2 -s65536 -DmaxHeartbeats=4000000 -Dlinter.all=false -o "$p.olean" "$p.lean" > "$p.log" 2>&1 || { tail -100 "$p.log"; exit 1; }
  echo "Built $p"
done
