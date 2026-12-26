#!/usr/bin/env bash
# Run at the workspace root, after prepare.sh. Arguments are module names.
set -euo pipefail
export TMPDIR="$PWD/.tmp"
for name in "$@"; do
 if [ -f "submission/lean/$name.lean" ]; then cp "submission/lean/$name.lean" .tmp/lean/; fi
done
cd .tmp/lean
export LEAN_PATH="$PWD"
for p in "${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"/*/.lake/build/lib/lean; do export LEAN_PATH="$LEAN_PATH:$p"; done
for name in "$@"; do
  echo "Checking $name"
  lean -j${LEAN_NUM_THREADS:-2} -s65536 -DmaxHeartbeats=4000000 -Dlinter.all=false -o "$name.olean" "$name.lean" > "$name.log" 2>&1 || { head -100 "$name.log"; exit 1; }
  cat "$name.log"
  echo "Checked $name"
done
