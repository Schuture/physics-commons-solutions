#!/usr/bin/env bash
# Optional replay of the prior PC-3620 input. Run in the workspace root.
# Expects Lean 4.35.0 and the matching Mathlib already built on LEAN_PATH.
set -euo pipefail
root="$(pwd)"
mkdir -p "$root/.tmp"
export TMPDIR="$root/.tmp"
d="$(mktemp -d "$TMPDIR/lean-replay-XXXXXXXX")"
trap 'rm -rf -- "$d"' EXIT
if [ "$#" -ge 1 ]; then
    cp "$1" "$d/Solution.lean"
else
    curl --fail --location --silent --show-error 'https://raw.githubusercontent.com/maxkrut/physics-commons-pc-3620/abc83be31eb6169f7dbd7b666506ee64c40a0257/submission/Solution.lean' -o "$d/Solution.lean"
fi
cp "$root/submission/refs/Inspect.lean" "$d/Inspect.lean"
cd "$d"
export LEAN_NUM_THREADS=1
if [ -z "${LEAN_PATH:-}" ] && [ -d "$HOME/lean-env/PhysLean/.lake/packages" ]; then
    export LEAN_PATH="$(printf '%s:' "$HOME"/lean-env/PhysLean/.lake/packages/*/.lake/build/lib/lean)"
fi
export LEAN_PATH=".:${LEAN_PATH:-}"
lean --version
sha256sum Solution.lean
test "$(sha256sum Solution.lean | cut -d' ' -f1)" = 'eb57d8316b5d731d9336cfe69e165085dc43e6b8bc97d3f5142b04670e802e23'
echo 'lean -j1 -M15000 -o Solution.olean Solution.lean'
lean -j1 -M15000 -o Solution.olean Solution.lean
printf '\tExit status: 0\n'
echo 'leanchecker -v Solution'
leanchecker -v Solution
echo 'leanchecker exit 0'
lean -j1 Inspect.lean
echo 'Inspect exit 0'
