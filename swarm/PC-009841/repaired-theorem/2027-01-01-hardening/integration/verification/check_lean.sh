#!/usr/bin/env bash
# Use an installed Lean and prebuilt mathlib, without lake or any downloads.
set -euo pipefail
cd "$(dirname "$0")/lean"
if [ -z "$(printenv LEAN_PATH || true)" ]; then
    mathlib_packages=$(printenv MATHLIB_PACKAGES || true)
    if [ -z "$mathlib_packages" ]; then mathlib_packages="$HOME/lean-env/PhysLean/.lake/packages"; fi
    paths=()
    for path in "$mathlib_packages"/*/.lake/build/lib/lean; do
        if [ -d "$path" ]; then paths+=("$path"); fi
    done
    if [ ! -r "$mathlib_packages/mathlib/.lake/build/lib/lean/Mathlib.olean" ]; then
        echo "Set LEAN_PATH or point MATHLIB_PACKAGES to a prebuilt package directory." >&2
        exit 1
    fi
    export LEAN_PATH="$(IFS=:; echo "${paths[*]}")"
fi
export LEAN_NUM_THREADS=1
lean --version
for name in Five Freeze Polar Slots Tags W3 W6; do
    echo "Checking $name"
    lean -j1 "$name.lean"
done
echo 'Checked all seven files.'
