#!/usr/bin/env bash
# In a pinned checkout under lake env, after unmodified ancestors are ready.
# Recheck the original text with synchronous elaboration on STOCK Lean.
set -eu
src=QS/Data/TransverseInvRawNormal.lean
name=QS.Data.TransverseInvRawNormal
dest="${2:-../extra}"
obj="$dest/${src%.lean}.olean"
export LEAN_NUM_THREADS=1 LEAN_PATH="$(realpath "${1:-../build}"):$LEAN_PATH"
test ! -e "$obj" && test ! -L "$obj" || exit 2
mkdir -p "$(dirname "$obj")"
date -Is
lean --version
set -x
/usr/bin/time -v lean -j1 -DElab.async=false -DautoImplicit=false -DrelaxedAutoImplicit=false -o "$obj" "$src"
test -s "$obj"
echo "$name" > "$dest/$name.ok"
date -Is
echo "OK $name"
