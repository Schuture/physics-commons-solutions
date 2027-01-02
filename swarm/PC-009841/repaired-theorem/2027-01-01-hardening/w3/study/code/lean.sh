#!/usr/bin/env bash
# Optional isolated Lean checks, with the prebuilt offline template.
set -eu -o pipefail
src=$(cd "$(dirname "$0")" && pwd)
work="$PWD/.tmp/w3"
mkdir -p "$work/home" "$work/cache"
export HOME="$work/home" XDG_CACHE_HOME="$work/cache" TMPDIR="$work" LEAN_NUM_THREADS=1
source $LEAN_ENV/scripts/env.sh
dest=$(mktemp -d "$work/lean-XXXXXXXX")
cp -R "$LEAN_ENV/template/." "$dest/"
cp "$src/W3.lean" "$dest/"
cd "$dest"
lean --version
lake env lean -j1 W3.lean
