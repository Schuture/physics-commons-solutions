#!/usr/bin/env bash
# Run after ../replay.sh native
set -euo pipefail
cert="$(cd "$(dirname "$0")" && pwd)"
base="$PWD/.tmp/b1-replay"
ver="${B1_VERSION:-4.37.0-rc1}"
export PATH="$base/toolchain-$ver/bin:$PATH" LEAN_PATH="$base/check-$ver" LEAN_NUM_THREADS=1
export HOME="$base/home" TMPDIR="$base/scratch" XDG_CACHE_HOME="$base<path>"
mkdir -p "$LEAN_PATH/four"
cd "$LEAN_PATH/four"
ln -sf ../power.bin power.bin
cp "$cert"/{targets,definitions} .
sed '/^unsafe def main /,$d' "$cert/../Direct.lean" >Four.lean
cat "$cert/Extend.lean" >>Four.lean
lean --trust=0 -DwarningAsError=true -c Four.c -o Four.olean Four.lean
leanc -O2 -o Four Four.c ../Extract.o ../CloneCore.o
./Four "$@" | tee direct.log
if [[ $# -eq 0 ]]; then grep -Fxq "Empty-environment replay complete" direct.log; fi
