#!/usr/bin/env bash
# Run from the experiment directory. Writes only within .tmp/b1-replay.
# Requires Linux x86-64, Bash, curl, sed, sha256sum, tar, zstd and xz.
set -euo pipefail
cert="$(cd "$(dirname "$0")" && pwd)"
case "${1:-native}" in
    native) ver=4.37.0-rc1; opts=(--strict) ;;
    port) ver=4.33.1; opts=() ;;
    *) echo "Usage: bash $0 [native|port]" >&2; exit 2 ;;
esac
work="$PWD/.tmp/b1-replay"
tc="$work/toolchain-$ver"
run="$work/check-$ver"
mkdir -p "$work"/{scratch,home} "$tc" "$run"
export HOME="$work/home" TMPDIR="$work/scratch" XDG_CACHE_HOME="$work<path>"
export ELAN_HOME="$work<path>" LEAN_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$work"
verify() {
    awk -v name="$1" '$2 == name {print}' "$cert/SHA256SUMS" | sha256sum --check -
}
fetch() {
    if [[ ! -f "$2" ]]; then
        curl --fail --location --show-error --silent --retry 3 "$1" -o "$2.part"
        mv "$2.part" "$2"
    fi
    verify "$2"
}
tool="lean-$ver-linux.tar.zst"
fetch "https://github.com/leanprover/lean4/releases/download/v$ver/$tool" "$tool"
repo=NERV-WMY/ising-cubic-critical-lean
rev=74685f88775d08567d51a38a58a4c99a93553831
for f in Reader.lean Cache.lean Rebuild.lean; do
    fetch "https://raw.githubusercontent.com/$repo/$rev/proof/$f" "$f"
done
for f in power.ndjson.xz critical-derivation.tar.gz; do
    fetch "https://github.com/$repo/releases/download/beta-v1/$f" "$f"
done
# The archive of source files is only used as a reading guide.
tar --extract -f "$tool" --no-same-owner --no-same-permissions --strip-components=1 -C "$tc"
export PATH="$tc/bin:$PATH" LEAN_PATH="$run"
lean --version
if [[ ! -f power.ndjson ]]; then
    xz -T1 -dc power.ndjson.xz >power.ndjson.part
    mv power.ndjson.part power.ndjson
fi
verify power.ndjson

cd "$run"
cp ../{Reader,Cache}.lean .
cp "$cert"/{Direct.lean,Extract.lean,targets,definitions} .
sed '/^unsafe def main /,$d' ../Rebuild.lean >CloneCore.lean
for f in Reader Cache CloneCore Extract Direct; do
    lean --trust=0 -DwarningAsError=true -c "$f.c" -o "$f.olean" "$f.lean"
    leanc -O2 -fPIC -c -o "$f.o" "$f.c"
done
leanc -O2 -o Parse Cache.o Reader.o
leanc -O2 -o DirectVerified Direct.o Extract.o CloneCore.o
./Parse ../power.ndjson power.bin | tee parse.log
./DirectVerified "${opts[@]}" | tee direct.log
grep -Fxq "Empty-environment replay complete" direct.log
echo "Completed in $run"
