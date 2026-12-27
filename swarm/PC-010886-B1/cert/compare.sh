#!/usr/bin/env bash
# Run after replay.sh native. This checks the dictionary, not the proof terms.
set -euo pipefail
cert="$(cd "$(dirname "$0")" && pwd)"
work="$PWD/.tmp/b1-replay"
cd "$work"
export HOME="$work/home" TMPDIR="$work/scratch" XDG_CACHE_HOME="$work<path>"
export ELAN_HOME="$work<path>" LEAN_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PATH="$work/toolchain-4.37.0-rc1/bin:$PATH"
export MATHLIB_CACHE_PARALLEL_MAX=4 GIT_TERMINAL_PROMPT=0
export GIT_CONFIG_COUNT=2 GIT_CONFIG_KEY_0=pack.threads GIT_CONFIG_VALUE_0=1
export GIT_CONFIG_KEY_1=index.threads GIT_CONFIG_VALUE_1=1
unset LEAN_PATH
rev=31ce06eaadf4a200c0e1407c5f10953cf606b8f8
if [[ ! -f mlib.tar.gz ]]; then
    curl -fsSL --retry 3 "https://codeload.github.com/leanprover-community/mathlib4/tar.gz/$rev" -o mlib.tar.gz.part
    mv mlib.tar.gz.part mlib.tar.gz
fi
grep -F '  mlib.tar.gz' "$cert/SHA256SUMS" | sha256sum --check -
mkdir -p mathlib
tar -xf mlib.tar.gz --strip-components=1 --no-same-owner --no-same-permissions -C mathlib
cd mathlib
modules=(Mathlib.Data.Fin.VecNotation Mathlib.MeasureTheory.Measure.ProbabilityMeasure Mathlib.MeasureTheory.Integral.Bochner.Basic Mathlib.Analysis.SpecialFunctions.Pow.Real Mathlib.Analysis.Calculus.Deriv.Basic Mathlib.Data.Fintype.Pi Mathlib.Data.Int.Interval Mathlib.Analysis.InnerProductSpace.Basic)
if [[ ! -s .lake/build/lib/lean/Mathlib/Analysis/InnerProductSpace/Basic.olean ]]; then
lake exe cache --repo=leanprover-community/mathlib4 get "${modules[@]}"
fi
lake env printenv LEAN_PATH >../paths
cd ../check-4.37.0-rc1
export LEAN_PATH="$PWD:$(cat ../paths)"
cp "$cert/Compare.lean" .
cmp targets "$cert/targets"
cmp definitions "$cert/definitions"
lean --trust=0 -DwarningAsError=true -o Compare.olean -c Compare.c Compare.lean
leanc -O2 -o Compare Compare.c Extract.o CloneCore.o
./Compare "${modules[@]}" | tee compare.log
