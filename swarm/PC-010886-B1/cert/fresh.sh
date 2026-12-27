#!/usr/bin/env bash
# Optional additional check of the NERV-WMY port through an olean.
# First run bash submission/cert/replay.sh port from the experiment directory.
set -euo pipefail
cert="$(cd "$(dirname "$0")" && pwd)"
work="$PWD/.tmp/b1-replay"
export HOME="$work/home" TMPDIR="$work/scratch" XDG_CACHE_HOME="$work<path>"
export ELAN_HOME="$work<path>" LEAN_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PATH="$work/toolchain-4.33.1/bin:$PATH" LEAN_PATH="$work/check-4.33.1"
cd "$LEAN_PATH"
cp "$cert/View.lean" .
# The target is independent of the project's reals bridge. Import Init only.
sed 's/let root := if mod == "CubicArchive.Power".*/let root := `Init/' ../Rebuild.lean >ReplayB1.lean
grep -F 'let root := `Init' ReplayB1.lean
lean --trust=0 -DwarningAsError=true -c ReplayB1.c -o ReplayB1.olean ReplayB1.lean
leanc -O2 -o ReplayB1 ReplayB1.c
./ReplayB1 power.bin B1Proof B1Proof.olean Cubic.beta_exists | tee core.log
grep -Fxq 'Pinned kernel accepted CLMX437.Cubic.beta_exists' core.log
grep -Fxq 'Saved B1Proof' core.log
lean --trust=0 -DwarningAsError=true View.lean | tee view.log
leanchecker --fresh -v B1Proof | tee fresh.log
echo 'Leanchecker passed' | tee -a fresh.log
