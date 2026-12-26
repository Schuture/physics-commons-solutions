#!/usr/bin/env bash
# From the task root. Pass --reuse-seed only for a previously successful
# prepare.sh in this directory. Check all files sequentially.
set -euo pipefail
mkdir -p .tmp/lean .tmp/pycache
export TMPDIR="$PWD/.tmp" PYTHONPYCACHEPREFIX="$PWD/.tmp/pycache"
export LEAN_NUM_THREADS=2
export MATH_PACKAGES="${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"
sha256sum -c submission/lean/seed.sha256
if [[ "${1-}" != --reuse-seed ]]; then
  bash submission/lean/prepare.sh
else
  lean --version
  cmp files/gmb/Solution.lean .tmp/lean/Solution.lean
  cmp files/gmb/challenge/Jellium.lean .tmp/lean/Jellium.lean
  cmp files/gmb/challenge/JelliumGMB.lean .tmp/lean/JelliumGMB.lean
fi
python3 submission/lean/generate.py
sha256sum .tmp/lean/Power{Lower,Upper}.lean
bash submission/lean/run.sh PowerStatement PowerLower PowerUpper ExchangeWeight \
    ExchangeClear AnnularRate EnvelopeRate PhysicalRate RingBound PowerGMB
for target in physical_jellium_gmb_power Jellium.two_rates; do
  grep -Fqx "'$target' depends on axioms: [propext, Classical.choice, Quot.sound]" .tmp/lean/PowerGMB.log
done
echo "Built both results using only the three standard Lean axioms."

