#!/usr/bin/env bash
# Requires stock outputs for two successful controls, compiled by compile.py.
set -euo pipefail
work=$(cd "${1:-.tmp/reproduce}" && pwd)
export TMPDIR="$work" LEAN_NUM_THREADS=1
export PATH="$work/elan/toolchains/leanprover--lean4---v4.36.0/bin:$PATH"
cd "$work/qs"
export LEAN_PATH="$work/build:$(lake env printenv LEAN_PATH)"
set -x
sha256sum "$(command -v lean)" ../bench/bin/low6
for bin in lean ../bench/bin/low6; do
  "$bin" --version
  if "$bin" -j1 --stdin <<'LEAN'
example : (299 : Nat) * 8 = 2391 := by decide +kernel
LEAN
  then echo 'False control was accepted'; exit 1; fi
  "$bin" -j1 --stdin <<'LEAN'
theorem testMemRecompute : (299 : Nat) * 8 = 2392 := by decide +kernel
#print axioms testMemRecompute
LEAN
done
mkdir -p ../bench/low6
for f in Data/QuarticRigidityBoundQ3 Lib/RowLiftRowN; do
  prefix="../bench/low6/${f#*/}"
  if [[ "${COMPARE_ONLY:-0}" != 1 ]]; then
    /usr/bin/time -v ../bench/bin/low6 -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false -o "$prefix.olean" "QS/$f.lean"
  fi
  for suffix in olean olean.private olean.server ir ir.sig; do
    cmp "$prefix.$suffix" "../build/QS/$f.$suffix"
    sha256sum "$prefix.$suffix" "../build/QS/$f.$suffix"
  done
done
