#!/usr/bin/env bash
# Optional replay of the .olean files with Lean's bundled checker.
# No global scan or prebuilt dependencies are being replayed.
set -euo pipefail
export TMPDIR="$PWD/.tmp" LEAN_NUM_THREADS=2
cd .tmp/lean
export LEAN_PATH="$PWD"
for p in "${MATH_PACKAGES:-<lean-env>/PhysLean/.lake/packages}"/*/.lake/build/lib/lean; do
  export LEAN_PATH="$LEAN_PATH:$p"
done
for m in Jellium JelliumGMB Solution PowerStatement PowerLower PowerUpper ExchangeWeight \
    ExchangeClear AnnularRate EnvelopeRate PhysicalRate RingBound PowerGMB; do
  leanchecker -v "$m"
  echo "Replayed $m"
done

