#!/usr/bin/env bash
# Usage: bash check-lean.sh checkout scratch [orbit]
# The checkout must already have the dependencies specified in README.md.
set -eu -o pipefail
replay="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$1" && pwd)"
mkdir -p "$2"
scratch="$(cd "$2" && pwd)"
mode="${3:-all}"
export LEAN_NUM_THREADS="${LEAN_NUM_THREADS:-2}"
cd "$root"
order="$(python3 -B "$replay/lean_inputs.py" . --order)"
if [[ "$mode" == all ]]; then
    python3 -B "$replay/lean_inputs.py" . --check-built > "$scratch/lean-inputs.txt"
    cat "$scratch/lean-inputs.txt"
    order="$(python3 -B "$replay/lean_inputs.py" . --all-order)"
elif [[ "$mode" != orbit ]]; then
    echo "Third argument must be orbit or all" >&2
    exit 1
fi
# LEAN_PATH is set once for the whole sequence. Only this checkout, its
# pinned packages, the Lean distribution and the scratch directory are used.
export LEAN_PATH="$scratch"
paths="$(lake env printenv LEAN_PATH)"
export LEAN_PATH="$paths"
lean --version
for name in $order; do
    out="$scratch/$name.txt"
    lean --root="$replay" -o "$scratch/$name.olean" "$replay/$name.lean" 2>&1 | tee "$out"
    python3 -B - "$out" <<'PY'
from pathlib import Path
import sys
log = Path(sys.argv[1]).read_text(encoding='utf-8')
if "sorry" in log or "error:" in log:
    raise SystemExit("unexpected diagnostic")
rows = [s.partition("depends on axioms: ")[2] for s in log.splitlines() if "depends on axioms: " in s]
allowed = {"propext", "Classical.choice", "Quot.sound"}
if not rows or any(not set(row.strip("[]").split(", ")) <= allowed for row in rows):
    raise SystemExit("missing or unexpected axiom report")
PY
done
