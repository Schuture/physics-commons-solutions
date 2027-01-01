#!/usr/bin/env bash
# Compile the 60 local modules of this package with `lean`, in dependency order,
# against an already built checkout of quasisymmetry-lean at the pinned revision
# (its .lake must contain the oleans of QS.Proofs.Rigidity and of Mathlib).
# Usage: bash scripts/check_local.sh <built quasisymmetry-lean checkout> <empty output dir>
set -euo pipefail
here="$(cd "$(dirname "$0")/.." && pwd)"
up="$(cd "$1" && pwd)"
mkdir -p "$2"; out="$(cd "$2" && pwd)"
test "$(git -C "$up" rev-parse HEAD)" = 0cf8fd578b51f12e71214f2035cbcd991de359fc
lean --version
# Make sure every upstream module imported by the local sources is built.
qs_mods=$(grep -h '^import QS\.' "$here"/src/*.lean | awk '{print $2}' | sort -u)
(cd "$up" && lake build $qs_mods)
paths="$out:$up/.lake/build/lib/lean"
for d in "$up"/.lake/packages/*; do paths="$paths:$d/.lake/build/lib/lean"; done
export LEAN_PATH="$paths"
opts=(-DautoImplicit=false -DrelaxedAutoImplicit=false)
for m in $(python3 -B "$here/scripts/topo_order.py" "$here/src"); do
  /usr/bin/time -f "$m %e s %M KB" lean "${opts[@]}" --root="$here/src" \
      -o "$out/$m.olean" -i "$out/$m.ilean" "$here/src/$m.lean" > "$out/$m.log" 2>&1 \
    || { cat "$out/$m.log"; echo "FAILED $m"; exit 1; }
  tail -1 "$out/$m.log"
  if grep -q "error:\|declaration uses 'sorry'" "$out/$m.log"; then cat "$out/$m.log"; exit 1; fi
done
lean "${opts[@]}" "$here/CheckAxioms.lean" 2>&1 | tee "$out/CheckAxioms.log"
python3 -B - "$out/CheckAxioms.log" <<'PY'
import sys
log=open(sys.argv[1]).read()
rows=[l.partition("depends on axioms: ")[2] for l in log.splitlines() if "depends on axioms: " in l]
bad=[l for l in log.splitlines() if "error" in l or "does not depend on any axioms" in l and False]
allowed={"propext","Classical.choice","Quot.sound"}
assert len(rows)>=19, ("too few axiom reports", len(rows))
for r in rows:
    assert set(r.strip("[]").split(", "))<=allowed, r
assert "error" not in log, "error in CheckAxioms"
print("AXIOMS OK:", len(rows), "reports, all within", sorted(allowed))
PY
