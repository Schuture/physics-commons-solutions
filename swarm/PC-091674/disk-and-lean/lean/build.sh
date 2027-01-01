#!/usr/bin/env bash
# Build the Lean project and check every statement listed in theorems.json.
#
# Usage:  LEAN_ENV=/path/to/lean-env ./build.sh [BUILD_DIR]
#
# LEAN_ENV must contain
#   $LEAN_ENV/PhysLean                  PhysLean checkout 4a0b4acf (Mathlib v4.35.0),
#                                       with its packages already built in .lake/packages
#   $LEAN_ENV/elan/toolchains/leanprover--lean4---v4.35.0/bin   (lean, lake)
# and `bwrap` must be on PATH for `lake comparator`.
#
# The project is copied to BUILD_DIR (default ./.build), the placeholder $LEAN_ENV in
# lakefile.toml and lake-manifest.json is replaced there, then
#   lake build ImgDefs ImgProofs ImgChallenge ImgSolution
#   lake comparator --config=comparator.json
# are run. The comparator replays every statement of ImgChallenge (where each proof is
# `sorry`) against the proof in ImgSolution and accepts only the axioms
# propext, Classical.choice and Quot.sound.
set -euo pipefail
: "${LEAN_ENV:?set LEAN_ENV}"
SRC="$(cd "$(dirname "$0")" && pwd)"
OUT="${1:-$SRC/.build}"
TC="$LEAN_ENV/elan/toolchains/leanprover--lean4---v4.35.0/bin"
export ELAN_HOME="$LEAN_ENV/elan" PATH="$TC:$LEAN_ENV/bin:$PATH"
mkdir -p "$OUT"
( cd "$SRC" && tar --exclude=./.build --exclude=./.lake -cf - ImgChallenge.lean ImgSolution.lean \
    ImgDefs.lean ImgProofs.lean ImgDefs ImgProofs Audit.lean theorems.json lean-toolchain ) | ( cd "$OUT" && tar -xf - )
for f in lakefile.toml lake-manifest.json; do
  sed "s|\\\$LEAN_ENV|$LEAN_ENV|g" "$SRC/$f" > "$OUT/$f"
done
python3 - "$OUT" <<'PY'
import json, sys, pathlib
out = pathlib.Path(sys.argv[1])
names = [t["name"] for t in json.loads((out / "theorems.json").read_text())]
assert len(names) == len(set(names))
(out / "comparator.json").write_text(json.dumps({
    "challenge_module": "ImgChallenge", "solution_module": "ImgSolution",
    "theorem_names": names, "permitted_axioms": ["propext", "Classical.choice", "Quot.sound"]}))
print(f"{len(names)} statements in theorems.json")
PY
cd "$OUT"
lake build ImgDefs ImgProofs ImgChallenge ImgSolution
lake comparator --config=comparator.json
