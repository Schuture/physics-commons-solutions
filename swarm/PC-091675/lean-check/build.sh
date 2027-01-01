#!/usr/bin/env bash
# Run from the task root. Needs git, elan, curl, Python 3.9+, bash, and network for setup.
# build.sh [full|other|rows|assembly|moving|pressure|conics|joined|combined|horizon|narrow|clock|final|separate|slope|rankseven|rankfour|ranktwo|interface|setup|replay|lake|memo|motion|parts|resolved|body|inspect|axioms] [optional working directory]
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
mode=${1:-full}
work=${2:-"$PWD/.tmp/reproduce"}
mkdir -p "$work"
work=$(cd "$work" && pwd)
export TMPDIR="$work" ELAN_HOME="$work/elan" XDG_CACHE_HOME="$work/xdg" MATHLIB_CACHE_DIR="$work/cache"
export LEAN_NUM_THREADS=${LEAN_NUM_THREADS:-8}
export PYTHONDONTWRITEBYTECODE=1
unset LEAN_PATH LEAN_SRC_PATH LEAN_SYSROOT ELAN_TOOLCHAIN
rev=0cf8fd578b51f12e71214f2035cbcd991de359fc
tc=$(cat "$here/lean-toolchain")
elan=${ELAN:-$(command -v elan || true)}
if [[ -z "$elan" && -x <lean-env>/elan/bin/elan ]]; then
  elan=<lean-env>/elan/bin/elan
fi
if [[ -z "$elan" ]]; then echo 'Provide ELAN=/path/to/elan' >&2; exit 2; fi
exec > >(tee "$work/$mode-$(date +%Y%m%d-%H%M%S).log") 2>&1
set -x
cd "$work"
date -Is
"$elan" toolchain install "$tc"
# Elan separates the version with three hyphens in the installation path.
prefix="$work/elan/toolchains/leanprover--lean4---v4.36.0"
test -x "$prefix/bin/lean"
export PATH="$prefix/bin:$PATH"
lean --version
test "$(lean -g)" = 611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9
lake --version
if [[ ! -d qs/.git ]]; then
  git init -q qs
  git -C qs remote add origin https://github.com/finn-rudolph/quasisymmetry-lean.git
  git -C qs fetch --depth=1 origin "$rev"
  git -C qs checkout --detach FETCH_HEAD
fi
cd qs
test "$(git rev-parse HEAD)" = "$rev"
git show -s --format='%H %T %s'
python3 -Bu "$here/fetch.py"
python3 -Bu "$here/audit.py"
python3 -Bu "$here/graph.py"
mapfile -t roots < "$here/sources/mathlib.txt"
lake exe cache get "${roots[@]}"
case "$mode" in
  setup) exit 0 ;;
  interface) targets=(Paper) ;;
  motion) targets=(Motion) ;;
  slope) targets=(Slope) ;;
  moving) targets=(Moving) ;;
  pressure)
    bash "$here/memo/make.sh" "$work"
    lake env python3 -Bu "$here/compile.py" --memo "$work/mixed/build" PressurePart
    exit 0 ;;
  other)
    lake env python3 -Bu "$here/other.py" "$work/build"
    exit 0 ;;
  conics)
    lake env python3 -Bu "$here/further.py" "$work" conics
    exit 0 ;;
  joined|combined|horizon|narrow|clock|final|separate)
    bash "$here/memo/make.sh" "$work"
    lake env python3 -Bu "$here/further.py" "$work" "$mode"
    exit 0 ;;
  rankfour)
    lake env python3 -Bu "$here/rank.py" "$work" --four
    exit 0 ;;
  rankseven)
    lake env python3 -Bu "$here/rank.py" "$work"
    exit 0 ;;
  ranktwo)
    bash "$here/memo/make.sh" "$work"
    lake env python3 -Bu "$here/rank.py" "$work" --memo
    exit 0 ;;
  assembly)
    lake env python3 -Bu "$here/compile.py" "$work/build" Exact RowReduction
    lake env python3 -Bu "$here/assembly.py" "$work/build" "$work/assembly"
    exit 0 ;;
  axioms) targets=(Axioms) ;;
  body)
    lake env python3 -Bu "$here/compile.py" "$work/build" Endpoint Exact
    lake env python3 -Bu "$here/test_body.py" "$work/build" "$work/test-body"
    exit 0 ;;
  inspect)
    lake env bash "$here/diagnostic/inspect.sh" "$work/build" "$work/modules.txt"
    exit 0 ;;
  resolved)
    lake env python3 -Bu "$here/frontier.py" "$work" Resolved
    exit 0 ;;
  parts)
    lake env python3 -Bu "$here/frontier.py" "$work"
    exit 0 ;;
  replay)
    LEAN_NUM_THREADS=1 LEAN_PATH="$work/build:$(lake env printenv LEAN_PATH)" leanchecker --fresh -v Paper
    exit 0 ;;
  rows) targets=(Exact Axioms RowReduction) ;;
  memo)
    bash "$here/memo/make.sh" "$work"
    lake env python3 -Bu "$here/compile.py" --memo "$work/mixed/build" QS.Proofs.Rigidity QS.Proofs.Rigidity_witness Endpoint Exact Axioms RowReduction Moving Resolved Slope Closed
    exit 0 ;;
  full) targets=(QS.Proofs.Rigidity QS.Proofs.Rigidity_witness Endpoint Exact Axioms RowReduction Moving Resolved Slope Closed) ;;
  lake)
    lake build QS.Proofs.Rigidity QS.Proofs.Rigidity_witness
    lake env lean --stdin <<'LEAN'
import QS.Proofs.Rigidity
import QS.Proofs.Rigidity_witness
#print axioms QS.Rigidity.proof
#print axioms QS.Rigidity_witness.proof
LEAN
    exit 0 ;;
  *) exit 2 ;;
esac
lake env python3 -Bu "$here/compile.py" "$work/build" "${targets[@]}"
