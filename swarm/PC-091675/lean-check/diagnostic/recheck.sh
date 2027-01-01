#!/usr/bin/env bash
# Recheck each named module in the standard kernel, one at a time,
# with exactly that module's imports. No --fresh here. Run from QS.
set -euxo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
base=$(realpath "$1")
out=$(mktemp -d "${TMPDIR:?}/recheck.XXXXXX")
shift
# leanchecker resolves symlinks when inferring module names. Use read-only
# hard links into a new directory so every module is found by its own name.
PYTHONPATH="$here" python3 -B - "$base" "$out" "$@" <<'PY'
from graph import *
import os,sys
src,out=map(Path,sys.argv[1:3])
for m in sorted(scope(sys.argv[3:])):
    rel=Path(m.replace('.','/'))
    assert (src/(m+'.ok')).is_file() and (src/rel.with_suffix('.olean')).is_file()
    (out/rel.parent).mkdir(parents=True,exist_ok=True)
    for ext in ('.olean','.olean.private','.olean.server','.ir','.ir.sig'):
        p=src/rel.with_suffix(ext)
        if p.is_file():os.link(p.resolve(),out/rel.with_suffix(ext))
PY
export LEAN_PATH="$out:$LEAN_PATH" LEAN_NUM_THREADS=1
lean --version
for m in "$@"; do
    date -Is
    /usr/bin/time -v leanchecker -v "$m"
    date -Is
    echo "REPLAYED $m"
done
