#!/bin/bash
set -eu
./files/python - <<'PY'
from pathlib import Path
import re
base=Path('submission/patches')
def inc(name):
    src=(base/(name+'.tex')).read_text()
    return re.sub(r'\\input\{([^{}]+)\}',lambda m:inc(m[1]),src)
Path('submission/proofs.tex').write_text(inc('main'))
PY
mkdir -p .tmp/build
tectonic --only-cached -o .tmp/build --keep-logs submission/proofs.tex > .tmp/log 2>&1 || { tail -50 .tmp/log; exit 1; }
cp .tmp/build/proofs.pdf submission/
grep -E 'warning|error|overfull' .tmp/log | head -60
