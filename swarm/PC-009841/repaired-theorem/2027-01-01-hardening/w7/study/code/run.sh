#!/bin/bash
# Execute from any directory. Workers use one BLAS thread each.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
root=$(cd ../.. && pwd)
if [[ -z "${PYTHON:-}" ]]; then
    if [[ -x "$root/files/python" ]]; then PYTHON="$root/files/python"; else PYTHON=python3; fi
fi
if [[ -d "$root/.tmp" && -x "$root/files/python" ]]; then
    workspace="$root/.tmp"
else
    workspace="$here/.work"
fi
export TMPDIR="$workspace"
export XDG_CACHE_HOME="$workspace/cache" MPLCONFIGDIR="$workspace/mpl"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$MPLCONFIGDIR"
make -s all
exec "$PYTHON" "$@"
