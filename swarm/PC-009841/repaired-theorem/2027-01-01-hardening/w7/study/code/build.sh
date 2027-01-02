#!/bin/bash
# Build the standalone appendix. Use only local TeX packages.
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -d ../.tmp ]]; then
    scratch=$(cd ../.tmp && pwd)
else
    scratch=$PWD/code/.work
fi
build=$scratch/appendix
mkdir -p "$build" "$scratch/texcache" "$scratch/texconfig"
export TMPDIR="$scratch"
if command -v tectonic >/dev/null; then
    source_cache="${XDG_CACHE_HOME:-$HOME/.cache}/Tectonic"
    if [[ -d "$source_cache" && ! -e "$scratch/texcache/Tectonic" ]]; then
        cp -a "$source_cache" "$scratch/texcache/"
    fi
    export XDG_CACHE_HOME="$scratch/texcache" XDG_CONFIG_HOME="$scratch/texconfig"
    tectonic --only-cached --keep-logs --keep-intermediates --outdir "$build" writeup.tex
else
    export TEXMFVAR="$scratch/texcache" TEXMFCONFIG="$scratch/texconfig"
    for pass in 1 2 3; do
        pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$build" writeup.tex
    done
fi
cp "$build/writeup.pdf" .
echo "Wrote $PWD/writeup.pdf"
