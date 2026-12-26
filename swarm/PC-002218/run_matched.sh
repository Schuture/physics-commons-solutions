#!/usr/bin/env bash
# Recreate the separate size control with one serial process.
# By default write to a new folder, leaving deposited inputs unchanged.
set -euo pipefail
cd "$(dirname "$0")"
dest=${1:-.tmp/replay}
first=${2:-1}
last=${3:-6}
mkdir -p "$dest"
export TMPDIR="$PWD/.tmp"
mkdir -p "$TMPDIR"
g++ -O3 -ffp-contract=off -Wall -Wextra -std=c++17 matched.cpp -o "$dest/matched"
"$dest/matched" "$dest/matched" "$first" "$last"
gzip -nf "$dest"/matched_{history,hits}.csv
