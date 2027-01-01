#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/gamma.tsv' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-011568-rev4/gamma.tsv'
mkdir -p 'data' && curl -fL -o 'data/minima.txt.gz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-011568-rev4/minima.txt.gz'
cat > .data_sha256 <<'EOF'
6ee71ce3812e284bc94ff3eb4718d94c6ddf113d2175c193a5b5de8c67a4a954  data/gamma.tsv
f94f88beb0a543f21550ece245b2e1066a998c8f8e7695594e5dcd532750f07b  data/minima.txt.gz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
