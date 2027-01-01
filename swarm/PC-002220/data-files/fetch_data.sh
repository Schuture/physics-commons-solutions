#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data/controls' && curl -fL -o 'data/controls/xyz.zip' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-002220-rev3/xyz.zip'
mkdir -p 'data/replay/mlmw' && curl -fL -o 'data/replay/mlmw/crossings.zip' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-002220-rev3/crossings.zip'
mkdir -p 'data/replay/mw' && curl -fL -o 'data/replay/mw/crossings.zip' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-002220-rev3/data__replay__mw__crossings.zip'
cat > .data_sha256 <<'EOF'
16796082ef3693f63277fdde37fb51621187e46a44a267a5663509172dba8a73  data/controls/xyz.zip
d740aef727e86dded2ce68d429cb0c5bb56e7acd76d0e66bfab3bb72673b2005  data/replay/mlmw/crossings.zip
8021f7b89f2c78c3c5cb345ef7529443208251a5d0c312bbc4d2edb445252bf2  data/replay/mw/crossings.zip
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
