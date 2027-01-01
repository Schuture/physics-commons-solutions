#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/ECE__piCtrl__tos.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-006751-rev1/ECE__piCtrl__tos.npz'
mkdir -p 'data' && curl -fL -o 'data/LL__piCtrl__tos.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-006751-rev1/LL__piCtrl__tos.npz'
mkdir -p 'data' && curl -fL -o 'data/MM__piCtrl__ts.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-006751-rev1/MM__piCtrl__ts.npz'
cat > .data_sha256 <<'EOF'
2c6ea6f273162c29893ecbe1e306979c46ba8d97f2b27a18bd10ffce6186fda3  data/ECE__piCtrl__tos.npz
3442d205c2d1dd09295b2a2b204db5dcc761a89dfd3493d87c7f44e921b90a8b  data/LL__piCtrl__tos.npz
691cf4accb6df08c74b05e7ee76a4cc19bde21ad94ee032baa6019f88fa74f2e  data/MM__piCtrl__ts.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
