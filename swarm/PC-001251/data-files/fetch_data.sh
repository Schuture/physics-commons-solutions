#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/miroc_es2l_clims.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-001251-rev1/miroc_es2l_clims.npz'
cat > .data_sha256 <<'EOF'
e05b9518db83d658de82c5a6a8e9311a9d362cc6910e03d113f7cd9abf693da1  data/miroc_es2l_clims.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
