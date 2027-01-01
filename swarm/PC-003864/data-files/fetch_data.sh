#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/fr_commune.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003864-rev1/fr_commune.npz'
cat > .data_sha256 <<'EOF'
63fc75cebd8e2fa1d307cb36383daf72a4d679d3f44c742c2c2de542e39d1da8  data/fr_commune.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
