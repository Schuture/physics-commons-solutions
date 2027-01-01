#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p '.' && curl -fL -o 'tomo_ulvz_compact.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-002203-rev1/tomo_ulvz_compact.npz'
cat > .data_sha256 <<'EOF'
a2127a809a5e703a59b57c0a101e6d812b217a5964296be26d6efc82a25a08d3  tomo_ulvz_compact.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
