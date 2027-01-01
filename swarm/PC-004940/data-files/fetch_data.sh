#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'results' && curl -fL -o 'results/atlas_grids.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-004940-rev2/atlas_grids.npz'
cat > .data_sha256 <<'EOF'
e1b0bbdf6cc70e2f53f6aca8c0bdc9e7ffd44e642ef0f917e38c8d47c428f0af  results/atlas_grids.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
