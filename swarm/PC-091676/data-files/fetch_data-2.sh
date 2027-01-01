#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'results' && curl -fL -o 'results/maps_2048.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-091676/maps_2048.npz'
cat > .data_sha256 <<'EOF'
fd29cc3a7c4cc7e9e42730caba330a1b453fa011decd577660fefe3037545f66  results/maps_2048.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
