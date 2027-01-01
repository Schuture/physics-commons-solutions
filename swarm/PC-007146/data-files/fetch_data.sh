#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/events_variants.csv.gz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-007146-rev2/events_variants.csv.gz'
mkdir -p 'data' && curl -fL -o 'data/exposure_30s.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-007146-rev2/exposure_30s.npz'
cat > .data_sha256 <<'EOF'
03d025eb0e09d816bd44b00a6e88616b6ab1b929b65210de054d7d645c2f30ef  data/events_variants.csv.gz
9bda3bf9b1759888598c0ffe244865869e829ab0c5d74f154070e8a2d1f71971  data/exposure_30s.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
