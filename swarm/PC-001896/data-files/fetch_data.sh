#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p '.' && curl -fL -o 'kernels.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-001896-rev3/kernels.npz'
cat > .data_sha256 <<'EOF'
7fda34db21a5be40d5fa5133f32d7ab32eb7eca9ac0d8460417cbaa7f6a3fa39  kernels.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
