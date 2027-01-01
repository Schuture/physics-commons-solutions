#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p '.' && curl -fL -o 'data.zip' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-001857-rev3/data.zip'
cat > .data_sha256 <<'EOF'
d613d17a7d92d6b05e0d9ed783c5ee6c2d91b8abd94e27361b71c6c547491a0d  data.zip
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
