#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/phases_review.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005953-rev3/phases_review.npz'
cat > .data_sha256 <<'EOF'
f4f60b4b219b60958204e14314f726e264c5d4795ba4c6c672f2d057badbd61e  data/phases_review.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
