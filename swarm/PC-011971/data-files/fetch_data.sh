#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'results' && curl -fL -o 'results/sxs_validity_map.json' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-011971-rev3/sxs_validity_map.json'
cat > .data_sha256 <<'EOF'
f98037f50be7975252188d95b2200c5e6cec87ced9c9ad4bd8dc7f43f0c2e5ce  results/sxs_validity_map.json
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
