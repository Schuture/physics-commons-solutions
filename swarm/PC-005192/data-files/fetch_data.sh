#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/amazon_amoc_bundle.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005192-rev2/amazon_amoc_bundle.npz'
mkdir -p 'data' && curl -fL -o 'data/utrack_matched_416.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005192-rev2/utrack_matched_416.npz'
cat > .data_sha256 <<'EOF'
40461db57f7f1f343e7046977396017b9739f400de442f09cf0b1601b7fbd10e  data/amazon_amoc_bundle.npz
2842c048d1ecf362550c1819b2f7fa3bea5a089eb796846f4c2170aeea3237fe  data/utrack_matched_416.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
