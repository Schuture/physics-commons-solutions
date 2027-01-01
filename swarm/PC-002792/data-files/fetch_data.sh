#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/planck_multiscale_bundle.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-002792-rev1/planck_multiscale_bundle.npz'
cat > .data_sha256 <<'EOF'
e42d1173767645de4fb3e2edc53e83c79191d6347672674fd71782992c5e9f11  data/planck_multiscale_bundle.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
