#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/feats_Tf0070.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-011530-rev2/feats_Tf0070.npz'
mkdir -p 'data' && curl -fL -o 'data/feats_Tf0092.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-011530-rev2/feats_Tf0092.npz'
cat > .data_sha256 <<'EOF'
8be9b75fd1c0b0aee828e66e325c03aa31080d554d25139ec56c73d02217a8da  data/feats_Tf0070.npz
9f8e7aa38059437065d74e88f72fcc09fa3f6e549aeaf44faabf462debb5d381  data/feats_Tf0092.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
