#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/DES_STAT+SYS.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003186-rev1/DES_STAT_SYS.npz'
mkdir -p 'data' && curl -fL -o 'data/PantheonPlus_STAT+SYS.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003186-rev1/PantheonPlus_STAT_SYS.npz'
cat > .data_sha256 <<'EOF'
ffd3124b32148b1372bd95fda9299269f0352a9f8eee02d416c610e38495463b  data/DES_STAT+SYS.npz
bcfc388e129f252a7cb13beb67bf1a49f8d68970cae8674a3bbef6267d2c9dd2  data/PantheonPlus_STAT+SYS.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
