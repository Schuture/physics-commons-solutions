#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/obs_1p25_1980_2025.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003878-rev1/obs_1p25_1980_2025.npz'
mkdir -p 'data' && curl -fL -o 'data/obs_sst_compact.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003878-rev1/obs_sst_compact.npz'
cat > .data_sha256 <<'EOF'
db5b460034d75cff0aa1155aa6b74ca67d31ec7fb2ad575966df0d218041363b  data/obs_1p25_1980_2025.npz
7cf88b838291f9536e8bf3093665b73309d5412a7ba45216a1a53d48d563e57f  data/obs_sst_compact.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
