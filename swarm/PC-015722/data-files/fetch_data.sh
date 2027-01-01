#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/traj_main_samples.csv.gz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-015722-rev2/traj_main_samples.csv.gz'
cat > .data_sha256 <<'EOF'
ff293ff1538a0c88ac5192cd7fd9ee2c3b64ec91b3b5a7774074452421ed77df  data/traj_main_samples.csv.gz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
