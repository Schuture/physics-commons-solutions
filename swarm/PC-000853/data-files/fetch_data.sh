#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'results' && curl -fL -o 'results/bayesian_posteriors.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-000853-rev2/bayesian_posteriors.npz'
cat > .data_sha256 <<'EOF'
ecfa61abd953c7bd362a3f4e83f5620acc7c3ab8636e4afae906a2112ba60b75  results/bayesian_posteriors.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
