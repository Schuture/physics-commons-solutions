#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p '.' && curl -fL -o 'benchmark_results.json' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-004845-rev2/benchmark_results.json'
cat > .data_sha256 <<'EOF'
63f78be6c058f16d3df68d0ba9ed61e4928a5cc1e387e73c094ac083b7ff2f38  benchmark_results.json
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
