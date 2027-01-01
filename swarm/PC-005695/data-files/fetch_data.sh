#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/summary_all.json' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005695-rev2/summary_all.json'
cat > .data_sha256 <<'EOF'
4f4b7f9c04cdbb172f9e461df7cec139827c7d9164a9de3fcb7f2bda404c113e  data/summary_all.json
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
