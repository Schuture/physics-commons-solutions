#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/scaled_raw.zip' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-011566-rev4/scaled_raw.zip'
cat > .data_sha256 <<'EOF'
f518ec8f9e0f87159faef750c372f229e9fd116e65e17074acf775c279cddf33  data/scaled_raw.zip
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
