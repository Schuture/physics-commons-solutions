#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/ensemble_observables.json' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-006476-rev1/ensemble_observables.json'
cat > .data_sha256 <<'EOF'
111f8bb3b1467ef48bee55177b6b17937cc3cf510e3b577ebdd46d99ad6e15c6  data/ensemble_observables.json
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
