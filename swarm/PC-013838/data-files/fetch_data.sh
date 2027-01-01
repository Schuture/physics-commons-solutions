#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/cmip6_Tstar_2deg.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-013838-rev2/cmip6_Tstar_2deg.npz'
cat > .data_sha256 <<'EOF'
f9b2558368370756aff1b99b6331a781cdca36bb0e45cee9017d568a2689a7b2  data/cmip6_Tstar_2deg.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
