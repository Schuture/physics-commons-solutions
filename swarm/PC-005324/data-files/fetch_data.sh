#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data/banks' && curl -fL -o 'data/banks/bank_QGSJetII04_s104.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005324-rev1/bank_QGSJetII04_s104.npz'
mkdir -p 'data/banks' && curl -fL -o 'data/banks/bank_Sibyll23d_s101.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005324-rev1/bank_Sibyll23d_s101.npz'
cat > .data_sha256 <<'EOF'
86f39c8a77d840fa9a2a02caf24de38bbbe6a06cacf1772935a9b746c222cd35  data/banks/bank_QGSJetII04_s104.npz
25c86127d5c2b8f12b3bff195b00da5ab59a50d12332fda21e1ca46455546ff8  data/banks/bank_Sibyll23d_s101.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
