#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/cmip6_monthly_indices.csv.gz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005894-rev1/cmip6_monthly_indices.csv.gz'
mkdir -p 'data' && curl -fL -o 'data/cmip6_unmasked_3damip.csv.gz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005894-rev1/cmip6_unmasked_3damip.csv.gz'
mkdir -p 'data' && curl -fL -o 'data/obs_trop_pac_sst.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005894-rev1/obs_trop_pac_sst.npz'
cat > .data_sha256 <<'EOF'
8ef5a03772406a98af2af79a1dcbd5dadb85ad5419aea42ab4d3c891f90051d0  data/cmip6_monthly_indices.csv.gz
620052dd7a9a99018efa20b229effc4ddd6b4f4f51c1895a2a79c68384c8a4f4  data/cmip6_unmasked_3damip.csv.gz
7f8dd1907b269609a6585423a2b52c647262d376932e2e9fc3ae71e0fddeb26e  data/obs_trop_pac_sst.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
