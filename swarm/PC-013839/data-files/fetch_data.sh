#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/isccp_hgm_5deg.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-013839-rev2/isccp_hgm_5deg.npz'
mkdir -p 'data' && curl -fL -o 'data/modis_nd_5deg.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-013839-rev2/modis_nd_5deg.npz'
mkdir -p 'data' && curl -fL -o 'data/reanalysis_sst_5deg.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-013839-rev2/reanalysis_sst_5deg.npz'
cat > .data_sha256 <<'EOF'
831b43001cee74e914886e5be0e15f2a159f5f0b6486ed06dab01b7971e0147d  data/isccp_hgm_5deg.npz
93d771fbe49b1c8dcb2cc9cb719575d19e146a74f7fa0eb4a97a7e3d778d6aa3  data/modis_nd_5deg.npz
b4d1ae15a6f680986001c3e02762d4595616ca584f82280ad0ef1dd413c17e1d  data/reanalysis_sst_5deg.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
