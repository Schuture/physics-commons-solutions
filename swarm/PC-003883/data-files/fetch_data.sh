#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data/aprp_clim2d' && curl -fL -o 'data/aprp_clim2d/CESM2_1pct_fix.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003883-rev1/CESM2_1pct_fix.npz'
mkdir -p 'data/aprp_clim2d' && curl -fL -o 'data/aprp_clim2d/CESM2_1pct_withism.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003883-rev1/CESM2_1pct_withism.npz'
mkdir -p 'data/aprp_clim2d' && curl -fL -o 'data/aprp_clim2d/CESM2_ssp585_withism__y2015_2034.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003883-rev1/CESM2_ssp585_withism__y2015_2034.npz'
mkdir -p 'data/aprp_clim2d' && curl -fL -o 'data/aprp_clim2d/CESM2_ssp585_withism__y2080_2099.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003883-rev1/CESM2_ssp585_withism__y2080_2099.npz'
mkdir -p 'data/aprp_clim2d' && curl -fL -o 'data/aprp_clim2d/CESM2_ssp585_withism__y2130_2149.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003883-rev1/CESM2_ssp585_withism__y2130_2149.npz'
mkdir -p 'data/aprp_clim2d' && curl -fL -o 'data/aprp_clim2d/CESM2_ssp585_withism__y2180_2199.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003883-rev1/CESM2_ssp585_withism__y2180_2199.npz'
mkdir -p 'data/aprp_clim2d' && curl -fL -o 'data/aprp_clim2d/CESM2_ssp585_withism__y2230_2249.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003883-rev1/CESM2_ssp585_withism__y2230_2249.npz'
mkdir -p 'data/aprp_clim2d' && curl -fL -o 'data/aprp_clim2d/CESM2_ssp585_withism__y2280_2299.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003883-rev1/CESM2_ssp585_withism__y2280_2299.npz'
mkdir -p 'data/aprp_clim2d' && curl -fL -o 'data/aprp_clim2d/UKESM1ice_1pct_withism.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-003883-rev1/UKESM1ice_1pct_withism.npz'
cat > .data_sha256 <<'EOF'
ba72df8f78ea6b51b2c53d9a1374e060b367eb50b3b8658b31543b4a2a21406e  data/aprp_clim2d/CESM2_1pct_fix.npz
fcbe60dc665e96fa52fd82ec5f08459b7feb2f93589c887c078eb5b530ec960f  data/aprp_clim2d/CESM2_1pct_withism.npz
b28c35598ec89149624a6c4c34590a0edbbe825877bdba326dc8d2580b92bed2  data/aprp_clim2d/CESM2_ssp585_withism__y2015_2034.npz
7e58b5bd83994b559893e83c4ae597e5039f4f07c83874f6cc25c80217a6cfa5  data/aprp_clim2d/CESM2_ssp585_withism__y2080_2099.npz
14e125c5b49568a7c87e36a47d8ad2ead6514ccb677b6292fae29d98012db1fc  data/aprp_clim2d/CESM2_ssp585_withism__y2130_2149.npz
973c25bfed373b2dd5e4dcca69c33bf0b349b4426c6e003e8cc547a08c4f9f66  data/aprp_clim2d/CESM2_ssp585_withism__y2180_2199.npz
fe30439ea9a73007b7a7490fd6e6d195ddb1a3966462529b96fe75c813b74c1a  data/aprp_clim2d/CESM2_ssp585_withism__y2230_2249.npz
0a769c38717315a67ec152f77a48674e67a086a310478251094942087710e2e2  data/aprp_clim2d/CESM2_ssp585_withism__y2280_2299.npz
118239b82e35f6bb0066359e2529d68913a938564607394e1fe1c107bded37b0  data/aprp_clim2d/UKESM1ice_1pct_withism.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
