#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/esacci_atsr_5deg.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-010528-rev2/esacci_atsr_5deg.npz'
mkdir -p 'data' && curl -fL -o 'data/esacci_avhrr_am_5deg.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-010528-rev2/esacci_avhrr_am_5deg.npz'
mkdir -p 'data' && curl -fL -o 'data/esacci_avhrr_pm_5deg.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-010528-rev2/esacci_avhrr_pm_5deg.npz'
mkdir -p 'data' && curl -fL -o 'data/isccp_hgm_5deg.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-010528-rev2/isccp_hgm_5deg.npz'
mkdir -p 'data' && curl -fL -o 'data/reanalysis_20crv2c_5deg.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-010528-rev2/reanalysis_20crv2c_5deg.npz'
mkdir -p 'data' && curl -fL -o 'data/reanalysis_sst_5deg.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-010528-rev2/reanalysis_sst_5deg.npz'
cat > .data_sha256 <<'EOF'
6106249a9496b999168ebc279d4400f210851f37a0de1d0db3f0aa4943b1f802  data/esacci_atsr_5deg.npz
f64c0f7914c1bb8b298178e34f28a5d7c3838bdddbb4eb9f2f274a4bd6272910  data/esacci_avhrr_am_5deg.npz
077e82e49599e33b5410517fea863c54f42b6140c9af8fdc52c55364466af313  data/esacci_avhrr_pm_5deg.npz
97b9af4b148ed0a7cf7078cb25f171acf0e77e2a5cbc3513310979da2af4e304  data/isccp_hgm_5deg.npz
afae71d45eefeb6312fc3edf64275fcd4c36987c3021346c028148f2613a9c12  data/reanalysis_20crv2c_5deg.npz
30ec4257f2d48a36bf2db7a93fb93af3342dfd2d14ec854725fe18775559a21b  data/reanalysis_sst_5deg.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
