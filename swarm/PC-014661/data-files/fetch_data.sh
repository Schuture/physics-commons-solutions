#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/damip_bundle.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-014661-rev1/damip_bundle.npz'
mkdir -p 'data' && curl -fL -o 'data/obs_sst_compact.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-014661-rev1/obs_sst_compact.npz'
cat > .data_sha256 <<'EOF'
c46f78e94cb64d1deeeefffa7ea5f7931872d4266454011285e4c70c79be959e  data/damip_bundle.npz
9019de2dcf03a91b0c0b9364d1215778e3087e9952b512772a038b9c2cfb3d2c  data/obs_sst_compact.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
