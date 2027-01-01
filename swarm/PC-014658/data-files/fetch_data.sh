#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/cmip6_monthly_bundle.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-014658-rev1/cmip6_monthly_bundle.npz'
mkdir -p 'data' && curl -fL -o 'data/cmip6_picontrol_bundle.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-014658-rev1/cmip6_picontrol_bundle.npz'
mkdir -p 'data' && curl -fL -o 'data/maps_5deg_trends_bundle.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-014658-rev1/maps_5deg_trends_bundle.npz'
cat > .data_sha256 <<'EOF'
89ba74b828c58ac959de63623183ec39bf99ed56039cc0f8edb0067b0720fc0c  data/cmip6_monthly_bundle.npz
d246bcbf5dbcb4fb873191c464400c4666b127e679c7ef6b99a149671d089a0b  data/cmip6_picontrol_bundle.npz
be4d0d96e0c9347671cc571623d665a00511fdfa198d952f44896f1d55d721c9  data/maps_5deg_trends_bundle.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
