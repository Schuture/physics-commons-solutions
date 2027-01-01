#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'results' && curl -fL -o 'results/big_fields_2048_0.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-091676/big_fields_2048_0.npz'
mkdir -p 'results' && curl -fL -o 'results/big_fields_4096_0.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-091676/big_fields_4096_0.npz'
mkdir -p 'results' && curl -fL -o 'results/certified_2048.zip' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-091676/certified_2048.zip'
mkdir -p 'results' && curl -fL -o 'results/certified_4096.zip' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-091676/certified_4096.zip'
mkdir -p 'results' && curl -fL -o 'results/certified_512.zip' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-091676/certified_512.zip'
mkdir -p 'results' && curl -fL -o 'results/local_0_0.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-091676/local_0_0.npz'
mkdir -p 'results' && curl -fL -o 'results/local_1_0.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-091676/local_1_0.npz'
mkdir -p 'results' && curl -fL -o 'results/maps_512.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-091676/maps_512.npz'
cat > .data_sha256 <<'EOF'
2e92309699b3d87ba2a947628c6a35744a7f174249f52648d4d67bd5893ff891  results/big_fields_2048_0.npz
9b3485458ecb3eb0d127b97ebbafe7b7f111f7a55d5596e2b7881de93ad8b1cd  results/big_fields_4096_0.npz
c7961035bd914d0ca128410141e5b2f6a9e392aca8b08350e55c64c68e5b6ded  results/certified_2048.zip
f1419a56c13c919e9479e3ebf52880097f0e3d5747dddde448a4dcebdbf09a6f  results/certified_4096.zip
77c623e432e9c6decb82cfc5fbb3f337e4c32762f0b5126fcff2e2d728819114  results/certified_512.zip
abba32a4d2d546e310179ac91a03bae8951a1210c8ce2b47d7e83bd1f3acb7e3  results/local_0_0.npz
036a60276144949c5a60dc9aae5ba8d022697bd5ea2958e005dacb5bc7fb575e  results/local_1_0.npz
5232d1f438ac95a486e6d8fffc98d98d8d85df6f7b295c8aa8dadbe5d90dccb8  results/maps_512.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
