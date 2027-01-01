#!/bin/sh
# Download the data files of this submission into the paths the code expects and check their SHA-256.
# Run from the submission folder (the parent of data-files/).
set -e
mkdir -p 'data' && curl -fL -o 'data/coupled_trop_pac_lim.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005893-rev1/coupled_trop_pac_lim.npz'
mkdir -p 'data' && curl -fL -o 'data/godas_eq_budget.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005893-rev1/godas_eq_budget.npz'
mkdir -p 'data' && curl -fL -o 'data/soda_eq_budget.npz' 'https://github.com/Schuture/physics-commons-data/releases/download/PC-005893-rev1/soda_eq_budget.npz'
cat > .data_sha256 <<'EOF'
d5f34054d999c447419b0a212ec3f583a175d7d82275ebb20674ff7c305b29de  data/coupled_trop_pac_lim.npz
59be0da03ce6c7fdd1992edea1f1c23cbbf50f1fdc5ffcb695c810aaf9909e14  data/godas_eq_budget.npz
82cc17feb283af5281b4300e9de3c4d243c4a0f01e459d8debb694ba29b82fee  data/soda_eq_budget.npz
EOF
sha256sum -c .data_sha256 && rm -f .data_sha256
