#!/usr/bin/env bash
# usage: drive.sh case threads : rebuild matrix.txt, search tree, then check the tree with the exact verifier
set -euo pipefail
R=<review-run>
c=$1; export OMP_NUM_THREADS=$2 OMP_THREAD_LIMIT=$2 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
W=$R/.tmp/work_$c; for p in dft proof zone search; do cp $R/.tmp/replay/$p $W/; done
cd $R/.tmp/replay/voxel
date
python3 -B verify.py $c $W generate
date
k=$(python3 -c "import json;d=json.load(open('$c/case.json'));print(*d['kA'],*d['kB'])")
echo "--- exact verifier on the regenerated tree"
$W/zone $W/matrix.txt $c/tree.bin $k
sha256sum $c/tree.bin; ls -la $c/tree.bin
date
