#!/usr/bin/env bash
# tamper.sh tag case key value : replace one endpoint (units 2^-24) by a FALSE one, rebuild the matrices, let the search look for a cover. Must fail.
R=<review-run>; tag=$1; c=$2
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
D=$R/.tmp/tamper/$tag; mkdir -p $D/work $D/voxel/$c; cp $R/.tmp/replay/{arith.hpp,form.hpp,zone.cpp} $D/; cp $R/.tmp/replay/voxel/*.py $D/voxel/
cp $R/files/material/voxel/$c/{case.json,mag.z,trial.z} $D/voxel/$c/; chmod -R u+w $D
for p in dft proof zone search; do cp $R/.tmp/replay/$p $D/work/; done
python3 - "$D/voxel/$c/case.json" $3 $4 <<'P'
import json,sys
f,k,v=sys.argv[1:]; d=json.load(open(f)); print("original",k,d[k]/2**24,"-> tampered",float(v)); d[k]=round(float(v)*2**24); json.dump(d,open(f,"w"))
P
cd $D/voxel; timeout 200 python3 -B verify.py $c $D/work generate 2>&1 | grep -v -E "^  File|Traceback|subprocess"; rm -f $D/work/*.bin $D/voxel/$c/*.z
