#!/usr/bin/env python3
"""Low-order regression test of shared supplemental calculations.

Use the actual quick projection and a separate, already excluded
rectangle to exercise the spin-two projection. Check the affine planes
by equality to the ordinary unshared code. No Ward bound is inferred.
"""
from pathlib import Path
import json,time
from collections import defaultdict
from flint import ctx
from radial import require
import verify as v
from extras import Supplement
import enclose as p


def run():
    t=time.perf_counter()
    ctx.prec=160
    ctx.threads=1
    group=Supplement.__new__(Supplement)
    X,limits,b=group.inputs=p.inputs(True)
    group.prior=limits[2:]
    group.rows=defaultdict(list)
    group.ward_keys=set()
    group.output=defaultdict(list)
    ls=(Path(__file__).resolve().parent/'projection'/'quick.jsonl').read_text().splitlines()
    rows=list(map(json.loads,ls))
    L,K=key=(rows[0]['L'],rows[0]['K'])
    reference=p.group(X,group.prior,rows,2)
    for j,r in enumerate(rows):
        require((r['L'],r['K'])==key)
        group.rows[key].append(('cut#'+str(j),dict(r,box=X)))
    name,r=next((name,r) for name,r in v.readfiles(['outer']) if r['L']==L and
                r['K']==K and len(r['alpha'])==5*(L+1)*(L+3)//8 and r['box'][0]>v.D//2)
    group.ward_keys.add(key)
    group.rows[key].append(('stress#example',r))
    print('Test stress expression only on excluded tile',name,flush=True)
    v.SUPPLEMENT=group
    check=v.by_spin({key:[(name,r)]},2)
    v.SUPPLEMENT=None
    require(check[key][0][1]==v.expected_groups(r))
    planes=group.totals()
    require(planes==reference,'two constructions of the supporting planes')
    print('EXTRAS AUDIT PASSED',len(planes),'matched planes',v.perf_counter_ms(t),'ms')

if __name__=='__main__':run()
