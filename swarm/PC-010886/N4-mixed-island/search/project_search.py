#!/usr/bin/env python3
"""Optional independent replay of the supporting-plane search (numerical)."""
from pathlib import Path
import sys,os
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[key]='1'
import argparse,json
import time
import oracle,survey,stable,tables
from certify import Model


def search(jobs):
    prev=None
    for k,row in enumerate(jobs,1):
        L,K,scale,n,beta=(row[t] for t in ('L','K','scale','stable','center_bias'))
        key=L,K,scale,n,beta
        if key!=prev:
            T=tables.Tables(L,K,sc=scale,MXL=survey.settings[L][1])
            if n:T=stable.Stable(T,Model(L,K),order=n,nworkers=1,beta=beta)
            prev=key
        alpha,info=oracle.search(T,*survey.real(row['box']),supports=row['supports'],return_info=True,**row['options'])
        print('trial',k,row['label'],info,flush=True)
        if alpha is None:raise ArithmeticError('no candidate')
        v=T.rounded(alpha) if n else [int(round(float(x)*1.e28)) for x in alpha]
        yield dict(L=L,K=K,t=row['t'],alpha=v)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--quick',action='store_true')
    ap.add_argument('--compare',action='store_true')
    args=ap.parse_args()
    t=time.perf_counter()
    name='quick' if args.quick else 'full'
    jobs=[json.loads(z) for z in (HERE/('projection-'+name+'.jsonl')).read_text().splitlines()]
    with args.out.open('x') as f:
        for row in search(jobs):print(json.dumps(row,separators=(',',':')),file=f,flush=True)
    if args.compare:
        ref=HERE.parent/'projection'/(name+'.jsonl')
        print('same rows',list(map(json.loads,ref.read_text().splitlines()))==list(map(json.loads,args.out.read_text().splitlines())))
    print('Search seconds',round(time.perf_counter()-t,3))
