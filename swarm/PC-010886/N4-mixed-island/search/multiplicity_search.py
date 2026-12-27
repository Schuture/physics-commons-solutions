#!/usr/bin/env python3
"""Reproduce the two auxiliary order-seven search examples."""
import sys,os,argparse
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[key]='1'
from flint import ctx
import tables,oracle
import numpy as np,json,time
import survey

class Proxy:
    def __init__(self,T):self.T=T
    def __getattr__(self,x):return getattr(self.T,x)
    def frame(self,s,e,mixed=True,only=False,edge=None,ope=None):
        T=self.T
        u,l,v,t=oracle.frame(T,s,e,mixed,only,edge,ope)
        if mixed:
            # Only the even block at e, with an arbitrary Gram matrix.
            l[0,T.n:]=0
        else:
            # The sum of the identity and the scalar block at e,
            # up to the positive factor (4R)^(-e).
            l=T.light(e,0)[0]@T.k(s,1)+(4*oracle.R)**(-e)*u
        return u,l,v,t

B=(518130000,518180000,1412370000,1412970000)
def solve(L,mix,sc,box=B):
    t=time.perf_counter()
    W=tables.Tables(L,28,sc=sc,MXL=15)
    T=Proxy(W)
    y,info=oracle.search(T,*survey.real(box),mixed=mix,return_info=True,lights=3 if mix else 0,
                         cut=.08,maxround=32,merge=True,warm=True)
    print('Search',L,mix,sc,info,round(time.perf_counter()-t,3),flush=True)
    if y is None:return
    d=dict(L=L,K=T.K,t=6,box=list(box),alpha=[int(round(float(x)*1.e28)) for x in y])
    return d
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--compare',action='store_true')
    args=ap.parse_args()
    candidates=[]
    for mix in [False,True]:
        d=solve(7,mix,6.)
        if d is None:raise ValueError('no candidate')
        candidates.append(d)
    with args.out.open('x') as f:
        for v in candidates:print(json.dumps(v,separators=(',',':')),file=f)
    if args.compare:
        ref=HERE.parent/'multiplicity.jsonl'
        print('same rows',candidates==list(map(json.loads,ref.read_text().splitlines())))
