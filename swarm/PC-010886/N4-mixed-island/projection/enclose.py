#!/usr/bin/env python3
"""Optional joint enclosure after the dimension and OPE checks."""
from fractions import Fraction as F
import argparse
import json
import multiprocessing as mp
from pathlib import Path
import sys
import time

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from flint import ctx, fmpq as Q
import verify
import quick
from basis import kernels
from certify import Box, Model
from radial import require
from hull import normalized, summary, value
from halfspaces import Supporting


def inputs(short):
    m=quick if short else verify
    target=m.TARGETS if short else m.OPE
    def coefs(i):
        return tuple(Q(str(target[i,s])) for s in (1,-1))
    a,A=coefs(0)
    r,R=map(lambda f:Q(str(f)),m.RATIO)
    box=m.INNER
    s,S,e,E=[Q(t,verify.D) for t in box]
    require(Q(1,2)<s<S<e<E<3 and 0<r<R and 0<a<A)
    limits=[(s,S),(e,E),(r,R),(1/A**2,1/a**2)]
    return box,limits,coefs(1)


def one(job):
    X,prior,tasks,spins=job
    L,K=tasks[0]['L'],tasks[0]['K']
    model=Model(L,K,spins)
    require(set(model.odd)==set(spins) and set(model.even)=={j for j in spins if j%2==0})
    res=[]
    for row in tasks:
        region=Box(*[Q(x,verify.D) for x in X],row['t'])
        p=Supporting(model,region,row['alpha'])
        p.prior=prior
        z=p.check()
        res.append((z.groups,getattr(p,'plane',None)))
    return spins,res


def group(X,prior,rows,n):
    L,K=rows[0]['L'],rows[0]['K']
    require(all((row['L'],row['K'])==(L,K) for row in rows))
    for row in rows:
        require(set(row)=={'L','K','alpha','t'})
        verify.validate(dict(row,box=X))
        require(len(row['alpha'])==5*(L+1)*(L+3)//8)
    kernels(L)
    if n==1:
        batches=[one((X,prior,rows,list(range(K-1))))]
    else:
        n=min(K-1,n)
        sets=[[0]]+[[] for j in range(n-1)]
        for i in range(K-2):
            k,j=divmod(i,n-1)
            sets[n-1-j if k%2 else 1+j].append(i+1)
        with mp.get_context('fork').Pool(n) as pool:
            batches=pool.map(one,[(X,prior,rows,l) for l in sets])
    require(sorted(j for g,z in batches for j in g)==list(range(K-1)))
    require(all(len(z)==len(rows) for g,z in batches))
    out=[]
    for i in range(len(rows)):
        ans=[z[i] for g,z in batches]
        trial=[v for count,v in ans if v is not None]
        require(len(trial)==1 and sum(count for count,v in ans)==K//2+(K-1)+3)
        out.append(trial[0])
    return out


def reference(limits,planes):
    s=Q(518148806,10**9)
    e=Q(141262528,10**8)
    a=Q(105185373,10**8)
    b=Q(153244304,10**8)
    x=normalized(limits,(s,e,b/a,1/a**2))
    require(all(abs(t)<1 for t in x) and all(value(row,x)<0 for row in planes),
            'reference point outside cuts')
    print('Reference point inside half-spaces')


def run(short,n):
    ctx.prec=160
    ctx.threads=1
    t=time.perf_counter()
    X,limits,bc=inputs(short)
    name='quick' if short else 'full'
    print('After',name,'dimension and OPE bounds',X,flush=True)
    grouped={}
    for s in (HERE/(name+'.jsonl')).read_text().splitlines():
        r=json.loads(s)
        grouped.setdefault((r['L'],r['K']),[]).append(r)
    planes=[]
    for (L,K),records in sorted(grouped.items()):
        print('L',L,'K',K,'rows',len(records),flush=True)
        for g in group(X,limits[2:],records,n):
            print('PASS',g,flush=True)
            planes.append(g)
    require(planes,'no half-spaces')
    reference(limits,planes)
    V,W,f=summary(limits,planes,bc)
    if short:require(f<=Q(3561,10000),'area')
    else:require(0<10*f<3,'area')
    print('PROJECTED ENCLOSURE VERIFIED',name,'in',verify.perf_counter_ms(t),'ms')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--quick',action='store_true')
    ap.add_argument('--workers',type=int,default=8,choices=range(1,9))
    args=ap.parse_args()
    run(args.quick,args.workers)
