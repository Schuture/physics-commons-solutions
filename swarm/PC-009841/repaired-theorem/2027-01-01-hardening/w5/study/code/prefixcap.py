"""Predict H>18 from the first t click positions in the high run, plus
a fresh cohort. Haar-averaged exchangeability, no conditioning on U.
"""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
from functools import lru_cache
from math import comb,fsum,sqrt
from multiprocessing import Pool
from time import monotonic
import numpy as np
from optics import Data,haar
from truth import point

def replay(job):
    new,j,t=job
    rng=np.random.default_rng([31122026 if not new else 916021,
        sum((r+1)*ord(c) for r,c in enumerate('truth')),3,j])
    U=haar(rng,400,8)
    ex=Data(rng,U,point(.02,.8),400,0,18)
    ex.repair=True
    C=[]
    s=0
    lp=ex.loghet
    for z in range(t):
        if s==400:break
        target=lp+np.log(rng.random())
        top=ex.logmass(400,C)
        assert top<=lp+2.e-6
        if top>=target:break
        left,right=s,400
        while right>left+1:
            mid=(left+right)//2
            if ex.logmass(mid,C)>=target:left=mid
            else:right=mid
        C.append(left)
        s=right
        if z<t-1:lp=ex.logmass(s,C)
    return [0]+[x+1 for x in C]+[-1]*(t-len(C)),ex.reruns

@lru_cache(None)
def spectrum():
    v=[[] for _ in range(401)]
    v[0].append((5/9)**4)
    for i in range(1,201):
        n=2*i
        b=comb(i+3,3)*(5/9)**4*(4/9)**i
        for h in range(1,n+1):
            v[h].append(b*(comb(n-1,h-1)/comb(399+n,n)))
    p=list(map(fsum,v))
    assert abs(sum(comb(400,h)*x for h,x in enumerate(p))-1)<1e-13
    return p

@lru_cache(None)
def risk(t,s):
    if s<0:return 0.
    ph=spectrum()
    w=[comb(400-s,h-t)*ph[h] for h in range(t,401-s+t)]
    return fsum(w[19-t:])/fsum(w)

def tail(weights):
    p=np.array([1.])
    for z in weights:p=np.convolve(p,[1-z,z])
    return p[35:].sum()

if __name__=='__main__':
    start=monotonic()
    with Pool(2) as pool:
        for new,N,t in [(False,1200,14),(True,6400,8)]:
            rows=pool.map(replay,((new,j,t) for j in range(N)),chunksize=2)
            a=np.array([row[0] for row in rows])
            print('cohort','fresh' if new else 'high','N',N,'192bit_evaluations',sum(r[1] for r in rows))
            print('t reached avg_risk SE predicted_count P_at_least_35_conditional')
            for z in [0,1,2,4,6,8,10,12,14]:
                if z>t:continue
                w=np.array([risk(z,int(s)) for s in a[:,z]])
                p='-' if new else '%.7g'%tail(w)
                print(z,int(np.sum(a[:,z]>=0)),'%.9g %.5g %.6g'%(w.mean(),w.std()/sqrt(N),w.sum()),p,flush=True)
    print('seconds',round(monotonic()-start,1))
