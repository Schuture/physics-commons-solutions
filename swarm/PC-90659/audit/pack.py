"""Sanity tests for the elementary logarithmic comparison in P2."""
from itertools import product
import numpy as np
from math import sqrt, log, ceil
from scipy.special import logsumexp
rng=np.random.default_rng(76531)

for d in (2,4,6):
    T=rng.normal(size=(13,d))
    T=np.vstack([np.zeros((1,d)),T,-T])
    G=rng.normal(size=(30000,d))
    Norm=lambda A:np.max(np.abs(A@T.T),axis=-1)
    norms=Norm(G)
    M=norms.mean()
    R=np.linalg.norm(T,axis=1).max()
    assert np.mean(norms<=2*M)>.5 and R < 1.34*M
    X=np.array(list(product([-1.,1.],repeat=d)))
    for p in (2,4,8,16):
        left=np.mean(Norm(X)**p)**(1/p)
        assert left <= 100*(1+log(1+d)+sqrt(p))*M
    J=ceil(log(max(2,d),2)/2)
    at=[(0,list(range(len(T))))]
    for j in range(1,J+1):
        r=R*2**(-j)
        a=9*M/r**2
        nxt=[]
        for root,bucket in at:
            children=[]
            for k in bucket:
                c=next((v for v in children if np.linalg.norm(T[k]-T[v[0]])<=r),None)
                if c is None:children.append((k,[k]))
                else: c[1].append(k)
            nxt.extend(children)
            count=len(children)
            assert log(count)<=log(2)+162*(M/r)**2
            for u,_ in children:
                v=a*(T[u]-T[root])
                assert v@v/2<=162*(M/r)**2+1e-10
                x=G[:120]
                logw=lambda z: -np.sum(z*z,axis=1)/2
                assert (logsumexp([logw(x+v),logw(x-v)],axis=0)+1e-9 >= log(2)+logw(x)-v@v/2).all()
                for t,_ in children:
                    if t==u:continue
                    D=T[u]-T[t]
                    assert a*(D@D)>8*M
        at=nxt
        assert log(len(at))<=220*(M/r)**2
    assert max(np.linalg.norm(T[i]-T[t]) for t,rows in at for i in rows)<=R/sqrt(d)+1e-12
    print('dimension',d,'estimated Gaussian mean',round(M,6),'levels',J,'terminal centers',len(at))
print('PASS. Gaussian pairing, separation, local and global packing, and residual.')

