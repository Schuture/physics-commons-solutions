"""Numerical candidate generation. Group all descendants at fixed height
with common angular frequencies. Nothing here is used in verification."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[k]='1'
import sys
import numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'explore'))
from blocklp import coeff,pairs
from functools import cache
wide=np.longdouble
@cache
def b(k):
    z=np.arange(1,k+1,dtype=wide)
    return np.cumprod(np.r_[wide(1),1-wide('.5')/z])
@cache
def angular(k):
    d=np.zeros((1+k//2,1+k),dtype=wide)
    for j in range(0,k+1,2):
        d[j//2,k//2-j//2:k//2+j//2+1]=b(j)*b(j)[::-1]
    return d
def value(d,p,w,order,l):
    wl=b(order)
    d=np.asarray(d,dtype=wide)
    y=(d[:,None]+np.arange(-l,l+1,2)[None,:])/np.sqrt(wide(2))
    A=[np.ones_like(y)]
    for i in range(order):
        A.append(((y-(p/2+i))*A[-1]+y*sum(A[i-j]*wl[j] for j in range(1,i+1)))/(i+1))
    return np.stack([np.sum(A[a]*A[u][:,::-1]*w,axis=1) for a,u in pairs(order)],axis=1)
def calc(l,d,p,order):
    return value(d,p,angular(l)[-1],order,l)
def block(l,d,p,order,m):
    d=np.asarray(d,dtype=wide)
    q=(3-2*np.sqrt(wide(2)))**2
    H=coeff(l,d,m)
    ans=0
    for t in range(m+1):
        f=l+2*t
        j=max(0,l-2*t)//2
        w=np.stack([H[t,2*u] for u in range(j,f//2+1)],axis=1)@angular(f)[j:]
        ans+=value(d+2*t,p,w,order,f)*q**t
    return ans
if __name__=='__main__':
    import blocklp
    rng=np.random.default_rng(72)
    for k,M in ((17,9),(27,12),(29,17),(31,18)):
        for l in (0,6,2*M):
            d=rng.uniform(l+1.38,2*M+3,32)
            A=block(l,d,1.028,k,M)
            B=blocklp.block(l,d,1.028,k,M)
            e=np.max(abs(A-B)/np.max(abs(A),axis=1)[:,None])
            print(k,M,l,"relative error",float(e))
            assert e<1.e-12

