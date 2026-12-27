"""Finite tests of complex conditioning, oscillation and multi-radius estimates."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from math import exp,log
from itertools import product

def check(n):
    X=np.array(list(product((-1,1),repeat=n)))
    # circle, two-site interactions
    P=X*np.roll(X,1,axis=1)
    base=.15*P.sum(axis=1)
    rng=np.random.default_rng(276213)
    corr=rng.uniform(-1,1,(n,2))+1j*rng.uniform(-1,1,(n,2))
    tilt=.0003*(P@corr[:,0]+X@corr[:,1])
    # sup per edge < .001
    b0=np.exp(base);b=np.exp(base+tilt)
    s=3;A={j%n for j in range(-s,s+1)}
    ext=[(-s-1)%n,(s+1)%n]
    mx=er=0
    w=lambda u,M:u[M]/u[M].sum()
    pred=lambda v:np.array([v.real,1-v.real])
    def compare(M):
        pr=np.sum(b0[M]*(X[M,0]+1)/2)/b0[M].sum()
        res=np.sum(b[M]*(X[M,0]+1)/2)/b[M].sum()
        return pred(pr),np.array([res,1-res])
    # all interior pin subsets & assignments, station 0 free
    for pin in product((-1,0,1),repeat=len(A)-1):
        M=np.ones(len(X),dtype=bool)
        for a,c in zip(sorted(A-{0}),pin):
            if c:M&=X[:,a]==c
        ps=[];vs=[]
        for a,c in product((-1,1),repeat=2):
            m=M&(X[:,ext[0]]==a)&(X[:,ext[1]]==c)
            p,v=compare(m)
            ps.append(p);vs.append(v)
            delta=exp((2*s+2)*.001)-1
            assert sum(abs(p-v))<=2*delta/(1-delta)
        err=max(sum(abs(x-y)) for x in ps for y in ps)
        er=max(er,err)
        marginal=np.array([sum(b[M&(X[:,ext[0]]==a)&(X[:,ext[1]]==c)]) for a,c in product((-1,1),repeat=2)])
        marginal/=sum(marginal)
        bound=1.1
        assert sum(abs(marginal))<=bound**2
        assert max(abs(marginal@vs-compare(M)[1]))<1.e-10
        up=1+(err+2*delta/(1-delta))*bound**2
        tv=sum(abs(compare(M)[1]));mx=max(mx,tv)
        assert tv<=up<bound
    print('sites',n,'max single-site norm %.9f'%mx,'max oscillation %.9f'%er)
def threetorus():
    rng=np.random.default_rng(221391)
    for j in range(1,12):
        theta=np.exp(2j*np.pi*np.arange(8192)/8192)
        a=rng.normal(size=j+1)+1j*rng.normal(size=j+1)
        def sup(x,y):
            return max(abs(np.polynomial.polynomial.polyval(x*theta/y,a)))*y**j
        for x,y in [(3,1),(.8,.35),(.005,3)]:
            assert sup(x,y)**2<=sup(x*x,1)*sup(1,y*y)*(1+1e-4)
    # scale sums for cubic terms, 3u>3 and 2u+k>3
    for u,k in [(1.02,1.07),(1.31,1.08),(1.55,1.33),(1.68,1.1)]:
        for n in (10,50,120,204):
            a=np.arange(n).astype(float)
            b=a+1
            lam=2.**(-u*a)
            es=[sum((2.**((a-j)*(3-k))*b**12*lam**2)[j:]) for j in range(n)]
            bd=b**12*lam**2*sum(b**12*2**(-a*(2*u+k-3)))
            assert np.all(es<=bd*(1+1e-10))
            assert sum(2**(3*a)*lam*np.array(es))<=sum(2**(3*a)*lam*bd)*(1+1e-10)
    print('sampled logarithmic interpolation and cubic series estimates passed')
if __name__=='__main__':
    check(10)
    check(11)
    threetorus()
