"""Power, pinching and polynomial estimates for a one-length test."""
from purity_checks import heisenberg
import numpy as np
from math import log,exp
from scipy.linalg import expm,eigvalsh

def run(n,t):
    H=heisenberg(.5,n).toarray().real
    r=np.arange(1<<n)[:,None]>>np.arange(n)&1
    s=(-1.)**r[:,::2].sum(1)
    H=H*np.outer(s,s)
    D=expm(-t*H)
    rng=np.random.default_rng(43812)
    y=np.exp(r@rng.normal(size=n)*.4)
    D=D*np.outer(y,y)/np.trace(D)
    def vect(A,k):
        return A.diagonal()[k].sum(), eigvalsh(A[np.ix_(k,k)])[::-1] if np.any(k) else []
    ratio=0.
    for l in range(1,n+1):
        for start in range(0,len(D),1<<l):
            e=np.arange(start,start+(1<<l))
            h=r[e,:l].sum(1)
            a=D[np.ix_(e,e)]
            vals=[vect(a,h==j) for j in range(l+1)]
            for j in range(1,l):
                tl,wl=vals[j-1];mid,w=vals[j];tr,wr=vals[j+1]
                assert w[1]<=np.sqrt(wl[0]*wr[0])+1.e-11
                p=sum(vect(a,(h==j)&(r[e,l-1]==d))[1][0] for d in (0,1))
                assert p<=w[0]+w[1]+1.e-11
                assert mid-w[0]<=l*np.sqrt(tl*tr)+1.e-11
                if tl*tr>1.e-23:ratio=max(ratio,(mid-w[0])/np.sqrt(tl*tr))
    print('n,t, max (trace-max)/geometric',n,t,ratio)

def margins():
    for L in [12*log(10),32,55,100,200]:
        n=exp(L)
        assert 200*L<=n**.4
        assert 2*n**.4<=n**.45
        assert 3*n**2.6*(n**(-3)+n**(.45-8))<1/64
        assert n**(-2+.45)<1.e-8
        assert (1-exp(-1/1000))/4>=n**(-.4)
        assert 4*n**1.2<=n**1.3
        assert 32<=n**.8
        print("n, T/n^1.4, charge constant times n^.4",n,200*L*n**(-.4),(1-exp(-1/1000))/4*n**.4)
if __name__=='__main__':
    for n in [4,6,8]:
        for t in [.3,1,3,10]:run(n,t)
    margins()

