"""Small checks on block coding of phases (4N)."""
import numpy as np
from collections import Counter
import math

def short_test():
    # A finite-range phase, two coordinates. Use exact integer bins here.
    for l in [12,18]:
        w=((np.arange(2**l)[:,None]>>np.arange(l))&1).astype(np.int8)
        key=np.stack([w[:,0],w[:,1],w[:,-2],w[:,-1],w.sum(axis=1),
                      (w*np.roll(w,1,axis=1)).sum(axis=1)],axis=1)
        cnt=Counter(map(tuple,key))
        val,n=cnt.most_common(1)[0]
        z=w[(key==val).all(axis=1)]
        lower=len(w)/len(cnt)
        rng=np.random.default_rng(l)
        seq=z[rng.integers(n,size=256)].ravel()
        a=seq*np.roll(seq,1)
        b=np.stack([seq,a],axis=1)
        mean=b.mean(axis=0)
        sums=b.reshape((-1,l,2)).sum(axis=1)
        ps=np.cumsum(b-mean,axis=0)
        print('length, bins, lower, largest class, entropy/letter, max discrepancy',l,len(cnt),
               lower,n,np.log(n)/l,np.max(np.ptp(ps,axis=0)))
        assert n>=lower and np.max(abs(sums-l*mean))<1.e-10 and np.max(np.ptp(ps,axis=0))<=2*l

def estimates():
    for h in (10,20,40,80,160):
        N=2**h
        # toy constants for cost of freezing prefixes and of binning Taylor data
        cost=2*N**(-.75)*math.log(2)+24*math.log(N)*N**(-.75)
        print('log2 N, cost proxy/letter, L epsilon if epsilon=L^-4',h,cost,2.**(-3*h))
        assert 1+(-.25)*24==-5.
    # Test uniform complex power matching of bounded rotations.
    for e in (0.01,.1):
        t=np.linspace(-e,e,500)
        y=np.exp(1j*t)
        print('phase spread, |<t>|, cos lower bound',e,abs(y.mean()),math.cos(e))
        assert abs(y.mean())>=math.cos(e)
if __name__=='__main__':short_test();estimates()
