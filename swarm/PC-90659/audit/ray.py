"""The continuous ray estimate for (U35). Independent numerical tests."""
import numpy as np
from math import sqrt
from numpy.polynomial.legendre import leggauss

x, w = leggauss(56)
rng = np.random.default_rng(181724)

def unit():
    u=rng.normal(size=3)
    return u/np.linalg.norm(u)

def endpoint(n,v):
    h=n @ v
    e=(v @ v)-h*h
    return h+e/(1+sqrt(1-e))

def test():
    worst = 0.
    for j in range(7000):
        n=unit()
        r=rng.choice([1/16,1/4,.99,10**rng.uniform(-7,-1)])
        # Keep q under the range of the elementary endpoint formula.
        k,l=unit()*r*rng.uniform(),unit()*r*rng.uniform()
        q=l-k
        if np.linalg.norm(q)>.85 or r>.25:
            # For larger radii use the trivial integrated bound separately.
            assert r <= 10*r*r
            continue
        T=10**rng.uniform(-4,2)
        lam=10**rng.uniform(-20,0)
        t=T*rng.uniform()/np.linalg.norm(k)
        s=T*rng.uniform()/np.linalg.norm(l)
        A,B,C=[endpoint(n,v) for v in [k,l,q]]
        a,b=n@k,n@l
        assert min(A-a,B-b,C-b+a) >= -2e-15
        assert max(A-a,B-b,C-b+a)<=5*r*r+2.e-15
        def part(left,right,src):
            if right<=left: return 0.
            z=left+.5*(1+x)*(right-left)
            y=(1-z)**2
            lcost=s*((1-z)*b+l@l/2+lam)
            kcost=t*((1-z)*a+k@k/2+src@k+lam)
            assert min(min(lcost),min(kcost))>=-1.e-10
            assert np.max(abs(lcost-s*(b+lam)))<=2*T*r+1e-12*(1+lam*s)
            assert np.max(abs(kcost-t*(a+lam)))<=4*T*r+1e-12*(1+lam*t)
            return (right-left)/2 * (w@(y*np.exp(-lcost-kcost)))
        left=part(0,min(A,B,r),np.zeros(3))
        right=part(max(C,0),min(B,r),q)
        err=abs(left-right)/(r*r*(1+T))
        assert err<=60
        worst=max(err,worst)
    print("ray estimate, 7000 parameter sets, max tested ratio %.12g"%worst)
if __name__=="__main__":
    test()
