"""Dyadic profile comparisons and many-disjoint-witness exponent arithmetic."""
import numpy as np
from math import log,exp
def check():
    K=100
    a=1.e-8;s=1.e-12
    xi=s*a/(1.e6*K)
    eta=1.e-30*xi/K**2
    h=1.e-14
    rho=1/(5000*K)
    assert eta<h*xi/(10000*K**2)
    alpha=1.e-4
    assert (eta/50)**alpha>.95
    assert (h/(5*K))**alpha>.95
    # At r0 large, W is very large. The estimates verify how the
    # exponential profiles are transported, not an onset field strength.
    for r in [rho,xi/(250*K)]:
        h0=h if r==rho else 4*eta
        assert 8/r*h0**(1-alpha)<.125
    # z and L are dyadic. Test in log coordinates to avoid underflow.
    for b in [1,5,10]:
        for N in [0,100,10000]:
            def weight(j,c=1.):
                return c*(1.e5+b*j*log(2)+2**((j-N)*alpha))
            for m in [1,30,50,400,20000,70000]:
                w=weight(m)
                for r,h0 in [(rho,h),(xi/(250*K),4*eta)]:
                    for z in range(max(0,m-2000),m+1):
                        x=2.**(z-m)
                        if x>h0:continue
                        # log of p_z times tilt no bigger than -weight(z)/2
                        assert 8*w*x/r<=weight(z)/2
                for ratio in [h/(2*K),xi/1000, eta/16,1.,4.]:
                    small=weight(max(0,m+np.log2(ratio)))
                    assert 2*small>=1.85*w
                    assert 1.5*small>=1.38*w
    # Numerical finite example of the maximum disjoint sum and the tile
    # mgf product. Overlapping intervals use independent fair bits.
    def test(L):
        from itertools import product
        lengths=[2,4,8]
        x=np.array(list(product([0,1],repeat=L)))
        n=len(x); best=np.zeros((n,L+1),int); tile={}
        for j in range(1,L+1):
            best[:,j]=best[:,j-1]
            for z in lengths:
                if j>=z:
                    a=x[:,j-z:j]
                    hit=(a.sum(axis=1)==z)
                    best[:,j]=np.maximum(best[:,j],best[:,j-z]+z*hit)
                    tile.setdefault((z,(j-z)//z),np.zeros(len(x),bool))[:] |=hit
        # p_z is the maximum probability of any witnessing bit run
        # within a z-wide tile. Truncated end tiles cost less.
        p={z:max(w.mean() for (v,j),w in tile.items() if v==z) for z in lengths}
        t=.05
        logbound=sum(log(1+p[z]*(exp(2*t*z)-1)/(1-p[z]*exp(2*t*z))) for z,j in tile)
        value=np.exp(t*best[:,-1]).mean()
        assert value<=exp(logbound)
        print("tile test L=%d, exact mgf %.7g, product %.7g"%(L,value,exp(logbound)))
    test(12); test(16)
    print("stretched exponential profiles and small-witness tilts passed")
if __name__=='__main__':check()
