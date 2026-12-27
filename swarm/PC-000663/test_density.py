"""Coverage, interval deviations and pinching for Corollary 50.1."""
import numpy as np
from scipy.linalg import expm
from test_chain import norm,spins

def packing():
    rng=np.random.default_rng(165263)
    largest=0
    for k in range(1500):
        intervals=[]
        for a in rng.integers(0,120,size=rng.integers(1,20)):
            l=int(rng.integers(1,25))
            intervals.append(set(range(a,a+l)))
        covered=set()
        for I in sorted(intervals,key=len,reverse=True):
            if not I.intersection(covered):
                covered.update(I)
        total=len(set.union(*intervals))
        largest=max(largest,total/len(covered))
        assert total<=3*len(covered)
    print("longest-first cover max ratio",round(largest,5))

def tiling():
    L=2**90
    alpha=.009
    for l in (24.,36.,72.,240.):
        rho=np.exp(-l/16)
        h=rho*rho/10**8
        assert 8/rho*h**(1-alpha)<.125
        assert 8/rho*h*np.log(1./h)<.125
        for j in range(10,120,5):
            x=h*2.**(-j)
            y=l+np.log(1./x)+1/x**alpha
            z=l+1
            assert 8*x*y/rho<=z/2.
    # full moment sum at finitely many dyadic scales
    for l in (120.,240.):
        rho=np.exp(-l/16)
        h=rho*rho/1.e8
        W=lambda z:l+np.log(float(z))+(float(z)/128.)**alpha
        t=4*W(L)/(rho*L)
        logsum=0.
        for k in range(90):
            z=2**k
            if z>=h*L:continue
            y=np.exp(-W(z)+2*t*z)
            logsum+=(30.*L/z+2)*np.log1p(np.exp(-W(z))*np.expm1(2*t*z)/(1-y))
        assert logsum<.5*rho*L*t
    print("small density tilts, summability margins and moment sum passed")

def pinching():
    n=4
    rng=np.random.default_rng(462)
    X=rng.normal(size=(2**n,)*2)
    Z=np.diag(spins(n)[:,1])
    U=expm(1.e-4*(X-X.T))
    Q=U@np.diag(np.diag(U.T@Z@U))@U.T
    assert norm(Q-Z)<=2*norm(U.T@Z@U-Z)+1.e-12
    for t in (.4,100.,1.e4):
        v=U@np.diag(np.exp(1j*t*np.arange(2**n)))@U.T
        assert norm(v@Z@v.conj().T-Z)<=2*norm(Q-Z)+1.e-12
    print("operator pinching and uniform change passed")

packing()
tiling()
pinching()

