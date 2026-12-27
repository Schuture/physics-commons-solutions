"""Fine and coarse projections, analytic extrapolation and scales."""
import numpy as np
from itertools import product
from math import log,exp
from test_chain import spins,hamiltonian
rng=np.random.default_rng(85173)

def project():
    n=5
    # Alphabet is represented by two bits. First bit coarse.
    bits=np.array(list(product(range(4),repeat=n)))
    def ok(s):
        for i in range(n-2):
            L=s[i:i+3]
            if max(L)>=2 and sum(v>0 for v in L)>2:
                return False
        return True
    modes=[u for u in product(range(4),repeat=n) if ok(u)]
    def chi(u):
        a=np.array(u)
        flips=(bits&a)
        return np.prod(1-2*((flips==1)|(flips==2)).astype(int),axis=1)
    R=np.column_stack([chi(u) for u in modes])
    good=np.ones(len(bits))
    # rare exclusions on full words
    good[np.all(bits==1,axis=1)|np.all(bits==2,axis=1)]=0
    good[317]=0
    B=R@np.linalg.solve(R.T@(good[:,None]*R), np.eye(len(modes))[:,0]*len(good))
    den=good*B
    assert min(B)>0
    err=max(abs(R.T@den/len(den)-np.eye(len(modes))[:,0]))
    for idx in [[0,1,3,4],[0,2,3],[0,1],[0,3,4]]:
        ids=bits[:,idx]@(4**np.arange(len(idx)))
        assert np.max(abs(np.bincount(ids,weights=den)/4**(n-len(idx))-1))<1.e-12
    ids=(bits%2)@(2**np.arange(n))
    assert np.max(abs(np.bincount(ids,weights=den)/2**n-1))<1.e-12
    assert err<1.e-13
    print("levels, rank, projection residual, min multiplier",len(bits),len(modes),f"{err:.2g}",round(min(B),6))

def homogeneity():
    worst=0
    for W in (13,20,200):
        for n in (3,4,5):
            t=rng.uniform(.25,.75,n)
            S=spins(n)
            E=hamiltonian(np.zeros(n))[0]/(2*W)
            for a in (.95,1.002,1.05):
                v,U=np.linalg.eigh(np.diag(S@t)+a*E)
                z,V=np.linalg.eigh(np.diag(S@(t/a))+E)
                assert max(abs(v/a-z))<1.e-12
                g,h=(U**2).T@S,(V**2).T@S
                err=np.max(abs(g-h))
                assert err<3.e-9
                worst=max(worst,err)
    print("ray scaling and field derivatives maximum error",f"{worst:.4g}")

def circle():
    # interpolate from a small interval near 1 to the unit circle about 0
    for m in range(2,9):
        L=.02
        a=1+L*np.linspace(-.5,.5,m)
        z=np.exp(1j*np.arange(32)*2*np.pi/32)
        c=rng.normal(size=(16,2))
        c=(c[:,0]+1j*c[:,1])*100.**(-np.arange(len(c)))
        f=lambda x: np.polynomial.polynomial.polyval(x,c)
        val=np.zeros_like(z)
        total=np.zeros(len(z))
        for i in range(m):
            l=np.ones_like(val)
            for j in range(m):
                if i!=j: l*=(z-a[j])/(a[i]-a[j])
            val+=l*f(a[i]);total+=abs(l)
        assert max(total)<=m*(16*m/L)**(m-1)
        assert max(abs(val-f(z)))<100*(4/20)**m+1.e-14*max(total)*max(abs(f(a)))
        assert max(abs(f(z)))>=max(abs(c))
    # degree budget in logs for R=2^k, S=R^5; use log arithmetic
    for k in (16,32,64,128,256):
        u=(1000*k)**.5
        assert 3*k*log(2)+4*log(u)<5*k*log(2) or k<32
    print("circle interpolation, Cauchy lower estimates and degree margins passed")
if __name__=='__main__':
    project()
    homogeneity()
    circle()
