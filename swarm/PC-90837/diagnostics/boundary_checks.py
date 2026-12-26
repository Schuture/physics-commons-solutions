"""Spectral and time-correlation tests with one free coherent boundary.
Checks a proposed log-convexity, without assuming positivity of the coefficients."""
import numpy as np
from scipy.linalg import eigh
from scipy.special import comb
from uv_checks import heisenberg

def run(b,n):
    # Use full signed eigenbasis on weight zero.
    H=heisenberg(b/2,n)
    r=np.arange((b+1)**n)[:,None]//(b+1)**np.arange(n)% (b+1)
    I=np.flatnonzero(r.sum(1)==b*n//2)
    r=r[I]
    h=H.tocsr()[I,:][:,I].real.toarray()
    d=(-1.)**r[:,::2].sum(1)
    h*=d[:,None]*d
    E,F=eigh(h)
    y=F[:,0]
    a=np.sqrt(np.prod(comb(b,r),axis=1));a/=a@y
    w=E-E[0]
    levels=np.r_[0,np.flatnonzero(np.diff(E)>1.e-7)+1]
    print("b,n",b,n,"number of levels",len(levels))
    for k in range(1,n//2+1):
        q=2*np.pi*k/n
        x=(r-b/2)@np.exp(1.j*q*np.arange(n))/np.sqrt(n)
        c=np.conj(F.T@(a*x))*(F.T@(y*x))
        assert abs(c.sum()-np.dot(a*y,abs(x)**2))<1.e-9
        c=np.add.reduceat(c.real,levels)
        L=w[levels]
        s=np.linspace(0,3.,85)
        J=np.exp(-s[:,None]*L[None,:])*c
        v=J.sum(1)
        d1=J@L;d2=J@(L*L)
        print("  k,variance,D0,min coeff,min curvature, tangent slack",k,v[0],d1[0],
              min(c),min(v*d2-d1*d1),min(v[1:]-v[0]+s[1:]*d1[0]))
        if k==1:print("  extremal negative coefficients",np.round(c[c<-1.e-8][:6],8))
if __name__=="__main__":
    for b,n in [(1,6),(1,8),(1,10),(1,12),(2,4),(2,6),(2,8),(3,4),(3,6)]:
        run(b,n)

