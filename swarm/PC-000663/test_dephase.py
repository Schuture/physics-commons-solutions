"""Checks of the label-space formulas, four-level test and cylinder estimates."""
from itertools import product
from math import pi
import numpy as np
from scipy.linalg import eigh, norm
from test_chain import spins,hs,hamiltonian,exchange
from test_noise import P,twirl
from test_plateau import correlation

def gaps():
    n=4; N=2**n
    rng=np.random.default_rng(4125)
    H=hamiltonian(rng.uniform(-6,6,n))[0]
    V=twirl(P([1,2,1,2]),n)
    K=twirl(P([1,1,3,3]),n)
    H=H+.03*V
    E,U=eigh(H)
    d=np.diag(U.conj().T@K@U).real
    step=2.e-5
    a,b=[eigh(H+x*K,eigvals_only=True) for x in [step,-step]]
    der=(a-b)/(2*step)
    dd=d[:,None]-d[None,:]
    err=(der[:,None]-der[None,:])-dd
    assert np.max(abs(err[:,:,None,None]-err[None,None,:,:]))<1.e-6
    # Count ordered pairs of differences on a line by the polynomial pencil
    # HxI-IxH-HxI+IxH at a regular target for a two-dimensional matrix.
    M=np.array([[1.,.2],[.2,-.4]])
    Q=np.array([[.8,.17],[.17,-.5]])
    def diff(G):return np.kron(G,np.eye(len(G)))-np.kron(np.eye(len(G)),G)
    for t in [-.61,.21,1.62]:
        A=diff(diff(M)); B=diff(diff(Q))
        x=eigh(M+t*Q,eigvals_only=True)
        g=x[:,None]-x[None,:]
        f=g[:,:,None,None]-g[None,None,:,:]
        assert np.max(abs(np.sort(f.ravel())-eigh(A+t*B,eigvals_only=True)))<1.e-13
        for s in [-1,.8,1.2]:
            assert abs(np.linalg.det(A+t*B-s*np.eye(16))-np.prod(f-s))<1.e-12*(1+abs(np.prod(f-s)))
    print("four-level derivatives, tensor spectrum and coarea polynomial passed")

def labels():
    rng=np.random.default_rng(412)
    n=6; N=2**n
    E,U=eigh(hamiltonian(rng.uniform(-8.,8.,n))[0])
    A=U.T@np.diag(spins(n)[:,1])@U
    B=U.T@np.diag(spins(n)[:,4])@U
    cols=np.arange(N)
    flip=cols[:,None]^cols[None,:]
    a=A[flip,cols[None,:]]
    F=E[flip]-E[None,:]
    assert abs(np.sum(abs(a)**2)/N-1)<1.e-12
    assert abs(np.sum(abs(a[0])**2)/N-hs(np.diag(np.diag(A)))**2)<1.e-12
    for t in [1.,-.332,100.]:
        T=a*np.exp(1j*t*F)
        T=T[flip,cols[None,:]]
        assert norm(T-A*np.exp(1j*t*(E[:,None]-E[None,:])))<1.e-12
    # The integrated squared centered autocorrelation is a two-frequency
    # integral. Use a sparse non-local test observable to keep it small.
    w=rng.random(70); w/=sum(w)
    v=F[rng.integers(1,N,size=len(w)),rng.integers(0,N,size=len(w))]
    for t in [.05,.68,3.]:
        x=np.linspace(0.,t,12001)
        p=abs(w@np.exp(1j*v[:,None]*x[None,:]))**2
        i=w@np.sinc(t*(v[:,None]-v[None,:])/(2*pi))**2@w
        # exact kernel on |amplitude|^2; ordinary time bound by 2x triangle at 2T
        trap=np.trapezoid if hasattr(np,'trapezoid') else np.trapz
        assert abs(trap(2*(1-x/t)*p,x)/t-i)<1.e-6
        assert trap(p,x)/t<=2*w@np.sinc(t*(v[:,None]-v[None,:])/pi)**2@w
    # Local autocorrelation loss via commutator moments
    m=[np.sum(abs(a)**2*F**k)/N for k in [2,4]]
    assert m[0]>.2
    assert m[0]**2<=m[1]*np.sum(abs(a[1:])**2)/N+1.e-10
    assert correlation(E,A,B)>=0
    print("flip decomposition, triangular time comparison and moment loss passed")

def cantor():
    for n in [5,8,12]:
        S=spins(n)
        # explicit example of the common-prefix count used in the proof.
        f=S@(4.**(-np.arange(n)))
        d=np.argsort(f)
        for k in range(1,n):
            labels=S[d,:k]
            jump=np.any(labels[1:]!=labels[:-1],axis=1)
            assert np.min(np.diff(f[d])[jump])>=4.**(1-k)
            blocks=f[d].reshape(2**k,-1)
            assert np.ptp(blocks,axis=1).max()<=3*4.**(-k)
            assert np.max(np.searchsorted(f[d],f[d]+.9*4.**(1-k))-np.arange(len(f)))<=2**(n-k)
            # each pair in one block has sinc^2(T*gap/2) >= 1/2 at T=4^k/3
            T=4.**k/3.
            assert np.min(np.sinc(T*np.ptp(blocks,axis=1)/(2*pi))**2)>.5
        print("cylinder bounds and collision counts passed, depth",n)

def plateau():
    # Integrated distant product = 2*loss1*loss2 for independent label
    # supports and unique gaps. Arbitrary nonlocal diagonal phases.
    rng=np.random.default_rng(2027)
    for n in [4,6,8]:
        A=np.kron(np.array([[.8,.6],[.6,-.8]]),np.eye(2**(n-1)))
        B=np.kron(np.eye(2**(n-1)),np.array([[.28,.96],[.96,-.28]]))
        E=rng.uniform(-4.,4.,size=len(A))
        exact=correlation(E,A,B)
        assert abs(exact-2*.6**2*.96**2)<1.e-11
        a=np.arange(len(A)); l=len(A)//2
        v=E[a]-E[a^l]-E[a^1]+E[a^l^1]
        T=1.e6
        R=2*.6**2*.96**2*np.mean(1-np.sinc(T*v/pi))
        assert abs(R-exact)<=4/T/min(abs(v))
    print("disjoint plateau product and frequency error passed")
if __name__=='__main__':
    gaps()
    labels()
    cantor()
    plateau()
