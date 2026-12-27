"""Numerical checks for scattered anchors, the sublevel argument and collar choices."""
import numpy as np
from numpy.linalg import eigh, norm
from itertools import combinations, product
from math import log
from test_chain import spins,hamiltonian
from test_probe import graph_coeff

def separated_spectral():
    z=spins(7)
    h=np.array([.1,2.,-3.,.1,2.7,-1.9,.1])
    e,v=eigh(hamiltonian(h)[0])
    dh=(v*v).T@z[:,[1,2,4,5]]/2
    m=np.min(np.max(abs(dh[:,None]-dh[None,:]),axis=-1)+np.eye(128))
    assert np.min(np.diff(e))>1.e-8 and m>1.e-8
    print("nonadjacent equal anchored fields",round(np.min(np.diff(e)),9),round(m,9))
    # Disconnected tensor sums of two independent three-spin probes.
    es=[]; slopes=[]
    for y in [[.12,3.,1.],[-.61,3.,.29]]:
        w,v=eigh(hamiltonian(y)[0])
        es.append(w)
        slopes.append((v*v).T@spins(3)[:,[0,2]]/2)
    E=np.add.outer(*es).ravel()
    A=np.array([np.r_[a,b] for a in slopes[0] for b in slopes[1]])
    assert min(np.diff(np.sort(E)))>1e-6
    assert np.min(np.max(abs(A[:,None]-A[None,:]),axis=-1)+np.eye(64))>1e-5

def graph_multi():
    x=np.array([.34,.52,.44,.38,.61,.71,.34])
    # Compare first two centered orders for selected unanchored signs.
    tau=np.array([1,-1,1,-1,1,1,-1])
    z=spins(7)
    A=np.diag(z@x)
    H=hamiltonian(np.zeros(7))[0]
    I=np.flatnonzero(np.all(z[:,1:6]==tau[None,1:6],axis=1))
    O=np.setdiff1d(np.arange(len(z)),I)
    K1=H[np.ix_(I,I)]
    X=-H[np.ix_(O,I)]/((z[O,None]-z[I])@x)
    K2=H[np.ix_(I,O)]@X
    def center(y):
        return y-np.eye(len(y))*np.trace(y)/len(y)
    L,*_=graph_coeff(x[:3],0,1,tau[:3],2)
    R,*_=graph_coeff(x[4:],2,3,tau[4:],2)
    for j,M in enumerate([A[np.ix_(I,I)],K1,K2]):
        assert norm(center(M)-np.kron(np.eye(2),R[j])-np.kron(L[j],np.eye(2)))<1e-11
    print("disconnected graph expansion passed")

def radial():
    # Analytic interpolation with a bounded remainder, and the volume cost.
    z=np.linspace(0,1,20001)
    for d in [2,4,6]:
        for a in [.55,.97]:
            f=lambda x:(1-x/a)**(d-1)+.01*x**d
            assert abs(f(0))==1 and .01<.5
            for u in [.015,.05,.1]:
                ok=abs(f(z))<u
                m=ok.mean()
                assert m<4*d*(2*d*u)**(1/(d-1))
                for n in [2,8,60]:
                    assert (n*z[ok]**(n-1)).sum()/len(z)<=n*m+1e-15
    # Recovering a polynomial from a small translated cell.
    A=np.polynomial.Polynomial([.24,-.48,3.,2.,1.1])
    for r in [.1,.01]:
        shift=np.polynomial.Polynomial([.43,r])
        P=A(shift)
        assert np.max(abs(P.coef)) >= np.max(abs(A.coef))*r**A.degree()/50
    print("radial interpolation and coefficient rescaling passed")

def boundaries():
    rng=np.random.default_rng(93813)
    for b in [1,2,3,5,10,50]:
        for _ in range(50):
            S=50000
            points=rng.integers(0,5*S+1,size=b)
            # Bound the number of forbidden cut sites rather than storing every site.
            c=S//(16*(1+b))
            for lo,hi in [(2*S,3*S),(S//4,3*S//4)]:
                candidates=[lo]
                for p in sorted(points):
                    if abs(candidates[-1]-p)<=c: candidates.append(p+c+1)
                assert candidates[-1]<=hi
                assert min(abs(candidates[-1]-points))>c
            assert 2**(5*20)/2**(3*20)>1e8
            a=1e-8/(b+1)
            assert 32*100/(2*100*40*(b+1))>10*a
    print("shrinking and activating the cores, cut and slope margins passed")
separated_spectral()
graph_multi()
radial()
boundaries()
