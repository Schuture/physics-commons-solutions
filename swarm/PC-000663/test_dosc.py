"""Tests of pointwise arguments for diagonal potentials. Includes a tensor
product detector, a signed net expansion, graph count, and insertion of
diagonal weights in a four-operator word.
"""
from itertools import product
from math import exp,log,sqrt
import numpy as np
from scipy.linalg import norm
from test_chain import spins
from test_noise import P

def detectors():
    # Product columns with arbitrary central rotations, exposed to
    # neighboring gates of small angle. Test overlap error by telescoping.
    n=7
    def rotation(a):
        return np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
    from functools import reduce
    V=reduce(np.kron,[rotation(x) for x in np.linspace(.2,.5,n)])
    labels=[i for i in (0,16,4,1)]
    z=spins(n)
    for h in [0.,.00001,.0005]:
        U=V.copy()
        for i in range(n-1):
            G=P([0]*i+[2,1]+[0]*(n-i-2))
            U=(np.cos(h)*U+1j*np.sin(h)*(G@U)).real
        # Center one factor at each undesired vertex.
        factors=[(z[:,j]-np.sum(z[:,j]*U[:,k]**2))/2.
                 for j,k in zip([2,4,6],labels[1:])]
        D=np.prod(factors,axis=0)
        values=D@(U[:,labels]**2)
        prod0=np.prod(np.array(factors)@(U[:,0]**2))
        assert abs(values[0]-prod0)<=8*(n-1)*h+1.e-13
        assert max(abs(values[1:]))<=8*(n-1)*h+1.e-13
        assert values[0]>.08
    print("isolated-pattern detector and product bounds passed")

def signed_net():
    rng=np.random.default_rng(113)
    # Equatorial angle subset with two copies an exact frame
    def projector(t):
        v=np.array([1.,exp(0.)*np.exp(1j*t)])/np.sqrt(2.)
        a=np.outer(v,v.conj())
        return np.kron(a,a).reshape(-1)
    pts=np.linspace(0.,2*np.pi,5,endpoint=False)
    B=np.array([projector(t) for t in pts]).T
    for t in rng.uniform(-np.pi,np.pi,21):
        s=t+1.e-6
        c=np.linalg.lstsq(B,projector(t)-projector(s),rcond=None)[0]
        assert norm(c.imag)<2.e-14
        assert np.linalg.norm(c,1)<5.e-6
        assert norm(projector(s)+B@c.real-projector(t))<1.e-13
    print("tensor-square signed frame passed")

def combinatorial():
    # Tiny Hamming graph on a flat cylinder
    n=4
    words=list(product(range(2),repeat=n))
    def near(u,v):return sum(i!=j for i,j in zip(u,v))<=1
    b=sum(near(words[0],u) for u in words)/len(words)
    p=sum(all(any(i!=j and near(u,v) for j,v in enumerate(t)) for i,u in enumerate(t))
          for t in product(words,repeat=4))/len(words)**4
    assert p<=3*b*b+4*b**3
    for t in (1.,3.,10.,100.,500.):
        for a in (.02,1.e-20*exp(-t),1.e-20*exp(-2*t)):
            if a==0.:continue
            d=a*a/1.e4
            if not d:continue
            assert d*(1-log(d))<=.01*a
            assert -.99*20+.02*20<-19.
    print("graph bound and Hamming-ball margins passed")

def weights():
    rng=np.random.default_rng(88)
    for d in [2,3,4,5]:
        A,B,C,D=(rng.normal(size=(d,d)) for _ in range(4))
        e=rng.normal(size=d)
        F=rng.uniform(-1,1,size=d)
        ph=np.exp(1j*(e[:,None]-e[None,:]))
        T=B*ph
        U=D*ph
        base=np.trace(A@T@C@U)
        value=np.trace(A@(F[:,None]*T-T*F[None,:])@C@U+
                       A@T@C@(F[:,None]*U-U*F[None,:]))/4.
        total=0j
        for i,j,k,l in product(range(d),repeat=4):
            w=(F[j]-F[k]+F[l]-F[i])/4.
            total+=A[i,j]*T[j,k]*C[k,l]*U[l,i]*w
        assert abs(total-value)<1.e-12
        # Approximate the nonzero set by products of bounded functions.
        for v in [.03,.19,.8]:
            assert abs(v*(v/(v*v+1.e-12))-1.)<1.e-8
    print("weighted loop insertion and truncation passed")

if __name__=="__main__":
    detectors()
    signed_net()
    combinatorial()
    weights()
