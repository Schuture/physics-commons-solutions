#!/usr/bin/env python3
"""Test ingredients in the lower bound on the shortest period and index."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
from scipy.special import j1
from scipy.integrate import quad
rng=np.random.default_rng(440668)
stats={}
def test(k,a,b):
    z=np.asarray(a,dtype=float)/(np.asarray(b)+1.e-12)
    assert np.all(np.isfinite(z)) and z.max()<=1+1e-5,(k,z.max())
    n,m=stats.get(k,(0,0.))
    stats[k]=(n+z.size,max(m,z.max()))
def close(k,a,b,tol=2.e-8):
    test(k,abs(np.asarray(a)-np.asarray(b)),tol*np.maximum(1.,np.abs(b)))
def star(A):return A.conj().T
def H(n):
    z=rng.normal(size=(n,n))+1.j*rng.normal(size=(n,n))
    z=z+star(z)
    return z/tnorm(z)
def tnorm(A):return la.svdvals(A)[0]
def neg(A):return int(np.sum(la.eigvalsh(A)<0))
def section(A,n):
    B=A[:n,n:];C=A[n:,n:]
    return A[:n,:n]-B@la.solve(C,star(B),assume_a='her')
def blocks():
    for n in [3,6,12,23]:
        for j in range(100):
            k=2*n
            v=rng.uniform(.01,1.)
            eps=.025*v
            M=np.eye(3*n)+eps*H(3*n)
            Y=section(M,k)
            p=rng.uniform(.3,1.4,k)
            h=np.diag(np.r_[p,np.zeros(n)])-M
            A=np.diag(p)-Y
            test("Maxwell mass minimum",1.-eps,la.eigvalsh(Y)[0])
            test("eliminating negative block",tnorm(A-h[:k,:k]),eps**2/(1-eps))
            close("Schur pencil",section(h,k),A)
            close("Maxwell positive count",neg(h)-n,neg(A))
            close("mass band count",np.sum(la.eigvalsh(np.diag(p),Y)<1),neg(A))
            # Annulus and its free complement
            u=rng.uniform(-.1,.1,k)
            J=abs(u)<.055
            order=np.argsort(-J.astype(int))
            A=np.diag(1.+u)-Y
            if np.any(J) and np.any(~J):
                B=A[np.ix_(order,order)]
                D=section(B,J.sum())
                test("annulus feedback error",tnorm(D-B[:J.sum(),:J.sum()]),40*eps**2)
                close("inertia after feedback",neg(A),neg(D)+np.sum(u<-.055))
            a=rng.uniform(-2.,2.,3*n)
            r=.10
            W=.2*H(3*n)
            L=np.diag(a);C=L+W
            d=(abs(a)+r)**-.5
            R=np.sum(la.svdvals(d[:,None]*W*d)>.20)
            test("inertia rank",abs(neg(C)-neg(L)),R+np.sum(abs(a)<=r))
            test("upper small count",np.sum(abs(la.eigvalsh(C))<4*r),R+np.sum(abs(a)<64*r))
            # Singular-value truncation of the weighted sandwich
            d2=d.astype(complex)
            U=np.diag(a)+W
            vals,G=la.eigh(U)
            trace=np.sum(abs(G[:,vals<0])**2,axis=1)
            test("occupation diagonal tail",abs(trace-(a<0)),np.minimum(1.,tnorm(W)**2/a**2)+1.e-10)
            L0=float(rng.uniform(1.,20.))
            j=rng.integers(len(a))
            for sign in [-1,1]:
                def func(x):
                    return (np.sum(abs(G[j,vals+sign*x<0])**2)-int(a[j]+sign*x<0))*np.exp(1j*L0*x)
                x=np.sort(-sign*np.r_[a[j],vals])
                val=sum(func(.5*(s+t))*2*np.sin(L0*(t-s)*.5)/L0 for s,t in zip(x[:-1],x[1:]))
                rhs=(la.expm(-1j*L0*sign*U)[j,j]-np.exp(-1j*L0*sign*a[j]))/(1j*sign*L0)
                close("axial Fourier identity",val,rhs)
                dc=sum(func(.5*(s+t))*np.exp(-.5j*L0*(s+t))*(t-s) for s,t in zip(x[:-1],x[1:]))
                close("zero-axial integral",dc,-W[j,j])
def free_discrepancy():
    for d in (2,3):
        p=(1+d)/2
        L=np.geomspace(2**8,2**18,8000)
        def exact(x):
            return 2*np.pi*j1(x)/x if d==2 else 4*np.pi*(np.sin(x)-x*np.cos(x))/x**3
        test("pair of periods d=%d"%d,2.**-8,np.maximum(abs(exact(L)),abs(exact(2*L)))*L**p)
        if d==2:
            test("endpoint asymptotic",abs(exact(L)-2*np.sqrt(2*np.pi)*np.sin(L-np.pi/4)/L**1.5)*L**2.5,8.)
        Q=np.array([[.31,.03,.01],[.07,.34,-.04],[.01,-.03,.27]])[:d,:d]
        J=np.stack(np.meshgrid(*([np.arange(-5,6)]*d),indexing='ij')).reshape(d,-1).T
        for x in [np.eye(d)[0],np.ones(d),np.arange(d)+1]:
            Y=np.linalg.solve(Q.T,2*np.pi*x)
            m=91 if d==2 else 24
            A=np.stack(np.meshgrid(*([np.arange(m)/m-.5]*d),indexing='ij')).reshape(d,-1).T
            B=Q@J.T
            def count(z):return np.sum(np.sum((B+Q@z[:,None])**2,axis=0)<1)
            val=abs(np.linalg.det(Q))*np.mean(np.exp(1.j*(A@Q.T@Y))*np.array([count(z) for z in A]))
            close("ball unfolding d=%d"%d,val,exact(la.norm(Y)),.004)
    for z in [2.,7.,65.,700.]:
        F=lambda t:np.exp(1j*z)*np.sqrt(1.-(1.+1j*t/z)**2)*np.exp(-t)/z
        close("contour representation",4*quad(lambda t:np.imag(F(t)),0,120,epsabs=1.e-12)[0],2*np.pi*j1(z)/z)
def exponents():
    for d in (2,3):
        n=d-1
        a=8./9 if d==2 else 5./6
        q=(n+3)/3.
        close("critical exponents",a*(1+n/2),q)
        for b in [2000,2100,3000,8000,20000]:
            X=-450.+a*b
            test("gauge smallness",100.+X,b)
            test("rank error budget",500+(1+n/2)*X+20,q*b)
            test("propagator error budget",350+2*X+4*np.log2(3+X)+20,2*b)
            test("density normalization sizes",X+10,a*b)
if __name__=="__main__":
    blocks()
    free_discrepancy()
    exponents()
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:44s} n={n:7d} max ratio {m:.9g}")
    print("PASS")
