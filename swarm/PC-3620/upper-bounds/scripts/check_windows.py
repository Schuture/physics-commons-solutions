#!/usr/bin/env python3
"""Windowed Hilbert-Schmidt estimates from full-interval product errors."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
rng=np.random.default_rng(710705)
stats={}
def test(k,a,b):
    z=np.asarray(a,dtype=float)/(np.asarray(b)+1.e-12)
    assert np.all(np.isfinite(z)) and z.max()<=1+1e-5,(k,z.max())
    n,m=stats.get(k,(0,0.))
    stats[k]=(n+z.size,max(m,z.max()))
def X(n):
    x=rng.normal(size=(n,n))+1.j*rng.normal(size=(n,n))
    return (x+x.conj().T)/np.sqrt(8.*n)
def n2(x):return np.sum(abs(x)**2)**.5
def n1(x):return la.svdvals(x).sum()
def prod(x,y):return la.expm(1.j*x)@la.expm(1.j*y),la.expm(1.j*(x+y))
def cyc(n,r):
    # selfadjoint with translation period n on Z/(nr).
    h=X(n*r);y=np.zeros_like(h)
    for j in range(r):y+=np.roll(h,(j*n,j*n),axis=(0,1))/np.sqrt(r)
    return y
def run(n,r,N):
    d=n*r
    k=np.arange(d)
    chi=np.clip(1.-abs(k-(n-1)*.45)/(.45*n),0.,1.)
    s=(chi>0)
    J=np.diag(chi)[:,s]
    for i in range(5):
        U=Z=np.eye(s.sum());A=B=np.eye(d)
        eo=ee=eg=0.
        for j in range(N):
            x=X(s.sum());y=X(s.sum());u,z=prod(x,y)
            v=cyc(n,r);w=cyc(n,r);a,b=prod(v,w)
            eo+=n1(u-z);ee+=n1(a-b)/r
            eg+=n2((v+w)@J-J@(x+y))
            test("single restriction",n2((a-b)@J),n2(a-b)/np.sqrt(r))
            test("exponent through window",n2(b@J-J@z),n2((v+w)@J-J@(x+y)))
            A=a@A;B=b@B;U=u@U;Z=z@Z
        test("products restriction",n2((A-B)@J)**2,n2(A-B)**2/r)
        test("period HS from telescope",n2((A-B)@J)**2,2*ee)
        test("unextended HS from telescope",n2(U-Z)**2,2*eo)
        test("exponential products HS",n2(B@J-J@Z),eg)
        test("three errors",n2(A@J-J@U),np.sqrt(2*ee)+np.sqrt(2*eo)+eg)
def scale():
    for j in range(1,43):
        X=2.**np.linspace(0,j*1.5,400)
        N=np.ceil(X**(2/3))
        test("first term with optimal subdivision",N**(-.25),X**(-1/6))
        test("second term with optimal subdivision",np.sqrt(N/X),np.sqrt(2)*X**(-1/6))
        m=2.**np.linspace(0,1.2*j,400)
        x=2.**np.linspace(0,.95*j,400)
        y=x**(1/12)*m**(-.5)
        test("angular and radial powers",y**(1/6)*x**(-1/6),m**(-1/12)*x**(-1/8))
        test("opposite short time to long time",X**(-.5),X**(-1/6))
    test("level sum",1./(1.-2.**(-1/6)),32.)
    for q in [1/8,1/12]:
        x=2.**(-q)
        test("bands sum",1./(1-x),2.**7)
        test("pairs sum",(1+x)/(1-x)**2,2.**15)
if __name__=="__main__":
    for n in [4,9,12]:
        for r in [2,3,5]:
            for N in [1,2,5,10]:
                run(n,r,N)
    scale()
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:44s} n={n:7d} max ratio {m:.9g}")
    print("PASS")
