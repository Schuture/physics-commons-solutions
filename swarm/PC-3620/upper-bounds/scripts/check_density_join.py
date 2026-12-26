#!/usr/bin/env python3
"""Low shell comparison and axial gaps in the density example."""
import os
for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import scipy.linalg as la
from math import log,sqrt,pi
rng=np.random.default_rng(7777)
stats={}
def b(k,x,y):
    r=np.asarray(x)/np.asarray(y)
    assert np.max(r)<=1+1e-6,(k,np.max(r))
    n,m=stats.get(k,(0,0));stats[k]=n+r.size,max(m,np.max(r))
def op(A):return la.norm(A,2) if A.size else 0.
def rand(n):
    a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return .5*(a+a.conj().T)
def schur():
    for _ in range(240):
        m,n=rng.integers(10,22,2)
        W=rand(m+n)*.004
        D=rng.uniform(-5.,5.,n);D+=np.sign(D)*.5
        H=np.diag(np.r_[rng.uniform(-.2,.2,m),D])+W
        H0=H[:m,:m];X=W[m:,:m];G=H[m:,m:]
        S=H0-X.conj().T@la.solve(G,X)
        S2=H0-(X.conj().T/D)@X
        Y=1./np.sqrt(abs(D))
        r=op(Y[:,None]*W[m:,m:]*Y)
        b("Schur remainder",op(S2-S),op(Y[:,None]*X)**2*r/(1-r))
        V=la.eigh(H)[1];v=V[:,np.argmin(abs(la.eigvalsh(H)))]
        b("inverse on high",op(la.inv(G)),1./(min(abs(D))*(1-r)))
        b("compression residual",la.norm(S@v[:m]),(1+op(la.solve(G,X)))*la.norm(H@v))
        y=v[:m]
        z=np.r_[y,-la.solve(G,X@y)]
        b("lifting identity",la.norm(H@z-np.r_[S@y,np.zeros(n)]),1.e-11)
        Y0=np.diag(rng.uniform(0.,1.,m))
        F=rand(m)*.01
        b("oscillatory comparison",op(la.expm(1j*Y0)-la.expm(1j*(Y0+F))),op(F))
def axial():
    for _ in range(300):
        # dimensionless h=1, states matched by pairs at integer centers 
        q=np.array([-3200,-2100,-1000,0,1200,2500,4300])
        z=np.unique(np.r_[rng.integers(-20,21,size=6),rng.integers(-10,11,size=6)+q[:6],
                        rng.integers(-10,11,size=6)-q[:6]])
        z=z[:,None]+rng.uniform(-.5,.5)
        E=rng.uniform(-.025,.025)
        D=np.r_[2*z[:,0]+E,-2*z[:,0]+E]
        A=(np.isin(z-z.T,q)).astype(float)
        V=np.block([[np.zeros_like(A),A],[A.T,np.zeros_like(A)]])
        H=V+np.diag(D)
        R=(np.arange(len(D))//len(z))
        X=V.copy();X[:len(z),len(z):]-=np.eye(len(z))
        X[len(z):,:len(z)]-=np.eye(len(z))
        b("opposite detuning",np.abs(2*z+E-(-2*z+E)-4*z),1.e-10)
        w=abs(D)+1
        b("cross-axial weighted square",op(X/np.sqrt(w[:,None]*w)),
          np.sqrt(2*(1+np.log(len(q)))/1000))
        b("selected axial pair gap",.97,min(abs(la.eigvalsh(np.diag(D)+V-X))))
        b("selected graph bound",op(np.sqrt(w[:,None]*w)*la.inv(H-X)),3.)
        b("full axial gap",.5,min(abs(la.eigvalsh(H))))
        for F in [.0,10.,200.,501.]:
            d=D+F
            outside=abs(d)>100
            M=V[np.ix_(outside,outside)]
            w=abs(d[outside])
            b("off-window axial",op(M/np.sqrt(w[:,None]*w)),.02)
            b("off-window residual",95.,min(abs(la.eigvalsh(np.diag(d[outside])+M))))
        x=rng.uniform(-2000,2000)
        q0=q[np.argmin(abs(x-q))]
        b("reciprocal separation",np.sum(1./(1+abs(x-q)))-1./(1+abs(x-q0)),
          4*(1+np.log(len(q)))/1000)
def parameters():
    for M in [10.,100.,3000.,1.e5]:
        for A in [200.,500.,5000.]:
            gamma=-A;q=4./3.+1./A
            delta=1.5*gamma-.5
            for beta in [.01,.015,.02]:
                h=-1.-beta;a=-.14
                b('power margin',1.,2*gamma+h-delta*q+1.)
                for err in [-1.5-2*a,-1+a*.25,-1+a,2*h+1,h+.25*a]:
                    b('separation of powers',M**(err-h),1.)
    for _ in range(100):
        # low data in a sector remain below the upper ceiling of Y
        y=rng.uniform(-1.,1.,5)
        Y=np.diag(np.r_[y*y,rng.uniform(.8,2.,10)])
        G=rand(15);G*=.02/op(G);H=Y+G
        u,v=la.eigh(H)
        b('high transverse projection',op(v[:5,u>1.1]),sqrt(5)*op(G)/.1)
        # trace Jacobian
        g=rng.uniform(.0001,.02)
        a=rng.uniform(0.,pi)
        Q=np.array([[np.sin(a),-np.cos(a)],[np.cos(a),np.sin(a)]])
        b('Jacobian',abs(np.linalg.det(Q@np.diag([g,g*g]))/g**3-1),1.e-11)
if __name__=='__main__':
    schur();axial();parameters()
    for k,(n,r) in sorted(stats.items()):print(f"{k:32s} n={n:6d} max ratio {r:.9g}")
    print("PASS")
