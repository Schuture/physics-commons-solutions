#!/usr/bin/env python3
"""Small-model tests for the tensor reduction and growth-to-count steps in mirrors.md."""
import os
for k in ["OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"]:os.environ[k]="1"
import numpy as np
import scipy.linalg as la
from itertools import product
r=np.random.default_rng(9564784)
stats={}
def check(k,x,y):
    z=np.array(x)/np.array(y)
    v=float(z.max())
    assert np.isfinite(v) and v<=1+1.e-8,(k,v)
    n,b=stats.get(k,(0,0.))
    stats[k]=n+z.size,max(b,v)
def close(k,x,y,tol=1.e-8):
    check(k,np.abs(x-y),tol*np.maximum(1.,np.abs(y)))
def laminate():
    signs=np.array(list(product([1.,-1.],repeat=3)))
    for d in np.linspace(.0003,.5,80):
        a=d*d/512.
        BAR=(1-d/8.)**(-3)
        m=BAR*(1-.001*d*d)/(1.+3*a)
        check("scale range",np.array([1./m,m]),[1.,1.22])
        for _ in range(10):
            b,c,f=r.uniform(-a,a,3)
            eps=m*np.array([1.-c+2*f,1.+b+f,1.+2*b+c])
            check("effective upper",eps,BAR)
            check("effective lower",BAR*(1.-d*d/64),eps)
            rho=np.sqrt(1.-eps/BAR)
            s=1.+signs*rho
            value=BAR*s.prod(axis=1)
            check("dielectric range",value,1+d)
            check("positive lower",1./value,1.)
            w=(1.-rho*rho)/s
            close("potential corrector",w.mean(axis=0),1.)
            close("effective material",(value[:,None]*w).mean(axis=0),eps)
def separation():
    # Check the overdetermined separated equations on local jets.
    g=np.array([-1.,0.,1.])
    for _ in range(500):
        lam=r.uniform(1.,2.)
        v=r.choice([-1.,1.])*r.uniform(.05,.95)
        b=r.uniform(-.0003,.0003,3)
        bp=r.uniform(-.01,.01,3)
        a=b*g;a[1]=-b[1]
        ap=bp*g;ap[1]=-bp[1]
        t=a.sum();s=a@g
        ep=1.+s-g*t
        close("tensor decomposition",ep,np.array([1.-b[1]+2*b[2],1.+b[0]+b[2],1.+2*b[0]+b[1]]))
        y=r.uniform(.02,.48)
        if v<0:y=1.-y
        c=lam*np.array([-y,2*y-1.,1.-y])
        close("separation constants",np.array([c.sum(),g@c]),np.array([0.,lam]))
        A,C,B=lam*np.array([1+v,v,1-v])
        h=(g-v)*(c+lam*a)
        close("scalar equations",h,np.array([A*(y+b[0]),C*(1.-2*y+b[1]),B*(1.-y+b[2])]))
        V=r.normal(size=3)
        E=V/(g-v)
        div=-sum(h/(g-v))
        divg=-sum(g*h/(g-v))
        close("weighted divergence",(1+s)*div-t*divg,0.)
        close("vector operator",divg,-lam*(1+s))
        close("spectral multiplier",g*E-V,v*E)
        grad_div=-lam*(t*V+ap)
        dLap=-(h.sum()*V+lam*(g-v)*ap)
        close("curl-curl on products",grad_div-dLap/(g-v),lam*ep*E)
        R=(h.sum()-h)-lam*ep
        close("near-zero coupling terms",R,np.array([-A*(y-b[1]+b[2]),C*(2*y-1+b[0]-b[2]),-B*(1.-y+b[0]+b[1])]))
        check("small coupling residual",abs(R),1.01*abs(np.array([A,C,B])))
def pairs():
    x=np.linspace(0,1,9)[:-1]
    m=np.arange(-4,4)
    U=np.exp(2j*np.pi*x[:,None]*m)/np.sqrt(8)
    a=.0004
    w=r.uniform(-a,a,len(x))
    W=U.conj().T@(w[:,None]*U)
    h=2*np.pi/30
    b=.08
    for _ in range(200):
        mu=r.uniform(.3,4.)
        nu=mu*r.uniform(1.,1.5)
        L=la.eigvalsh(np.diag((h*m+b)**2/mu)-W)
        G=la.eigvalsh(np.diag((h*m+b)**2/nu)-W)
        check("monotonicity",G-L,1.e-12)
        check("lower log slope",(L-a)*(1-mu/nu),np.maximum(L-G,1.e-14))
        check("upper log slope",L-G,(L+a)*(1-mu/nu))
    # Synthesize monotone labels. Perturb both parameters until labels
    # agree within tau, and test the conditioning used in the count.
    for _ in range(1500):
        l=r.uniform(1.1,1.9)
        v=r.uniform(1.e-7,.999999)
        y=r.uniform(0.,.5)
        A,B,C=l*np.array([1+v,1-v,v])
        exact=np.array([y,1.-y,1.-2*y])
        r0=r.uniform(0.,a,3)
        D=(exact+r0)*[A,B,C]
        A1,B1=(A,B)*np.exp(r.normal(size=2)*1.e-6)
        C1=(A1-B1)/2
        if C1<=0:continue
        val=D/[A1,B1,C1]-r0
        y1=val[0]
        tau=max(abs(y1+val[1]-1.),abs(2*y1+val[2]-1.),1.e-12)
        check("label stability",abs(l-(A1+B1)/2),200*tau)
def sl2():
    theta=2*np.pi*np.arange(8192)/8192
    u=np.stack([np.cos(theta),np.sin(theta)])
    def f(v):
        a=np.arctan2(v[1],v[0])
        return (1.+.3*np.cos(2*a)-.2*np.sin(6*a))/la.norm(v,axis=0)
    for j in range(120):
        a,b,c=.35*r.normal(size=3)
        A=la.expm([[a,b],[c,-a]])
        Au=la.inv(A)@u
        close("unitarity",np.mean(f(Au)**2),np.mean(f(u)**2))
        check("matrix coefficient",1./la.norm(A,2),np.mean(1./la.norm(Au,axis=0)))
        def psi(v):
            return np.cos(2*np.arctan2(v[1],v[0]))
        close("projective pushforward",np.mean(psi(A@u)*f(u)**2),np.mean(psi(u)*f(Au)**2))
        check("projective mass motion",abs(np.mean(psi(u)*(f(u)**2-f(Au)**2))),
              2.*np.mean(f(u)**2)**.5*np.mean(abs(f(u)-f(Au))**2)**.5)
        z=r.normal(size=(4,6));z/=la.norm(z,axis=1)[:,None]
        close("uniform average defect",1.-la.norm(z.mean(axis=0))**2,
              np.mean(la.norm(z[:,None]-z[None,:],axis=-1)**2)/2.)
def endpoints():
    t,w=np.polynomial.legendre.leggauss(20)
    t=(1+t)/2;w=w/2
    for _ in range(200):
        x,y=r.normal(size=2)
        u=x*(1-3*t*t+2*t**3)+y*(t-2*t*t+t**3)
        up=x*(-6*t+6*t*t)+y*(1-4*t+3*t*t)
        upp=x*(-6+12*t)+y*(-4+6*t)
        check("Hermite patch",np.sqrt(w@(u*u+up*up+upp*upp)),10*la.norm([x,y]))
        omega=r.uniform(.00001,3.)
        s=r.uniform(-2.,2.)
        B=omega*np.array([[0.,1.],[-s,0.]])
        v=r.normal(size=2)
        amp=np.array([(la.expm(B*l)@v)[0] for l in t])
        check("endpoint recovery",abs(v[0])+abs(omega*v[1]),18.*np.sqrt(w@(amp*amp)))
if __name__=="__main__":
    laminate()
    separation()
    pairs()
    sl2()
    endpoints()
    for k,(n,v) in sorted(stats.items()):
        print(f"{k:35s} n={n:5d} max ratio={v:.9g}")
    print("PASS")
