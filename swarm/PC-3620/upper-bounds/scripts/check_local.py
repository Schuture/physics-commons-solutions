#!/usr/bin/env python3
"""Checks for spatial localization of the periodic trial subspaces."""
import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import scipy.linalg as la
from math import pi
rng=np.random.default_rng(111055)
stats={}
def check(name,x,y):
    r=np.atleast_1d(x)/y
    h=float(r.max())
    assert np.isfinite(h) and h<=1+1.e-6,(name,h)
    n,v=stats.get(name,(0,0.))
    stats[name]=(n+r.size,max(v,h))
def close(name,x,y):
    check(name,la.norm(x-y),1e-8*max(1,la.norm(y)))
def herm(n):
    u=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return (u+u.conj().T)/np.sqrt(n)
def local_trace():
    for _ in range(25):
        n=21
        t=.01
        # Finite Galerkin localizer with a fluctuating collar size.
        w=rng.uniform(.01,.3)
        modes=np.arange(n)
        d=modes[:,None]-modes[None,:]
        X=w*np.sinc(w*d)
        G=rng.uniform(.7072,1.,n)
        F=G[:,None]*X*G[None,:]
        lam,U=la.eigh(herm(n))
        # All scalar shifts between endpoint events.
        events=np.sort(np.r_[-lam-t,-lam+t])
        int_trace=0.
        for a,b in zip(events[:-1],events[1:]):
            S=U[:,abs(lam+.5*(a+b))<t]
            restricted=S.conj().T@F@S
            mass=np.trace(restricted).real
            int_trace+=(b-a)*mass
            check("bad collar dimension",np.sum(la.eigvalsh(restricted)>(1/16)**2),256*mass+1e-12)
        close("integrated collar trace",int_trace,2*t*w*np.sum(G**2))
        # Trace of direct sum synthesis has no cross terms.
        split=rng.integers(1,n-1)
        S=np.diag(np.exp(1j*rng.uniform(-pi,pi,n)))
        A=(G[:,None]*S)@U
        close("synthesis traces",np.trace(A.conj().T@X@A),sum(np.trace(a.conj().T@X@a) for a in [A[:,:split],A[:,split:]]))
def mismatch():
    # Several maps into the same physical space have overlapping outputs.
    for _ in range(80):
        n=38
        J=(np.arange(n)[:,None]%4==np.arange(4)[None,:])
        U=la.qr(herm(n))[0][:,:4]
        A=[]; D=[]; G=[]
        for j in range(4):
            main=np.where(J[:,j,None],U,0.)
            leakage=herm(n)[:,:4]*.001
            leakage[::11]*=25
            mix=main+leakage
            truncated=J[:,j,None]*mix
            out=mix-truncated
            A.append(out)
            D.append(main-truncated)
            G.append(mix-main)
        B=np.hstack(A)
        _,ss,vh=la.svd(B,full_matrices=False)
        close("mismatched support square sum",sum(la.norm(a)**2 for a in A),la.norm(B)**2)
        check("mismatch truncation rank",np.sum(ss>1./32),32**2*la.norm(B)**2)
        check("matching support orthogonality",la.norm(np.hstack(D),2),max(la.norm(a,2) for a in D))
        Z=vh[ss<=1./32].conj().T
        check("synthesis error on good inputs",la.norm(np.hstack(G)@Z,2),max(la.norm(a,2) for a in D)+1./32)
        e=2.**(-int(rng.integers(601,980)))
        check("near-edge mismatch rank budget",2.**(12+27+2+14)*np.sqrt(e),1./8)
        check("large axial errors in mismatch",2.**28*np.sqrt(e),1./64)

def graph():
    for eta,m in [(2.**-8,2.**8),(2.**-20,2.**14)]:
        for _ in range(40):
            t=.0002
            n=51
            l=np.r_[t*rng.uniform(-1.,1.,25),10.**rng.uniform(-2,1.4,n-25)]
            d=abs(l)+t
            W=herm(n)
            W*=eta/la.norm(W,2)
            bad=la.qr(herm(n))[0][:,:7]
            W+=bad@bad.conj().T
            K=np.sqrt(np.outer(d,d))*W
            val,U=la.eigh(np.diag(l)+K)
            mask=abs(val)>=t*m
            Q=U[:,mask]
            Zin=Q@(Q[:25].conj().T/val[mask,None])
            Z=la.null_space(bad.conj().T@(np.sqrt(d)[:,None]*Zin))
            check("graph discarded dimensions",25-Z.shape[1],7)
            Y=Zin@Z
            check("graph inverse control",la.norm(np.sqrt(d)[:,None]*Y,2),2/np.sqrt(t))
            check("graph projection error",la.norm(Q[:25].conj().T@Z,2)**2,1/m+2*np.sqrt(2)*eta)
def weak():
    k=5
    I=np.eye(k)
    dx=(np.roll(I,1,axis=1)-np.roll(I,-1,axis=1))*.5
    dxs=[np.kron(np.kron(dx,I),I),np.kron(np.kron(I,dx),I),np.kron(np.kron(I,I),dx)]
    X,Y,Z=dxs
    zero=0.*X
    curl=np.block([[zero,-Z,Y],[Z,zero,-X],[-Y,X,zero]])
    grad=np.vstack(dxs)
    close("curl gradient",curl@grad,0.)
    N=k**3
    for D,kdim in [(grad,1),(curl,3)]:
        mass=np.tile(rng.uniform(.92,1.08,N),kdim)
        a=1/np.sqrt(mass)
        U=D*a[None,:]
        l,S=la.eigh(U.T@U)
        p0=S[:,np.argmin(abs(l-1))]
        v=a*p0
        for _ in range(30):
            w=rng.normal(size=N*kdim)
            chi0=rng.uniform(.3,1.,N)
            chi=np.tile(chi0,kdim)
            chiout=np.tile(chi0,3)
            C=D*chi[None,:]-chiout[:,None]*D
            u=chi*v
            r=D.T@(D@v)-mass*v
            W=D.T@(D@u)-mass*u
            lhs=W@w
            rhs=r@(chi*w)+(C@v)@(D@w)-(D@v)@(C@w)
            close("weak cutoff identity",lhs,rhs)
            f=u/a
            z=S.T@f
            Sv=np.sum(z*z*(l-1)**2/(1+l))
            close("dual residual",Sv,np.sum((S.T@(a*W))**2/(1+l)))
            check("dual product bound",np.sqrt(Sv),2*la.norm(r)+la.norm(C,2)*(la.norm(v)+2*la.norm(D@v)))
            for b in [.1,.3,.8]:
                bad=abs(l-1)>=b
                check("scalar leakage",np.sum(z[bad]**2),3*Sv/b**2)
                check("magnetic leakage",np.sum(z[bad]**2*l[bad]),6*Sv/b**2)
            close("paired spectral mass",la.norm(U@f)**2,np.sum(l*z*z))
            if kdim==3:
                close("divergence free",grad.T@(U@f),0.)
                close("paired second moment",la.norm(U.T@U@f)**2,np.sum(l*l*z*z))
def margins():
    check("trace cost in boundary collar",64.*256*6*2**-20,1./8)
    check("sector projection error",(2**-14+2*np.sqrt(2)*2**-20)**.5,1./64)
    check("second projection error",(2**-8+2*np.sqrt(2)*2**-8)**.5,1./8)
    check("localized norm",.25,1./np.sqrt(2)-1./16-1./32-1./8-2**-50)
    for b in [2.**-20,.25,.75,1.]:
        l=np.r_[np.linspace(0.,1.-b),np.geomspace(1.+b,100.,1001)]
        check("scalar tail response",b*b*(l+1.),3*(l-1)**2)
        check("magnetic tail response",b*b*l*(l+1.),6*(l-1)**2)
local_trace()
mismatch()
graph()
weak()
margins()
for name,(n,m) in sorted(stats.items()):print(name,n,f"maximum ratio {m:.8g}")
