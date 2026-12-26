#!/usr/bin/env python3
"""Finite tests for the two-dimensional winding obstruction, winding.md."""
import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad_vec
r=np.random.default_rng(9527946)
stats={}
def check(k,x,y):
    z=np.asarray(x)/y
    v=float(z.max())
    assert np.isfinite(v) and v<=1+2.e-8,(k,v)
    n,b=stats.get(k,(0,0.))
    stats[k]=n+z.size,max(b,v)
def close(k,x,y,tol=1.e-8):
    check(k,np.abs(x-y),tol*np.maximum(1.,np.abs(y)))
def uni(p):
    return (p[...,0]+1j*p[...,1])**2/np.sum(p*p,axis=-1)
def wind(x):
    return np.angle(np.roll(x,-1)/x).sum()/(2*np.pi)
def topology():
    N=384
    theta=2.*np.pi*np.arange(N)/N
    for j in range(30):
        n=9
        id=np.eye(n,dtype=complex)
        A=r.uniform(.02,.2,size=n)
        W=r.normal(size=(n,n))+1.j*r.normal(size=(n,n))
        W=W+W.conj().T
        W*=.005/la.norm(W,2)
        d=np.r_[-1.,-A[1:4],A[4:]]
        val,Q=la.eigh(np.diag(d)+W)
        P=Q[:,:4]@Q[:,:4].conj().T
        b=id[:,0]
        f=P@b;f/=la.norm(f)
        check("near occupied origin",la.norm((id-P)@b),.005)
        P0=P-np.outer(f,f.conj())+np.outer(b,b.conj())
        check("rotation of subspace",la.norm(P-P0,2),.01)
        x=r.normal(size=(n,2));x[0]=0
        dx=1.e-5*np.column_stack((np.cos(theta),np.sin(theta)))
        U=uni(x+dx[:,None,:])
        D=np.linalg.det
        c=D(id-P+P@np.einsum('ij,tj->tij',P,U)@P)
        close("puncture determinant",wind(c),2.)
        c2=D(id-P0+P0@np.einsum('ij,tj->tij',P0,U)@P0)
        close("unrotated determinant",wind(c2),2.)
        for u in U[::20]:
            K=np.diag(u)
            comm=la.norm(P@K-K@P,2)
            A=id-P+P@K@P
            check("compression minimum",np.sqrt(1.-comm**2),la.svdvals(A)[-1])
    # Independent torus map with a compensating vortex.
    z=lambda x: np.sin(x[:,0])+1j*np.sin(x[:,1])
    v=np.c_[np.cos(theta),np.sin(theta)]
    close("net torus degree",sum(wind(z(point+.001*v)**2)
                                for point in np.array([[0,0],[0,np.pi],[np.pi,0],[np.pi,np.pi]])),0.)
def resolvent():
    for j in range(25):
        n=14
        Pts=r.normal(size=(n,2))
        D=(Pts**2).sum(axis=1)-1
        W=r.normal(size=(n,n))+1.j*r.normal(size=(n,n))
        W=W+W.conj().T
        W*=.08/la.norm(W,2)
        U=np.diag(uni(Pts))
        H=np.diag(D)-W
        val,Q=la.eigh(H);g=min(abs(val))
        P=Q[:,val<0]@Q[:,val<0].conj().T
        comm=H@U-U@H
        B=Q.conj().T@comm@Q
        def func(y):
            w=1./(val-1j*y)
            a=w[:,None]*w[None,:]
            return B*(2*a.real)
        I,err=quad_vec(func,0.,np.inf,epsabs=1.e-10,epsrel=1.e-10)
        close("projection integral",Q@I@Q.conj().T/(2*np.pi),P@U-U@P,2.e-8)
        for y in [0.,.01,.3,1.,2.]:
            X=Q@np.diag((g+y)/(val-1j*y))@Q.conj().T
            check("resolvent norm",la.norm(X,2),np.sqrt(2))
            check("resolvent graph",la.norm(np.diag(D)@X,2),np.sqrt(2)*(.08+g+y))
def geometry():
    for j in range(100):
        a=r.uniform(-.1,.1)
        y=r.uniform(.001,.14)
        b=r.uniform(.0005,y+.0005)
        n=400
        t=r.uniform(-np.pi,np.pi,n)
        Y=np.column_stack((np.cos(t),np.sin(t)))
        R=1.+r.uniform(-y,y,n)
        X=Y*R[:,None]
        amt=r.uniform(-b,b,n)
        norm=2.+amt
        q=np.stack((-np.cos(t+r.normal(size=n)*.45),-np.sin(t+r.normal(size=n)*.45)),axis=1)
        q=q/la.norm(q,axis=1)[:,None]*norm[:,None]
        Z=X+q
        d=np.maximum(abs(R**2-1.),abs((Z*Z).sum(axis=1)-1.))
        m=(d<.2)
        check("opposite angular jump",abs(uni(X[m])-uni(Z[m])),12*np.sqrt(d[m]+b))
        h=r.uniform(.0001,.2)
        q=r.normal(size=(n,2))
        q*=h/la.norm(q,axis=1)[:,None]
        check("short angular jump",abs(uni(X)-uni(X+q)),8*h)
        # For fixed endpoint p, a thin annular target confines angles by cos.
        r0=r.uniform(.01,.15)
        eps=r.uniform(r0**2,.15)
        p=np.array([r.uniform(1.,3.),0.])
        sign=np.sign(r.uniform(-1.,1.))
        th=r.uniform(-np.pi,np.pi,400)
        q=np.column_stack((np.cos(th),np.sin(th)))*(2+sign*r0*r0)
        val=abs(((q-p)**2).sum(axis=1)-1.)
        s=val<=eps
        if s.any():
            check("sector width",np.ptp(abs(th[s])),12*np.sqrt(eps))
def masks():
    # Finite matrix with separated directions q of length nearly 2.
    for n in [16,24,32,50]:
        a=2*np.pi/n
        th=np.arange(n)*a
        Q=(2.+(.1*a*a)*np.cos(2.*th))[:,None]*np.column_stack((np.cos(th),np.sin(th)))
        X=np.r_[[[.99,0.]],[[1.3,.1]],[[2.5,.2]],[[.3,0.]]]
        Y=np.concatenate([x-Q for x in X])
        A=np.repeat(np.eye(len(X)),n,axis=1)*a*a
        d=abs((X*X).sum(axis=1)-1.)
        f=abs((Y*Y).sum(axis=1)-1.)
        for b in [a*a,.25,1.]:
            for c in [a*a,.25,1.]:
                B=A*((d[:,None]<=b)|(b==1.))*((f[None,:]<=c)|(c==1.))
                check("row mass",np.sum(abs(B),axis=1),32*a*np.sqrt(c))
                check("column mass",np.sum(abs(B),axis=0),32*a*np.sqrt(b))
                check("rectangular Schur",la.norm(B,2),32*a*(b*c)**.25)
                C=uni(X)[:,None]*B-B*uni(Y)[None,:]
                check("commutator block",la.norm(C,2),256*a*(b*c)**.25*np.sqrt(max(b,c)))
    # Operator norm estimate from a phase-band mask independent of entry sizes.
    for _ in range(200):
        a=r.uniform(.02,1.)
        v=r.uniform(-np.pi,np.pi,200)
        x=np.exp(1j*v)
        w=np.exp(1j*r.uniform(-np.pi,np.pi,(len(v),len(v))))
        w*=abs(x[:,None]-x[None,:])<=a
        check("phase band",la.norm((x[:,None]-x[None,:])*w,2),30*a*la.norm(w,2))
def scales():
    for k in range(1,120):
        s=2.**(-k)
        b=s*2.**np.arange(k+1)
        check("radial dyads",np.sum(b**-.5),4*s**-.5)
        check("large dyads",np.sum(b**-.75),3*s**-.75)
        check("weighted free part",np.sum(b**-.25),7*s**-.25)
        check("weighted tail",np.sum(np.sqrt(b)*s/b),4*np.sqrt(s))
        check("total tail",np.sum(s/b),2.)
        check("log sum",len(b),2*np.log(2./s))
    for i in range(75,501):
        u=2.**(-i)
        m=2.**60*u*u
        check("absorption",2.**23*u/np.sqrt(m),.5)
        check("log perturbation",2.**36*u*np.log(2./m),.05)
    for g in [.015,.01,.004]:
        for w in [g,.05,1.]:
            y=np.linspace(0.,1.,100001)
            y=(y[1:]+y[:-1])/2
            q=np.maximum(w,y)
            check("resolvent square-root integral",np.mean(np.sqrt(q)/(g+y)**2),4*np.sqrt(w)/g)
            check("resolvent linear integral",np.mean(q/(g+y)**2),w/g+np.log(1./w))
if __name__=="__main__":
    topology();resolvent();geometry();masks();scales()
    for k,(n,v) in sorted(stats.items()):
        print(f"{k:34s} n={n:7d} max ratio={v:.9g}")
    print("PASS")
