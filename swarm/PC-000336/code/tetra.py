#!/usr/bin/env python3
"""Independent small numerical checks for the rigid sphere construction.

Constants-on-each-ball Galerkin test in arbitrary precision, not the proof
for the isolated cluster, which controls all moments on all four balls.
"""
import numpy as np
import mpmath as mp
import itertools
from math import pi, sqrt, log10
from fractions import Fraction as Q
mp.mp.dps=90
rng=np.random.default_rng(36200336)
d=np.array([v for v in itertools.product((-1,1),repeat=3) if np.prod(v)==1])
rho=.001
v=4*pi*rho**3/3
def K(r):
    a=np.linalg.norm(r,axis=-1)
    u=r/a[...,None]
    return (np.eye(3)-3*u[...,None]*u[...,None,:])/(4*pi*a[...,None,None]**3)
def dK(r,t):
    a=np.linalg.norm(r,axis=-1)
    u=r/a[...,None]
    b=(u*t).sum(axis=-1)
    du=(t-b[...,None]*u)/a[...,None]
    return (-3*(du[...,None]*u[...,None,:]+u[...,None]*du[...,None,:])/(4*pi*a[...,None,None]**3)
            -3*b[...,None,None]/a[...,None,None]*K(r))
def local():
    err=0
    minnorm=1
    wmax=0
    dmax=0
    for q in np.linspace(1,2,25):
        for i in range(4):
            t=d[i]-np.delete(d,i,0)
            a=K(q*t).sum(0)
            p=a*(q**3*4*pi*sqrt(8)**3)
            err=max(err,max(abs(np.linalg.eigvalsh(p)-[-3,1.5,1.5])))
            x=rng.normal(size=(256,3))
            x*=rho*rng.uniform(size=(256,1))**(1/3)/np.linalg.norm(x,axis=1,keepdims=True)
            r=q*t+x[:,None,:]
            z=K(r).sum(1);y=dK(r,-t).sum(1)
            wmax=max(wmax,np.linalg.norm(y-3/q*z,ord=2,axis=(1,2)).max())
            dmax=max(dmax,np.linalg.norm(dK(r,-t),ord=2,axis=(-2,-1)).max())
            minnorm=min(minnorm,np.linalg.svd(z,compute_uv=False).min())
    print('tetrahedral spectrum error %.3g, min local singular value %.7g, derivative error %.7g, dK max %.7g'%(err,minnorm,wmax,dmax))
    assert err<1e-12 and minnorm>1/2000 and wmax<.18*rho and 3*dmax<1.
def norm_budgets():
    for z in [1,2,5,50,500,10000]:
        e=Q(1,2**z)
        b=Q(1,10**50)*e**2
        c=e/6;V=Q(1,10**9)
        main=Q(1,10**16)*c**3*V**3*b**3
        slack=Q(1,10**46)*e**3*b**3
        # square to avoid floating roots
        assert main>slack and (slack/10)**2>10**42*b**9
        assert slack/2>b**6
    for e in (1,1e-2,1e-4,1e-10):
        b=1e-50*e**2
        diff=1e21*b**1.5/(1e-46*e**3)
        assert diff<1e-7
    sumtail=sum(j*.06**(j-1)*v**(j-3) for j in range(3,33))
    assert sumtail<.02
    assert (1/(4*pi*2**3))*2*3<.06
    assert 12/(4*pi*2**4)<.06
    print('Neumann derivative tail constant %.12g; main/error margins passed'%sumtail)
def MpK(r):
    r=mp.matrix(list(map(int,r)))
    n=mp.norm(r)
    return (mp.eye(3)-3*r*r.T/n**2)/(4*mp.pi*n**3)
def static():
    W=mp.pi*4/(3*10**9)
    L=mp.matrix(12)
    for i in range(4):
        for j in range(i):
            L[3*i:3*i+3,3*j:3*j+3]=W*MpK(d[i]-d[j])
            L[3*j:3*j+3,3*i:3*i+3]=W*MpK(d[i]-d[j])
    J=mp.matrix(np.tile(np.eye(3),(4,1)).tolist())
    assert mp.norm(J.T*L*J)<mp.mpf('1e-80')
    for D in (mp.mpf(1)/3,mp.mpf(1)/6,mp.mpf('0.001'),mp.mpf('1.e-7')):
        def solve(t):
            q=2-t
            B=(1+D/3)*mp.eye(12)+D/q**3*L
            X=mp.inverse(B)*J
            return D*W*J.T*X, -D**2*W*X.T*(3*L/q**4)*X
        mn=mp.inf;err=mp.mpf(0)
        for t in (mp.mpf(0),mp.mpf(1)/2,mp.mpf(1)):
            h=mp.mpf('1.e-11')
            A,der=solve(t)
            ff=(solve(t+h)[0]-solve(t-h)[0])/(2*h)
            err=max(err,mp.norm(ff-der)/mp.norm(der))
            coef=mp.eigsy(der,eigvals_only=True)[0]/(D*W)**3
            mn=min(mn,coef)
        print('static Galerkin D %.6g min derivative / (D*v)^3 %.8g rel FD error %.4g'%(float(D),float(mn),float(err)))
        assert mn>mp.mpf('1e-8') and err<mp.mpf('1e-15')
def pullback():
    err=0.
    for _ in range(32):
        A=rng.normal(size=(3,3))
        M=np.trace(A)*np.eye(3)-A-A.T
        def G(t):
            J=np.eye(3)+t*A
            R=np.linalg.inv(J)
            return np.linalg.det(J)*R@R.T
        fd=(G(1.e-5)-G(-1.e-5))/(2.e-5)
        err=max(err,np.linalg.norm(fd-M))
    print('pullback differentiation error %.5g'%err)
    assert err<5e-8
def neighboring():
    # Several further identical tetrahedra at varying separation. For this
    # auxiliary test use larger ball volume so ordinary double resolves
    # angular effects. Compare to the exact static Galerkin single term
    # using a cancellation-free difference.
    p=np.array([.2,.7,-.5]);p/=np.linalg.norm(p)
    u=2.1
    q=1.3
    t=d.astype(float)*q
    rot=np.linalg.qr(rng.normal(size=(3,3)))[0]
    dt=-d.astype(float)
    delta=.25
    def test(dist):
        centers=np.concatenate((t,t@rot+dist*np.array([[.7,1.,-.3]])))
        dxyz=np.concatenate((dt,dt@rot))
        x=centers[:,None,:]-centers[None,:,:]
        z=dxyz[:,None,:]-dxyz[None,:,:]
        idx=np.arange(len(x))
        x[idx,idx]=[100,0,0]
        L=K(x);L[idx,idx]=0
        D=dK(x,z);D[idx,idx]=0
        def m(Z):return Z.transpose(0,2,1,3).reshape(24,24)
        L=m(L);D=m(D)
        W=.0003;u=delta/(1+delta/3)
        def E(n):
            J=np.tile(p,n//3)
            Y=np.linalg.solve(np.eye(n)+u*W*L[:n,:n],J)
            return -(Y@D[:n,:n]@Y)/W
        return abs(E(24)/(E(12)+E_alt(L,D,rot,p,W,u))-1)
    def E_alt(L,D,rot,p,W,u):
        J=np.tile(p,4);Y=np.linalg.solve(np.eye(12)+u*W*L[12:,12:],J)
        return -(Y@D[12:,12:]@Y)/W
    diffs=[test(t) for t in (40,100,400,1000)]
    assert diffs[0]>diffs[1]>diffs[2]>diffs[3]
    print('two-cluster Galerkin relative errors with increasing spacing',*['%.5g'%a for a in diffs])
if __name__=='__main__':
    norm_budgets();local();static();pullback();neighboring()
