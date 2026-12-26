#!/usr/bin/env python3
"""Tests of spectral-set endpoints and the constants for the separable cell obstruction."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
rng=np.random.default_rng(258968)
stats={}
def chk(k,x,y):
    z=np.asarray(x)/y
    assert np.isfinite(z).all() and z.max()<=1+5.e-8,(k,z.max())
    n,v=stats.get(k,(0,0.))
    stats[k]=(n+z.size,max(v,z.max()))
def test_positions():
    for _ in range(200):
        n=rng.integers(3,21);T=rng.uniform(.001,.1)
        v=np.sort(rng.random(2*n))
        lab=rng.integers(0,2,n)
        lab[:2]=[0,1]
        t=np.linspace(0.,1.,1500)
        U=v[::2]-t[:,None];V=t[:,None]-v[1::2]
        closein=np.maximum(U,V)<=T
        ans=(closein[:,lab==0].any(axis=1)&closein[:,lab==1].any(axis=1))
        for i in (0,1):
            m=np.minimum(abs(U),abs(V))[:,lab==i]
            chk("proximity to endpoints of both spectra",ans*np.min(m,axis=1),T)
            chk("one factor count by covering",ans.mean(),(4*T+2./len(t))*sum(lab==i))
def test_counts():
    for L in [1.,4.,15.,28.]:
        mu=2*np.pi/L
        x=mu*(.5+(np.arange(4000)+.5)/4000)
        m=int(np.ceil(5./mu))+2
        p=x[:,None]+np.arange(-m,m+1)*mu
        A=np.eye(2*m+1)
        V=.002*(np.roll(A,-1,axis=0)+np.roll(A,1,axis=0))
        eig=np.linalg.eigvalsh((p[:,None,:]**2)*A+V)
        n=np.sum(eig<1.,axis=1)
        chk("fibre free upper",n,np.maximum(1,np.sum(p*p<1.005,axis=1)))
        chk("fibre free lower",np.sum(p*p<.995,axis=1),np.maximum(1,n))
        # Count bands starting below one and starting above the previous maximum
        gaps=(eig.min(axis=0)[1:]-eig.max(axis=0)[:-1])
        chk("different spectral gaps and ranks",np.sum((eig.min(axis=0)[:-1]<1.)&(gaps>.00002)),
            n.mean()+1.)
        chk("normalized trace volume",n.mean(),4*L/(2*np.pi))
def test_constants():
    K=1.45
    C=.225/K**3
    z=np.linspace(.17,.83,100001)
    w=np.where(z<=.70,z-.08,.48)*C
    integral=C*(.53*(.435-.08)+.13*.48)
    chk("weight quadrature",abs(np.mean(w)*.66-integral),2.e-6)
    chk("common energy length",.2*np.max(w),integral-np.pi/352)
    eps=np.linspace(1.e-9,1./96.,2000)
    chk("both neighborhoods inside unit energy",.85+184*eps**2,1.)
    chk("one-dimensional label average",2*np.sqrt(1+eps),4.)
    chk("two-dimensional label average",np.pi*(1+eps),4.)
    chk("projected area lower",4.*2.**(-15)+eps**2,.2/(4*184.))
    eps=np.linspace(1.e-9,.5,2000)
    for n,vol in [(2,np.pi),(3,4.*np.pi/3.)]:
        chk("gap index lower volume",1.,vol*(1.-eps)**(n/2.))
        chk("gap index upper volume",vol*(1.+eps)**(n/2.),8.)
if __name__=="__main__":
    test_positions();test_counts();test_constants()
    for k,(n,v) in sorted(stats.items()):
        print(f"{k:47s} n={n:7d} max ratio {v:.9g}")
    print("PASS")
