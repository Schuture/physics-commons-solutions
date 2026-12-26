"""Numerical tests for angular perturbations and the clipped-square bound."""
from math import pi, sqrt
import numpy as np
from scipy.signal import fftconvolve
from scipy.integrate import quad
from graph import close

rng=np.random.default_rng(625164)
def f(u):
    if u>50:
        h=u**(-2)
        return h*(1/3-h*(1/5-h*(1/7-h/9)))
    if not u: return 1.
    return 1-u*np.arctan(1/u)
def check_profile():
    top=0.
    for b in (1.,.7,.034,1.e-7,0.):
        radii=[a for a in ((2-b**3)**(1/3),b) if a>0]
        F=lambda u:sum(a*f(u/a) for a in radii)/2
        close(quad(F,0,np.inf,epsabs=1e-12)[0],pi/8*sum(a*a for a in radii))
        for t in (.13,.5,1.8,8.):
            Y=lambda u:4*F(u)/(pi*t*t)
            ideal=3*t/8*sum(a*a for a in radii)
            pred=3*t/pi*quad(lambda u:F(u)/(1+Y(u)),0,np.inf)[0]
            der=3*t**3/4*quad(lambda u:Y(u)**2/(1+Y(u)),0,np.inf)[0]
            close(ideal-der,pred)
            for h in (-.16,.14,.002):
                # pointwise in direction, using the actual logarithm
                exact=ideal*h+3*t**3/4*quad(lambda u:
                   np.log1p(h*Y(u)/(1+Y(u)))-h*Y(u),0,np.inf)[0]
                rem=3*t**3/4*h*h*quad(lambda u:(Y(u)/(1+Y(u)))**2,0,np.inf)[0]
                assert abs(exact-h*pred)<=rem+2e-11
                for g in [0.05,.0001,1.e-6]:
                    r=t*sqrt(g)
                    sea=sum(a**3*(1 if 2*a<r else 3*r/(4*a)-r**3/(16*a**3)) for a in radii)/2
                    top=max(top,abs(sea-ideal*sqrt(g))/r**3)
                    assert abs(sea-ideal*sqrt(g))<=r**3/4+1e-14
    print("spin-uniform profile derivative and sea, max scaled error %.7g"%top)
def positions():
    # Fourier normalization on a nonradial signed mesh
    g=.02
    xy=rng.normal(size=(8,3))
    c=np.array([1.]*5+[-2.,-1.,-2.])
    u=rng.normal(size=(700,3))
    u=np.concatenate([u,-u],0)
    p=np.linalg.norm(u,axis=1)
    h=(p>.55)*(p<2.)*np.cos(3*u[:,0]*u[:,1])*.07
    v=4*pi*h/p**2
    dx=.02**3
    C=np.exp(1j*sqrt(g)*u@xy.T)
    K=(C.conj().T@(dx*g**1.5*v[:,None]*C)/(2*pi)**3).real
    S=abs(C@c)**2/5
    close(c@K@c/10,g*g/(4*pi**2)*dx*np.sum(h/p**2*S/sqrt(g)))
    # Deterministic cube counts with a nonuniform cluster
    for _ in range(50):
        x=rng.normal(size=(100,3))*rng.uniform(.2,10.)
        m=np.floor(x)
        hist=np.unique(m,axis=0,return_counts=True)[1]
        d=np.linalg.norm(x[:,None,:]-x[None,:,:],axis=2)
        for R in (1.,1.25,2.,4.):
            assert np.sum(d<=R)<=(2*np.ceil(R)+3)**3*sum(hist**2)
            assert sum(hist**2)<=len(x)+np.sum((d<=sqrt(3))&(d>0))
    print("anisotropic Fourier normalization and physical pair count passed")
def partition():
    # Mean fraction of pair weight lost on translating a square partition.
    D=10.
    w=.19
    m=40000
    def weight(x):
        b=np.maximum(0.,np.minimum(1.,(np.abs(x)-(D-w)/2)/w))
        return np.cos(pi*b/2)**2
    x=(np.arange(m)+.5)*D/m
    losses=[]
    for r in (0.,.1,.35,1.,2.):
        z=sum(weight(x-j*D)*weight(x+r-j*D) for j in range(-2,4))
        assert np.min(z)>=0 and np.max(z)<=1+1e-12
        loss=1-np.mean(z)
        assert loss<=min(1,(w+r)/D)+3/m
        losses.append(loss)
    print("lost fractions for shifted one-dimensional pairs",np.round(losses,6))
def dual():
    # Convolution, symmetrization and truncated linear test.
    n=17
    m=(n-1)//2
    mesh=np.arange(-m,m+1)/m
    u=np.stack(np.meshgrid(mesh,mesh,mesh,indexing='ij'),-1)
    r2=np.sum(u*u,axis=-1)
    par=np.zeros_like(r2)
    par[4:8,5:9,7:10]=rng.uniform(size=(4,4,3))
    par=par/par.sum()
    # Use smaller kernel so zero extension avoids edges in the active region
    par=np.zeros_like(r2)
    par[6:11,7:10,7:10]=rng.uniform(size=(5,3,3))
    par/=par.sum()
    assert np.max(abs(par-par[::-1,::-1,::-1]))>0.
    grid=1/m**3
    for g in (.01,.005):
        for scale in (.03,1.,4.,25.):
            mask=(r2<=.49)&(r2>=.25)
            f=scale*rng.normal(size=r2.shape)
            f=(f+np.flip(f))/2
            D=mask*fftconvolve(f,par,'same')
            A=grid*np.sum(np.minimum(D*D,abs(D)))
            H=np.clip(D,-1.,1.)
            close(A,grid*np.sum(H*D))
            assert grid*np.sum(H*H)<=A+1e-12
            c=min(1,sqrt(g/A))
            test=fftconvolve(H,np.flip(par),'same')
            test=c*(test+np.flip(test))/2
            close(c*A,grid*np.sum(f*test))
            assert grid*np.sum(test*test)<=g+1.e-11
            assert abs(test).max()<=1.+1.e-11
            for b in [.001,.05,.4,3.]:
                gamma=min(1,sqrt(g/b))*b
                assert abs(gamma-min(b,sqrt(g*b)))<1.e-12
                assert b<=gamma+gamma**2/g+1e-12
    print("reflected convolution, even projection and clipped square passed")
if __name__=="__main__":
    check_profile()
    positions()
    partition()
    dual()
