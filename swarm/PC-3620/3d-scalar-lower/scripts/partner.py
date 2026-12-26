"""Darboux partner and simultaneous Abel half-turn, floating-point checks."""
import numpy as np
from math import pi
from flat_search import Orbit
from period_tuning import Spectrum,grid

rng=np.random.default_rng(715182)
def sample(n):
    a,b=grid(n,.87)
    a+=rng.uniform(-.002,.002,n)/n
    b+=rng.uniform(-.002,.002,n)/n
    s=Spectrum(a,b,70)
    orbit=Orbit(s,42)
    A=rng.uniform(0.,2*pi,(80,n))
    alpha=np.r_[A,np.zeros((1,n))]
    (q,dq,p),(r,dr,t)=[orbit.valgrad(alpha+j*pi,tol=5.e-14) for j in range(2)]
    I=np.eye(n)
    def data(phi):
        x=s.m+s.g*np.cos(phi)/2
        dx=-s.g*np.sin(phi)*np.array([s.phi_speed(u) for u in phi])/2
        B=(dx/x).sum(axis=1)/2
        def FD(z):
            # Normalization n / h_i(m_i)
            prod=np.where(I,1.,z[:,:,None]-x[:,None,:])/(s.m[:,None]-s.m+I)
            F=n*(z-x)*np.prod(prod,axis=2)
            y=z[:,:,None]-x[:,None,:]
            cof=np.where(I,1.,(z-x)[:,:,None]/(y+I))*np.prod(prod,axis=2)[:,:,None]
            D=-.5*n*z*np.sum((dx/x)[:,None,:]*cof,axis=2)
            return F,D
        return x,B,FD
    x,B,f=data(p)
    y,C,g=data(t)
    assert np.max(abs(q+r-2*B**2))<1.e-10
    assert np.max(abs(B+C))<1.e-10
    z=x*0.+s.m
    F,D=f(z)
    G,E=g(z)
    R=-.25*(s.g*n)**2*np.prod(np.where(I,1.,1.-(.5*s.g/(s.m[:,None]-s.m+I))**2),axis=1)
    e=[np.max(abs(q+r-2*B**2)),np.max(abs(D+E)),np.max(abs(F*G-D**2/z-R))]
    assert max(e)<1.e-10
    # Check the signs and angles at the moving roots of G
    T=-2*f(y)[1]
    W=2*g(y)[1]
    assert np.max(abs(W-T))<1.e-9
    assert np.max(abs(W-n*s.g*np.sin(t)*np.array([np.prod(np.where(I,1., (row[:,None]-s.m)/(s.m[:,None]-s.m+I)),axis=1)/s.base(row) for row in y])))<1.e-10
    h=1.e-5
    _,B1,f1=data(orbit.inverse(alpha+h*s.omega,p,tol=1.e-13))
    _,B0,f0=data(orbit.inverse(alpha-h*s.omega,p,tol=1.e-13))
    gdiff=(f1(z)[1]-f0(z)[1])/(2*h)
    err=np.max(abs(gdiff-z*(G-F)))
    assert err<1.e-7
    print('n',n,'potential, D, product, derivative errors',*('%.4g'%r for r in e+[err]))
    k=np.sqrt(z)
    Z=F-G+2j*D/k
    assert np.amax(abs(Z))<=4*max(np.amax(abs(F)),np.amax(abs(G)),1.)
    Fp=2*(B[:,None]*F+D)
    assert np.amax(abs(dq-Fp@s.H/n))<1.e-10
    print('f, g, Z and ||diag(k)H|| maxima',*(round(float(r),5) for r in
        [np.amax(abs(F)),np.amax(abs(D/k)),np.amax(abs(Z)),np.linalg.norm(s.H*k[0,:,None],2)]))

if __name__=='__main__':
    for n in [1,3,7,16,29]:
        sample(n)
