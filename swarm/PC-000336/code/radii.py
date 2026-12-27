#!/usr/bin/env python3
"""Numerical tests of moving-boundary inequalities. The last test uses
exact radial Maxwell solutions of a concentric dielectric sphere in a PEC
sphere, independent of the finite-size simulation in sim/."""
import numpy as np
from scipy.special import spherical_jn as j,spherical_yn as y
from scipy.optimize import brentq
from scipy.integrate import quad
from math import pi,sqrt

def budget():
    kappa=1/4096
    hF=1e-14
    m=(1/sqrt(8)-258*kappa-129*sqrt(500*hF)-129*160*hF)/257
    assert m>1/2000
    print('interior sphere mass lower bound %.8g'%m)
    assert 4*pi/375/512>1/128**2
    for delta in (1e-10,1e-3,1/3):
        for span in (1,1e-2,1e-5):
            d=delta*span/1024
            assert d*delta*span/8e7>=d**3/1024
            w=quad(lambda a:4*pi*(.2+span*a/20)**2*span/20*a*(1-a),0,1)[0]
            assert w>span/256
    print('response and weighted volume (minimum span 1e-5) passed')

def radial():
    # Exact interior spherical Bessel L2 against boundary estimate
    xx,ww=np.polynomial.legendre.leggauss(128)
    rr=(1+xx)/2
    lo=1e20
    err=0
    for l in range(33):
        for x in np.geomspace(.01,1,30):
            rat=j(l,x*rr)/j(l,x)
            a=.5*(ww@(rat**2*rr**2))
            lo=min(lo,1/a)
            assert a<=4/3
            term=1.
            z=1.
            for k in range(1,25):
                term*=-x*x/(2*k*(2*l+2*k+1))
                z+=term
            err=max(err,abs(j(l,x)*float(np.prod(np.arange(1.,2*l+2,2)))/x**l-z))
    assert err<1e-11
    print('R*surface mass / interior mass minimum %.9g, series max error %.3g'%(lo,err))

def profile(F,l,z,TM,D,R):
    k=z
    n=sqrt(1+D)
    def V(fun,x):
        return np.array([fun(l,x),fun(l,x)+x*fun(l,x,derivative=True)])
    L=V(j,n*k*R)
    b=V(j,k*R);c=V(y,k*R)
    if TM:L[1]/=1+D
    p=(L[0]*c[1]-L[1]*c[0])/(b[0]*c[1]-b[1]*c[0])
    q=(b[0]*L[1]-b[1]*L[0])/(b[0]*c[1]-b[1]*c[0])
    if F:return (p*V(j,k)+q*V(y,k))[int(TM)]
    return (lambda r:V(j,n*k*r)),(lambda r:p*V(j,k*r)+q*V(y,k*r))

def roots(l,TM,D,R):
    def F(x):return profile(True,l,x,TM,D,R)
    x=np.arange(.5,18,.08)
    a=[F(t) for t in x]
    return np.array([brentq(F,b,c,xtol=1e-14) for b,c,u,v in zip(x,x[1:],a,a[1:]) if u*v<0])[:3]
def cavity():
    for TM in (False,True):
        shape=[];mass=[];equip=[];jump=[]
        for l in (1,2,3):
            for D in (.05,1/3):
                R=.05
                dz=1e-5
                z=roots(l,TM,D,R)
                diff=(roots(l,TM,D,R-dz)**2-roots(l,TM,D,R+dz)**2)/(2*dz)
                for k,der in zip(z,diff):
                    if k*R*sqrt(1+D)>1:continue
                    vin,vout=profile(False,l,k,TM,D,R)
                    def density(V,r,e):
                        a,b=V(r)
                        pol=a*a*r*r
                        curl=(b*b+l*(l+1)*a*a)/k**2
                        if TM: return np.array([pol,curl/e,curl/e**2])
                        return np.array([curl,e*pol,pol])
                    def inside(r):return density(vin,r,1+D)
                    def outside(r):return density(vout,r,1)
                    H,I,E=[quad(lambda x:inside(x)[i],0,R)[0] for i in range(3)]
                    G,J,_=[quad(lambda x:outside(x)[i],R,1)[0] for i in range(3)]
                    equip.append(abs((H+G)/(I+J)-1))
                    u=inside(R)[2];v=outside(R)[2]
                    mass.append(R*v/E)
                    jump.append(v/u)
                    # skip finite differences too close to roundoff
                    if abs(der)>1e-6:
                        rhs=D/(1+D)*k*k*v/(G+H)
                        shape.append(der/rhs)
        assert max(equip)<1e-8 and min(mass)>.5 and min(jump)>1-1e-10
        assert min(shape)>1-1e-4 and len(shape)>4
        print(('TM' if TM else 'TE'),'cavity radial modes',len(mass),'equipartition error %.4g'%max(equip),
              'min boundary ratios %.5g %.5g'%(min(mass),min(jump)),
              'shape tests',len(shape),'min measured/bound %.6g'%min(shape))
if __name__=='__main__':budget();radial();cavity()
