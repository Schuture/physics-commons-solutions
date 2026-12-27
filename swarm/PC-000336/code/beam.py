#!/usr/bin/env python3
"""Tests of two-branch propagation and of the finite-source estimates."""
import numpy as np
from scipy.linalg import norm,eigh
from scipy.optimize import brentq
from math import pi,sqrt
rng=np.random.default_rng(87377)
I=np.eye(2)
sx=np.array([[0,1],[1.,0]])
sz=np.diag([1.,-1.])
def roots(k,n=1.4,dk=.002,dj=.0007,constant=False):
    # nearly scalar pencil changing both eigenvectors and slopes; n=1/v.
    def S(k,z):
        return -(z+k[0]/n)*I+dk*(k[1]*sx+k[2]*sz)+z*dj*sz+dk*z*z*sx+dk*k[0]*sz
    a=[];p=[]
    for j in [0,1]:
        if constant:
            a.append(-k[0]/n)
            p.append(I[:,j]);continue
        z=brentq(lambda z:eigh(S(k,z))[0][j],-.5,.5,xtol=1.e-16)
        v=eigh(S(k,z))[1][:,j]
        a.append(z);p.append(v)
        assert norm(S(k,z)@v)<1.e-13
    p=np.column_stack(p)
    if constant:
        ang=10000*k[0]+233*k[1]
        p=np.array([[np.cos(ang),np.sin(ang)],[-np.sin(ang),np.cos(ang)]])
    assert norm(p.T@p-I)<.02
    return np.array(a),p
def trans(k,t,n=1.4,dk=.002,dj=.0007,constant=False):
    a,p=roots(k,n,dk,dj,constant)
    return (p*np.exp(2j*pi*t*a))@np.linalg.inv(p)
def coherent():
    err=ov=0.
    for t in [10.,150.,1.e3,1.e5,1.e7]:
        for typ in [0,1]:
            for _ in range(61):
                n=1.4
                k=rng.normal(size=3)*.011
                w=rng.normal(size=3)/t*.2
                v=w[0]/n
                z,u=roots(k,n,constant=typ)
                y,p=roots(k+w,n,constant=typ)
                M=trans(k,t,n,constant=typ)
                Q=trans(k+w,t,n,constant=typ)
                r=norm(Q-M*np.exp(-2j*pi*v*t))
                assert r<.1*(1+t*norm(w))
                err=max(err,r/(1+t*norm(w)))
                assert norm(M.T.conj()@M-I)<.02
                for i in range(2):
                    for j in range(2):
                        a=(p[:,i]@u[:,j])*abs(np.exp(2j*pi*t*(y[i]-z[j]+v))-1)
                        assert abs(a)<.03*(1+t*norm(w))
                        ov=max(ov,abs(a)/(1+t*norm(w)))
                        if not typ:
                            J=I-.0007*sz-.002*(y[i]+z[j])*sx
                            e=abs((p[:,i]@J@u[:,j])*(y[i]-z[j]+v))
                            assert e<.01*norm(w)+2.e-15
    print('largest scaled two-branch phase and overlap errors',err,ov)
def window():
    n=1001
    k=np.fft.fftfreq(n,d=1./n)
    x=np.mod(np.arange(n)/n+.5,1)-.5
    g=np.zeros(n)
    g[abs(x)<.035]=np.cos(pi*x[abs(x)<.035]/.07)**4
    g=g/norm(g)
    h=np.fft.fft(g,norm='ortho')[:,None]*np.array([[.6,.8]])
    src=norm(x*g)
    t=1611.
    z=np.stack([trans(np.array([p/8000,0.,.001]),t) for p in k])
    y=np.einsum('kab,kb->ka',z,h)
    for j in (1,3,10,30):
        V=np.exp(2j*pi*j/8000*t/1.4)
        err=norm(np.roll(y,j,axis=0)-V*y)
        print('shift, spatial phase mismatch, input cost',j,err,2*pi*j*src)
        assert err<2.1*pi*j*src+.05*(1+t*j/8000)
    # finite speed sign test, Euclidean metric
    for i in range(200):
        u=rng.normal(size=3)+1j*rng.normal(size=3)
        v=rng.normal(size=3)+1j*rng.normal(size=3)
        p=rng.normal(size=3)
        assert abs(2*np.vdot(v,np.cross(p,u)))<norm(p)*(norm(u)**2+norm(v)**2)
    eta=.002
    for g in [.01,.1,1.]:
        a=np.sqrt(1+g)
        assert 2*a*(a-1)>eta*g
        # dispersion speed and compact support estimates
        f=.4
        R=2.e12
        s=1/np.sqrt(f*R)
        assert 500/(f*s)<.001*R
        assert abs(R*f*s*s-1.)<1.e-12
    print('energy flux, carrier, input scales passed')
if __name__=='__main__':
    coherent()
    window()
