"""Small phase averages for a bounded field of many length-two waves."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm
from math import gcd
from itertools import product
rng=np.random.default_rng(84667)
def rational(n):
    points=[]
    prod=30
    div=[]
    used=[]
    for r in range(1,26):
        for i,j in product(range(1,r+1),range(-r,r+1)):
            d=int(r*r+i*i+j*j)
            v=np.array([4*i*r,4*j*r,2*(r*r-i*i-j*j)])
            if d<7 or gcd(d,prod)>1 or np.all(v%d==0):continue
            h=d//gcd(d,int(v[0]),int(v[1]),int(v[2]))
            assert h>=7 and gcd(h,prod)==1
            points.append(v/d)
            div.append(h)
            prod*=h
            used.append((v,d))
            if len(div)>=n: return np.asarray(points),np.array(div),used
    raise ValueError('supply')
def check(m):
    q,D,U=rational(m)
    assert max(abs(norm(q,axis=1)-2))<1.e-12
    X=rng.normal(size=(64,3))*50
    Y=X+10*rng.normal(size=X.shape)
    a=1/np.sqrt(m)
    cp=np.ones(len(X),dtype=complex)
    cm=cp.copy()
    c0=cp.copy()
    coeff=[]
    for p,d in zip(q,D):
        phases=2*np.pi*np.arange(d)/d
        x=np.cos((X@p)[:,None]+phases)
        y=np.cos((Y@p)[:,None]+phases)
        cp*=np.mean(np.exp(1j*a*(x+y)),axis=1)
        cm*=np.mean(np.exp(1j*a*(x-y)),axis=1)
        c0*=np.mean(np.exp(1j*a*x),axis=1)
        assert max(abs(np.mean(x,axis=1)))<1.e-11
        assert max(abs(np.mean(x*x,axis=1)-.5))<1.e-11
    for p,d in zip(q,D):
        phases=2*np.pi*np.arange(d)/d
        x=np.cos((X@p)[:,None]+phases)
        r=c0/np.mean(np.exp(1j*a*x),axis=1)
        y=np.imag(r[:,None]*np.exp(1j*a*x))
        val=np.mean(y*np.exp(-1j*((X@p)[:,None]+phases)),axis=1)
        coeff.append(np.mean(val))
        assert np.max(abs(val-a*.5*np.exp(-.25)))<4*a*a
    coeff=np.array(coeff)
    err=norm((.5*(cm-cp)).real-np.exp(-.5)*np.sinh(.5*np.mean(np.cos((X-Y)@q.T),axis=1)),np.inf)
    print('m %d phase-group min order %d covariance error %.6g min carrier sqrt(m) %.6g power %.6g'%(
        m,min(D),err,min(coeff.real)/a,2*norm(coeff)**2))
    assert err<4/m and min(coeff.real)>a/8
    if m==3:
        # exact average by enumeration, with actual translations reduced modulo D
        phase=np.array(list(product(*[np.arange(d)/d for d in D])))*2*np.pi
        sX=np.sin(a*np.cos(phase+q@X[0]).sum(axis=1))
        sY=np.sin(a*np.cos(phase+q@Y[0]).sum(axis=1))
        assert abs(np.mean(sX*sY)-.5*(cm[0]-cp[0]).real)<1.e-11
def sphere():
    # Equal area grid in height and azimuth at several resolutions
    p=rng.normal(size=(400,3))
    r=np.linspace(.001,17.,len(p))
    p=p/norm(p,axis=1)[:,None]*r[:,None]
    for n in (8,24,70):
        h=np.linspace(-1+1/n,1-1/n,n)
        t=(np.arange(n)+.5)*2*np.pi/n
        q=2*np.stack([np.sqrt(1.-h[:,None]**2)*np.cos(t),np.sqrt(1-h[:,None]**2)*np.sin(t),
                      np.broadcast_to(h[:,None],(n,n))],axis=-1).reshape(-1,3)
        k=np.mean(np.cos(p@q.T),axis=1)
        e=max(abs(k-np.sinc(2*r/np.pi)))
        print('sphere m',len(q),'max sinc diff %.6g max (1+r) |avg| %.5g'%(e,max(abs(k)*(1+r))))
        assert max(abs(k-np.sinc(2*r/np.pi))/(r/np.sqrt(n)))<12.
if __name__=='__main__':
    for m in [3,20,80,128]:check(m)
    sphere()
    print('PASS')
