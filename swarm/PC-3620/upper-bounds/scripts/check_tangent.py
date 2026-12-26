#!/usr/bin/env python3
"""Directional split tests, including axial high frequencies and near-zero transfers."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(811261)
stats={}
def check(name,x,y=1.):
    assert x<=y*(1+3.e-10)+1.e-24,(name,x,y)
    n,q=stats.get(name,(0,0))
    stats[name]=(n+1,max(q,x/y if y else 0))
def tent(a,u):
    return np.maximum(0.,2-abs(u)/a).clip(max=1.)
def low(a,u):
    return tent(a,u[:,0])*tent(a,u[:,1])
def geometry():
    for H in [1.,.125,.002,1.e-6]:
        r=H**2*2.**-10
        n=60000
        theta=rng.uniform(0,6.29,n)
        length=2.**rng.uniform(np.log2(.08*r*r),np.log2(.12*H),n)
        u=length[:,None]*np.stack([np.cos(theta),np.sin(theta)],axis=1)
        v=length*H*rng.uniform(-2,2,n)
        v[::100]=2.**rng.uniform(2,20,len(v[::100]))
        big=low(H/64,u)
        R=r; total=np.zeros(n)
        while R<H:
            R*=2
            part=big*(low(R,u)-low(.5*R,u))*tent(.5*H*R,v)
            j=part>1e-12
            if j.any():
                check('masked range',max(np.max(R/length[j]),np.max(length[j]/R)),3.)
                check('fast axial fraction',np.max(abs(v[j])/length[j]/H),2.)
            total+=part
        check('full split coefficient',np.max(total-big),1e-14)
        j=(big-total>1.e-11)&(length>3.*r)
        check('residual axial component',np.max(H*length[j]/abs(v[j])),6.)
        x=rng.uniform(-1.,1.,size=(n,2))*H/128
        y=x+u
        j=j&(length<=H/22)
        alpha=norm(x[j],axis=1); beta=norm(y[j],axis=1)
        d=(beta**2-alpha**2)/(np.sqrt(1-alpha**2)+np.sqrt(1-beta**2))
        check('normal detuning',np.max(H*length[j]/abs(v[j]+d)),16.)
        check('normal probability mass',np.max(H/np.maximum(H,length)))
        # support where the slow tangent and fast masks contribute to the new weight
        z=(big-total>1.e-11)&(abs(v)<=H*length/6)
        if z.any():
            check('slow tangential support',np.max(length[z]/r),3.)
def scales():
    n=70000
    H=2.**rng.uniform(-6.,0.,n)
    r=2.**rng.uniform(-50.,-15.,n)*H**2
    R=r**rng.uniform(.1,1,n)
    S=np.minimum(R**-2,r**-2)**rng.random(n)
    Q=r**rng.uniform(1.,2.5,n)
    x=H**rng.uniform(0,3,n)
    for a,b in [(Q,R),(x,Q),(x,R),(x,x),(R,Q)]:
        aa=np.maximum(1/S,a)
        bb=np.maximum(1/S,b)
        check('uniform commutator product',np.max((a+b+S*a*b)/(aa*bb)/S),3.)
    check('slow comm budget',np.max(S*np.maximum(Q,1/S)/np.maximum(1,Q/r**2)))
    check('fast comm before averaging',np.max(S*np.maximum(R,1/S)*R))
    phi=r**rng.random(n)
    h=phi/100
    check('normal weight for high transfer',np.max(h/np.maximum(h,x)))
    check('slow window difference',np.max(np.minimum(1,Q/h)**2/np.maximum(Q,1/S)/np.maximum(1,Q/r**2)),10000.)
    S=r**(-2*rng.random(n))
    score=1.+rng.random(n)*r**-.5
    cost=(np.sqrt(S)*score+1/R)*np.minimum(S*np.sqrt(R),np.sqrt(S/R))
    check('smoothed fast integral',np.max(cost/S/score*np.sqrt(R)),2.)
    cost=(np.sqrt(S)*score+1/phi)*np.minimum(S*phi,np.sqrt(S))
    check('opposite integral',np.max(cost/S/score),2.)
    # aperture and critical scale exponents
    a=rng.random(n)/39
    check('aperture versus remainder exponent',np.max((5/3)/(12/7-13*a/7)))
    z=2*a+.1*rng.random(n)
    check('smallest spectral weight',np.max((5/3+z-2*a)**(-1)*(5/3)))
if __name__=='__main__':
    geometry()
    scales()
    for name,(n,v) in sorted(stats.items()):
        print(f'{name:44s} n={n:4d} max ratio {v:.7g}')
    print('PASS')
