#!/usr/bin/env python3
"""Check the common choice in n=1,2 and the smaller constants.
All log-domain evaluations below use base 2.
"""
import os
for key in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
from math import log2,log,pi,ceil
import numpy as np
rng=np.random.default_rng(641005)
stats={}
def bound(k,a,b,logs=True):
    r=np.max(np.asarray(a)-np.asarray(b)) if logs else np.log2(np.max(np.asarray(a)/np.asarray(b)))
    assert r<1.e-8,(k,r)
    n,m=stats.get(k,(0,-np.inf))
    stats[k]=n+np.size(a),max(m,r)
def ls(*x):
    return np.logaddexp2.reduce(x)
def test(n):
    power=(3+n)/3
    c=400
    for neg in [c/(power-1)+.01,c/(power-1)+1.,2000.,5000.,6.e4]:
        E=-neg
        et=power*E
        t=c+et
        ell=1-E
        r=2*E/3
        bound("log loss absorb",16*log2(ell)+E/3,0.)
        bound("dyadic count high",3*log2(4*ell)+E/6,0.)
        bound("time cutoff",0.,-2*r+(t-1)/2)
        bound("norm gap",25+E-.5*t,min(-21.-log2(ell),-57.))
        bound("edge rank cost",ls(100+10*log2(ell),100+10*log2(ell)+42+2*log2(ell))+2*E,150+et-log2(ell))
        bound("free leakage",ls(22+2*t,150+et-log2(ell))+27,t)
        bound("pair rank cost",ls(220+116+et,260+58+et,100+116+2*E+10*log2(ell)),338+et)
        bound("summed ranks",ls(338+et,152+et)+54,t-3)
        bound("summed norm",27+20-55,-5.)
        bound("resulting gap",ls(6+t,9+2*E),8+t)
        for lam in [t,t+4,t/2,-3,-2,.7]+list(rng.uniform(t,1,10)):
            z=lam-t    # log m
            T0=min(-2*r-z/2,-2-lam)
            if T0 < 0:
                bound("short time cutoff",-2.,lam)
                continue
            for same in [True,False]:
                ph0=-T0/(4 if same else 2)
                bound("cutoff",r,ph0)
                if not same and n==1:
                    bound("planar opposite cut time",T0,-2-lam)
                    bound("planar opposite cut time",-2-lam,T0)
                for j in [0.,1.,1-ph0]+list(rng.uniform(1.,1-ph0,10)):
                    ph=j+ph0
                    f=0. if same else (n-2)*ph/2
                    T=min(-2*r+j/12-z/2,-2-lam)
                    X=ph+T/2
                    a=E+.75*T
                    y=T+2*r
                    bound("time choice",T0,T)
                    bound("angular coverage",j,X)
                    if not same and j==0:
                        bound("bottom support",2*T+n*ph,T+2*f)
                    long=2*E+2*f-lam-T
                    if not same and n==1:
                        bound("planar opposite square",long,et-z/2-j+1)
                    else:
                        bound("3D or equal square",long,max(et-z/2-j/12,2*E+2))
                    if same:
                        bound("same integration by parts",2*E+T,2*ph)
                        bound("same low-time error",2*E-.5*ph+log2(1+max(0,-ph)),et-z/8-j/2+4)
                        bound("same bottom trace",2*E+T0/4,et-z/8)
                    if j==0: continue
                    rate=E-T/2+np.logaddexp2(a,5*a/6)-X/24+f
                    bound("main trace rate",rate,et-5*z/96-j/48+1)
                    # Time summation down to 2^-10. Cap the depth for stress cases.
                    s=T-np.arange(1,min(4000,12+int(T)))
                    x=ph+s/2
                    v=E+.75*s
                    diff=np.where(x>=0,np.logaddexp2(v,5*v/6)-x/24,E+.5*(s-ph))
                    sig=np.minimum(s*.5,s if same else s+ph)+f
                    total=np.logaddexp2.reduce(T-s+diff+sig)
                    RHS=T/2+np.logaddexp2(a,5*a/6)-X/24+f
                    if same:
                        RHS=np.logaddexp2(RHS,E+T-ph/2+log2(1+max(-ph,0)))
                    bound(f"time sum n={n}",total,RHS+8)
        # extra stress when the contrast exponent and log powers are close
        bound("high terms in rank",2*E+16*log2(ell),et)
    for i in range(30):
        # Candidates for windows in n=1, n=2. Count multiplicity away from ties.
        h=2**rng.uniform(-9,-2)
        shift=rng.uniform(-.5,.5,n)
        x=rng.uniform(-.65,.65,(200,n))/h-shift
        from itertools import product
        offsets=np.array(list(product([-1.,0.,1.,2.],repeat=n)))
        w=x[:,None,:]-np.floor(x)[:,None,:]-offsets[None,:,:]
        chi=np.where(abs(w)<1,np.cos(np.pi*w/2),0.).prod(axis=2)
        bound("window partition",np.max(abs((chi**2).sum(axis=1)-1)),1e-13,False)
        d=rng.uniform(-.5,.5,n)
        chi2=np.where(abs(w+d)<1,np.cos(np.pi*(w+d)/2),0.).prod(axis=2)
        bound("window increment",np.max(((chi-chi2)**2).sum(axis=1)),256*np.dot(d,d),False)
    if n==1:
        # Plane partition. Measure by uniform sampling of the rotation parameter.
        grid=2*pi/1024
        w=rng.uniform(-.75,.75,30)
        shift=(np.arange(100000)+.5)*grid/100000.
        a=np.arcsin(w)[:,None]
        b=1.e-5
        z=(a-shift[None,:]+grid/2)%grid-grid/2
        p=(abs(z)<2*b).mean(axis=1)
        bound("arc crossing",p,(2.**14)*b,False)
        bound("arc fixed mismatch",4*4*b,(2.**14)*b,False)
def constants():
    # Separate strip argument.
    for l in [205.,206.,234.,989.,5000.]:
        E=1-l
        t=68+4*E/3
        bound("strip rank",96+2*E-t/2,t-5)
        bound("strip tail",3+E-t/2,-5.)
    bound("HS angular sum",2*(64+7+15+2),220.)
    bound("trace angular sum",210+7+15,260.)
    bound("calculus comm",ls(33+12+2,34+1,33+14),60)
    bound("unitary finite trace",ls(90,166+1,95+1)+2,172)
    bound("separation perturbation",ls(9-24,13-600/3),-4)
if __name__=='__main__':
    test(1);test(2);constants()
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:35s} n={n:6d} max log ratio {m:9.4f}")
    print("PASS")
