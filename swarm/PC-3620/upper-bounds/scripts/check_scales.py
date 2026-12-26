#!/usr/bin/env python3
"""Time choice by band and window. Tests use logarithms to cover the stated asymptotic range."""
import os
for key in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
from math import log2,log,sqrt,ceil
import numpy as np
import scipy.linalg as la
rng=np.random.default_rng(227344973)
stats={}
def check(k,a,b):
    assert a<=b+1e-10*max(1.,abs(b)),(k,a,b)
    n,m=stats.get(k,(0,0.))
    stats[k]=n+1,max(m,a/b if b>0 else 0.)
def checkpow(k,x,y):
    check(k,2.**min(80,x-y),1.)
def logsum(x):
    return np.logaddexp2.reduce(x)
def times():
    # logs base two
    for neg in [12,35,50,100,450,901,943,1456,1800,6000,12971,34678]:
        E=-neg
        t=min(600,.66666*neg-6)+5*E/3
        r=2*E/3
        # also include stress values in the pre-asymptotic range
        for b in [-9,0,.5]+list(rng.uniform(t,0,40))+[t,.5*t,t+4]:
            b=max(t,b)
            z=b-t
            T0=min(-2*r-z/2,-2-b)
            if T0<0:
                # At small times the method uses one unsplit interaction.
                checkpow('shortest square budget',2*E-b+2*min(0,b),5*E/3-z/2+4 if z<5 else 2*E-b+2*min(0,b)+1)
            # HS for the bottom (for short times too, using T0)
            checkpow('bottom weighted square',2*E-b-T0,max(5*E/3-z/2,2*E+2))
            if T0<0: continue
            for same in [True,False]:
                ph0=-T0/4 if same else r
                if same:
                    checkpow('same bottom cutoff',r/2,ph0)
                for j in [1,1-ph0]+list(rng.uniform(1,1-ph0,7)):
                    ph=ph0+j
                    T=min(-2*r+j/12-z/2,-2-b)
                    X=ph+T/2
                    a=E+.75*T
                    y=T+2*r
                    checkpow('time lower',T0,T)
                    checkpow('weighted angular square',2*E-b-T,max(5*E/3-z/2-j/12,2*E+2))
                    if same:
                        checkpow('same far e^2 T',2*E+T,2*ph)
                        checkpow('same long x',0,X)
                        checkpow('same short trace',2*E-.5*ph+log2(1+max(0,-ph)),5*E/3-z/8-j/2+4)
                    if X<0: continue
                    checkpow('trace cost long',E-T/2+max(a,5*a/6)-X/24,5*E/3-5*z/96-j/48)
                    # Time sewing over all dyadic subintervals at once using logsum.
                    # 1200 levels are sufficient for a small-case numerical stress test.
                    scale=T-np.arange(max(1,min(1200,int(T)+2)))
                    g=ph+scale/2
                    v=E+.75*scale
                    err=np.where(g>=0,np.logaddexp2(v,5*v/6)-g/24,E+.5*(scale-ph))
                    sig=.5*scale if same else np.minimum(.5*scale,scale+ph)
                    total=logsum(T-scale+err+sig)
                    long=.5*T+max(a,5*a/6)-X/24
                    extra=E+T-.5*ph
                    checkpow('anti time sum' if not same else 'same time sum',total,(max(long,extra+log2(1+max(0,-ph))) if same else long)+8)
def assembly():
    # dyadic counts and infinite series
    n=np.arange(20000,dtype=float)
    for x in [1/4,1/8,1/24,1/48,5/96]:
        check('geometric angles',np.sum(2.**(-x*n)),128.)
        check('geometric windows',np.sum((1+2*n)*2.**(-x*n)),2**15)
    for l in [901.,952.,1002.,1234.,2400.,100000.,1e7]:
        E=1-l
        t=600+5*E/3
        checkpow('log tail',16*log2(l)+E/3,0.)
        checkpow('smooth error',24+E-.5*t,-84-2*log2(l))
        checkpow('edge rank',100+10*log2(l)+2*E+6+160+4*log2(l),270+5*E/3-log2(l))
        checkpow('dyad-square high remainder',3*log2(4*l)+E/6,0.)
        checkpow('trial count 1',27+22+2*t,t-2)
        checkpow('trial count 2',27+272+5*E/3,t-2)
        checkpow('global rank',54+460+5*E/3,t-3)
        checkpow('synthesis',logsum([6+t,9+2*E]),8+t)
    checkpow('global norm',54+2*10-100,-5)
    checkpow('lost ranks',logsum([210+220,104+260,4+272]),459)
    # Numerical weighted graph test on random matrices with a tiny congruence error.
    for rep in range(160):
        m=18
        t=2.**rng.uniform(-11,-5)
        eta=10.**rng.uniform(-8,-3)
        v=rng.uniform(.6,1.5,m)
        Z=la.qr(rng.normal(size=(m,m)))[0]@np.diag(v)
        L=(2.**rng.uniform(log2(t)-3.,-2.,m))*rng.choice([1.,-1.],m)
        D=np.sqrt(abs(L)+t)
        E=rng.normal(size=(m,m))
        E=E+E.T
        G=np.diag(L)+eta*(D[:,None]*D[None,:])*E/la.norm(E,2)
        C=Z.T@G@Z
        u,W=la.eigh(C)
        T=D[:,None]*(Z@W)/np.sqrt(abs(u)+t)[None,:]
        scan=np.arange(-log2(t)+2.)
        U=np.triu(np.ones((len(scan),)*2))
        M=10*(2.**(-.5*abs(scan[:,None]-scan[None,:]))+eta*U)
        check('Schur graph majorant',la.norm(M,2),2.**10)
        check('graph norm',la.norm(T,2),2.**10)
        for i in scan:
            a=t*2**i
            x=(abs(u)<a)&((abs(u)>=.5*a)|(i==0))
            if not np.any(x): continue
            for j in scan:
                b=t*2**j
                y=(abs(L)<b)&((abs(L)>=.5*b)|(j==0))
                if not np.any(y): continue
                bound=32*(min(a/b,b/a)**.5+eta)
                check('individual spectral graph blocks',la.norm(T[y,:][:,x],2),bound)
def margins():
    # keep the estimates in the written proof independently easy to reproduce
    checkpow('clip slope variation',10+3+3-24+2,-1)
    checkpow('contour velocity error',10-24,-4)
    checkpow('time regime 1',log2(1/(1-2**(-5/48))),5)
    checkpow('short anti summation',log2(1/(1-2**(-.5))),3)
    checkpow('full Taylor factor',33+12+3,60)
    checkpow('full near-sum',60+14+5,80)
    checkpow('periodic estimates',32+80+1+5,160)
    checkpow('time extension comparison',logsum([100,100,90]),110)
    checkpow('long mixed cost',110+60+3+5,190)
    checkpow('short mixed cost',110+60+3+6,190)
    checkpow('trace angular sum',200+8+7+15+4,260)
    checkpow('HS angular sum',2*(60+5+7+15+4),220)
if __name__=='__main__':
    times()
    assembly()
    margins()
    print("Ratios include stressed cases and logarithmic evaluations.")
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:39s} n={n:6d} max ratio {m:.9g}")
    print('PASS')
