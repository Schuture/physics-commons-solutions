#!/usr/bin/env python3
"""Universal small-angle probe, spectral comparison, and bootstrap scales."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
from math import pi,exp,log
import numpy as np
from numpy.linalg import norm
from verify_tangents import strings,local,word,Z
from verify_sensitivity import spectrum,minsep
from verify_encoder import basis,dense
from itertools import combinations
seed=443928
rng=np.random.default_rng(seed)
def universal(m):
    ops=[]
    if m>1:
        for x in range(m-2,-1,-1):
            for _ in range(2):
                ops.extend(local(m,x,x+2,p) for p in strings(2)[1:])
    else:
        ops=strings(1)[1:]*2
    return ops
def sample(G,t):
    I=np.eye(len(G[0]))
    W=I
    for g,x in zip(G,t):
        if x!=0:
            W=(np.cos(x)*I-1j*np.sin(x)*g)@W
    return W
def paths():
    worst=np.zeros(3)
    for m in (1,2,3,4):
        g=universal(m)
        a,k=word(m)
        P=strings(m)[1:]
        assert len(g)<=30*m
        prev=0
        for i,j in enumerate(k):
            off=0
            t=np.zeros(len(g))
            for s in a[prev:j]:
                while abs(np.trace(g[off]@s))<1:
                    off+=1
                t[off]=np.sign(np.trace(g[off]@s).real)*pi/4
                off+=1
            C=sample(g,t)
            B=C.conj().T@a[j]@C
            worst[0]=max(worst[0],min(norm(B-sign*P[i],2) for sign in (-1,1)))
            prev=j+1+(j-prev)
        if m<=3:
            t=rng.uniform(-.03,.03,len(g))
            mask=rng.integers(len(g))
            for _ in range(3):
                H=basis(2**m)
                K=dense(H[:,1])-dense(H[:,2**m-2])
                def probe(x):
                    t[mask]=x
                    C=sample(g,t)
                    return np.trace(K@C.conj().T@a[k[0]]@C)
                fft=np.fft.fft([probe(x*2*pi/10) for x in range(10)])/10
                worst[1]=max(worst[1],max(abs(fft[3:-2])))
                w=.03
                # One-variable estimate with an evaluation outside the sample interval.
                fval=abs(probe(pi/4))
                xx=(.5+np.arange(4000))*w/2000-w
                b=sum(fft[j%10]*np.exp(1j*j*xx) for j in range(-2,3))
                if fval>0:
                    moment=(fval/np.maximum(abs(b),1.e-15))**.125
                    worst[2]=max(worst[2],np.mean(moment)*w/(1+10*pi))
        print("size",m,"universal rotations",len(g),"Paulis",len(P))
    assert max(worst[:2])<1.e-11 and worst[2]<1
    print("path and Fourier errors, example inverse-moment ratio",worst)

def fresh():
    worst=np.zeros(4)
    for m in (1,2,3):
        G=universal(m)
        d=2**m
        Z0=local(m,0,1,Z)
        for _ in range(25):
            V=basis(d)
            W=basis(d)
            z,Q=spectrum(W@V)
            gap=minsep(z)
            delta=gap*rng.uniform(.0001,.01)
            c=sample(G,rng.uniform(-.3,.3,len(G)))
            P=c.conj().T@Z0@c
            U=W@(np.cos(delta)*np.eye(d)-1j*np.sin(delta)*P)@V
            B=W@P@W.conj().T
            w,R=spectrum(U,z)
            worst[0]=max(worst[0],max(abs(w-z))/delta)
            worst[1]=max(worst[1],max(norm(dense(q)-dense(r),2) for q,r in zip(Q.T,R.T))*gap/(2*delta))
            s=R.conj().T@B@R-Q.conj().T@B@Q
            worst[2]=max(worst[2],np.ptp(s.diagonal().real)*gap/(8*delta))
            worst[3]=max(worst[3],abs(minsep(w)-minsep(z))/(2*delta))
    print("spectral movement, projections, pair and minimum gap ratios",worst)
    assert max(worst)<1.000001

def weights():
    K=100.
    h=1/(2**18*log(2+200*K))
    worst=np.zeros(5)
    for N in (1,128,10.**55):
        def f(v):
            return 1.+h*np.log(v)+(v/N)**h
        logv=rng.uniform(0.,360.,20000)
        v=np.exp(logv)
        u=v*np.exp(rng.uniform(0.,100.,len(v)))
        C=1+200*K
        worst[0]=max(worst[0],np.max((f(u+C*v)-f(u))/f(v))*4096)
        worst[1]=max(worst[1],np.max(f(u)*v/(f(v)*u)))
        worst[2]=max(worst[2],np.max(f(C*v)/f(v))*.5)
        worst[3]=max(worst[3],np.max(f(u+v)/(f(u)+f(v))))
        worst[4]=max(worst[4],np.max(f(v)*.5/f(v*.5+1)))
    assert max(worst)<1.000001
    print("collar cost ratios for increment, Laplace weight, enlargement, splitting, half order",worst)
    # Exhaust a hitting-set calculation on five sites.
    L=[(a,b) for a in range(5) for b in range(a,5)]
    num=0
    for r in range(1,6):
        for family in combinations(L,r):
            points=[]
            chosen=[]
            for a,b in sorted(family,key=lambda pair:pair[1]):
                if not points or a>points[-1]:
                    points.append(b)
                    chosen.append((a,b))
            assert all(any(a<=x<=b for x in points) for a,b in family)
            assert all(b<c for (a,b),(c,d) in zip(chosen,chosen[1:]))
            num+=1
    print("interval families checked",num)

def balances():
    # Illustrative exponents on log scales. Constants here do not fix gamma_0.
    K=100.
    s=1.e-8
    a=1/(1.e4*K)
    p=s*a/(2*K)
    b=p/200.
    T=1.e24
    ratios=np.zeros(8)
    for x in (12000.,30000.,150000.):
        # x is log n. All costs normalized by n*T.
        ratios[0]=max(ratios[0],(6*x/T+b*(1+x))/(3*b*(1+.36*x)))
        ratios[1]=max(ratios[1],(10**5*exp(-.2*x))/(p/100))
        ratios[2]=max(ratios[2],(p/50+8/T)/(p/6))
        ratios[3]=max(ratios[3],(p*.5+40*exp(-.08*x))/(p*.6))
        ratios[4]=max(ratios[4],(1.e5*(1+x/T)*exp(-.08*x)+5/T)/(p/80))
        ratios[5]=max(ratios[5],exp(-.06*x)*1.e8)
        ratios[6]=max(ratios[6],(p*.1+p/6)/(p*.49))
        ratios[7]=max(ratios[7],(p*.1+p*.6)/p)
    q=sum(m*(61*m)*.001*(1+m)**(-6) for m in range(1,1000))
    q+=sum(m*(4*m+1)*16**m*exp(-8*m) for m in range(1,35))
    print("time sum partial upper series",q)
    print("three failures, span, coarea, pulse exponent, moment, range, gap transfer and slope ratios",ratios)
    assert max(ratios)<1. and q<.25
if __name__=="__main__":
    print("seed",seed)
    paths()
    fresh()
    weights()
    balances()
