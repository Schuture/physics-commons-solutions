"""Finite tests of the scale limit argument in XXXI, including the reverse comparison."""
from math import pi,log,exp
import numpy as np
import mpmath as mp
def dyadic():
    # Two-state ring with energy increments as in doubling_checks.py
    mp.mp.dps=80
    def z(m,t):
        k=mp.exp(-t/2)
        dt=2*k**4/(mp.sqrt((1-k)**2+4*k**4)+1-k)
        return m*mp.log1p(dt)+mp.log1p(((k-dt)/(1+dt))**m)
    def p(m,t):
        return 2*z(m,t)-z(m,2*t)
    a=4;t0=mp.mpf(6)
    theta=mp.mpf(1)/128
    assert 4*z(a,t0)-z(2*a,2*t0)<mp.mpf(1)/200
    higher=None
    for k in reversed(range(14,22)):
        R=2**k
        u=2**int(np.ceil(np.log2(4*k)))
        t=theta*R
        a0=p(a*R,t*t0);a1=p(2*a*R,t*t0)
        l=-mp.log(a0)/t
        assert z(2*a*R,t0*u)<mp.log(2)
        assert u<=t/2 and a1/4<=a0<=a1
        g=2*t0
        assert abs(l-g)<=(u*g+mp.log(2))/t
        assert a0>mp.exp(-t*g)/2
        assert a1<=2*mp.exp(-(t-u)*g)
        assert g<=(t*g+mp.log(16))/(t-u)
        print('R',R,'u',u,'scaled p estimate',float(l),'true',float(g),'relative spatial error',mp.nstr(abs(2*a0/a1-1),6))
    rng=np.random.default_rng(832)
    for _ in range(1000):
        g1=13.;g2=7.
        k=rng.integers(20,60); R=2.**k
        t=R/128.;u=2**int(np.ceil(np.log2(4*k)))
        g2=rng.uniform(1,g1)
        logp2=-g2*t+rng.uniform(-log(2),log(2)+g2*u)
        # choose the worst lower bound for g(n) and worst upper bound
        low=(-logp2-log(2))/t; hi=(-logp2+log(8))/(t-u)
        assert max(abs(low-g2),abs(hi-g2))<=(g1*u+log(16))/(t-u)+1e-12
    print('backward comparison of extremal envelopes passed')
def ordinary(N,s):
    H=200.;L=32;gamma=log(L)/(2*pi)
    x=H+gamma*N
    b=x+log(x/H)/(2*pi)+s
    shape=0.
    for h in range(N):
        x=H+gamma*(N-h)
        a=-gamma+.7*.2**h
        kap=-gamma/(2*pi)+.6*.1**h
        r=x**-1.25*(.43+shape+.1*np.sin(b/x))
        shape=.03*shape+np.cos(b/x)+.1**h
        b+=a+kap/b+r
    return np.array([b,shape])
def sensitivity():
    out=[]
    for N in [64,256,1024,4096,16384]:
        f=ordinary(N,.45)
        d=ordinary(N,.46)-f
        err=np.abs(ordinary(2*N,.45)-f)
        out.append(err[0])
        assert abs(d[0])<=.013
        assert err[0]<=40/(200+N*log(32)/(2*pi))**.25
        print('model orbit depth',N,'b0,shape',f,'offset sensitivity',d/.01,'difference to double depth',err)
    assert out[-1]<out[-2]
def offsets():
    H=90.;a=.19
    for L in (32,96):
        g=log(L)/(2*pi)
        for S in (1000,10000,1000000):
            u=S*.5
            N=round((u+a-H-log(u/H)/(2*pi))/g)
            d=H+N*g
            s=u+a-d-log(d/H)/(2*pi)
            rho=(pi*S-log(S)+2*pi*(a-H)+log(2*H))/log(L)-N
            lhs=pi*S-log(S)-N*log(L)
            rhs=2*pi*(H-a+s)-log(2*H)
            assert abs(lhs-rhs-log(2*d/S))<1.e-8
            assert abs(s-g*rho)<3*log(S)/S
            print('L,S,N,offset,error',L,S,N,s,lhs-rhs)
    f=1/np.log(np.array([32.,96.]))
    x=np.arange(10**5)
    t=(x+17.23)
    phase=np.outer(t,f)
    grid=np.floor(30*(phase%1)).astype(int)
    count=len(set(map(tuple,grid)))
    print('linear sample occupied boxes',count,'of 900')
    base=np.arange(1000,201000)
    ph=np.outer(pi*base-np.log(base),f)
    grid=np.floor(30*(ph%1)).astype(int)
    count=len(set(map(tuple,grid)))
    print('integer-spin sample occupied boxes',count,'of 900')
    assert count>800
if __name__=='__main__':
    dyadic()
    sensitivity()
    offsets()

