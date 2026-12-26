"""Tests for the exact finite-step frequency formulas (T3),(T4) and high words."""
import numpy as np
from itertools import product
from graph import close
from math import pi
import mpmath as mp
mp.mp.dps=160
rng=np.random.default_rng(26122622)
def check(n):
    dt=0.045
    j=np.arange(n)
    z=np.exp((2*j+1)*1j*pi/n)
    r=np.exp(2j*j*pi/n)
    close(z**n,-1)
    for m in range(2*n+1):
        if m%n:
            close(sum(z**m),0)
    def G(a):
        return dt/(z-a)
    def occ(a):
        return a**n/(1+a**n)
    beta=n*dt
    worst=0.
    for a,b in product([.58,.99,1.,1.1],[.36,.99,1.,1.23]):
        P=G(a)
        close(P,-dt/(1+a**n)*np.sum(z[:,None]**j*a**(n-1-j),axis=1))
        close(P.sum()/beta,-occ(a)/a)
        close(np.sum(P**2)/beta,dt*(occ(a)-n*occ(a)*(1-occ(a)))/a**2)
        B=(P[None,:]*G(b)[(j[:,None]+j[None,:])%n]).sum(1)/beta
        assert max(B.real)<=dt*max(occ(a),occ(b))/(a*b)+1e-10
        idx=j if a!=b else j[1:]
        test=-(occ(a)-occ(b))/(a*((r[idx]*a-b)/dt))+dt*occ(b)/(a*b)
        if idx.size: close(B[idx],test)
        close(B.sum()/beta,occ(a)*occ(b)/(a*b))
        # The integrated contact remains of order one as dt decreases.
        contact=dt*occ(b)/(a*b)
        close(np.sum(B-contact)/beta,(occ(a)-1)*occ(b)/(a*b))
    zeroes=[mp.exp((2*j+1)*mp.pi*1j/n) for j in range(n)]
    step=mp.mpf('.045')
    for m in range(1,6):
        for rep in range(20):
            a=rng.uniform(.1,.84,m)
            k=rng.integers(0,n,m)
            loop=abs(np.prod([G(x)[(j+y)%n] for x,y in zip(a,k)],axis=0).sum())/beta
            dom=(n*dt)**(m-1)*max(a)**max(0,n-m)
            assert loop<=dom+1e-12
            # The sum is exponentially cancelling, so use higher precision for ratios.
            a=list(map(mp.mpf,a))
            loop=abs(mp.fsum(mp.fprod(step/(zeroes[(j+y)%n]-x) for x,y in zip(a,k))
                                 for j in range(n)))/(n*step)
            dom=(n*step)**(m-1)*max(a)**max(0,n-m)
            assert loop<=dom*(1+mp.mpf('1e-45'))
            worst=max(worst,float(loop/dom))
    for rep in range(250):
        a,b=rng.uniform(.35,1.4,2)
        if rep%10==0: b=a+10**(-rng.uniform(2,14))
        B=(G(a)[None,:]*G(b)[(j[:,None]+j[None,:])%n]).sum(1)/beta
        assert max(B.real)<=dt*max(occ(a),occ(b))/(a*b)+1e-10
    print("n",n,"T3, diagonal, T4, integrated contact, real part bound passed, largest loop ratio",worst)
if __name__=="__main__":
    for n in (1,2,3,6,17,64,96):
        check(n)
    print("PASS (numerical only)")
