"""Sanity checks for the length choices in XV in logarithmic units.

Illustrative constants only. None of the large-coupling thresholds in the
proof are assigned numerical values here.
"""
from math import pi,log,floor,ceil
def scales(L,H,level):
    gamma=log(L)/(2*pi)
    J=H+gamma*level
    a=2*J**2
    P=J**8
    k=ceil((P+1)**2)
    v=.0001
    terminal=J+gamma*k
    seal=ceil(log(ceil(log(terminal)**3)**12,2))+1
    width=log(a)+k*log(L)
    vol=2*width+3*log(k)
    error=vol+80*log(k)-4*(2-v)*k*log(L)
    incr=seal*log(2)-width+log(P)+3*log(k)
    charge=3*(log(k)+width+4*k*log(L))-.001*k*k
    print("L, illustrative H, j, k bits, tile bits,",
          "three log errors / P, j log L - log(a k^3)",
          L,H,level,k.bit_length(),seal,
          tuple(round(x/P,5) for x in [error,incr,charge]),
          round(level*log(L)-log(a)-3*log(k),6))
    assert max(error,incr,charge)<-10*P
def interpolation():
    # positive finite spatial lists, with a separate twisted list
    import numpy as np
    rng=np.random.default_rng(9018)
    mx=0
    for _ in range(200):
        w=rng.uniform(.8,1.1,12)
        w1=w*rng.uniform(.999,1.,len(w))
        r=20;n=28;u=30
        f=lambda m,v:log(np.sum(v**m))
        d=f(u,w)-f(u,w1)
        q=2*f(r,w)-f(2*r,w)
        g=f(n,w)-f(n,w1)
        bound=(2-n/u)*d+(u-n)/(u-r)*q
        mx=max(mx,g/bound)
        assert 0<=g<=bound+1e-12
    print("largest ratio in two-lists interpolation",mx)
if __name__=='__main__':
    interpolation()
    for n in (0,1,5,50,500,5000): scales(16,7,n)
