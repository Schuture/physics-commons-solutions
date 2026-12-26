"""Independent small-case numerical tests of the integer enclosures and lifts."""
from math import pi, sqrt, factorial
import numpy as np
import mpmath as mp
from verify import layer,compose,S,Q,BITS
mp.mp.dps=135


def exact(t):
    a=mp.mpf(t)/Q
    k=mp.sqrt(a)
    c=mp.cos(k/8)
    s=mp.sin(k/8)/k if k else mp.mpf(1)/8
    return mp.matrix([[c,s],[-a*s,c]]).apply(mp.re)


def compare(m,A):
    a,b,c,d,r,k=m
    y=mp.matrix([[a,b],[c,d]])-A*S
    err=mp.norm(y,mp.inf)
    assert err<r
    assert (b<0)==bool(k&1)
    return float(err/r)


powers=mp.mpf
tail=S*powers(2)**(-95)*2/factorial(38)
print('Taylor tail upper bound in ulps',mp.nstr(tail,10))
assert tail<.01
rng=np.random.default_rng(2075)
worst=0.
for t in [-2*Q,-Q,0,Q,2*Q]+list(map(int,rng.integers(-2*Q,2*Q,size=200))):
    worst=max(worst,compare(layer(t),exact(t)))
print('max layer entry error / radius',worst)


def lift(ts):
    states=[(layer(t),exact(t)) for t in ts]
    worst=0.
    while len(states)>1:
        states=[(compose(l,r),B*A) for (l,A),(r,B) in zip(states[::2],states[1::2])]
        for m,M in states:
            worst=max(worst,compare(m,M))
    m,M=states[0]
    # Track the lifted direction by its increment from layer to layer.
    x=mp.matrix([0,1])
    theta=mp.mpf(0)
    for t in ts:
        y=exact(t)*x
        theta+=mp.atan2(y[0]*x[1]-x[0]*y[1],y[0]*x[0]+y[1]*x[1])
        x=y
    assert int(mp.floor(theta/mp.pi))==m[-1]
    return m[-1],worst


for n in [8,32,128,512]:
    for k in [0,1]:
        ts=list(map(int,rng.integers(-Q//2,3*Q//2,size=n))) if k else [Q]*n
        index,worst=lift(ts)
        if k==0:assert index==int(n/(8*pi))
        print(f'{n:4} layers pattern {k} angle turns/pi floor={index:2} max product error/radius={worst:.5g}')
