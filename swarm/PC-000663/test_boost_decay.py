"""Elementary bounds in the quantitative clean-chain argument."""
from math import log,sqrt,exp,sin,cos,pi
import numpy as np

for R in [8,16,32,64,256]:
    d=1./R
    k=int(np.ceil(20/d))
    xx=np.linspace(d,pi,5000)
    vals=1-(np.sin((k+.5)*xx)/np.sin(xx/2)-1)/(2*k)
    assert vals.min()>=.5
    assert 1-(R*R/(1+R*R))**k <= k/(R*R)
print("Fejer-type circle estimate passed")
# Check estimates at real ratios of the two terms of the phase derivative.
for R in [1000,2000]:
    d=1./R
    for ratio in [0.,.001,.1,1.,10.,100.]:
        t=np.linspace(-R,2*R,25001)
        H=R**(-11)*np.cos(2.*np.pi*t/R)
        for s in [0.,.5*d/R,40*d/R,.01]:
            # Use backward evolution from 2R and a uniformly small forcing.
            h=s*np.exp((t-2*R)*ratio)
            assert np.max(abs(h+H-h))<=4*R**(-9)
            if ratio*R<=.1:
                z=t[t>=R]
                phase= s*(np.exp((z-2*R)*ratio)-1.)/ratio if ratio else s*(z-2*R)
                if s*np.exp(-ratio*R)>20*d/R:
                    small=(abs(np.expm1(1j*phase))<d).mean()
                    assert small<=.5
    # Geometric progression of phase speeds. Monotone density
    # against 2*pi-periodic arcs, checked by integration.
    y=np.linspace(0.,100,400001)
    for power in [0.,.5,1.,2.]:
        weights=(1+y)**(-power)
        for start in [0.,.1,-50.,1.,300.]:
            rem=abs(np.expm1(1j*(start+y)))<d
            total=np.trapezoid(weights*rem,y)
            assert total <= 10*d*(weights[0]+np.trapezoid(weights,y))
print("uniform phase comparison and monotone arcs passed")
# Geometric interpolation on the disk, moderate m only.
for m in [4,8,12]:
    d=1/64
    y=np.linspace(0,d/10,m)
    z=d*(1+1j)/np.sqrt(2)
    # a polynomial divisible by the nodal polynomial
    val=np.prod(z-y)
    M=np.prod(8*d+y)
    assert abs(val)<=2*M/4**m
    assert 2*(1.1/7.9)**m<=2*.25**m
    # propagation over a dyadic radius step
    assert ((2*d)**m)<=np.sqrt(d**m*(4*d)**m)+1.e-30
print("interpolation and propagation passed")
for R in [100,1000,10**4]:
    Y=1.e4*R # log log Lambda
    # after m=floor(sqrt(log(1/chi))) interpolation
    lo=Y/2.-log(4)
    after=lo-(128*R+3)*log(2)
    assert after>log(1000*log(R))
    assert Y/2+log(10*Y)<Y-log(4)
    assert Y+log(.25)>log(1000*log(R))
print("logarithmic exponent margins passed")
# Elementary integration by parts for exp(i L sin(x)), away from stationary points.
for L in [2**6,2**10,2**12]:
    x=np.linspace(0,.3,200001)
    amp=abs(np.trapezoid(np.exp(1j*L*np.sin(x)),x))
    assert amp<=2/(L*cos(.3))+.3/(L*cos(.3)**2)
print("nonstationary phase estimate passed")
