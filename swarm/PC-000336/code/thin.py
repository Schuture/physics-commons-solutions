"""Scale checks for vanishing wall fraction and finite-range patch versions."""
from fractions import Fraction as Q
from math import log2,log,pi,exp
import numpy as np
from itertools import product
for n in [2000000,10000000,100000000]:
    for m in [1,2,8,25]:
        beta0=20+Q(1,2*m)
        s=Q(1,32*m*beta0)
        assert s<=Q(1,656)
        assert beta0*(1+16*s)==20+Q(1,m)
        k=int(n*s)
        assert k>=1
        c=log2(n)+k # log2 N (count scale)
        D=26+103*n/200+16*k # log2(1/d)
        a=101+10*c+D
        assert a<.56*n
        assert D<n and (103/200)*n+16*k < .54*n
        assert 86+10*c < .2*n
        assert 3*c<.01*n
        assert n+31+16*k+c<2*n
        assert -(100+10*c)+8*c+96<-2*c
        assert -12*n+n+31+16*k+c < -10*n
        assert -4*n+.5*n < -D-3*c
        assert -2*(3*c+1)<-c
        assert -20*n/6 < -3*n - n/4
        assert -50+3*6+2*6 < -12
        assert -32+6+.5<-12
        assert 1/27==12/324
        assert 2*s*beta0==Q(1,16*m)
        assert a-1-k-c >.5*n
    print('thin wall powers tested at log2 U',n)
for k in [2,16,256,2**20]:
    phi=(1-2**-10/k)**3
    assert abs(1-phi-3*2**-10/k)<4e-6/k**2
    clear=(1-2**-10/k-2/(40*k))**3
    assert clear>=1-1/(5*k)
    assert 3*(1/1024+1/20)<.2
# Test shrinkage around a fixed core response in measuring a distorted average.
rng=np.random.default_rng(7289)
for _ in range(250):
    mask=rng.random(10000)<.01
    value=rng.uniform(0,10,len(mask))
    c=rng.uniform(0,11)
    for choice in [0,1]:
        x=np.where(mask,value+.2*choice,c)
        y=x+1e-5*(2*rng.random(len(mask))-1)
        w=1+3e-6*(2*rng.random(len(mask))-1)
        def cut(q):
            u=q-c
            return np.sign(u)*np.maximum(0.,abs(u)-1e-5)
        assert np.max(abs(cut(y)[~mask]))<1.e-12
        assert abs((x-c).mean()-w@cut(y)/w.sum()) < mask.mean()*.0002
# Constant bias law and rare event bound for finite-range marking
for k in [8.,64.,2.**20]:
    L=100*k
    g=4/(L*k)
    assert exp(-4*pi/3*L**3)<1/(4*k)
    # exact expected number of ordered pairs in thin radial separation
    v=4*pi/3*(L+g)**3
    dv=4*pi*(L+2*g)**2*2*g
    # in the patch argument use g=20/T with T=2^40 K^8
    g=20/(2**40*k**8)
    v=4*pi/3*(k+g)**3
    dv=4*pi*(k+2*g)**2*2*g
    assert v*dv<1/(4*k)
    assert exp(-4*pi/3*k**3)<1/(4*k)
print('geometry, clipped averages, rare patch boundary and RB6 passed')
