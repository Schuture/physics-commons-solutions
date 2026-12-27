#!/usr/bin/env python3
"""Finite arithmetic and matrix checks for the uniform support extension of Theorem D."""
import numpy as np
from numpy.linalg import norm
from math import exp,log,ceil
from verify_hierarchy import configs,unitary,eigen,gap,X,Z
seed=443938
rng=np.random.default_rng(seed)

def cylinders():
    maximum=0.
    separation=100.
    m0=4.
    for x in (-4,-1,0,1,3):
        m=m0*(1+abs(x))**2
        s=log(2)/m
        r=exp(-m)
        for L in (1,2,4,8,20,32):
            t=L*1.26
            k=ceil(t/m)
            assert k*log(2)<=log(2)+t*s+1e-12 and k*m>=t
            assert abs(exp(-m*k*s)-2**(-k))<1.e-14
        centers=np.array([0.])
        for i in range(1,8):
            if i*m>=31: break
            centers=np.sort(np.r_[centers,centers+(1-r)*r**(i-1)])
            sep=min(np.diff(centers))
            assert sep>r**i
            separation=min(separation,sep/r**i)
            for a in np.r_[rng.uniform(0,1,5),centers,centers-r**i]:
                length=exp(rng.uniform(-i*m,-(i-1)*m))
                n=np.count_nonzero((centers<=a+length)&(centers+r**i>=a))
                assert n<=4
                maximum=max(maximum,n*2**(-i)/(4*length**s))
    sig=log(2)/m0
    sums=0.
    for L in (1,2,4,20,32,120):
        t=22*L
        m=m0*(1+abs(np.arange(-L,L+1)))**2
        entropy=log(2)*np.ceil(t/m).sum()
        bound=(2*L+1)*log(2)+3*sig*t
        sums=max(sums,entropy/bound)
        assert entropy<=bound and (1/m).sum()<=3/m0
    print("cylinder separation/cell %.5g, interval mass/bound %.5g, joint entropy/bound %.5g"%(separation,maximum,sums))

def matrices():
    worst=np.zeros(5)
    gamma=.43
    for L in (1,2,3,4):
        cfg=configs(L)
        for rep in range(65):
            h=rng.uniform(.12,1.25,L)
            J=rng.uniform(.2,1.,L-1)
            z=rng.uniform(.05,.25,L)
            e=1.e-7
            h1=h+rng.uniform(-e,e,L);J1=J+rng.uniform(-e,e,L-1);z1=z+rng.uniform(-e,e,L)
            a=unitary(h,J,gamma**3*z)
            b=unitary(h1,J1,gamma**3*z1)
            move=norm(a-b,2)
            ra,rb=[gap(eigen(p)[0]) for p in (a,b)]
            if ra>4*move:
                worst[0]=max(worst[0],abs(ra-rb)/(2*move))
            worst[1]=max(worst[1],move/(3*L*e))
            q=rng.uniform(-.5,.5)
            def phase(hi,zi):
                v=np.exp(1j*q*hi*Z.diagonal())
                return (2*gamma**3*zi)*(v[:,None]*X*v.conj())
            for j in range(L):
                v=phase(h[j],z[j]);w=phase(h1[j],z1[j])
                worst[2]=max(worst[2],norm(v-w,2)/(3*gamma**3*e))
            # profiles of three phase differences, with both field and bond changes
            def values(h,J):
                u=cfg@h+(cfg[:,:-1]*cfg[:,1:])@J
                return (u-u[0])[1:]
            ds,ds1=values(h,J),values(h1,J1)
            d=abs(np.sin(.5*ds)); d1=abs(np.sin(.5*ds1))
            worst[3]=max(worst[3],max(abs(d-d1))/(2*L*e))
            ids=rng.integers(0,len(d),3)
            worst[4]=max(worst[4],abs(np.prod(d[ids])-np.prod(d1[ids]))/(6*L*e))
    assert max(worst)<1+1e-6
    print("gap, period, simultaneous initial profile, chord and triple ratios",*(f"{x:.6f}" for x in worst))

def stability():
    # Universal inequality applied in the two-point recursion, without conditioning.
    vals=[]
    for j in range(50):
        n=rng.integers(3,10)
        x=rng.uniform(.3,1.,n)+1j*rng.uniform(-.2,.2,n)
        u=rng.uniform(.0,.04,n)+1j*rng.uniform(-.02,.02,n)
        vals.append(abs(np.prod(x+u)-np.prod(x))/sum(abs(u[k])*np.prod(np.abs((x+u)[:k]))*np.prod(abs(x[k+1:])) for k in range(n)))
    assert max(vals)<=1+1e-12
    C=80; beta=.97; p=.0001; d=.0001; H=2*C+50; s=.00000001
    assert H*s<min(p,d)/8
    for L in (1.,2.,12.,60.,800.):
        log_eps=-1.
        assert (H-C)*L>log(8)
        assert H*L>4*L+log(50*L)
        assert H*L>p*L+log(20*L)
    print("product quotient max %.7g, example margin and normalized entropy budgets ok"%max(vals))
if __name__=='__main__':
    print("seed",seed)
    cylinders()
    matrices()
    stability()
