"""Checks of disorder-bin comparisons, scales, and changing strength."""
from math import log,exp
from fractions import Fraction as F
import numpy as np
from test_chain import hamiltonian,spins

rng=np.random.default_rng(66191)
def density():
    high=0.
    for q in (1,2,4,10):
        for _ in range(36):
            x=np.r_[.25,np.sort(rng.uniform(.25,.75,size=q-1)),.75]
            y=rng.uniform(1.,2.,size=q)
            y/=np.dot(np.diff(x),y)
            assert max(y)<=4
            for N in (8,25,64):
                M=2*N*N
                grid=np.linspace(.25,.75,M+1)
                k=np.searchsorted(x[1:],grid[:-1])
                r=np.searchsorted(x[1:],grid[1:],side='left')
                h=np.maximum(y[np.minimum(k,q-1)],y[np.minimum(r,q-1)])
                h[k!=r]=4.
                h=np.ceil(N*N*h)/(N*N)
                z=(.5/M)*h.sum()
                z2=(.5/M)*np.sum(h**2)
                assert 1-1.e-13<=z<=1+(2*q+1)/N**2
                assert max(h/z)<4+1.e-12 and z2<=4*z+1.e-12
                for j in range(q):
                    assert min(h[(grid[1:]>x[j])&(grid[:-1]<x[j+1])])>=y[j]-1.e-12
                high=max(high,N*N*(z-1)/q)
    print("upper step mass error scaled",round(high,6))

def shifts():
    vmax=0
    for V,T in [(4.,4.),(4.,8.),(4.,512.)]:
        for W in (T,1.43*T,1.99*T):
            for n in (4,6):
                sp=spins(n)
                h=rng.uniform(-W,W,n)
                H=hamiltonian(h)[0]
                Z=np.diag(np.sum(sp,axis=1))
                A=np.diag(np.prod(sp,axis=1))
                r0=V**(-n/2)/(2*4**n)
                T0=(h+4*T)/(8*T)
                B=(H+2*T*Z+2*V*r0*A)/(4*T)
                C=hamiltonian(np.zeros(n))[0]/(4*T)+np.diag(sp@T0)+(V/(2*T))*r0*A
                assert min(T0)>=.25 and max(T0)<=.75
                assert np.max(np.abs(B-C))<2.e-15
                U=rng.normal(size=n)
                U-=np.mean(U)
                L=(H+2*T*Z+r0*np.dot(U,h)*A)/(4*T)
                K=C-(V/(2*T))*r0*A+2*r0*np.dot(U,T0)*A
                vmax=max(vmax,np.max(np.abs(L-K)))
                # Vary the field density inside one fixed bin.
                assert 4*T/W<=4
    assert vmax<3.e-15
    print("normalization and common-shift worst error",f"{vmax:.3g}")

def costs():
    # log_V units, measured in xi_i n; allow a fixed slack
    assert F(1,2)+F(1,10)+F(1,5)<1
    assert 150+1+1<200
    assert 1200>2*210 and 400>210 and 2500>210
    for l in (8,64,1024,65536):
        y=F(l,10)
        # either normalized perturbation inverse is affordable
        # or scaled exchange is far beneath bare-spacing tolerance
        for k in (0,1,l//11,l//10,l,10*l):
            if k<y:
                assert F(l,2)+k+F(l,5)<l
            else:
                assert k-l*F(1,20)>=l*F(1,20)
    # polynomial factors vs a stretched exponential using illustrative exponent
    for a in (.1,.3,.8):
        for k in (1,10,100,300,700):
            u=a*k*log(2)
            expo=exp(u)
            if expo>100*k:
                assert 20*k*log(2)-expo<-.5*expo
    print("gap margins, slope margins, dyadic growth and stretched tails passed")

if __name__=='__main__':
    density()
    shifts()
    costs()
