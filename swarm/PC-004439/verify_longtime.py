#!/usr/bin/env python3
"""Tests of the gap, projection and boundary arguments in LONG_TIME.
Includes a constructed diagonal representation with exponentially small tails.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
from math import log
import numpy as np
from scipy.linalg import expm, schur
from numpy.linalg import norm
from verify_kam import spin_basis
from verify_resonance import geom

seed=443910
rng=np.random.default_rng(seed)


def test_gaps():
    # Quasienergy phases differing locally. The exterior-only terms are
    # unrestricted and near-degeneracies elsewhere are allowed.
    worst=np.zeros(6)
    n=7
    X,s=spin_basis(n)
    j=3
    I=[j]
    D=np.arange(1,6)
    q=1 << (n-1-j)
    b=np.arange(len(s))
    c=b^q
    Z=np.diag(s[:,j])
    outside=1 << (n-1)
    sigma=s[:,D]
    signs=np.unique(sigma,axis=0)
    ref_idx={tuple(u):i for i,u in enumerate(signs)}
    P=np.array([ref_idx[tuple(u)] for u in sigma])
    for _ in range(20):
        d=rng.uniform(-2,2,len(signs))
        gap=min(np.abs(np.expm1(1j*(d[x]-d[y]))) for x in range(len(d))
                for y in range(x))
        tail=.05*gap
        eps=.0001
        out=rng.uniform(-1,1)
        z=d[P]+out*s[:,-1]+eps*s[:,0]+tail*np.prod(s[:,:j+1],axis=1)
        ratio=np.exp(1j*(z[c]-z[b]))
        orig=np.exp(1j*(d[P[c]]-d[P[b]]))
        side=np.exp(1j*(z[b^outside]-z[b]))
        # Observable O0 = cos(h) Z + sin(h) X, O = O0 + eps X_0
        h=rng.uniform(-2,2)
        O0=np.cos(h)*Z+np.sin(h)*X[j]
        O=O0+eps*X[0]
        mass=np.mean(np.sum(abs(O)**2,axis=1))
        assert abs(mass-(1+eps**2))<1.e-12
        for N in (2,35,126,691):
            off0=np.mean(geom(np.angle(ratio),N).real)*np.sin(h)**2
            off=off0+eps**2*np.mean(geom(np.angle(side),N).real)
            # The tracial and gap estimates used in the text
            worst[0]=max(worst[0],max(abs(ratio-orig))/(2*tail))
            worst[1]=max(worst[1],.5*gap/min(abs(1-ratio)))
            worst[2]=max(worst[2],abs(off0)*N*gap/4)
            worst[3]=max(worst[3],abs(off-off0)/(eps*(2+eps)))
            # exact invariant projection and instantaneous versus mean errors
            loss=np.sin(h)**2*(1-np.mean(ratio**(N-1)).real)
            avg=np.sin(h)**2-off0
            worst[4]=max(worst[4],loss/(4*avg))
            worst[5]=max(worst[5],loss/(2*np.sin(h)**2))
    print("phase displacement, inverse separation, averaged off-diagonal,"
          " observable change and spin loss ratios",worst)
    assert max(worst)<1.00001


def test_boundary():
    n=5
    X,s=spin_basis(n)
    Z=np.array([np.diag(col) for col in s.T])
    worst=np.zeros(5)
    for _ in range(25):
        # a diagonal orbit with a central and an exterior frame, followed
        # by a genuine perturbative long rotation bearing a small parameter
        h=rng.uniform(-2,2,n)
        J=rng.uniform(-.5,.5,n-1)
        W=expm(-1j*(.14*X[1]+.07*X[2]))
        eps=10**rng.uniform(-6,-3)
        K=X[1]@X[3]
        W1=W@expm(-1j*eps*K)
        source=Z[1]
        central=W.conj().T@source@W
        a=W1.conj().T@source@W1
        theta=s@h+(s[:,1:]*s[:,:-1])@J
        long=eps*s[:,1]*s[:,3]
        z=np.exp(-1j*(theta+long))
        U0=(W1*z)@W1.conj().T
        crossing=np.diag(np.exp(-1j*.2*s[:,3]*s[:,4]))
        U=U0@crossing
        current=source.copy()
        csum=0.
        base=U0.copy()
        for k in range(1,13):
            orb=(z.conj()**k)[:,None]*a*(z**k)
            bare=np.exp(1j*k*(theta[:,None]-theta))*central
            approx=W@bare@W.conj().T
            exact=W1@orb@W1.conj().T
            err=norm(exact-approx,2)
            com=norm(crossing@exact-exact@crossing,2)
            csum+=com
            current=U.conj().T@current@U
            assert norm(crossing@approx-approx@crossing,2)<2e-14
            worst=np.maximum(worst,[norm(a-central,2)/(2*eps),
                    norm(orb-bare,2)/(2*eps*(1+k)),
                    err/(2*eps*(2+k)),com/(2*err+1.e-15),
                    norm(current-exact,2)/(csum+1.e-14)])
    print("local approximation and telescoping ratios. First frame, evolution,"
          " both frames, crossing commutator and boundary telescoping",worst)
    assert max(worst)<1.00001


def test_termination_sums():
    # Log arithmetic, with didactic parameters for asymptotic balances,
    # not claims about the constants selected by the proof.
    for b in (.2,.05):
        for l in (12,105,50000,1000000):
            logr=.125*b*l  # normalized by T
            logtime=np.sqrt(l)  # normalized by T
            ratio=logtime/logr
            drop=logr-b*(1+l)
            print("b, log T, target log-log time/log radius,"
                  " cutoff union log-probability bound / T",
                  b,l,round(ratio,7),round(drop,6))
            assert drop<0
        assert ratio<1
    # Costs for a local interval and simultaneous choices of its endpoints.
    assert 1.03-2*.001>1.02
    assert (.46-.002)-np.log(4)/80>.4406


if __name__=="__main__":
    print("seed",seed)
    test_gaps()
    test_boundary()
    test_termination_sums()
