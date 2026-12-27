#!/usr/bin/env python3
"""Spectral rank certificates on finite intervals and bounds for the sign selection."""
import os
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import itertools
from math import comb,pi
from functools import reduce
import numpy as np
from numpy.linalg import det,norm,svd
from scipy.linalg import expm,schur
from verify_hierarchy import configs,kick,bare
from verify_pulses import gen,pulse

seed=443924
rng=np.random.default_rng(seed)
def tensor(xs):
    return reduce(np.kron,xs)
def direct(A,Q,r):
    d=A.shape[0]
    m=np.zeros(Q.shape[1],dtype=complex)
    for J in itertools.combinations(range(d),r):
        ix=np.array(J)
        m+=det(A[np.ix_(ix,ix)])*Q[ix].sum(axis=0)
    return m
def via_diag(A,Q,r):
    z,V=schur(A,output='complex')
    a=z.diagonal()
    q=(abs(V)**2).T@Q
    R=np.array([sum(a[i]*np.poly(np.delete(-a,i))[r-1]*q[i,j]
                      for i in range(len(a))) for j in range(q.shape[1])])
    return R,q
def check():
    worst=np.zeros(6)
    for n,m in ((2,2),(3,2),(3,3),(4,2),(5,3)):
        d=2**n
        P=configs(n)
        rlist=2**np.arange(m)
        A=tensor(kick(g) for g in rng.uniform(0,.8,n))
        H=gen(n,pulse(n,min(3,n),.006))
        K=expm(H)@A
        h=rng.uniform(-pi,pi,n)
        J=rng.uniform(-.8,.8,n-1)
        U=K*bare(h,J)
        Q=P[:,-m:]
        leading=np.array([Q[:r].sum(axis=0) for r in rlist])
        assert round(abs(det(leading)))==2**(m*(m-1)//2)
        F=[]
        for r in rlist:
            b,q=via_diag(U,Q,r)
            F.append(b)
            if n<5:
                y=direct(U,Q,r)
                worst[0]=max(worst[0],max(abs(b-y)))
            c=r*comb(d,r)*np.sqrt(d)
            for i in range(10):
                x=rng.normal(size=m)+1j*rng.normal(size=m)
                worst[1]=max(worst[1],abs(b@x)/(c*norm(q@x)*d**(-.5)))
        F=np.vstack(F)
        M=q.T@q/d
        S=svd(F,compute_uv=False)
        B=max(r*comb(d,r)*np.sqrt(d) for r in rlist)
        for j in range(8):
            x=rng.normal(size=m)+1j*rng.normal(size=m)
            x/=norm(x)
            angle=norm(q@x)*d**(-.5)
            worst[2]=max(worst[2],S[-1]/(np.sqrt(m)*B*angle))
            worst[3]=max(worst[3],abs(det(F))/((m*B)**m*angle))
        worst[4]=max(worst[4],norm(np.conj(M).T-M,2))
        if n<4:
            # Fourier coefficient of det F from the extremal collection
            # of prefix sets, with the last m spins as the fastest labels
            d0=bare(np.zeros(n),J)
            vals=np.array([det((K*d0)[:r,:r]) for r in rlist])
            exp=det(leading)*np.prod(vals)
            w=P@(2**np.arange(n)[::-1])
            freq=sum(w[:r].sum() for r in rlist)
            size=2*int(sum(rlist)*max(abs(w)))+1
            obs=0.j
            for v in np.arange(size)*2*pi/size:
                z=(K*d0)*np.exp(1j*v*w)
                obs+=det(np.vstack([direct(z,Q,r) for r in rlist]))*np.exp(-1j*v*freq)/size
            worst[5]=max(worst[5],abs(obs-exp))
    print("minor transform error, Cauchy and minimum singular value ratios,"
          " determinant ratio, Gram and leading coefficient errors",worst)
    assert max(worst[[0,4,5]])<1e-8 and max(worst)<1.001
def signs():
    worst=np.zeros(3)
    for _ in range(500):
        a=rng.uniform(-1.5,1.5)
        g=rng.uniform(.01,1.54)
        h=rng.uniform(-pi,pi)
        K=np.diag(np.exp(1j*np.array([a,-a])))@kick(g)
        U=K@np.diag(np.exp(-1j*h*np.array([1.,-1.])))
        Z=np.diag([1.,-1.])
        q,v=schur(U,output='complex')
        T=v@np.diag((v.conj().T@Z@v).diagonal())@v.conj().T
        level=abs(np.trace(U@Z)/2)
        worst[0]=max(worst[0],abs(level-abs(np.cos(g)*np.sin(h-a))))
        worst[1]=max(worst[1],level/min(svd(T,compute_uv=False)))
        X=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
        v0=X+X.conj().T
        gap=min(svd(T,compute_uv=False))
        t0=T+gap*v0/(20*norm(v0,2))
        def sign(A):
            z,q=np.linalg.eigh(A)
            return q@np.diag(np.sign(z))@q.conj().T
        worst[2]=max(worst[2],gap*norm(sign(T)-sign(t0),2)/(8*norm(T-t0,2)))
    print("isolated-site trace error, polarization and sign ratios",worst)
    assert worst[0]<1.e-12 and max(worst)<1.00001
if __name__=="__main__":
    print("seed",seed)
    check()
    signs()
