#!/usr/bin/env python3
"""Comparison with multiple insertions, localization of a cut, probe radii."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
from math import log,exp,ceil
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm
from verify_pulses import local,rand_her
from verify_tangents import X,Y,Z
from verify_kam import spin_basis
seed=443929
rng=np.random.default_rng(seed)
def comm(g,x):
    return norm(g@x-x@g,2)
def orb(U,x):
    return U.conj().T@x@U
def insertions():
    n=5
    x,s=spin_basis(n)
    z=np.array([np.diag(t) for t in s.T])
    worst=np.zeros(6)
    for _ in range(10):
        h=rng.uniform(-1,1,n)
        tail=.002
        H=np.diag(s@h+np.sum(.23*s[:,:-1]*s[:,1:],axis=1))
        K=sum(expm(1j*rng.uniform(0.,.4)*w) for w in x)
        # bulk W consists of one-site rotations, up to a small summable tail
        W=expm(1j*tail*rand_her(2**n))@expm(1j*(K+K.conj().T))
        U=W@expm(-1j*H)@W.conj().T
        P=expm(-.53j*x[0])
        Q=expm(.51j*z[1])
        G=expm(-.38j*x[-1])
        A=z[0]
        a=expm(-1j*tail*rand_her(2**n))
        B=orb(a,A)
        e0=norm(B-A,2)
        D=P@Q@U
        R=G@D
        AA,BB,ref=A,B,A
        p,q=P,Q
        total=e0
        previous=0.
        partial=0.
        L=np.eye(2**n)
        for t in range(14):
            if t>0:
                L=p@q@L
            worst[0]=max(worst[0],norm(AA-orb(L,ref),2))
            err=comm(G,AA)
            previous+=err
            ub=comm(G,ref)+2*partial
            worst[1]=max(worst[1],err/(ub+1.e-13))
            total+=ub
            p,q,ref=(orb(U,w) for w in (p,q,ref))
            partial+=comm(G,p)+comm(G,q)
            AA=orb(D,AA)
            BB=orb(R,BB)
            sep=norm(AA-BB,2)
            worst[2]=max(worst[2],sep/(previous+e0))
            worst[3]=max(worst[3],sep/total)
            worst[4]=max(worst[4],err/((1+4*t)*8*tail))
            worst[5]=max(worst[5],sep/((1+4*t)*(t+1)*8*tail+e0))
    print("orbit identity, commutator, telescoping, product, and locality ratios",worst)
    assert worst[0]<1.e-10 and max(worst)<1.000001

def cuts():
    # A gate sequence with a varied family of deletions at a boundary.
    n=5
    I=np.eye(2**n)
    worst=np.zeros(6)
    lam=.86
    for t in range(18):
        genes=[]
        bound=np.zeros(n)
        cross=0.
        for j in range(14):
            m=int(rng.integers(1,4))
            a=int(rng.integers(n-m+1))
            b=a+m
            size=.01*rng.random()*exp(-lam*m)
            A=size*local(n,a,b,rand_her(2**m))
            bound[a:b]+=size*exp(lam*m)
            if a<2<b:
                cross+=size*exp(lam*m)
            genes.append((a,b,A))
        def step(u):
            W=I.copy()
            gen=0*I
            for a,b,G in genes:
                f=a<2<b
                V=expm(-1j*(u if f else 1)*G)
                gen=V@gen@V.conj().T+(G if f else 0)
                W=V@W
            return W,gen
        u=.56
        U0,_=step(0)
        W,H=step(u)
        h=1.e-5
        diff=(step(u+h)[0]-step(u-h)[0])/(2*h)
        worst[0]=max(worst[0],norm(1j*diff@W.conj().T-H,2))
        A=local(n,4,5,Y)
        C=W@U0.conj().T
        worst[1]=max(worst[1],comm(A,C)/(u*2*exp(-lam*2)*cross*exp(4*max(bound))+1.e-14))
        worst[2]=max(worst[2],norm(H,2)/(cross+1.e-14))
        worst[3]=max(worst[3],norm(W-U0,2)/(u*cross+1.e-14))
        B=local(n,0,1,Z)
        worst[4]=max(worst[4],comm(A,W@B@W.conj().T)/(2*exp(-lam*4)*exp(4*max(bound))))
        worst[5]=max(worst[5],norm(orb(W,A)-orb(U0,A),2)-comm(C,A))
    print("suffix derivative, cut commutator, generator, perturbation, weighted and identity errors",worst)
    assert max(worst)<1.000001 and max(worst[0],worst[5])<1.e-9

def scales():
    worst=np.zeros(4)
    for k in range(2000):
        n=int(rng.integers(1000,10**9))
        sites=rng.integers(0,n,3)
        r0=rng.integers(100,n//5+100)
        last=0
        for j in range(50):
            r=r0*4**j
            choices=[r+t*r//10 for t in range(11)]
            sep=np.array([min(abs(abs(sites[0]-q)-d) for q in sites[1:])
                          for d in choices])
            nxt=choices[np.argmax(sep)]
            assert sep.max()>=r//10
            if last:
                worst[0]=max(worst[0],nxt/(8.*last))
                worst[1]=max(worst[1],2.*last/nxt)
            worst[2]=max(worst[2],nxt/(20.*max(1,float(sep.max()))))
            last=nxt
            if nxt>=n: break
        assert nxt>=n
    # End-to-end sum at the indicated choice of a small time exponent.
    for r in (200.,600.,2000.):
        b=30.
        a=20.*b
        c=5.*a
        logcost=2*17*r*log(2)+2*b*r-a*r
        worst[3]=max(worst[3],5*b*r/(-logcost),b/(c-3*a))
    print("maximum jump, minimum jump, clearance and late/early cost ratios",worst)
    assert max(worst)<1.000001
if __name__=="__main__":
    print("seed",seed)
    insertions()
    cuts()
    scales()
