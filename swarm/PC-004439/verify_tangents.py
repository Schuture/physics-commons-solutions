#!/usr/bin/env python3
"""Local controls, spectral moment rank and conditional compression tests."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from functools import reduce
from math import pi
import itertools
import numpy as np
from numpy.linalg import det,norm,svd,solve
from scipy.linalg import expm,qr,schur
from verify_pulses import rand_her,local,pulse,gen
from verify_hierarchy import kick,bare

seed=443925
rng=np.random.default_rng(seed)
Id=np.eye(2,dtype=complex)
X=np.array([[0.,1.],[1.,0.]],complex)
Z=np.diag([1.,-1.]).astype(complex)
Y=1j*X@Z
pauli=(Id,X,Y,Z)
def tensor(seq):
    return reduce(np.kron,seq)
def strings(n):
    return [tensor(q) for q in itertools.product(pauli,repeat=n)]
def quarter(Q):
    return (np.eye(len(Q))-1j*Q)/np.sqrt(2.)
def step(S,T,basis):
    if abs(np.trace(T@S))>0:
        return []
    if np.max(abs(T@S+S@T))==0:
        return [1j*S@T]
    mid=next(P for P in basis if np.max(abs(S@P+P@S))+np.max(abs(T@P+P@T))==0)
    return [1j*S@mid,1j*mid@T]
def word(n):
    # Return all the gates and the positions of the control pulses
    P=strings(n)
    special=[]
    gates=[]
    for idx,p in enumerate(P[1:],start=1):
        sub=list(np.unravel_index(idx,(4,)*n))
        E=[]
        for j in range(n-1,0,-1):
            if sub[j]==sub[j-1]==0:
                continue
            seq=step(np.kron(pauli[sub[j-1]],pauli[sub[j]]),np.kron(Z,Id),strings(2))
            E.extend(local(n,j-1,j+1,q) for q in seq)
            sub[j-1],sub[j]=3,0
        if n==1:
            E=step(p,Z,strings(1))
        # Our path may reach -Z. Either sign suffices.
        gates.extend(E)
        special.append(len(gates))
        gates.append(local(n,0,1,Z))
        gates.extend(-q for q in E[::-1])
    return gates,np.array(special)
def differential(n,G,I,theta):
    y=np.eye(2**n,dtype=complex)
    p=[]
    special=set(I)
    for j,(q,h) in enumerate(zip(G,theta)):
        if j in special:
            p.append(y.conj().T@q@y)
        y=(np.cos(h)*np.eye(len(y))-1j*np.sin(h)*q)@y
    return y,np.array(p)
def tangent_tests():
    worst=np.zeros(4)
    for n in (1,2,3):
        d=2**n
        G,I=word(n)
        theta=np.full(len(G),pi/4)
        theta[I]=0.
        R,P=differential(n,G,I,theta)
        basis=np.array(strings(n)[1:])
        pflat=P.reshape(d*d-1,-1)
        S=pflat.conj()@basis.reshape(d*d-1,-1).T/d
        worst[0]=max(worst[0],norm(R-np.eye(d),2))
        worst[1]=max(worst[1],np.max(abs(abs(S)-np.eye(len(I)))))
        R,P=differential(n,G,I,rng.uniform(-.28,.28,len(G)))
        pflat=P.reshape(d*d-1,-1)
        sigma=svd(pflat/np.sqrt(d),compute_uv=False)
        print("length",n,"gates",len(G),"generators",len(I),"sample minimum singular value %.5g"%sigma[-1])
        assert sigma[-1]>1.e-9
        # Exact one-angle right generator, valid for any size shift
        a=rng.uniform(-.4,.4,len(G))
        R,P=differential(n,G,I,a)
        W=expm(1j*rand_her(d))
        for _ in range(5):
            k=rng.integers(len(I))
            b=a.copy()
            h=rng.normal()
            b[I[k]]+=h
            Q,_=differential(n,G,I,b)
            A=W.conj().T@P[k]@W
            worst[2]=max(worst[2],norm(Q@W-R@W@expm(-1j*h*A),2))
        # scalar and full local algebra through a general prefix
        v=np.vstack([np.eye(d).ravel(),pflat])
        a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
        c=solve(v.T,a.ravel())
        worst[3]=max(worst[3],norm((c@v).reshape(d,d)-a,2))
    print("reference word, tangent basis, insertion, reconstruction errors",worst)
    assert max(worst)<1.e-8
def moment(U,obs):
    d=len(U)
    F=np.zeros((d,len(obs)),complex)
    # i derivative of the generating polynomial det(1+t exp(-isO) U)
    e=np.poly(-U)
    u=U.copy()
    for j in range(d):
        v=np.trace(obs@u,axis1=-2,axis2=-1)
        F[j:,:]+=(-1)**j*e[:d-j,None]*v[None,:]
        u=u@U
    return F
def compressed():
    d=8
    # Columns |v_j> tensored with distinct two-spin flags
    a=np.array([[1,0],[0,1],[1,1],[1,1j]],complex)
    a/=norm(a,axis=1)[:,None]
    V=np.column_stack([np.kron(v,f) for v,f in zip(a,np.eye(4))]+
                      [np.kron([-np.conj(v[1]),np.conj(v[0])],f)
                       for v,f in zip(a,np.eye(4))])
    N=V@np.diag(np.exp(2j*pi*np.arange(d)/d))@V.conj().T
    O=np.array([np.kron(v,np.eye(4)) for v in pauli])
    F=moment(N,O)
    p=np.sort(qr(F.T,pivoting=True)[2][:4])
    a0=det(F[p])
    q=sum(p+1)
    print("witness row sizes",p+1,"witness determinant %.5g"%abs(a0),"total degree",q)
    assert abs(a0)>.01
    F2=np.array([np.diag(V.conj().T@u@V) for u in O]).T
    J=np.exp(2j*pi*np.arange(d)/d)
    jac=np.array([np.poly(-np.delete(J,i))*J[i] for i in range(d)]).T
    ratios=[norm(F-jac@F2),0.,0.,0.]
    for _ in range(6):
        ext=kick(.33)
        K=expm(gen(4,pulse(4,2,.0002)))
        L=K@np.kron(ext,np.eye(d))
        M=L[:d,:d]
        ratios[1]=max(ratios[1],(np.cos(.33)*np.exp(-2./64))**(4*d)/abs(det(M)))
        W=expm(.6j*rand_her(d))
        z=solve(M,N)@W.conj().T
        ratios[2]=max(ratios[2],abs(det(moment(M@z@W,O)[p])-a0))
        R=expm(.25j*rand_her(d))
        expected=det(moment(M@R@W,O)[p])
        B=L@np.kron(Id,R@W)
        data=np.array([np.kron(Id,y) for y in O])
        t=2*pi*np.arange(4*q+1)/(4*q+1)
        # Evaluate on radius 4, factoring 4 out of every copy. The
        # extremal coefficient stays fixed and cancellation is smaller.
        f=np.array([det(moment(B@np.kron(np.diag(
            [np.exp(1j*x),np.exp(-1j*x)/16.]),np.eye(d)),data)[p]) for x in t])
        ob=np.mean(f*np.exp(-1j*t*q))
        ratios[3]=max(ratios[3],abs(ob-expected))
    print("moment identity, compressed determinant ratio, complex substitution,"
          " exterior coefficient error",np.array(ratios))
    assert max(ratios[0],*ratios[2:])<2e-8 and ratios[1]<1.
if __name__=='__main__':
    print("seed",seed)
    tangent_tests()
    compressed()
