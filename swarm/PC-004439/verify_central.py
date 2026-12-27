#!/usr/bin/env python3
"""Separated-spin commutators, finite change of inverse and coarea."""
import os
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm
from verify_hierarchy import configs,eigen,unitary
from math import pi

seed=443941
rng=np.random.default_rng(seed)

def make(n):
    h=rng.uniform(-pi,pi,n)
    J=rng.uniform(.04,.5,n-1)
    g=rng.uniform(.02,.46,n)
    return h,J,g

def generator(h,J,g):
    z,V=eigen(unitary(h,J,g))
    t=(abs(V)**2).T@configs(len(h))[:,0]
    F=z[None,:]/z[:,None]
    A=(V*t)@V.conj().T
    P=(V*(t>0))@V.conj().T
    mask=(t[:,None]>0)!=(t[None,:]>0)
    D=len(t)
    diff=np.abs(t[:,None]-t)
    inv=np.where(mask,1/(1-F+np.eye(D)),0.0)
    weight=np.sum((diff**2/abs(1-F+np.eye(D)))**2)**.5
    sep=min(abs(t))*2
    assert max(abs(inv).flat)*sep**2<=weight+1.e-12
    return z,V,t,F,A,P,mask,inv,weight

def resol():
    ratios=np.zeros(6)
    for n in (1,2,3,4):
        D=2**n
        for _ in range(5):
            h,J,g=make(n)
            U=unitary(h,J,g)
            z,V,t,F,A,P,M,B,w=generator(h,J,g)
            I=np.eye(D)
            L=np.kron(U.conj().T,U.T)
            L0=np.eye(D*D)-L
            Eg=np.kron(V,V.conj())[:,np.arange(D)*(D+1)]
            Eg=Eg@Eg.conj().T
            R=np.linalg.inv(L0+Eg)-Eg
            c=np.kron(A,I)-np.kron(I,A.T)
            ratios[0]=max(ratios[0],abs(norm(c@c@R,'fro')-w)/w)
            for _ in range(3):
                H=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D))
                X=V.conj().T@(P@H-H@P)@V
                ratios[1]=max(ratios[1],norm(X[~M])/norm(H))
                for k in (1,2,4):
                    Y=V@(B**k*X)@V.conj().T
                    z1=norm(Y,2)/(D*max(abs(B).flat)**k*norm(X,2))
                    ratios[2]=max(ratios[2],z1)
                    assert norm((1-F)**k*(B**k*X)-X)<1.e-9*norm(H)
                    assert norm(Y@P+P@Y-Y)<1.e-9*norm(Y)
                for N in (1,4,11):
                    S=X*sum(F**k for k in range(N))
                    ratios[3]=max(ratios[3],norm(S,2)/(2*norm(B*X,2)))
                # The lift of the dephasing estimate to a changed unitary.
                h1=h+rng.normal(size=n)*1e-7
                U1=unitary(h1,J,g)
                z1,V1,t1,F1,A1,P1,M1,B1,w1=generator(h1,J,g)
                X0=P@H-H@P
                X1=P1@H-H@P1
                for k in (1,2,3):
                    Y0=V@(B**k*X)@V.conj().T
                    Y1=V1@(B1**k*(V1.conj().T@X1@V1))@V1.conj().T
                    O1=lambda Q:P1@Q@(I-P1)+(I-P1)@Q@P1
                    er0=norm(X1-X0,2)+k*2**k*norm(U1-U,2)*norm(Y0,2)
                    er1=4*norm(P-P1,2)*norm(Y0,2)
                    ratios[4]=max(ratios[4],norm(Y0-O1(Y0),2)/(er1+1.e-16))
                    ratios[5]=max(ratios[5],norm(Y1-Y0,2)/(er1+2*D*max(abs(B1).flat)**k*er0))
    print("weighted inverse and sector errors, inverse, mean and two change-of-period ratios",ratios)
    assert max(ratios[:2])<1.e-8 and max(ratios)<1.00001

def tail():
    # Quadrature check of the truncated measure for the weighted sum.
    worst=0.
    for n in (1,2,3):
        D=2**n
        h,J,g=make(n)
        u=[]
        for q in (np.arange(1024)+.5)*2*pi/1024:
            h[0]=q
            z,V,t,F,A,P,M,B,w=generator(h,J,g)
            v=abs(t[:,None]-t)/abs(1-F+np.eye(D))
            v2=abs(t[:,None]-t)/np.sqrt(abs(1-F+np.eye(D)))
            assert abs(np.sum(v2**4)**.25-w**.5)<1.e-9 and w**.5<=v2.sum()+1.e-10
            u.append([v,v2])
        for x in (.5,1.,2.,4.,8.,16.,64.):
            # Determinant degree at most 2D^2 per period, arc radius 2/x.
            arc=4*np.arcsin(min(1.,1./x))
            vq=np.array(u)[:,:,].mean(axis=0)[1].sum()
            assert vq<4*D**2*4
            w=np.array(u)[:,0]
            s=(1.*(w>=x)).mean(axis=0)
            worst=max(worst,s.sum()/(4*D**2*max(arc/(2*pi),1.e-16)))
    print("truncated coarea test",worst)
    assert worst<1.
if __name__=="__main__":
    print("seed",seed)
    resol()
    tail()
