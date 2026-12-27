#!/usr/bin/env python3
"""Check the cut coefficient and strictly local coboundaries."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from numpy.linalg import norm,svd
from scipy.linalg import expm
from verify_kam import spin_basis
from verify_pulses import rand_her,local
from verify_tangents import X,Y,Z,Id,strings
seed=443933
rng=np.random.default_rng(seed)
def verify():
    worst=np.zeros(7)
    for n in (3,4,5):
        K,S=spin_basis(n)
        d=2**n
        Q=local(n,1,2,Z)
        for j in range(10):
            g=rng.uniform(.04,.7,n)
            J=rng.uniform(.04,.5,n-1)
            h=rng.uniform(-3.,3.,n)
            A=expm(-1j*sum(p*q for p,q in zip(K,g)))
            B=np.diag(np.exp(-1j*(S@h+S[:,:-1]*S[:,1:]@J)))
            V=A@B
            AA=local(n,1,n-1,rand_her(2**(n-2)))
            R=local(n,0,1,X)
            half=lambda O,P:.5*(O-P@O@P)
            ext=half(B@AA@B.conj().T,R)
            worst[0]=max(worst[0],abs(norm(ext,2)-abs(np.sin(2*J[0]))*norm(half(AA,Q),2)))
            test=Q*np.cos(2*g[1])-local(n,1,2,Y)*np.sin(2*g[1])
            worst[1]=max(worst[1],norm(A@Q@A.conj().T-test,2))
            O=Q-V.conj().T@Q@V
            worst[2]=max(worst[2],abs(norm(O,2)-2*np.sin(g[1])))
            NN=17
            T=O.copy()
            for r in range(NN-1):
                T=V.conj().T@T@V+O
            T/=NN
            G=np.linalg.matrix_power(V,NN)
            worst[3]=max(worst[3],norm(T-(Q-G.conj().T@Q@G)/NN,2))
            worst[4]=max(worst[4],norm(T,2)*NN/2)
            if n<5 and j==0:
                W=np.array([(VV@V-V@VV).ravel() for q in strings(n-2)[1:] for VV in
                            [local(n,1,n-1,q)]])
                small=svd(W,compute_uv=False)[-1]
                assert small>1.e-7
                worst[5]=max(worst[5],1.e-7/small)
            worst[6]=max(worst[6],norm(half(A.conj().T@AA@A,R),2))
    print("boundary, axis, spin loss and telescoping errors, norm ratio, local kernel"
          " check ratio and exterior error",worst)
    assert max(worst)<1.000001 and max(worst[[0,1,2,3,6]])<1.e-10
if __name__=="__main__":
    print("seed",seed)
    verify()
