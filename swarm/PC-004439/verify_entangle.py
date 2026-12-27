#!/usr/bin/env python3
"""Checks for MOTION, using small cores and resolvable perturbations."""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from numpy.linalg import norm,svd
from math import log
from itertools import product
from scipy.linalg import expm
from verify_hierarchy import unitary,eigen,tensor,tr2,configs,Id,Z
from verify_sensitivity import minsep
from verify_motion import ratios,connected
from verify_encoder import basis,dense
from verify_tangents import strings
seed=443947
rng=np.random.default_rng(seed)
def vec(d):
    a=rng.normal(size=d)+1j*rng.normal(size=d)
    return a/norm(a)
def S(p):
    p=np.asarray(p)
    return -np.sum(p[p>0]*np.log(p[p>0]))
def F(M):
    return norm(M@M.conj().T)**.5
def physical():
    worst=np.zeros(13)
    for n in (2,3,4):
        P=strings(n)
        d=2**n
        a=2**(n//2)
        b=d//a
        for k in range(20):
            V=basis(d)
            W=expm(.05j*(V+V.conj().T))
            c=np.array([np.vdot(p,W-np.eye(d))/d for p in P])
            Q=1+sum(abs(c))
            worst[0]=max(worst[0],norm(sum(x*p for x,p in zip(c,P))+np.eye(d)-W))
            worst[1]=max(worst[1],(Q-1)/(4**n*norm(W-np.eye(d),2)))
            x=vec(d)
            M=x.reshape(a,b)
            N=(W@x).reshape(a,b)
            A=basis(a)[:,:a-1]@basis(a)[:a-1,:]
            B=basis(b)[:,:b-1]@basis(b)[:b-1,:]
            worst[2]=max(worst[2],F(N)/(F(M)*Q))
            worst[3]=max(worst[3],F(A@M@B.T)/(norm(A,2)*norm(B,2)*F(M)))
            worst[4]=max(worst[4],norm(M.conj().T@N)/(F(M)*F(N)))
            worst[5]=max(worst[5],F(M+N)/(F(M)+F(N)))
            x=np.kron(vec(a),vec(b))
            y=W@x
            p=svd(y.reshape(a,b),compute_uv=False)**2
            u=p[1:].sum()
            h=norm(x-y)**2
            worst[6]=max(worst[6],u/h)
            worst[7]=max(worst[7],S(p)/(S([1-h,h])+h*log(a)))
            worst[8]=max(worst[8],(-.5*log(p@p))/(-log(max(p))))
            worst[9]=max(worst[9],-log(max(p))/S(p))
            z,V=eigen(unitary(rng.uniform(-1,1,n),rng.uniform(.1,.6,n-1),np.full(n,.39)))
            rho=tensor([dense(vec(2)) for _ in range(n)])
            cov=connected(V)
            w=(V.conj().T@rho@V).diagonal().real
            worst[10]=max(worst[10],max(abs(cov)/(6*np.sqrt(1-w))))
            dist=np.array([norm(rho-dense(v),'nuc') for v in V.T])
            worst[11]=max(worst[11],max(abs(cov)/(3*dist)))
            # isolated products of eigenprojectors
            y=np.kron(rho,rho)
            ref=np.kron(V,V)
            w2=np.einsum("ij,ij->j",ref.conj(),y@ref)
            worst[12]=max(worst[12],max(w2.real)/(1-min(abs(cov))**2/36)**2)
    print("Pauli reconstruction, projective cost, four norm (4), tail,"
          " entropies (3), covariance and isolated products (3)",worst)
    assert max(worst)<1+1.e-10 and worst[0]<1.e-10

def crossing():
    worst=np.zeros(9)
    for n in (2,3):
        for rep in range(20):
            a=4
            b=2**n
            N=33
            z=np.exp(1j*rng.uniform(-np.pi,np.pi,a*b//4)).reshape(a//2,b//2)
            sep=minsep(ratios(z.ravel()))
            v=np.exp(1j*rng.uniform(-np.pi,np.pi,2))
            u=np.exp(1j*rng.uniform(-np.pi,np.pi,2))
            p=np.kron(np.kron(v[:,None],z),u[None,:])
            t=p*np.exp(1j*rng.uniform(-sep/9,sep/9,(a,b)))
            M=vec(a*b).reshape(a,b)
            f=lambda x:x[:,None,:,None]*x.conj()[None,:,:,None]*x[None,:,None,:]*x.conj()[:,None,None,:]
            G=f(M)
            L=np.arange(a)%(a//2)
            R=np.arange(b)//2
            sameL=(L[:,None]==L)[...,None,None]
            sameR=(R[:,None]==R)[None,None,...]
            D=~(sameL|sameR)
            worst[0]=max(worst[0],np.max(abs(f(p)-f(z)[np.ix_(L,L,R,R)])))
            worst[1]=max(worst[1],np.max(abs(f(t)-f(p)))/(4*sep/9))
            worst[2]=max(worst[2],sep/(2*min(abs(1-f(t)[D]))))
            lp=np.bincount(L,(abs(M)**2).sum(axis=1))
            rp=np.bincount(R,(abs(M)**2).sum(axis=0))
            worst[3]=max(worst[3],np.sum(abs(G)*sameL)/(lp@lp))
            worst[4]=max(worst[4],np.sum(abs(G)*sameR)/(rp@rp))
            worst[5]=max(worst[5],np.sum(abs(G)))
            mean=np.mean([F(M*t**k)**4 for k in range(N)])
            s=f(t)
            approx=np.mean([np.sum(G*s**k) for k in range(N)])
            worst[6]=max(worst[6],abs(mean-approx))
            worst[7]=max(worst[7],mean/(max(lp)+max(rp)+4/(N*sep)))
            # direct sum of geometric series with a long N
            big=int(2.e4/sep)
            H=(1-s[D]**big)/(big*(1-s[D]))
            worst[8]=max(worst[8],abs(G[D]@H)*big*sep/4)
    print("cross ratio identity, displacement, separation, coincident"
          " cores (2), l1 sum, purity error and bounds",worst)
    assert max(worst)<1+1.e-10 and max(worst[[0,6]])<1.e-10

def spread():
    worst=np.zeros(10)
    for a,b in ((2,2),(2,4),(4,4)):
        d=a*b
        for rep in range(20):
            A,B=basis(a),basis(b)
            Y=np.kron(A,np.eye(b))
            X=np.kron(np.eye(a),B)
            z=np.exp(1j*rng.uniform(-np.pi,np.pi,d))
            sep=minsep(ratios(z))
            w=vec(d)
            P=abs(w)**2
            weights=abs(X)*np.sqrt(P[:,None]*P)
            worst[0]=max(worst[0],norm(weights)**2/max(P))
            worst[1]=max(worst[1],weights.sum()/d)
            N=int(1.e4/sep)
            a0=tr2(Y-np.diag(Y.diagonal()))
            b0=tr2(X-np.diag(X.diagonal()))
            for k in (1,31,1604):
                Yt=z[None,:]**k*Y*z.conj()[:,None]**k
                zz=z.reshape(a,b)
                D=zz[:,None,:,None]*zz.conj()[None,:,:,None]*zz[None,:,None,:]*zz.conj()[:,None,None,:]
                C=abs(A)[:,:,None,None]**2*abs(B)[None,None,:,:]**2
                worst[2]=max(worst[2],abs(tr2(Yt@X-X@Yt)-np.sum(C*abs(1-D**k)**2)/d))
            o=(1-np.eye(a))[:,:,None,None]*(1-np.eye(b))[None,None,:,:]>0
            H=(1-D[o]**N)/(N*(1-D[o]))
            avg=np.dot(C[o],2-2*H.real)/d
            worst[3]=max(worst[3],abs(avg-2*a0*b0)*N*sep/4)
            worst[4]=max(worst[4],abs(np.sum(C[o])/d-a0*b0))
            n=int(np.log2(d))
            g=rng.uniform(.1,.6)
            j=rng.uniform(.1,.6,n-1)
            h=rng.uniform(-1.,1.,n)
            U=unitary(h,j,np.full(n,g))
            z,V=eigen(U)
            Z1=np.diag(configs(n)[:,0])
            worst[5]=max(worst[5],abs(tr2(U.conj().T@Z1@U-Z1)-4*np.sin(g)**2))
            worst[6]=max(worst[6],np.sin(g)**2/(1-np.mean(abs((V.conj().T@Z1@V).diagonal())**2)))
            # deleting a cut and bounding rank
            m=int(np.log2(a))
            j[m-1]=.001
            U=unitary(h,j,np.full(n,g))
            j[m-1]=0.
            U0=unitary(h,j,np.full(n,g))
            x=np.kron(vec(a),vec(b))
            for t in (1,2,7):
                V=np.linalg.matrix_power(U,t)
                W=np.linalg.matrix_power(U0,t)
                worst[7]=max(worst[7],norm(V-W,2)/(.001*t))
                worst[8]=max(worst[8],norm((V.conj().T@Z1@V)@X-X@(V.conj().T@Z1@V),2)/(.004*t))
                worst[9]=max(worst[9],np.linalg.matrix_rank((V@x).reshape(a,b))/2**t)
    print("initial weights (2), commutator identity, long average and"
          " weight error, kick identity and lower bound, deletion and rank ratios",worst)
    assert max(worst)<1.000001 and max(worst[[2,4,5]])<1.e-9
if __name__=="__main__":
    print("seed",seed)
    physical()
    crossing()
    spread()
