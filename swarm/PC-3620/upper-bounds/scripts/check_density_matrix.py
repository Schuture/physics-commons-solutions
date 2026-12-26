#!/usr/bin/env python3
"""Random matrices, two-step return, resonance geometry for density.md."""
import os
for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import scipy.linalg as la
from itertools import product
from math import log,sqrt,pi
rng=np.random.default_rng(65471)
stats={}
def b(k,x,y):
    r=np.asarray(x)/np.asarray(y)
    assert np.max(r)<=1+2e-7,(k,np.max(r))
    n,m=stats.get(k,(0,0))
    stats[k]=n+r.size,max(m,np.max(r))
def op(x):return la.norm(x,2)
def rand(shape):return rng.normal(size=shape)+1j*rng.normal(size=shape)
def mat():
    # exact sign moments, the even Gaussian integration by parts inequality
    for _ in range(30):
        n,m=5,7
        A=rand((m,n,n));A=(A+A.conj().transpose(0,2,1))/2
        V=op(sum(a@a for a in A))
        sign=np.array(list(product([1.,-1.],repeat=m)))
        for k in [1,2,3,6]:
            e=np.linalg.eigvalsh(np.einsum('ij,jkl->ikl',sign,A))
            mom=(e**(2*k)).sum(1).mean()
            b('sign trace moments',mom,n*((pi/2)*(2*k-1)*V)**k)
            G=rng.normal(size=m)
            Y=np.einsum('j,jkl->kl',G,A)
            powers=[np.linalg.matrix_power(Y,i) for i in range(2*k)]
            for i in range(2*k-1):
                deriv=sum(np.trace(a@powers[i]@a@powers[2*k-2-i]) for a in A)
                b('Gaussian derivative',abs(deriv),V*np.trace(powers[2*k-2]).real)
    for _ in range(20):
        m,n=6,5
        A=rand((m,m,n,n))
        C=rand((m,m));C/=op(C)
        D=np.einsum('abij,ka,lb->klij',A,C,C)
        def flat(X):
            return [op(X.transpose(perm).reshape(n*m**cnt,-1))
                    for perm,cnt in [((2,0,1,3),0),((3,0,1,2),0),
                                     ((2,0,1,3),1),((2,1,0,3),1)]]
        b('coefficient contraction',flat(D),flat(A))
        val=0.;tot=np.zeros((n,n),complex)
        s=rng.choice([-1.,1.],m)
        for part in np.array(list(product([0.,1.],repeat=m))):
            tot+=np.einsum('abij,a,b->ij',A,part*s,(1.-part)*s)
        target=np.einsum('abij,a,b->ij',A,s,s)-np.einsum('aaij->ij',A)
        b('exact decoupling',op(target-4*tot/2**m),1.e-10)
        for _ in range(30):
            u=rng.choice([-1.,1.],m)
            val+=op(np.einsum('abij,a,b->ij',D,s,u))/30
        b('decoupled quadratic',val,6*log(2*m*n)*max(flat(D)))
def geo():
    N=64;g=pi/(2*N);eta=.10;c0=eta**2/100
    theta=2*g*np.arange(N)
    B=np.stack([np.cos(theta),np.sin(theta)],axis=1)
    C=np.stack([-np.sin(theta),np.cos(theta)],axis=1)
    en=lambda v:((v*v).sum(-1)-1)/g**2
    for _ in range(400):
        y=rng.uniform(-1,1)
        i=rng.integers(N)
        sign=rng.choice([-1.,1.])
        t=theta[i]+g*y
        p=sign*np.array([np.cos(t),np.sin(t)])*np.sqrt(1+g*g*rng.uniform(-c0,c0))
        D=np.abs(i-np.arange(N));D=np.minimum(D,N-D)
        u=rng.choice([-1.,1.])*rng.uniform(eta,2-eta)
        s=p+u*g*C;v=en(s)
        b('slow foreign exclusion',c0,np.min(abs(v[D!=0])))
        b('slow angular count',D*eta*.1,1+abs(v))
        F=(2-g*g*rng.uniform(0.,(1-eta)**2))*B
        for sg in [-1,1]:
            z=en(p+sg*F)
            b('fast foreign exclusion',c0,np.min(abs(z[D!=0])))
            b('fast angular count',D*D*.1,1+abs(z))
        E=rng.uniform(.02,.75)
        p=sign*B[i]+g*E*C[i]+g*g*(-.5*E*E*sign)*B[i]
        b('chart expansion',abs(en(p)),g*g)
        u=rng.uniform(eta,2-eta)
        ex=np.delete(abs(en(p+g*u*C)),i)
        q=np.delete(u*u+2*u*((sign*B[i]/g+E*C[i])@C.T),i)
        b('external Taylor',abs(1/ex-1/abs(q)),50*g*g/np.maximum(abs(q),1.e-6))
        f=lambda Y:sum(1/(z*z+2*z*(np.cos(theta[1:])*Y-np.sin(theta[1:])/g)) for z in (u,-u)).sum()
        b('even self energy',abs(f(E)-f(-E)),1.e-9)
    for _ in range(1000):
        M=300
        r=rng.uniform(-4,4);s=rng.uniform(-1.,1.)
        a=10.**rng.uniform(-5,-.1);u=np.arange(-2*M,2*M+1)/M
        cnt=(np.abs(u**2+2*r*u+s)<=a).sum()
        b('slow quadratic slice',cnt,2+3*M*np.sqrt(a))
    for ell in range(1,12):
        D=2**ell
        e=np.arange(D)
        y=rng.uniform(-1,1);off=rng.uniform(-1,1);al=10**rng.uniform(-5,-1)
        times=0
        for j in e:
            U=np.arange(-150,151)/100
            times+=np.sum(np.abs((U+y+off)**2-4*j*U+off)<al)
        b('crossed tensor count',times,D*(2+300*np.sqrt(al)))
def shifts():
    # arbitrary duplicated shifts on a momentum grid
    for _ in range(60):
        n=19
        m=9
        low=(rng.random(n)<.46)
        R=(1-low)*rng.uniform(-1,1,n)
        q=rng.integers(-7,8,size=m)
        X=np.array([np.roll(np.eye(n),i,0) for i in q])
        H=np.einsum('aij,j,bjk,i,k->abik',X,R,X,low,low)
        M=abs(H)
        for A in [M.transpose((0,2,1,3)).reshape(m*n,m*n),
                  M.transpose((1,2,0,3)).reshape(m*n,m*n)]:
            b('reshuffled Schur',op(A),sqrt(A.sum(0).max()*A.sum(1).max())+1.e-10)
        row=np.einsum('abij,abkj->ik',H,H)
        b('disjoint rows square sum',op(row-np.diag(np.diag(row))),1.e-12)
        A=rng.normal(size=(n,n))
        T=low[None,:,None]*X
        Y=T@np.diag(R)@A@np.diag(low)
        counts=np.sum(np.abs(T)@np.diag(abs(R)>0),axis=(0,2))
        b('shift support variance',op(sum(y@y.T for y in Y)),counts.max()*max(op(y)**2 for y in Y)+1.e-11)
if __name__=='__main__':
    mat();geo();shifts()
    for k,(n,r) in sorted(stats.items()):print(f"{k:32s} n={n:6d} max ratio {r:.9g}")
    print("PASS")
