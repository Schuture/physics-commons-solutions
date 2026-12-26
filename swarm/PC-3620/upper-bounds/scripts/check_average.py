#!/usr/bin/env python3
"""Energy parameter contours and gap counting for mass-weighted media."""
import os
for key in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
from scipy.linalg import norm,eigh,expm
from math import pi
rng=np.random.default_rng(911099)
tests={}
def aim(label,lhs,rhs):
    assert lhs<=rhs*(1+1e-9)+1e-15,(label,lhs,rhs)
    n,m=tests.get(label,(0,0))
    tests[label]=(n+1,max(m,lhs/rhs) if rhs else m)
def eq(label,a,b):
    aim(label,norm(a-b),2e-10*max(1,norm(b)))
def M(p,s,sign):
    x=p/np.sqrt(s)
    d=np.sqrt(1-x@x)
    R=np.vstack([np.eye(2)-np.outer(x,x)/(1+d),-sign*x])
    return R/np.sqrt(2*d)
def kernel():
    n=5
    p0=rng.normal(size=(2,n,2))
    p0/=norm(p0,axis=-1)[:,:,None]
    p0*=rng.uniform(.08,.815,(2,n,1))
    n0=n*2
    high=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    high+=high.conj().T
    high/=norm(high,2)
    w=rng.normal(size=(2,n))
    v=np.repeat(w,2,axis=1)
    e=1.e-3
    def one(s,side,scaled=False):
        sign=1-2*side
        p=p0[side]
        d=np.repeat(np.sqrt(s-(p*p).sum(1)),2)
        C=np.stack([M(z,s,sign) for z in p])
        W=np.einsum('ilj,ik,klm->ijkm',C,high,C).reshape(n0,n0)
        A=np.diag(v[side]-sign*d)-sign*e*np.sqrt(s)*W
        if scaled:
            ds=np.repeat(np.sqrt(1-(p*p).sum(1)/s),2)
            X=np.stack([M(z/np.sqrt(s),1.,sign) for z in p])
            V=np.einsum('ilj,ik,klm->ijkm',X,high,X).reshape(n0,n0)
            A=np.diag(v[side]/np.sqrt(s)-sign*ds)-sign*e*V
        return A,C
    def D(s):
        A,C=one(s,0)
        B,E=one(s,1)
        return np.kron(A,np.eye(n0))-np.kron(np.eye(n0),B.T)
    for angle in np.linspace(0,2*pi,90):
        s=1.+2**-11*np.exp(1j*angle)
        step=1.e-6
        Y=-(D(s+step)-D(s-step))/(2*step)
        aim('derivative across two signs',.5,eigh(.5*(Y+Y.conj().T),eigvals_only=True)[0])
        if s.imag>=1.e-8:
            G=D(s)
            Z=-(G-G.conj().T)/(2j)
            aim('sign of imaginary generator',.5*s.imag,eigh(Z,eigvals_only=True)[0])
    for T in [1,100,10000]:
        total=0
        S0=2**-12
        for s in 1.+np.linspace(-S0,S0,120):
            A,C=one(s,0)
            B,E=one(s,1)
            X=np.einsum('ilj,ik,klm->ijkm',C,high,E).reshape(n0,n0)
            a,U=eigh(A); b,V=eigh(B)
            diff=(a[:,None]-b[None,:])/np.sqrt(s)
            Z=T*np.exp(.5j*T*diff)*np.sinc(.5*T*diff/pi)*(U.conj().T@X@V)
            total+=norm(Z)**2
            if T<=100:
                F,_=one(s,0,True)
                eq('rescaled generator',F,A/np.sqrt(s))
                eq('time dilation',expm(1j*T*F),expm(1j*T/np.sqrt(s)*A))
            y=rng.uniform(-1.,1.,1000)*T
            aim('time varying Poisson kernel',np.max(np.sinc(y/(2*pi*np.sqrt(s)))**2*(1+y**2)),10.)
        aim('averaged moving time integral',total*(2*S0)/120,100*T)
def gaps():
    for num in range(1,60):
        U=rng.uniform(1,2,num*2)
        U.sort()
        D=U[1::2]-U[::2]
        w=D*2/(U[1::2]+U[::2])
        for h in [1.e-5,.002,.01,.05]:
            x=np.minimum(h,.5*D)
            y=(.5*D-x)
            eq('tail integration for gaps',np.sum(D**2/4),np.sum(y**2+x*(D-x)))
            aim('square sum and integral',np.sum(w*w),np.sum(D**2))
    for l in [401,501,901,1024,1800,4096,26000]:
        u=20*np.log2(l)+480-2*(l-1)
        if u>=1-l: continue
        aim('small operator tail in logs',100+np.log2(l),.5*(2*(l-1)+u))
    aim('scale interval cover',3.5*2**14+2,2**17)
    aim('planar chart edge',2*2*2*1024/(2*pi)*3,2**18)
    aim('scaled gap distance',64+2**-12,2**10*(1-2**-12)/2)
if __name__=='__main__':
    kernel()
    gaps()
    for k,(n,m) in sorted(tests.items()):
        print(f'{k:44s} n={n:5d} max ratio {m:.7g}')
    print('PASS')
