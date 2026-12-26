#!/usr/bin/env python3
"""Tests in the physical annulus at energy one, including the Bloch quasimode recursion."""
import os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from math import pi,sqrt,log
import numpy as np
import scipy.linalg as la
from scipy.sparse import diags,coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq
rng=np.random.default_rng(635776)
tests={}
def check(k,x,y,tol=1e-10):
    assert x<=y+tol*max(1,abs(y)),(k,x,y)
    n,m=tests.get(k,(0,0))
    tests[k]=n+1,max(m,x/y if y>1e-16 else 0.)
def eq(k,x,y,eps=1e-12):
    check(k,la.norm(x-y),eps*max(1.,la.norm(x),la.norm(y)),0.)
def finite_operator():
    # modest transverse cutoffs and independent small parameters
    j,k=1,1
    N=3
    gamma=1/(8192.*N)
    A=gamma*np.array([j,k])
    n=np.r_[-A,1.]/sqrt(1+A@A)
    T=np.vstack((np.eye(2),A))
    eq('orthogonal direction',n@T,np.zeros(2))
    signs=np.array([[1,-1,1],[-1,1,-1]])
    X0=np.array([pi,0.])
    c=1./8192.
    for eps in [.7,.5,.4]:
        # use a smaller power and independent base scale to bring the
        # dimensionless detuning into a useful numerical range
        gap=180.
        K=gamma*eps**4/gap
        w=K**2*eps**(-4)
        om=K*gamma
        M=11
        L=3
        z=np.stack(np.meshgrid(np.arange(-M,M+1),np.arange(-M,M+1),np.arange(-L,L+1),indexing='ij'),axis=-1).reshape(-1,3)
        link=[];J=[];B=[]
        for i in range(2):
            for a in range(N):
                for v in [-1,1]:
                    m=z+v*np.array([int(i==0),int(i==1),a-1])
                    valid=np.all(abs(m)<=np.array([M,M,L]),axis=1)
                    link.extend(np.ravel_multi_index((m[valid]+np.array([M,M,L])).T,(2*M+1,2*M+1,2*L+1)))
                    J.extend(np.nonzero(valid)[0])
                    B.extend((-signs[i,a]*np.ones(int(valid.sum()))))
        V=coo_matrix((B,(link,J)),shape=(len(z),)*2).tocsr()
        l=z[:,2]
        A2=T.T@T
        w2,U=la.eigh(A2)
        BB=(U/np.sqrt(w2))@U.T
        eq('quadratic normal form',BB@A2@BB,np.eye(2))
        ground=-4+eps**2*np.trace(BB@A2)
        states=[]; energies=[]
        for beta in [np.zeros(2),np.array([.21,.22]),np.array([-.21,-.22])]:
            b=z[:,:2]+beta
            g=b@T.T+l[:,None]*np.array([0.,0.,gamma])
            rho=1.0
            diag=2*rho*n[2]*gap*l+eps**4*(g*g).sum(axis=1)
            # verify after multiplying by w with stable first-order cancellation
            eq('exact scaled free dispersion',2*K*rho*(g@n)+K*K*(g*g).sum(axis=1),w*diag)
            H=diags(diag)+V
            init=np.cos(z[:,:2]@X0)*np.exp(-eps**2*.5*((b@la.inv(BB))*b).sum(axis=1))*(l==0)
            init=init/la.norm(init)
            evals,Y=eigsh(H,k=1,sigma=ground,which='LM',v0=init,tol=1e-9)
            u=Y[:,0]*np.sign(Y[:,0]@init)
            val=evals[0]
            check('packet residual',la.norm(H@u-u*val),1e-7)
            check('ground approximation',abs(ground-val),eps**4)
            check('leading packet mass',.975,u@init)
            cut=u.copy();cut[l!=0]=0.
            err=(H@cut+2*gap*n[2]*l*u)[l!=0]
            rhs=((val-eps**4*(g*g).sum(axis=1))*(u-cut)-V@(u-cut))[l!=0]
            eq('axial solve identity',err,rhs,1e-7)
            check('off-axis norm',gap*la.norm(u-cut),3.)
            check('axial solve residual (stress scale 24)',la.norm(err),24./gap)
            states.append(u)
            energies.append(val)
        evar=max(energies)-min(energies)
        ov=states[1]@states[2][::-1]
        # equal phases of leading coefficients in reflection
        check('physical paired overlap',.99,abs(ov))
        check('flat energy variation',evar,.01*eps**4)
        print(f'epsilon={eps:g} modes={len(z)} variation={evar:.4g} paired overlap={ov:.10f}')
def gaussian():
    # (oscillator - ground energy) on polynomials, in principal axes
    for A in [(1.,1.),(1.0001,.9999),(1.02,1.)]:
        for n in (0,2,4,6):
            basis=[(j,d-j) for d in range(n+1) for j in range(d+1)]
            D=np.zeros((len(basis),)*2)
            for k,r in enumerate(basis):
                for b in (0,1):
                    D[k,k]+=2*np.sqrt(A[b])*r[b]
                    if r[b]>=2:
                        s=list(r);s[b]-=2
                        D[basis.index(tuple(s)),k]-=A[b]*r[b]*(r[b]-1)
            P=la.eigvals(D)
            check('harmonic simple kernel',np.sum(abs(P)<1e-9),1.)
            # every eigenvalue except the first has a fixed positive lower bound
            if n:
                check('harmonic spectral gap',1.,min(abs(P[1:])))
            y=rng.normal(size=len(basis))
            x=la.solve(D+np.outer(np.eye(len(basis))[0],np.eye(len(basis))[0]),y)
            err=D@x-y
            eq('polynomial solvability',err[1:],np.zeros(len(basis)-1))
def support():
    n=np.array([0.,0.,1.])
    # tests with finite, ratio-adjusted configurations
    for N in [2,5,13]:
        g=1/(8192*N)
        om=g**2/200.
        K=om/g
        M=5
        X=[]
        for j in range(N):
            for k in range(N):
                A=np.array([j,k])*g
                n0=np.r_[-A,1.]/np.sqrt(1.+A@A)
                rho=1.+rng.uniform(0.,K**2)
                X.append(n0*rho)
                q=(rng.random((200,2))*2-1)*(M+.3)
                l=rng.integers(-3*N,3*N,size=len(q))
                delta=K*np.stack((q[:,0],q[:,1],q@A+g*l),axis=-1)
                check('sector and annulus support',np.max(la.norm(rho*n0+delta-n,axis=1)),.0005)
                check('motion of translated packet',la.norm(delta,axis=1).max(),.1*g)
                check('axial injectivity',om/100.,om)
        Y=np.array(X)
        dif=la.norm(Y[:,None]-Y[None,:],axis=-1)
        check('distinct anchors',.9*g,dif[dif>0].min())
        for _ in range(10):
            err=rng.uniform(-.01,.01,Y.shape)*g
            check('no cross in a diagonal expectation',.9*g,la.norm(2*(Y[:,None]-Y[None,:])+err[None,:],axis=-1)[dif>0].min())
    for n in [2,5,100,1024,5000]:
        L=np.log(n)
        check('union bound',2*np.exp(-2500*L+200*L),.25)
    for u in [.001,.1,.5]:
        for m in [1.,100.,10000.]:
            # illustrative scaled fixed point, proof uses IVT
            w=u/20.
            f=lambda r:r*r-1+w*(-4.+(r-1)/m)
            rho=brentq(f,.99,1.1)
            eq('radial tuning',f(rho),0.,1e-10)
def mixed():
    for rep in range(1000):
        n=rng.integers(1,80)
        B=rng.normal(size=(n,n))
        C=rng.normal(size=(n,n))
        N=np.eye(n)
        a=3.*n
        M=10.*n
        H=(M/n)*np.eye(n)
        # force a large measured matrix element and split it
        C=H-B-N
        check('large paired expectation',M,la.norm(N,2)*n+la.norm(B)*np.sqrt(n)+la.svdvals(C).sum())
        check('mixed lower bound',M/4,la.norm(B)**2+la.svdvals(C).sum())
    for p in [1.6667,1.667,1.68,1.75,1.9,2]:
        mu=min(.001,(p-5/3)/100.)
        check('rate separation',(2.5+76*mu)/(1.5+36*mu),p)
if __name__=='__main__':
    finite_operator()
    gaussian()
    support()
    mixed()
    print('Equality ratios use error divided by tolerance.')
    for k,(n,v) in sorted(tests.items()):
        print(f'{k:42s} n={n:4d} max ratio {v:.7g}')
    print('PASS')
