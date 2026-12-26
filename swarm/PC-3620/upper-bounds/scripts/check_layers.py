#!/usr/bin/env python3
"""Nested cutoff proof of suppression of distant transitions in shield.md."""
import os
for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import scipy.linalg as la
from math import log2,ceil,sqrt
rng=np.random.default_rng(6579203)
stats={}
def bound(k,x,y):
    r=np.array(x)/np.array(y)
    assert r.max()<=1+1.e-7,(k,x,y)
    n,m=stats.get(k,(0,0));stats[k]=(n+r.size,max(m,r.max()))
def logbound(k,x,y):
    bound(k,2**min(80,x-y),1.)
def geom():
    for d in [1,2]:
        for _ in range(800):
            p=rng.uniform(-1.,1.,d)
            b=10.**rng.uniform(-2.,-.2)
            a=rng.uniform(0.,.8)
            f=lambda x:np.clip((np.linalg.norm(x)-a)/b,0.,1.)
            q=p+rng.uniform(-2.,2.,d)*b
            prob=1.-np.prod(np.maximum(0,1-abs(p-q)/b))
            bound("grid probability",abs(f(p)-f(q))**2,2*prob)
def check(n,L,T):
    J=4;idx=np.arange(n)
    I0=n//4
    b=(n-I0)//(2*J+2)
    assert b>=2
    N=2**L
    H0=np.diag(rng.uniform(-.8,.8,n))
    B=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    B[np.abs(idx[:,None]-idx[None,:])>b-1]=0.
    B=.5*(B+B.T.conj());B/=la.norm(B,2)
    c=.52
    H=H0-c*B
    U=[np.exp(1j*np.diag(H0)*s)[:,None]*la.expm(-1j*H*s)
       for s in np.linspace(0,T,N+1)]
    intervals=[(i,i+m) for j in range(L+1) for m in [N>>j] for i in range(0,N,m)]
    inc=lambda i,k:U[k]@U[i].T.conj()
    step={I:inc(*I) for I in intervals}
    cat=lambda X:np.vstack([X[I] for I in intervals])
    op=lambda X:la.norm(X,2)
    hs=lambda X:la.norm(X)
    def cutoff(j):
        return np.diag(np.clip((idx-I0-2*j*b)/b,0.,1.))
    cuts=[cutoff(j) for j in range(J+1)]
    comm=lambda A,j:cuts[j]@A-A@cuts[j]
    P=np.eye(n)[:,:I0]
    X=[{(i,k):comm(step[i,k],j)@U[i] for i,k in intervals} for j in range(J+1)]
    for j in range(J):
        if not P.shape[1]:break
        Cp=cuts[j+1]
        C=cuts[j]
        bound("nested cutoff",op(Cp@C-Cp),1.e-12)
        a=max(op(cat(X[j])@P),1.e-12)
        for i in range(N+1):
            bound("binary norm",op(C@U[i]@P),sqrt(L+1)*a+1.e-13)
        A1={};A2={};A3={}
        total=sum(hs(comm(v,j+1))**2 for v in step.values())
        for i,k in intervals:
            A1[i,k]=comm(step[i,k],j+1)@C@U[i]@P
            A2[i,k]=np.zeros_like(A1[i,k]);A3[i,k]=np.zeros_like(A1[i,k])
            for r,t in intervals:
                if i<=r<t<=k:
                    if t==r+1:
                        Z=Cp@X[j][r,t]@P
                        bound("short increment remainder",op(Z),(c*T/N)**2+1.e-11)
                        A3[i,k]+=inc(t,k)@Z
                    else:
                        m=(r+t)//2
                        A2[i,k]+=inc(t,k)@comm(step[m,t],j+1)@X[j][r,m]@P
            bound("column identity",op(A1[i,k]+A2[i,k]+A3[i,k]-X[j+1][i,k]@P),1.e-10)
        bound("initial term HS",hs(cat(A1))**2,(L+1)*a*a*total+1.e-20)
        bound("product term HS",hs(cat(A2))**2,(L+1)*a*a*total+1.e-20)
        bound("leaves norm",op(cat(A3)),sqrt(2.)*(c*T)**2/N+1.e-10)
        win=cat(A1)+cat(A2)
        z=a/4
        W=la.svd(win,full_matrices=False)
        bound("removed dimension",(W[1]>z).sum(),64*(L+1)*total+1.e-8)
        P=P@W[2][W[1]<=z].T.conj()
        if P.shape[1]:
            bound("recursion after removal",op(cat(X[j+1])@P),a/4+op(cat(A3))+1.e-11)
def param():
    for ell in [601,640,1067,1.e4,1.e6]:
        e=1-ell;L=ceil(8*ell);J=ceil(4*ell)
        for n in [1,2]:
            for H in [-2.,-20.,e/12.,e/3.]:
                b=H-8-log2(J+2);Q=H-13-log2(ell)
                T=(n+1)*H-600-20*log2(ell)-2*e
                logbound("one-step distance",Q,b)
                logbound("last radius",np.logaddexp2(H-6,b+log2(2*J+1)),H-5)
                logbound("time bound",T,-112-2*e)
                logbound("leaf budget",.5+12+2*e+2*T-L,-J-3)
                cost=520+16*log2(ell)+2*e+T-b+log2(L+1)
                logbound("rank cost",cost+log2(1+64*J*(L+1)),n*H-13)
                logbound("final leakage",np.logaddexp2(.5*log2(L+1)-J,6+e+T-L),2*e)
if __name__=='__main__':
    geom()
    for n,L in [(35,3),(46,4),(53,5)]:
        for T in [1.,10.,50.,250.]:check(n,L,T)
    param()
    for k,(n,r) in sorted(stats.items()):print(f"{k:32s} n={n:6d} max ratio {r:.9g}")
    print("PASS")
