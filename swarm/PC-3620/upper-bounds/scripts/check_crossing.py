#!/usr/bin/env python3
"""Truncation cost, multiscale crossings, deletion of trajectories,
common-axial Plancherel and the physical residual in shield.md."""
import os
for key in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
from math import log2,pi,ceil,sqrt
from scipy.integrate import quad
rng=np.random.default_rng(8237311)
stats={}
def bound(k,x,y):
    r=np.max(np.asarray(x)/y)
    assert r<=1.+3.e-9,(k,x,y)
    n,m=stats.get(k,(0,0))
    stats[k]=n+np.size(x),max(m,r)
def logbound(k,x,y):bound(k,2**min(60,x-y),1.)
def cost(A,a):return np.minimum(1.,la.svdvals(A)/a).sum()
def cm(m,n):return rng.normal(size=(m,n))+1j*rng.normal(size=(m,n))
def herm(n):
    A=cm(n,n)
    return .5*(A+A.T.conj())
def ftests():
    for _ in range(400):
        m,n,p=rng.integers(3,18,3)
        eps=10.**rng.uniform(-3.,2.)
        a=cm(m,n)*10.**rng.uniform(-3.,1.)
        b=cm(n,p)*10.**rng.uniform(-3.,1.)
        c=cm(m,n)*10.**rng.uniform(-3.,1.)
        z=cm(m,2)@cm(2,n)
        bound("trace subadditivity",cost(a+c,eps),cost(a,eps)+cost(c,eps))
        bound("trace infimum",cost(a+z,eps),la.svdvals(a).sum()/eps+2)
        bound("trace multiplication",cost(a@b,eps),cost(a,sqrt(eps))+cost(b,sqrt(eps)))
        bound("stop after product",cost(a@b,eps),la.norm(a)*la.norm(b)/eps)
        a1=cm(8,m)
        bound("contractor",cost(a1@a/la.norm(a1,2),eps),cost(a,eps))
def path():
    n=43
    idx=np.arange(n)
    D=herm(n)
    D[abs(np.subtract.outer(idx,idx))>2]=0
    D/=la.norm(D,2)
    B=np.diag(rng.uniform(-.3,.5,n))
    e=.2
    def unit(t):return la.expm(1j*t*B)@la.expm(-1j*t*(B-e*D))
    for T in [.3,1.,8.,30.,80.]:
        U=unit(T)
        if T<=1:bound("sixth-order finite range",la.norm(U[19:,:8],2),(e*T)**6)
        for eps in [.0001,.003,.05,.4]:
            v=unit(T/2)
            w=U@v.T.conj()
            for lo in [12,18,22]:
                for hi in [lo+6,lo+12]:
                    r=(hi-lo)//3
                    A=w[hi:,:lo+r];B1=v[hi-r:,:lo+1]
                    M=w[hi:,lo+r:hi-r];N=v[lo+r:hi-r,:lo+1]
                    c=cost(A,eps)+cost(B1,eps)+cost(M,sqrt(eps))+cost(N,sqrt(eps))
                    bound("two-half recurrence",cost(U[hi:,:lo+1],eps),c)
    # dyadic constraints imposed on the starting data
    for T in [5.,40.,100.]:
        levels=6
        parts=2**levels
        table=[unit(i*T/parts) for i in range(parts+1)]
        n0=12
        z=.0003
        masks=[];r=0
        for j in range(levels+1):
            for k in range(2**j):
                t1=k*(parts>>j);t2=(k+1)*(parts>>j)
                L=table[t1]
                step=table[t2]@L.T.conj()
                m=n0+2*j
                u,s,vh=la.svd(step[m+2:,:m],full_matrices=False)
                a=vh[s>z]
                masks.append(a@L[:m,:n0])
                r+=len(a)
        Y=la.null_space(np.vstack(masks),rcond=1.e-10)
        bound("codimension",n0-Y.shape[1],max(r,1))
        if Y.shape[1]:
            for U in table:
                bound("binary trajectory deletion",la.norm(U[n0+2*(levels+1):,:n0]@Y,2),(levels+1)*z)
def shift():
    # Unnormalized full axial integral, using diagonalization and quadrature.
    n=6
    A=herm(n)
    W,V=la.eigh(A)
    T=3.6
    Q=la.qr(cm(n,n))[0][:,:2]
    P=np.diag([0.,1.,0.,1.,1.,0.])
    def inc(s):return V@(np.exp(-1j*s*W)[:,None]*(V.T.conj()@Q))
    def weight(x):
        c=pi/T
        y=x*T
        return T*(np.exp(-.5j*(y-pi))*np.sinc((y-pi)/(2*pi))-
                  np.exp(-.5j*(y+pi))*np.sinc((y+pi)/(2*pi)))/(2j)
    x=np.arange(-2400.,2400.,.04)
    F=weight(x[:,None]+W)
    Z=V@(F[:,:,None]*(V.T.conj()@Q))
    norm=la.norm(Z)**2*.04
    fz=P@Z
    part=la.norm(fz)**2*.04
    norml=np.sum(abs((x[:,None]+W)**2*F*F)*(np.sum(abs(V.T.conj()@Q)**2,axis=1)))*.04
    ref=2*pi*quad(lambda s:np.sin(pi*s/T)**2*la.norm(P@inc(s))**2,0.,T)[0]
    bound("full Plancherel",abs(norm-2*pi*T),1.e-7)
    bound("cut Plancherel",abs(part-ref),1.e-7)
    bound("axial residual",abs(norml/norm-(pi/T)**2),.0002)
def physical():
    for _ in range(1000):
        p=rng.uniform(-.03,.03,2)
        d=sqrt(1-p@p)
        w=np.r_[p,d]
        x=w.copy()
        x[2]+=rng.uniform(-.125,.125)
        R=np.vstack([np.eye(2)-np.outer(p,p)/(1+d),-p])
        G=1./sqrt(2*d)
        M=G*R
        e=10.**rng.uniform(-10.,-3.)
        E=x@x-1.
        Y=np.eye(3)-np.outer(x,x)/(x@x)
        f=2*e/sqrt(4*e**2+E*E)
        g=2*e/sqrt(4*e**2+1.)
        B=f*Y+g*(np.eye(3)-Y)
        J=Y@M
        bound("positive frame discrepancy",la.norm(J-M,2),4*abs(x[2]-d))
        bound("filtered output discrepancy",la.norm(B@((x[2]+d)*J@M.T-np.eye(3)),2),32.*e)
        bound("test mass",.5,la.svdvals(J).min())
def param():
    for ell in [601,620,1000,1500,3000,6700,15000,1.e5,1.e7]:
        E=1-ell
        k=ceil(log2(ell))+2
        J=ceil(6*ell)
        logA=600+24*log2(ell)+k*(6+2*log2(ell))
        for H in [-2.,-20.,E/11,E/3]:
            a=H-6-log2(J+1)
            Q=H-(k+2)*(14+log2(ell))
            b=a-1-k*log2(16*ell)
            T=-logA-2*E+3*H
            logbound("propagation margin",Q+4,b)
            logbound("stop threshold",(-3*E)/2**(k-1),2)
            logbound("time T maximum",T,-112-2*E)
            logbound("small time base",40+3*E,2*E)
            logbound("word sum",520+16*log2(ell)+1+k*log2(16*ell)+(k+1)*log2(4*ell),540+18*log2(ell)+k*(6+2*log2(ell)))
            logbound("deleted dimension",540+18*log2(ell)+k*(6+2*log2(ell))+2*E+T-a+log2(J+1),2*H-13)
            logbound("tail at all times",np.logaddexp2(log2(J+1)+3*E,6+E+T-J),2*E)
            logbound("velocity length",log2(2.)+2*E-H,-T)
if __name__=='__main__':
    ftests();path();shift();physical();param()
    for k,(n,r) in sorted(stats.items()):print(f"{k:33s} n={n:6d} max ratio {r:.9g}")
    print("PASS")
