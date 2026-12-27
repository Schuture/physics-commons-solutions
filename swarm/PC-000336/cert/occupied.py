#!/usr/bin/env python3
"""Certificate for the added ellipsoids. Exact integer/rational trial test.
The eigenvectors from LAPACK are only used to propose an integer matrix.
"""
import math
from fractions import Fraction as F
from functools import lru_cache
import itertools as it
import numpy as np
from scipy.linalg import eigh
from material import (D, TOL, inverse_candidate, beta_poly, mul,
                      uniform_bound, signed_label, coeff_poly)
if not __debug__: raise RuntimeError('keep assertions enabled')
J=64                         # step grid
Z=2**28                      # trig precision
A=2**16                      # step heights
qpi=F(314159265358979323846,10**20)

def checkpi():
    def at(x,n):
        return sum((-1)**k * F(1,(2*k+1)*x**(2*k+1)) for k in range(n))
    assert (qpi < 16*at(5,18)-4*at(239,19)
        < 16*at(5,19)-4*at(239,18) < qpi+F(1,10**20))

def trig(z,sinc=False):
    # cos(pi*z/J) or sinc(pi*z/J). All inputs satisfy |z|<=J.
    assert abs(z)<=J
    x=qpi*z/J
    y=sum((-1)**k*x**(2*k)/math.factorial(2*k+int(sinc)) for k in range(24))
    assert F(22,7)**48/math.factorial(48)+F(1,10**20)<F(1,2*Z)
    return round(Z*y)

def fill(k):
    # sigma at t=(1+u)/2 rounded upwards once k/4096 >= t
    assert 0<=k<=4096
    return A+math.ceil(F(5*A*sum(math.comb(32,i)*k**i*(4096-k)**(32-i)
                                   for i in range(21,33)),4096**32))

def step():
    # Nonzero cubes. Centers are i/(2J) where i has odd coordinates.
    checkpi()
    tab=np.array([trig((z+J)%(2*J)-J) for z in range(2*J)],dtype=np.int64)
    assert max(abs(tab)) <=Z
    sigmas=[fill(i) for i in range(4097)]
    centers=[];weights=[]
    for i in it.product(range(1-J,J,2),repeat=3):
        # Maximum radius on the closed subcube
        r2=sum(F(25*(abs(u)+1),2*J*r)**2 for u,r in zip(i,(8,7,6)))
        if r2>=1:continue
        r=F(1+math.isqrt(math.floor(r2*A*A)),A)
        t=max(F(0),min(F(1),(1-r)*F(20,7)))
        psi=t**3*(10-15*t+6*t*t)
        # Inverted diamond, sigma(r)=P(-u(r)).
        x,y,z=i
        def co(i):return int(tab[i%(2*J)])
        upper=F(181*(co(x+y+z)-co(x-y+z)-co(x+y-z)-co(-x+y+z)+4),512*Z)
        upper+=F(3*22,7*J)
        m=min(4096,math.ceil(2048*(1+upper)))
        sigma=F(sigmas[m],A)
        w=math.floor(A*8*psi/sigma/(sigma+8*psi))
        assert 0<=w<A
        if w:
            centers.append(i);weights.append(w)
    # Inversion symmetry ensures no imaginary part. Each entry stored as
    # double-checked integer. int64 sum cannot exceed J^3*A*Z = 2^62.
    N=len(centers)
    W=dict(zip(centers,weights))
    assert all(W[tuple(-j for j in c)]==W[c] for c in centers)
    print('step boxes',N,'total step height',sum(weights),flush=True)
    return np.array(centers,dtype=np.int64),np.array(weights,dtype=np.int64),tab

def majorant(modes):
    pos,w,tab=step()
    ep,den=beta_poly(32,21,6)
    q,dq=inverse_candidate(32,21,6,112)
    err=mul(ep,q);err[0]-=den*dq
    print('Bernstein leaves',uniform_bound(err,den*dq,TOL))
    @lru_cache(None)
    def recip(a):return coeff_poly(q,dq,a)
    @lru_cache(None)
    def calc(v):
        base=0
        if v[0]%2==v[1]%2==v[2]%2:
            a,s=signed_label(v)
            base=recip(a)*s*(-1 if sum(v)%2 else 1)
        z=tab[(pos@np.array(v,dtype=np.int64))%(2*J)]
        numer=int(z@w)
        val=F(numer,J**3*A*Z)
        for t in v: val*=F(trig(t,True),Z)
        return base-round(D*val)
    G=np.array([[calc(tuple(map(int,x-y))) for y in modes] for x in modes],
               dtype=object)
    assert np.array_equal(G,G.T)
    n=len(modes)
    # Rounding of Q, 4 trig errors per step coefficient and final rounding.
    padding=int(D*TOL)+math.ceil(n*F(8*D,Z))+n
    for i in range(n):G[i,i]+=padding
    assert all(type(x) is int for x in G.flat)
    print('Fourier differences',calc.cache_info().currsize,'diagonal pad / 2^46',padding,flush=True)
    return G

def trials(modes,G):
    # Use doubled momenta p=2q. Auxiliary vectors L define H=p x L exactly.
    p=2*modes+1
    n=len(modes)
    G0=G.astype(float)/D
    B=G0[:,None,:,None]*((p@p.T)[:,None,:,None]*np.eye(3)[None,:,None,:]
                          -p.T[None,:,:,None]*p[:,None,None,:])
    # second term B[i,a,j,b] contains p[j,a] p[i,b]
    ix=np.arange(n); B[ix,:,ix,:]+=p[:,:,None]*p[:,None,:]
    _,V=eigh(B.reshape(3*n,3*n),subset_by_index=(0,8))
    H0=V.reshape(n,3,9)
    L=-np.cross(p[:,:,None],H0,axis=1)/(p*p).sum(axis=1)[:,None,None]
    L=np.rint(L*(1<<30)).astype(np.int64).astype(object)
    def cross(W):
        return np.stack([p[:,[(i+1)%3]]*W[:,(i+2)%3,:]-p[:,[(i+2)%3]]*W[:,(i+1)%3,:]
                         for i in range(3)],axis=1)
    p=p.astype(object)
    H=cross(L)
    R=cross(H)
    assert all(type(x) is int for x in H.flat)
    M=H.reshape(-1,9).T@H.reshape(-1,9)
    E=sum(R[:,j,:].T@(G@R[:,j,:]) for j in range(3))
    assert np.array_equal(M,M.T) and np.array_equal(E,E.T)
    return M,E

def strict_pd(A):
    # Exact Schur pivots for 9 x 9 symmetric rational matrix
    B=np.vectorize(F,otypes=[object])(A)
    pivots=[]
    while len(B):
        z=B[0,0];assert z>0
        pivots.append(z)
        B=B[1:,1:]-B[1:,:1]*B[:1,1:]/z
    return pivots

if __name__=='__main__':
    m=np.array([v for v in it.product(range(-4,4),repeat=3)
                if sum((2*t+1)**2 for t in v)<=58])
    print('conventional cubic labels',len(m),'phase (1/2,1/2,1/2)')
    G=majorant(m)
    M,E=trials(m,G)
    bound=F(3,5)
    # E/D uses doubled momenta in the final curl
    p=strict_pd(4*D*bound.numerator**2*M-bound.denominator**2*E)
    print('positive pivots',len(p),'minimum floor',math.floor(min(p)))
    print('CERTIFIED: 9th frequency <',bound,'at amplitude 8')
