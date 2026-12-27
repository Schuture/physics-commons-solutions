#!/usr/bin/env python3
# Selected checks from the supplied seed2/wg2-upper/scripts/check_pairs.py
"""Numerical tests of transverse transfer and of averaging across two opposite cells.
All integrations and examples here are diagnostics, not proof.
"""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
from math import pi
rng=np.random.default_rng(900345)
records={}
def check(label,a,b,atol=1e-12):
    assert a<=b+atol*(1+abs(b)),(label,a,b)
    n,r=records.get(label,(0,0))
    records[label]=(n+1,max(r,a/b if b>0 else 0))
def equal(label,a,b,eps=1e-10):
    check(label,la.norm(a-b),eps*max(1,la.norm(b)),atol=1e-14)
def adj(A):
    return A.conjugate().T
def zmat(n,m):
    return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
def contraction(n):
    v=zmat(n,n)
    v=(v+adj(v))*.5
    return v/la.norm(v,2)
def d(p):
    return np.sqrt(1-p*p)
def g(p):
    return 1/np.sqrt(2*d(p))
def oblong_overlap(x,a,b):
    return np.maximum(0,np.minimum(a-x,b)-np.maximum(-a-x,-b))
def phase_checks(A,B,X,a,b):
    """Average projected pairs over all common scalar shifts."""
    u,U=la.eigh(A)
    v,V=la.eigh(B)
    m,n=X.shape
    Y=adj(U)@X@V
    D=np.kron(A,np.eye(n))-np.kron(np.eye(m),B.T)
    w,T=la.eigh(D)
    weights=abs(adj(T)@X.ravel())**2
    test=np.dot(weights,oblong_overlap(w,a,b))
    # independent count by integrating the piecewise constant projections
    stops=np.sort(np.r_[-u-a,-u+a,-v-b,-v+b])
    exact=0.
    trace1=0.
    trace2=0.
    for l,h in zip(stops[:-1],stops[1:]):
        s=(l+h)*.5
        P=U[:,abs(u+s)<=a]
        Q=V[:,abs(v+s)<=b]
        W=adj(P)@X@Q
        exact+=(h-l)*la.norm(W)**2
        trace1+=(h-l)*np.sum(la.svdvals(W))
        trace2+=(h-l)*la.norm(X@Q)**2
    equal('two spectral windows via difference operator',test,exact)
    equal('one-window trace',trace2,2*b*la.norm(X)**2)
    check('geometric trace norm transfer',trace1,2*np.sqrt(a*b)*np.sum(la.svdvals(X)))
    check('min-width transfer',exact,2*min(a,b)*np.sum(weights[abs(w)<=a+b+1e-13]))
    check('HS transfer',exact,2*min(a,b)*la.norm(X)**2)
    for u0 in [.02,13.7]:
        equal('interaction group vs kernel generator',la.expm(1j*D*u0)@X.ravel(),
              (la.expm(1j*u0*A)@X@la.expm(-1j*u0*B)).ravel())
    # Block restriction of a short average. Check triangle norm bounds in both ideals.
    P=U[:,abs(u)<=a]
    Q=V[:,abs(v)<=b]
    if P.shape[1] and Q.shape[1]:
        f=adj(P)@X@Q
        h=1/(4*max(a,b))
        energy=u[abs(u)<=a,None]-v[None,abs(v)<=b]
        ave=f*np.sinc(h*energy/(2*pi))*np.exp(.5j*h*energy)
        for lab,fn in [('HS',la.norm),('trace',lambda W:sum(la.svdvals(W)))]:
            check('short average perturbation '+lab,fn(f-ave),.5*fn(f))
            check('short average inverse '+lab,fn(f),2*fn(ave))

if __name__=='__main__':
    for i in range(60):
        n=5
        phase_checks(contraction(n),contraction(n+2),zmat(n,n+2),.55,.72)
    print('For equality checks the denominator is the error tolerance.')
    for k,(n,v) in sorted(records.items()):
        print(f'{k:49s} {n:6d} max ratio {v:.8g}')
    print('PASS')
