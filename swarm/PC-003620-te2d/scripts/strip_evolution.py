#!/usr/bin/env python3
# Selected checks from the supplied seed2/wg2-upper/scripts/check_evolution.py
"""Checks for the forward interaction estimates in the planar bound."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
from math import pi
rng=np.random.default_rng(22496)
stats={}
def test(name,x,y,atol=2e-11):
    assert x<=y+atol*(1+abs(y)),(name,x,y)
    n,m=stats.get(name,(0,0))
    stats[name]=n+1,max(m,x/y if y>0 else 0.)
def equal(name,x,y,tol=1e-10):
    test(name,la.norm(x-y),tol*max(1,la.norm(y)),atol=1e-14)
def d(p):
    return np.sqrt(1-p*p)
def g(p):
    return 1/np.sqrt(2*d(p))
def phase(a,b,D):
    # integral of exp(i*s*D) from a to b, also for complex D.
    return (b-a)*np.sinc((b-a)*D/(2*pi))*np.exp(.5j*(a+b)*D)
def adj(A):
    return A.conj().T
def one(A):
    return la.svdvals(A).sum()
def bracket(A,B):
    return A@B-B@A
def exponential(A):
    return la.expm(1j*A)
def integral(H,V,l,r):
    s,U=la.eigh(H)
    return U@((adj(U)@V@U)*phase(l,r,s[:,None]-s[None,:]))@adj(U)
def randomhermitian(n):
    A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    A=(A+adj(A))*.5
    return A/la.norm(A,2)
def dynamic_checks():
    for rep in range(35):
        n=9
        eps=rng.uniform(.01,.45)
        p=np.linspace(-.34,.34,n)
        cells=np.arange(n)//3
        mask=cells[:,None]==cells[None,:]
        B=randomhermitian(n)
        D=B*mask
        W=B-D
        A=np.diag(rng.normal(size=n)-d(p))
        H=A-eps*D
        T=rng.uniform(1,26)
        O=lambda t:exponential(t*A)@exponential(-t*H)
        U=lambda l,h:O(h)@adj(O(l))
        Y=lambda l,h:O(l)@integral(H,W,l,h)@adj(O(l))
        Z=lambda l,h:exponential(eps*integral(A,D,l,h))
        a,b,c=0.,T/2,T
        U1,U2=U(a,b),U(b,c)
        Z1,Z2=Z(a,b),Z(b,c)
        D1,D2=integral(A,D,a,b),integral(A,D,b,c)
        W1,W2=integral(A,W,a,b),integral(A,W,b,c)
        E=Y(a,c)
        equal('interaction product',U(a,c),U2@U1)
        equal('split conjugated integral',E,Y(a,b)+adj(U1)@Y(b,c)@U1)
        test('unitary splitting error',one(Z2@Z1-Z(a,c)),.5*eps**2*one(bracket(D2,D1)))
        test('two-level propagator error',one(U(a,c)-Z(a,c)),one(U2-Z2)+one(U1-Z1)+.5*eps**2*one(bracket(D2,D1)))
        test('unitary L1 to L2',la.norm(U1-Z1)**2,2*one(U1-Z1))
        test('commuting exponential',one(bracket(Z1,W2)),eps*one(bracket(D1,W2)))
        test('product trace inequality',one((U1-Z1)@W2),la.norm(U1-Z1)*la.norm(W2))
        test('mixed conjugation error',one(bracket(U1,W2)),eps*one(bracket(D1,W2))+2*la.norm(U1-Z1)*la.norm(W2))
        test('two-level integral error',one(E-W1-W2),one(Y(a,b)-W1)+one(Y(b,c)-W2)+one(bracket(U1,W2)))
        test('propagator direct short time',one(U1-Z1),n*eps**2*b**2)
        test('integral direct short time',one(Y(a,b)-W1),2*n*eps*b*b)
        test('trace pinching',one(B*mask),one(B))
if __name__=='__main__':
    dynamic_checks()
    print('For equality tests max ratio is norm of error divided by tolerance.')
    for k,(n,r) in sorted(stats.items()):
        print(f'{k:45s} n={n:5d} max ratio {r:.8f}')
    print('PASS')
