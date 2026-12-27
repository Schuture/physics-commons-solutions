#!/usr/bin/env python3
# Selected checks from the supplied seed2/wg2-upper/scripts/check_assembly.py
"""Numerical checks for the graph argument, escaping the strip and explicit constants."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad
from math import pi,log,log2,sqrt
rng=np.random.default_rng(49755)
stats={}
def test(name,x,y,tol=1e-11):
    assert x<=y+tol*max(1,abs(y)),(name,x,y)
    n,m=stats.get(name,(0,0))
    stats[name]=n+1,max(m,x/y if y>0 else 0)
def equal(name,x,y):
    test(name,la.norm(x-y),1e-10*max(1,la.norm(y)),tol=1e-14)
def F(s,a):
    return a*a/(a*a+s*s)
def random_hermitian(n):
    Z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    Z=(Z+Z.conj().T)/2
    return Z/la.norm(Z,2)
def graph():
    nonzero=0
    for j in range(1500):
        n=int(rng.integers(5,50))
        t=10.**rng.uniform(-5,0)
        diag=rng.normal(0,t*3,size=n)
        diag[::5]*=1/t
        d=abs(diag)+t
        A=np.diag(diag)
        V=10.**rng.uniform(-1,1)*t*random_hermitian(n)
        k=(d[:,None]*d[None,:])**-.5*V
        g=la.eigvalsh(k)
        p=np.sum(abs(diag)<t)
        q=np.sum(abs(la.eigvalsh(A+V))<4*t)
        r=np.sum(abs(g)>1/8)
        nonzero+=int(p>r)
        test('graph rank',p,q+r)
        # Test the intermediate estimate for inverse applied off the central window
        z,U=la.eigh(A+V)
        hi=abs(z)>=4*t
        if np.any(hi):
            x=rng.normal(size=hi.sum())
            x/=la.norm(x)
            y=U[:,hi]@(x/z[hi])
            test('D weighted inverse vector',la.norm(np.sqrt(d)*y),
                 1.25/sqrt(t)+la.norm(k@(np.sqrt(d)*y)))
        b,c=10**rng.uniform(-4,-1,size=2)
        k1=random_hermitian(n)*b
        k2=random_hermitian(n)*c
        tail=random_hermitian(n)/32
        test('singular rank split',np.sum(abs(la.eigvalsh(k1+k2+tail))>1/8),
             32*la.svdvals(k1).sum()+1024*la.norm(k2)**2)
    print('graph tests with positive predicted count:',nonzero)
def strip():
    for rep in range(48):
        e=10**rng.uniform(-3,-1.7)
        t=e*rng.uniform(.35,1)
        n=36
        p=rng.uniform(-.34,.34,n)
        p[0]=0.
        z=rng.uniform(-2.5,2.5,n)
        z[:12]=rng.choice([-1.,1.],12)*np.sqrt(1-p[:12]**2)+rng.normal(size=12)*t
        d=np.sqrt(1-p*p)
        G=1/np.sqrt(2*d)
        V=random_hermitian(n)
        A=np.r_[z-d,-z-d]
        GI=np.diag(G)
        S=np.hstack((GI,GI))
        inds=np.r_[z>=0,z<0]
        J=S*inds
        H0=np.diag(p*p+z*z-1)
        L=np.diag(A)-e*S.T@V@S
        val,T=la.eigh(L)
        X=T[:,abs(val)<4*t]
        test('strip maximal free energy',la.norm(A[:,None]*X,2),6*e)
        test('inactive z channels',la.norm(X[~inds,:],2),12*e)
        test('strip synthesis',.5,np.min(la.svdvals(J@X)))
        test('strip spectral domination',la.norm(X/np.sqrt(F(A,6*e)[:,None]),2),sqrt(2))
        R=(H0-e*V)@J@X
        expected=(np.hstack((np.diag(1/G),np.diag(1/G)))*inds)@L@X+J@((A*A)[:,None]*X)+e*V@(S-J)@X
        equal('strip residual identity',R,expected)
        test('strip filtered interior',la.norm(np.sqrt(F(np.diag(H0),2*e))[:,None]*R,2),50*t)
        zz=abs(z)
        small=zz<=2
        test('active z linear vs quadratic',np.max(F(zz[small]-d[small],6*e)/F(np.diag(H0)[small],24*e)),1)
        if np.any(~small):
            test('axial far tail',np.max(F(zz[~small]-d[~small],6*e)*zz[~small]**2),144*e**2)
if __name__=='__main__':
    graph()
    strip()
    print('For equality tests max ratio is error divided by tolerance.')
    for k,(n,z) in sorted(stats.items()):
        print(f'{k:40s} n={n:5d} max ratio {z:.9g}')
    print('PASS')
