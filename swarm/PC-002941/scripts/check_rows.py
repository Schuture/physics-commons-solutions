"""Tests of periodic cluster response at normal incidence, Section 7F.
Spatial kernel split of inverse Laplacian on a unit torus, with t0=.055.
Both image sums are truncated. The quantities in the output are NOT certificates.
"""
from itertools import product
from functools import lru_cache
import math
import numpy as np
from scipy.special import gamma,gammaincc,exp1

def sph(d):return 2*np.pi**(d/2)/gamma(d/2)

def points(d,s):
    return np.stack([z*e*r for r in s for e in np.eye(d)[:-1] for z in [1,-1]])
@lru_cache(None)
def table(d):
    x=np.array(list(product(range(-3,4),repeat=d)))
    v=2*np.pi*np.array(list(product(range(-6,7),repeat=d)))
    v=v[(v!=0).any(axis=1)]
    return x,v

def kernel(x):
    d=x.shape[-1]
    z,k=table(d)
    r=x[:,None,:]+z[None,:,:]
    u=(r*r).sum(-1)
    D=.055
    p=u/(4*D)
    a=d/2.
    G0=exp1(p) if d==2 else gammaincc(a-1,p)*gamma(a-1)*(4/u)**(a-1)
    G1=gammaincc(a,p)*gamma(a)*(4/u)**a
    G2=gammaincc(a+1,p)*gamma(a+1)*(4/u)**(a+1)
    C=(4*np.pi)**(-a)
    q=(k*k).sum(-1)
    ph=np.cos(x@k.T)*(np.exp(-D*q)/q)
    g=C*G0.sum(1)+ph.sum(1)-D
    H=-.5*C*G1.sum(1)[:,None,None]*np.eye(d)
    H+=.25*C*np.einsum('nm,nmi,nmj->nij',G2,r,r)
    H-=np.einsum('nm,mi,mj->nij',ph,k,k)
    assert np.max(abs(np.trace(H,axis1=-2,axis2=-1)-1.))<1.e-6
    return g,H

def response(d,s):
    r=points(d,s)
    n=len(r)
    ii,jj=np.where(~np.eye(n,dtype=bool))
    x=r[ii]-r[jj]
    g,H=kernel(x)
    act=np.array([g.sum(),H[:,0,0].sum()])
    # Include all repeated interactions between static point dipoles, as a separate test.
    R=s[0]*.06
    lam=4.
    c=1/(1+lam/d)
    f=sph(d)*R**d/d
    T=np.zeros((n,n,d,d))
    T[ii,jj]=H
    L=T.transpose(0,2,1,3).reshape(n*d,n*d)
    v=np.tile(np.eye(d)[0],n)
    res=v@np.linalg.solve(np.eye(d*n)-c*lam*f*L,L@v)
    return np.r_[act,res]

def compare(d,s):
    D=[]
    for i in [0,1]:
        u=np.eye(3)[i]*s[i]*1.e-5
        D.append((response(d,s+u)-response(d,s-u))/(2*u[i]))
    D=np.stack(D,axis=-1)
    A=points(d,[1.])
    mask=~np.eye(len(A),dtype=bool)
    dists=np.linalg.norm((A[:,None,:]-A[None,:,:])[mask],axis=-1)
    c=len(A)
    f1=sum(dists**(2-d))/sph(d)
    f2=sum(dists**(-d))/(sph(d)*(d-1))
    target=np.array([[-f1,-f1-2*c*c/sph(d)],
              [-d*f2,-d*(f2+2*c*c/(sph(d)*(d-1)))]])
    D0=D[:2]*s[:2][None,:]**np.array([[d-1],[d+1]])
    rho=s[0]**2/s[1]**2
    print('d, s, scaled derivative ratios, determinant ratio, dipole ratios',
      d,s[:2],(D0/target).ravel(),np.linalg.det(D0*np.array([[rho,1.],[1.,1.]]))/(-target[0,1]*target[1,0]),
      D[-1]/D[1])
    assert np.linalg.det(D[:2])<0 and np.max(abs(D0/target-1.))<.4
    return D0/target
if __name__=='__main__':
    for d in [2,3]:
        for t in [.08,.04,.02]:
            c=compare(d,np.array([t*t,t,.31]))
        assert np.max(abs(c-1))<.05
