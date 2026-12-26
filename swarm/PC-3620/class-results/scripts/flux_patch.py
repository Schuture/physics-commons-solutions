"""Test direction choices, electric projection flux and finite patch volumes."""
import os
for s in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[s]='1'
import numpy as np
from numpy.linalg import norm,eigh
from scipy.linalg import block_diag
from itertools import product
rng=np.random.default_rng(991811)
def directions():
    q=np.array([[.6,.4,-.2],[.599999,.400001,-.2],[.002,-.0008,.0011]])
    V=np.array([i for i in product(range(-3,4),repeat=3) if sum(map(abs,i))<=3])@q
    Q=V[:,None]-V[None,:]
    N=len(V)
    idx=np.tril_indices(N,-1)
    Q=Q[idx]
    G=norm(Q,axis=1)
    H=(np.sum(V**2,axis=1)[:,None]-np.sum(V**2,axis=1)[None,:])[idx]/G
    e=rng.normal(size=(1000,3))
    e=e/norm(e,axis=1)[:,None]
    dist=np.min(np.abs(2*e@(Q/G[:,None]).T+H[None,:]),axis=1)
    t=1/N**2
    print('directions',N,'kept',np.mean(dist>t),'union lower',1.-t*N*N/2)
    assert np.mean(dist>t)>.4
    u=e[dist.argmax()]
    Y=V+u
    Y=Y/norm(Y,axis=1)[:,None]
    test=np.max(np.abs(e@Y.T),axis=1)
    print('min max axis height',np.min(test))
    assert np.min(test)<.97
def projections():
    n=16
    a=.06
    u=np.array([1.,0.,0.])
    dp=rng.normal(size=(n,3))
    dp=dp/norm(dp,axis=1)[:,None]*rng.uniform(.0001,a/9,n)[:,None]
    p=u+dp
    p[5:]+=rng.normal(size=(n-5,3))*.35
    chi=np.maximum(0.,1.-(norm(p-u,axis=1)*4/a)**2)**8
    assert sum(chi[5:])==0
    def P(q):return np.eye(3)-np.outer(q,q)/(q@q)
    V=rng.normal(size=(n,n))
    V=V+V.T
    V=np.kron((np.eye(n)+V/norm(V,2))/2,np.eye(3))
    def f(x,d):
        y=p+x*u
        X=block_diag(*[c*P(q) for q,c in zip(y,chi)])
        H=block_diag(*[q@q*P(q)-np.eye(3) for q in y])-d*V
        E,U=eigh(H)
        W=U[:,E<0]
        return np.trace(W.T@X@W),X
    for d in [0.,.001,.008,.016]:
        z,X=f(-a,d)
        b,Y=f(a,d)
        print('d',d,'endpoint flux/chi', (z-b)/sum(chi))
        assert z-b>=1.5*sum(chi)
        X1=(f(a+1.e-6,d)[1]-f(a-1.e-6,d)[1])/(2.e-6)
        assert norm(X1,ord='nuc')<4*sum(chi)
    # volume of translated small balls, normalized lattice measure by grid sampling
    R=.145
    k=rng.uniform(-.5,.5,size=(200000,3))
    val=(np.maximum(0.,1.-(norm(k,axis=1)/R)**2)**8).mean()
    print('cutoff integral / R^3',val/R**3)
    assert val>.01*R**3
if __name__=='__main__':directions();projections();print('PASS')
