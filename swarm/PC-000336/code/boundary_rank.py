"""A finite-matrix test of a boundary rank loss in the local count argument.
These are algebra and scale tests, not proofs about the random Maxwell medium.
"""
import numpy as np
import scipy.linalg as la
from math import log2
rng=np.random.default_rng(171717)
def count(A):
    return int(np.sum(la.eigvalsh(A)<0))
def experiment(n,r,k):
    # Local inverse with an arbitrary low rank update from further degrees
    # of freedom. Preserve the local difference in counts up to rank loss.
    Q=la.qr(rng.normal(size=(n,n)))[0]
    z=rng.uniform(-.002,.008,size=n)
    z=np.where(abs(z)<1.e-4,.0001,z)
    M=(Q*z)@Q.T
    b=np.eye(n)*.004
    # base can have negative as well as positive levels
    R=la.inv(M)
    U=la.orth(rng.normal(size=(n,r)))
    if r==0:U=np.zeros((n,0))
    G=rng.normal(size=(n,n))
    E=(G+G.T)*1.e-8
    R1=R+E+(U*(rng.choice([-1.,1.],size=r)*3.e4))@U.T
    I=np.eye(n)
    H=lambda a,b:np.block([[-a,I],[I,-b]])
    assert la.norm(E,2)*la.norm(la.inv(H(R,b)),2)<.5
    assert count(H(R+E,b))==count(H(R,b))
    delta=[]
    for t in [R,R1]:
        assert count(H(t,0*b))==n
        m=count(H(t,b))-n
        D=la.inv(t)
        assert m==count(D-b)-count(D)
        delta.append(m)
    assert abs(delta[1]-delta[0])<=r
    # Injection into the column restrictions need not be orthogonal.
    if k==0: print('dimension, rank, count increments',n,r,*delta)
for r in (0,1,3,7,10):
    for k in range(12):experiment(35,r,k)
# Low rank coupling between a strip and an interior in a finite lattice.
for L in (12,18,25):
    p=np.arange(L)
    C=2*np.eye(L)-np.roll(np.eye(L),1,axis=0)-np.roll(np.eye(L),-1,axis=0)
    H=np.kron(C,np.eye(L))+np.kron(np.eye(L),C)
    H+=np.diag(rng.uniform(-.1,.1,L*L)-1.7)
    edge=(p==0)|(p==L-1)
    idx=edge[None,:]|edge[:,None]
    core=((p[None,:]>=2)&(p[None,:]<L-2)&(p[:,None]>=2)&(p[:,None]<L-2)).ravel()
    G=la.inv(H)[core][:,core]
    H[np.diag_indices_from(H)]+=rng.normal(size=L*L)*idx.ravel()
    k=la.svdvals(G-la.inv(H)[core][:,core])
    actual=sum(k>1.e-8)
    print('L, core volume, numerical rank, boundary',L,sum(core),actual,idx.sum())
    assert actual<=idx.sum()
# Uniform scale checks in log2 units. U can be any sufficiently large even integer
for n in (10000,220000,1000000):
    assert 2**50*n < 2**n
    assert 50000*n*4 < 2**n
    assert (3*2+1)*n+300 < 9*n-n/6-20
    assert (9000+18)*n+50<50000*n
    assert (1+2./10000)**324<2.
    assert 10 + n*3*(3+331)<1006*n
    assert 9+6*n+3*.125*n+.25*n <9*n-.25*n
    assert n/6>n/22*3
print('rank, inverse and frequency coverage exponents passed')

