"""Partial diagonalization with unresolved internal spectra. Numerical checks of
group separation, distinguishability, and spectral secants with an old dimer.
"""
import numpy as np
from itertools import product
from scipy.linalg import eigh,expm,norm
from test_chain import hamiltonian,spins,dimer,exchange

def current():
    # "seed" on sites 0,1; treated dimer on 2,3; ordinary sites 4,5,6
    n=7
    Z=spins(n)
    K=2**(n-2); N=len(Z)
    L=spins(n-2)
    # Seed Hamiltonian keeps an exact internal degeneracy. Diagonal terms can
    # depend on any of the exterior labels.
    x=L@np.array([128.,47.,16.,4.,1.])
    r=np.random.default_rng(1234)
    b=.1*r.normal(size=(4,K))
    b[2]=b[1]
    h=np.diag(np.tile(x,4)+b.ravel())
    g=min(min(abs(h[i,i]-h[j,j]) for j in range(N) if i%K!=j%K) for i in range(N))
    assert g>.3
    residual=1.e-5
    F=r.normal(size=h.shape); F=F+F.T
    F[Z.sum(axis=1)[:,None]!=Z.sum(axis=1)[None,:]]=0.
    F*=residual/norm(F,2)
    v,W=eigh(h+F)
    assert min(np.diff(v))>0
    ix=np.argsort(np.diag(h))
    groups=ix%K
    a=2*residual/g
    Ws=np.empty((4,N)); wit=np.zeros_like(W)
    for i in range(N):
        s=W[groups[i]::K,i]
        Ws[:,i]=s/norm(s)
        wit[groups[i]::K,i]=Ws[:,i]
        assert norm(wit[:,i]-W[:,i])<a
    for i in range(N):
        for j in range(i):
            if groups[i]==groups[j]:
                assert abs(Ws[:,i]@Ws[:,j])<2*a
                O=np.kron(np.outer(Ws[:,i],Ws[:,i]),np.eye(K))
            else:
                q=np.where(L[groups[i]]!=L[groups[j]])[0][0]+2
                O=np.diag(Z[:,q])
            assert W[:,i]@O@W[:,i]-W[:,j]@O@W[:,j]>.9 or abs(W[:,i]@O@W[:,i]-W[:,j]@O@W[:,j])>1.9
    A=dimer([.2,-.3,.8,.9,-.6,.7,.8],2)
    T=[]
    for i in range(n-1):
        X=exchange(n,i)
        T.append(.0007*(X@np.diag(Z[:,i])-np.diag(Z[:,i])@X))
    U=expm(sum(T))@A
    assert norm(U.T@U-np.eye(N),2)<1.e-12
    for j in [4,5,6]:
        O=np.diag(Z[:,j])
        er=norm(U.T@O@U-O,2)
        assert er<=2*sum(norm(T[i],2) for i in range(n-1) if i in [j-1,j])+1.e-12
        pred=np.diag((U@W).T@O@(U@W))
        assert max(abs(pred-L[groups,j-2]))<=er+2*a+1.e-12
    print("unresolved dimension 4, %d exterior groups, group gap %.6g, max vector error %.5g"%
          (K,g,np.sqrt(((W-wit)**2).sum(axis=0)).max()))

def sections():
    # Separation for two quantum levels over one changing dimer (all
    # internal eigenvalues are ordered separately at each parameter).
    rng=np.random.default_rng(831)
    D=rng.normal(size=(2,5,5)); D=(D+D.transpose(0,2,1))*.03
    Z=rng.normal(size=(2,5,5)); Z=(Z+Z.transpose(0,2,1))*.001
    v=np.r_[np.linspace(.5,.7,13),np.linspace(1.,1.5,12)]
    def f(t):
        a,b=[eigh(x+t*y,eigvals_only=True) for x,y in zip(D,Z)]
        return (a[:,None]-b[None,:]+np.sqrt(1+t*t))
    for i,t in enumerate(v):
        for u in v[:i]:
            q=(f(t)-f(u))/(t-u)
            assert q.min()>.42
            assert np.max(abs(q-(t+u)/(np.hypot(1,t)+np.hypot(1,u))))<=sum(norm(x,2) for x in Z)+1.e-12
    print("ordered spectra on disconnected dimer sections passed")

if __name__=='__main__':
    current()
    sections()
