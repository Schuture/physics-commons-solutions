"""Check rank accounting when several scales occur and the reference operator is block diagonal."""
import os
for item in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[item]='1'
import numpy as np
from scipy.linalg import norm, svdvals, block_diag
rng=np.random.default_rng(318)
def size(X):
    return np.minimum(svdvals(X)**2,1).sum()
def rand(M,N):
    return rng.normal(size=(M,N))+1j*rng.normal(size=(M,N))
def herm(n):
    Z=rand(n,n)
    return Z+Z.T.conj()
def split(X,k):
    return [s for t in np.array_split(X,k,axis=0) for s in np.array_split(t,k,axis=1)]
def rank_sizes():
    ratios=[]
    for it in range(100):
        a,b=rng.integers(14,52,2)
        X=rand(a,b)*10**rng.uniform(-3,.4)
        Y=rand(a,b)*10**rng.uniform(-3,.5)
        Z=rand(a,2)@rand(2,b)
        U,V=rand(a,a)*rng.uniform(0,.35),rand(b,b)*rng.uniform(0,.35)
        ratios.append([size(X+Y)/(2*(size(X)+size(Y))),size(X)/sum(map(size,split(X,3))),
                       size(X+Z)/(size(X)+2),size(U@X@V)/(max(1,norm(U,2)**2*norm(V,2)**2)*size(X))])
    print('max ratios sum / block / rank / product',np.max(ratios,axis=0))
    assert np.max(ratios)<=1+1.e-10

def resol(A,t):
    a,U=np.linalg.eigh(A)
    return (U*(abs(a)+t)**-.5)@U.conj().T

def one(d):
    # One-dimensional index for legibility. Inside each child allow full mixing.
    # Three transfer radii, with four equal indices per child in the finest transition.
    n=256
    x=np.arange(n)
    V=herm(n)
    f=.15*rng.normal(size=n)
    base=V*(abs(x[:,None]-x)<=1)
    small=V*np.isin(abs(x[:,None]-x),np.arange(6,9))
    large=V*np.isin(abs(x[:,None]-x),np.arange(29,47))
    fact=d/norm(base+small+large,2)
    base*=fact
    small*=fact
    large*=fact
    H=np.diag(f)+base+small+large
    t=d*d
    for lev,(scale,child,parent,high,extra) in enumerate(((8,4,16,small,large),(46,16,128,large,0))):
        groups=x//child
        fathers=x//parent
        near=(groups[:,None]==groups[None,:])
        broad=(fathers[:,None]==fathers[None,:])
        A=H*near
        D=H*broad
        R=resol(A,t)
        Q=resol(D,t)
        E=D-A
        C=(H-extra)*(~broad)
        assert norm(A-(H-extra-high)*near)<1.e-11
        assert norm((E+C)-((H-extra)*(~near)))<1.e-11
        assert np.max(abs(E)[abs(x[:,None]-x)>scale])<1.e-11
        lo=(H-extra-high)*(~near)
        b=R@lo@R
        c=R@high@R
        raw=R@(E+C)@R
        assert norm(raw-b-c)<1.e-10
        fine_bounds=0.
        for p in np.unique(groups):
            for q in np.unique(groups):
                if abs(p-q)>1+scale/child:continue
                m=groups==p
                n1=groups==q
                bb=b[np.ix_(m,n1)]
                cc=c[np.ix_(m,n1)]
                fine_bounds+=2*(size(bb)+size(cc))
        assert size(raw)<=fine_bounds*(1+1.e-10)
        for g in np.unique(fathers):
            pos=x[fathers==g]
            bottom,top=pos[0],pos[-1]
            z=np.minimum(x-bottom,top-x)
            in1=(z>=0)&(z<=scale)
            open0=np.isin(groups,np.unique(groups[in1]))
            mask=[open0]
            for r in range(2,6):
                mask.append(np.isin(groups,np.unique(groups[(z>=0)&(z<=(2*r-1)*scale)])))
            assert norm((A*open0)-(A*open0[:,None]),'fro')<1.e-12
            assert norm(C[(z>scale),:])<1.e-12
            for a,m in zip(mask[:-1],mask[1:]):
                assert norm(E[np.ix_(a,~m)],'fro')<1.e-11
        TC=size(Q@C@Q)
        start=size(R@C@R)+size(R@E@R)
        print(' d=%.4f stage=%d parent test count %.7g child and internal %.7g fine sum %.7g'%(d,lev+1,TC,start,fine_bounds))
        assert TC<1.e6*start
if __name__=='__main__':
    rank_sizes()
    for d in (.002,.009,.025,.07):one(d)
    print('PASS')
