"""Triplet matrix elements, exchange sums and field bounds."""
from math import comb
import numpy as np
from scipy.special import logsumexp
from scipy.linalg import eigh
from triplet_checks import low
from uv_checks import heisenberg
from doubling_checks import basis
rng=np.random.default_rng(72)
def factor(b,n):
    E0,F,r,i,w=low(b,n,0)
    E1,G,z,j,w=low(b,n,1)
    k=F.copy()
    a=np.array([comb(b,x) for x in range(b+1)])
    F/=np.linalg.norm(F*np.sqrt(a[r].prod(axis=1)))
    G/=np.linalg.norm(G*np.sqrt(a[z].prod(axis=1)))
    K=F*a[r].prod(axis=1)
    W=[]
    for pos in range(n):
        I=r[:,pos]<b
        u=G[np.searchsorted(j,i[I]+w[pos])]
        W.append((K[I]*(b-r[I,pos]))@u)
    assert np.ptp(W)<1.e-10 and min(W)>=1/n-1.e-10
    m=b*n
    h=np.repeat(w,b)
    lo=1.e4
    for _ in range(900):
        A=rng.permutation(m)[:m//2]
        B=rng.permutation(m)[:m//2+1]
        x=h[A].sum();y=h[B].sum()
        d=np.setdiff1d(B,A)
        L=F[np.searchsorted(i,x)]*G[np.searchsorted(j,y)]
        q=F[np.searchsorted(i,y-h[d])]*G[np.searchsorted(j,x+h[d])]
        lo=min(lo,np.sqrt(q).sum()/np.sqrt(L))
        assert np.sqrt(q).sum()>=.999999*np.sqrt(L)
    print("b,n,gamma,min ratio,local lowering, lower bound",b,n,E1-E0,lo,W[0],1/n)
def field(b,n):
    H=heisenberg(b/2,n).toarray().real
    ids=np.arange(len(H));D=b+1
    z=b/2-ids[:,None]//D**np.arange(n)%D
    mag=z.sum(1)
    E,V=eigh(H)
    Gap=E[1]-E[0]
    def Z(v,tau):
        H1=H+np.diag(.5*v@v-(z+np.roll(z,1,axis=1))@v)
        return logsumexp(-tau*eigh(H1,eigvals_only=True))
    worst=1.e3
    for trial in range(5):
        t=.42*3**trial
        v=rng.normal(size=n)*.5 if trial<4 else np.ones(n)*.27
        base=logsumexp(-t*E)
        # bond j joins j-1 and j, cut bonds 0,n/2.
        left=np.r_[0,v[1:n//2],0,-v[1:n//2][::-1]]
        right=np.r_[0,-v[n//2+1:][::-1],0,v[n//2+1:]]
        val=Z(v,t)
        slack=.5*(Z(left,t)+Z(right,t))-val
        worst=min(slack,base-val,worst)
        assert min(slack,base-val)>-1.e-9
        for j in np.unique(mag):
            e=eigh(H[np.ix_(mag==j,mag==j)],eigvals_only=True)
            assert logsumexp(-t*e)-base<=-2*t*j*j/n+1.e-9
        R=np.exp(base+t*E[0])
        if t>=n:assert 1-1/R<=min(1,4*np.exp(-2*t/n)+6*b*n*(4*np.exp(-2*t/n))**.25)+1.e-9
        X=np.kron((basis(b/2)[1]/1j).real/(b/2),np.eye(D**(n-1)))
        corr=np.dot(abs(V.T@X@V[:,0])**2,np.exp(-t*(E-E[0])))
        assert (b*n)**-2*np.exp(-t*Gap)-1.e-11<=corr<=np.exp(-t*Gap)+1.e-10
    print("b,n,reflection and Laplace minimum slack",b,n,worst)
if __name__=='__main__':
    for b,n in [(1,4),(1,8),(1,14),(2,6),(2,8),(2,10),(3,6),(4,6),(6,6)]:
        factor(b,n)
    for b,n in [(1,4),(1,6),(2,4),(2,6),(3,4),(4,4)]:
        field(b,n)
