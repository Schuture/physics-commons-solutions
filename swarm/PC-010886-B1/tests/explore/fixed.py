"""Mixed source test, with a chosen first hit set T containing both sources."""
from visits import *
def getdata(n,K):
    mask,V,E,pairs=structure(n)
    N=1<<n
    wt=np.exp(np.sum(E*(E@K),axis=1)/2)/(1<<np.abs(E).sum(1))
    Z=np.bincount(V,wt)
    raw=np.empty((N,n,n))
    for i in range(n):
        for j in range(i+1):
            raw[:,i,j]=raw[:,j,i]=np.bincount(V,wt*E[:,i]*E[:,j])
    G=raw/Z[:,None,None]
    con=raw*Z[:,None,None]
    for A in range(1,N):
        l=list(subsets(A))[1:]
        con[A]-=np.einsum('i,ijk->jk',Z[A^np.array(l)]**2,con[l])
    return Z,G,con
if __name__=='__main__':
    rng=np.random.default_rng(7319)
    for n in (4,5,6,7,8):
        N=1<<n
        for k in range(500):
            m=.02+rng.exponential(.9)
            s=np.tril(rng.uniform(.05,1,size=(n,n))*(rng.random((n,n))<rng.uniform(.25,.85)),-1)
            K=m*(s+s.T)
            Z,G,C=getdata(n,K)
            for l in range(2,n-1):
                T=(1<<l)-1
                U=N-1-T
                S=np.arange(0,N,1<<l)
                Q=(Z[U^S]/Z[U])*(Z[N-1-S]/Z[-1])*(G[-1,0,1]-G[N-1-S,0,1])
                R=np.einsum('i,ijk->jk',Q,C[S])[l:,l:]
                d=np.linalg.eigvalsh(R)
                if d.min()<-1.e-10:
                    print('candidate',k,T,d,K,R,flush=True)
                    raise SystemExit
        print(n,'passed',flush=True)

