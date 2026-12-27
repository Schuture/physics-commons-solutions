import numpy as np
from itertools import product
from functools import cache
def subsets(V):
    P=V
    while True:
        yield P
        if P==0:return
        P=(P-1)&V
@cache
def structure(n):
    N=1<<n
    mask=np.arange(N)[:,None]>>np.arange(n)&1
    E=np.array(list(product((-1,0,1),repeat=n)))
    V=(np.abs(E)@2**np.arange(n))
    pairs=np.where((~np.arange(N)[:,None]&np.arange(N))==0)
    return mask,V,E,pairs
def model(n,K):
    mask,V,E,pairs=structure(n)
    N=2**n
    wt=np.exp(np.sum(E*(E@K),axis=1)/2)/(1<<np.abs(E).sum(1))
    Z=np.bincount(V,wt)
    raw=np.empty((N,n,n))
    for i in range(n):
        for j in range(i+1):
            raw[:,i,j]=raw[:,j,i]=np.bincount(V,wt*E[:,i]*E[:,j])
    raw*=Z[:,None,None]
    Z=Z**2
    con=raw.copy()
    for A in range(1,N):
        l=list(subsets(A))[1:]
        con[A]-=np.einsum('i,ijk->jk',Z[A^np.array(l)],con[l])
    W=con*Z[::-1,None,None]/Z[-1]
    W=W.reshape((2,)*n+(n,n))
    for k in range(n):
        H=W.swapaxes(k,0)
        H[0]+=H[1]
    W=W.reshape((N,n,n))
    return W
def assess(W,n):
    N=1<<n
    _,_,_,(S,I)=structure(n)
    f=np.einsum('ixz,izy->ixzy',W[I],W[I^S])
    agg=np.add.reduceat(f,np.unique(S,return_index=True)[1])
    w=W[(np.arange(N)[:,None]|(1<<np.arange(n)))].transpose((0,2,1,3))
    k=np.where(w>1e-7, (w-agg)/np.maximum(w,1e-7),0)
    return np.max(k),np.unravel_index(k.argmax(),k.shape)
if __name__=="__main__":
    rng=np.random.default_rng(188)
    for n in (4,5,6,7,8,9):
        for k in range(1000):
            m=0.05+rng.exponential(.3)
            s=np.tril(rng.uniform(.05,1.0,size=(n,n))*(rng.random((n,n))<rng.uniform(.2,.9)),-1)
            K=m*(s+s.T)
            W=model(n,K)
            v,idx=assess(W,n)
            if v>2e-6:
                print('counter',v,idx,K)
                print(W[0])
                raise SystemExit
        print('passed',n,flush=True)

