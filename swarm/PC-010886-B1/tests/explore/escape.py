"""Compare losses for mirror hitting and the reflected pair. Numerical only."""
import numpy as np
from itertools import product
from functools import lru_cache
def parts(w):
    v=w
    while v:
        yield v
        v=(v-1)&w
@lru_cache(None)
def par(n):
    E=np.array(list(product((0,1,-1),repeat=n)),float)
    m=np.abs(E).astype(int)
    idx=m@(1<<np.arange(n))
    return E,idx,2.**(-m.sum(axis=1))
@lru_cache(None)
def get(n,j,k):
    Q=(1<<n)-1
    P=(1<<j)-1
    B=((1<<k)-1)<<j
    S=2**k
    T=np.arange(0,2**n,S*2**j)[:,None]+np.arange(S)[None,:]*2**j+P
    U=np.arange(S)[:,None]*2**j+P
    A=np.zeros((S,S))
    L=tuple((u,np.array([a for a in parts(u) if a&1 and a!=u],int)) for u in range(1,S,2))
    W=np.arange(1,S,2)*2**j
    return Q,P,B,S,T.ravel(),U,L,W
def calc(n,j,k,K):
    E,idx,R=par(n)
    wt=R*np.exp(.5*np.sum(E*(E@K),axis=1))
    Z=np.bincount(idx,weights=wt)
    G=np.bincount(idx,weights=wt*E[:,j]*E[:,j+k])/Z
    Z=Z*Z
    Q,P,B,S,T,U,L,W=get(n,j,k)
    A=Z[np.arange(S)<<j]
    con=A.copy()
    for u,a in L:
        con[u]-=con[a]@A[u^a]
    sub=con[1::2][None,:]*(Z[T[:,None]^W[None,:]]/Z[T,None])*((T[:,None]&W[None,:])==W[None,:])
    off=1-sub.sum(axis=1)
    # if origin absent
    off*=((T>>j)&1)
    return G[T],off,sub,T
def run(seed=81092,iters=3000):
    rng=np.random.default_rng(seed)
    for j,k in [(1,2),(2,2),(3,2),(1,3),(2,3)]:
        n=j+2*k
        Q,P,B,S,T,U,L,W=get(n,j,k)
        I=np.arange(S)
        cut=np.arange(S-1,-1,-1)
        refl=np.arange(S*S).reshape((S,S)).T.ravel()
        good=(I[:,None]==I[None,:]).ravel()
        best=np.zeros(4)
        for step in range(iters):
            A=np.tril(rng.uniform(.0,1.0,(n,n))*(rng.random((n,n))<.6),-1)
            K=A+A.T
            K*=np.exp(rng.uniform(-2,1))
            K[-k:,j:j+k]=0
            K[j:j+k,-k:]=0
            I0=list(range(j))+list(range(j+k,n))
            I1=list(range(j+k))
            K[np.ix_(I0,I0)]=K[np.ix_(I1,I1)]
            if step%2:
                K[j:j+k]*=0.85;K[:,j:j+k]*=0.85
            G,H,sub,V=calc(n,j,k,K)
            hi=(I[:,None]&I[None,:]).ravel()
            d=G[-1]-G[hi*S+hi]
            dif=H[-1]-H
            den=(d>1.e-8)
            a=(sub[-1]-sub).clip(min=0).sum(axis=1)
            # miss masses increasing when sites are removed, except on removed vertices
            b=(sub-sub[-1]).clip(min=0).sum(axis=1)
            # compare q, also consider deletion not required on both sides for pair
            l=G[-1]-G
            for i,(x,y) in enumerate(((dif,d),(dif[good],d[good]),(dif,l),(H,G))):
                v=np.where(y>1.e-8,x/np.maximum(y,1.e-8),0)
                best[i]=max(best[i],v.max())
                if v.max()>2.000001 and i in (0,1,2):
                    print("candidate",i,step,v.max(),int(V[v.argmax()]),K,flush=True)
                    return
        print(j,k,best,flush=True)
if __name__=='__main__':run()
