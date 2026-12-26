"""Check all the groupings in (P10), the mixed (P11), and a sharp case."""
import numpy as np
from itertools import product
def weight_path(F,weights,k):
    n,N=len(weights),len(weights[0])
    steps=np.indices((N,)*n).reshape(n,-1).T
    w=np.prod(np.stack([weights[i][steps[:,i]] for i in range(n)]),axis=0)
    p=k+steps@np.array(flags,dtype=int)
    u=F[0][p%N]
    for i in range(n):
        p-=steps[:,i]
        u*=F[i+1][p%N]
    return w@u
def norm_F(F,w):
    N=len(w)
    q=np.arange(N)
    return np.vstack([F[(q[:,None]+s*q[None,:])%N]@w for s in (-1,1)]).max()
def schedule(flags):
    if not flags:
        return [],0
    if flags[0]:
        sub,drop=schedule(flags[1:])
        return [(0,0)]+[(x+1,y+1) for x,y in sub],drop+1
    if not flags[-1]:
        sub,drop=schedule(flags[:-1])
        return [(len(flags)-1,len(flags))]+sub,drop
    return {(0,1):([(0,2),(1,0)],1),
            (0,0,1):([(1,3),(0,1),(2,0)],2),
            (0,1,1):([(1,0),(2,2),(0,3)],1)}[flags]
def rank_check(flags):
    n=len(flags)
    A=np.zeros((n+1,n),int)
    A[0]=flags
    A[1:]=flags-np.tril(np.ones((n,n),int))
    sub,drop=schedule(flags)
    A[drop]=0
    for c,r in sub:
        assert abs(A[r,c])==1 and (A[:,c]!=0).sum()==1
        A[r]=0
    assert not A.any()
    return sub,drop
if __name__=="__main__":
    rng=np.random.default_rng(906591014)
    for n in (1,2,3):
        worst=0
        for flags in product((0,1),repeat=n):
            sub,drop=rank_check(flags)
            print("group",flags,"sum (transfer, row)",sub,"omit",drop)
            for rep in range(100):
                N=rng.integers(2,9)
                w=rng.random(N)**4
                F=rng.random((n+1,N))**3
                L=np.array([norm_F(f,w) for f in F])
                norm=np.prod(L)*np.max(F.max(axis=1)/L)
                k=rng.integers(0,N)
                actual=weight_path(F,[w]*n,k)
                worst=max(worst,actual/norm)
                assert actual<=norm*(1+1e-11)
                ones=np.ones((n+1,N))
                unif=np.ones(N)/N
                assert abs(weight_path(ones,[unif]*n,k)-1.)<1e-11
                if n==2:
                    soft=rng.random(N)**2
                    mixed=weight_path(F,[w,soft],k)
                    best=F[drop].max()
                    for c,r in sub:
                        best*=norm_F(F[r],(w,soft)[c])
                    # The four costs in (P11) use row 2 as the missing row for O={2}.
                    if flags==(0,1):
                        best=min(best,F[2].max()*L[1]*norm_F(F[0],soft))
                    assert mixed<=best*(1+1e-11)
        print("length",n,"largest varying-weight ratio",worst,"flat case attained 1")
    print("PASS (numerical only)")

