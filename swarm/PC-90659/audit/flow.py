"""Numerical checks for the quotient and deletion bounds, D2-D6."""
from loops import words,bridge_free
import numpy as np
from itertools import product
def components(n,E):
    lab=np.arange(n)
    for a,b in E:
        lab[lab==lab[b]]=lab[a]
    return lab
def mat(n,E):
    # All isolated vertices remain in the graph.
    m=np.zeros((n,len(E)))
    for j,(a,b) in enumerate(E):
        m[a,j]+=1
        m[b,j]-=1
    return m
def cycle(n,E):
    a=mat(n,E)
    U,d,V=np.linalg.svd(a)
    r=(d>1e-8).sum()
    assert r==n-1
    return V[r:].T
def check_cuts(n,E,C,deleted,threshold):
    H=[e for i,e in enumerate(E) if i not in deleted]
    label=components(n,H)
    colors=set(label)
    cuts=[sum((label[a]==c)!=(label[b]==c) for a,b in E) for c in colors]
    assert sum(cuts)<=2*len(deleted)
    if len(cuts)>1:assert min(cuts)>=threshold
    r=0 if not deleted else np.linalg.matrix_rank(C[list(deleted)],tol=1.e-8)
    c=len(colors)
    assert r==len(deleted)+1-c
    return c,2*r-len(deleted),len(H)-3*(n-c)
def check(w):
    n=len(w)//2
    E=list(zip(w,w[1:]+w[:1]))
    C=cycle(n,E)
    E0=E[:-1]
    C0=cycle(n,E0)
    # Split pair w[0] into two prescribed vertices
    u=(n,)+w[1:]
    E1=list(zip(u,u[1:]+u[:1]))
    C1=cycle(n+1,E1)
    count=0
    for flags in product((0,1),repeat=2*n):
        L={i for i,f in enumerate(flags) if f}
        c,low,high=check_cuts(n,E,C,L,4)
        assert low>=min(len(L),2)
        if 0<len(L)<2*n:
            assert high<0 or (high==0 and n==2)
            if c>=2: assert 2*high<=len(L)-2*n
            if n>=4 and len(L)<=2*n-4:assert high<=-2
        else:
            if not L: assert high==3-n
        if 2*n-1 in L:
            co,lo,ho=check_cuts(n,E0,C0,L-{2*n-1},3)
            assert co==c and lo==low-1 and ho==high
            if len(L)>1: assert lo>=1
            assert ho<=0
        cs,ls,hs=check_cuts(n+1,E1,C1,L,2)
        assert c<=cs<=c+1
        assert ls>=0 and hs<=0
        if not L:assert hs+2<=0
        count+=1
    return count
if __name__=="__main__":
    for n in range(2,5):
        total=sum(check(w) for w in words(pairs=n) if bridge_free(w))
        print("m",n,"all cuts on fused, split and open primitive graphs",total,"fused sets")
    print("PASS (numerical only)")

