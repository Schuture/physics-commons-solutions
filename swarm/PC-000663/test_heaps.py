"""Finite checks for projecting all sparse marginals at once."""
import numpy as np
from itertools import product,combinations
import math
from functools import lru_cache

rng=np.random.default_rng(221002)
def orientation():
    count=0
    worst=0
    for n in range(2,6):
        E=list(combinations(range(n),2))
        for mask in range(1<<len(E)):
            edges=[e for j,e in enumerate(E) if mask>>j&1]
            lap=np.zeros((n,n))
            for x,y in edges:
                lap[x,y]-=1; lap[y,x]-=1
                lap[x,x]+=1;lap[y,y]+=1
            tau=round(np.linalg.det(lap[:-1,:-1]))
            if not tau:
                continue
            # Distinct orientations from linear extensions
            from itertools import permutations
            a=len({tuple(p[x]<p[y] for x,y in edges) for p in permutations(range(n))})
            assert a<=2**(n-1)*tau
            worst=max(worst, a/(2**(n-1)*tau))
            count+=1
    print("connected graphs",count,"max orientation ratio to tree bound",worst)

def heaps():
    # Noncommuting tensor factors with the required disjoint commutations
    supp=[(0,1),(1,2),(2,3),(0,),(3,)]
    B=[]
    w=[]
    for s in supp:
        a=1
        for i in range(4):
            a=np.kron(a,rng.normal(size=(2,2)) if i in s else np.eye(2))
        b=a/(40*np.linalg.norm(a,np.inf));B.append(b)
        w.append(np.linalg.norm(b,np.inf))
    base=np.eye(16)
    P=[np.zeros_like(base) for _ in range(7)]
    occ=0
    for mask in range(1<<len(B)):
        a=base;used=set()
        for i,s in enumerate(supp):
            if mask>>i&1:
                if set(s)&used: break
                used.update(s)
                a=a@B[i]
        else:
            P[mask.bit_count() if hasattr(mask,'bit_count') else bin(mask).count('1')]+=a
            occ+=1
    Q=[base]
    # Canonical representative via tuple of words observed at each site.
    for k in range(1,7):
        known=set()
        y=np.zeros_like(base)
        for word in product(range(len(B)),repeat=k):
            key=tuple(tuple(j for j in word if i in supp[j]) for i in range(4))
            if key in known: continue
            known.add(key)
            a=base
            for j in word:
                a=a@(-B[j])
            y+=a
        Q.append(y)
        err=np.linalg.norm(sum(P[j]@Q[k-j] for j in range(k+1)),np.inf)
        assert err<1.e-12
    bound=max(sum(w[i]*math.exp(1.1*len(s)) for i,s in enumerate(supp) if j in s) for j in range(4))
    print("disjoint terms",occ,"heaps order 6",len(known),"last residual",f"{err:.3g}","one-site weighted bound",round(bound,5))

def marginal():
    # Binary product cube. Conditions of lengths 5 and 6 with overlapping events
    n=12
    N=1<<n
    def indices(m): return [j for j in range(n) if m&(1<<j)]
    def interval(i,k): return ((1<<k)-1)<<i
    @lru_cache(None)
    def chi(j):
        if j==0: return np.ones(N)
        x=j & (-j)
        return chi(j-x)*np.where(np.arange(N)&x,-1.,1.)
    def ok(m):
        return not (m & (m<<1))
    fam=[j for j in range(N) if ok(j)]
    R=np.column_stack([chi(j) for j in fam])
    def bad(i,k,bits):
        return ((np.arange(N)>>i)&((1<<k)-1))==bits
    hits=[bad(i,5,0 if i%2==0 else 31) for i in range(n-4)]
    hits+= [bad(4,6,0b001110),bad(3,6,0b111001)]
    good=~np.logical_or.reduce(hits)
    T=R.T@(good[:,None]*R)/N
    h=R@np.linalg.solve(T,np.eye(len(fam))[:,0])
    p=good*h
    err=max(abs(R.T@p/N-np.eye(len(fam))[:,0]))
    assert err<1.e-12 and h.min()>0 and p[~good].max()==0
    print("binary cube size",N,"sparse rank",len(fam),"bad fraction",round(1-good.mean(),5),
          "marginal error",f"{err:.4g}","min multiplier",round(min(h),6))
    # local projection identity, and its factorization for remote operators
    def project(y,mask):
        F=np.column_stack([chi(j) for j in fam if j&mask==j])
        x=np.zeros(N)
        outside=interval(0,n)^mask
        # direct sum over boundary values
        vals=np.arange(N)&outside
        for v in np.unique(vals):
            ix=np.where(vals==v)[0]
            z=F[ix]
            x[ix]=z@(z.T@y[ix])/len(ix)
        return x
    f=R@rng.normal(size=len(fam))
    m1,m2=interval(0,6),interval(6,6)
    A=hits[0]; B=hits[7]
    p1=project(f*A,m1)
    p2=project(f*B,m2)
    q=project(p1*B,m2)
    z=R@(R.T@(A*B*f))/N
    err=max(max(abs(project(p2*A,m1)-q)),max(abs(q-z)),max(abs(p1-R@(R.T@(f*A))/N)))
    assert err<1.e-11
    print("localized projection and commutation error",f"{err:.3g}")
    # inspect a deliberately impossible set of marginal constraints
    h=~((np.arange(N)&5)==5)
    T=R.T@(h[:,None]*R)/N
    assert np.linalg.eigvalsh(T)[0]<1.e-10
    print("sparse forbidden cylinder gives singular compression as expected")

if __name__=='__main__':
    orientation()
    heaps()
    marginal()
