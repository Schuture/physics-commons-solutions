"""Small numerical checks for pinning on infinite residue classes."""
from itertools import product, combinations
from math import exp, log, log1p
import numpy as np

def lists():
    # Realize lists of fresh points outside all earlier domains, then enlarge.
    rng=np.random.default_rng(39040)
    most=0
    for b in [1,2,3,6]:
        d=45
        for _ in range(1000):
            residues=set(rng.choice(d,b,replace=False))
            fresh=set(range(10*d))
            lst=[]
            while fresh and len(lst)<100:
                x=int(rng.choice(sorted(fresh)))
                a=x-int(rng.integers(0,d))
                c=x+int(rng.integers(0,d))
                y=x%d in residues
                t=d//4 if y else 0
                lst.append((x,a,c,max(x-t,a),min(x+t,c)))
                fresh.difference_update(range(a,c+1))
            cls=[]
            for i in reversed(range(len(lst))):
                x,a,c,_,_=lst[i]
                later=[j for j in range(i+1,len(lst))
                       if lst[j][3]<=c and lst[j][4]>=a]
                assert len(later)<=2*b
                forbid={cls[len(lst)-j-1] for j in later}
                cls.append(min(set(range(2*b+1))-forbid))
                most=max(most,cls[-1])
            cls.reverse()
            for col in set(cls):
                w=set()
                for j,(_,a,c,e,f) in enumerate(lst):
                    if cls[j]!=col: continue
                    assert w.isdisjoint(range(e,f+1))
                    w.update(range(a,c+1))
    print("enlarged fresh intervals, 4000 lists, max colors used",most+1)
    for b in range(1,10000):
        h=6*(2*b+1)
        alpha=1/(4*h)
        a=1.e-8/(b+1)
        assert 3*h*alpha<1 and 12*100*a<alpha/8
    print("fractional moment margins through b=9999 passed")

def masks():
    # In a finite volume the same set may be included in many different masks.
    n=12
    full=set(range(n))
    z=np.array(list(product([-1.,1.],repeat=n)))
    ok=np.ones(len(z),dtype=bool)
    for i,j in [(0,10),(1,12),(3,12)]:
        ok&=z[:,i:j].min(axis=1)<0
    items=[]
    owner={}
    for p,b in [(3,1),(4,2),(5,2),(8,2)]:
        for m in range(1,b+1):
            for C in combinations(range(p),m):
                B=tuple(i for i in range(n) if i%p in C)
                k=len(items)
                items.append((p,C,B))
                for r in range(1,len(B)+1):
                    for S in combinations(B,r):
                        owner.setdefault(S,k)
    # Assign log interactions to the first covering mask, then compare every mask.
    sets=list(owner)
    F=np.array([np.prod(z[:,S],axis=1) for S in sets])
    matrices=[]
    for k,(p,C,B) in enumerate(items):
        I=[j for j,S in enumerate(sets) if owner[S]==k]
        T=((z[:,B]>0) @ (2**np.arange(len(B)))).astype(int)
        jj=np.unique(T,return_index=True)[1]
        assert len(jj)==2**len(B)
        matrices.append((I,T,F[I][:,jj]/len(jj)))
    c=np.zeros(len(sets))
    for t in range(50):
        P=np.exp(c@F)*ok
        P/=P.sum()
        d=np.zeros_like(c)
        err=0.
        for I,T,G in matrices:
            m=np.bincount(T,weights=P)
            err=max(err,max(abs(m*len(m)-1)))
            d[I]=G@np.log(len(m)*m)
        if max(abs(d))<1.e-13: break
        c-=d
    assert err<1.e-11 and max(abs(c))<.1 and max(P[~ok])==0
    print("overlapping periodic masks",len(items),"interactions",len(sets),
          "steps",t,"max marginal error",f"{err:.3g}")

def estimates():
    for m in range(30):
        for h in range(30):
            for s in range(30):
                # m distinct singly covered soft pins, h hard-covered,
                # s covered by at least two soft objects alone.
                lhs=8*m+(h+s)*log1p(2*exp(8))
                assert lhs<=8*(m+2*s)+10*h+1.e-10
    for v in [-.2,-.01,-.0005,.0001,.1,.2]:
        assert abs(log1p(v)-v)<=2*v*v
    assert sum(n*exp(-15*n+6*n+n-1) for n in range(1,100))<.001
    # At fixed b the count of masks in both ranges is small on a logarithmic scale.
    for l in [500,1000,2000]: # log log W
        for b in [1,4,8]:
            c=1.e-6
            pd=c/(40*(b+1))
            pl=c/(400*(b+1))
            limit=c*l/8 # divided throughout by log W
            first=(b+1)*pd*l
            second=(pl*b+2*b*exp(-l))*(.25*l+log(2))+2*l*exp(-l)
            assert max(first,second)<limit
    print("projection, logarithm and mask-count margins passed")

lists()
masks()
estimates()
