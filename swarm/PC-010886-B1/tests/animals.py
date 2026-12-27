"""Exact tests for the double cut, FK cluster tilts and animal estimates.
Only Python's standard library. The constants in the scale argument are not inferred here.
"""
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from math import prod
from functools import lru_cache

def ladder(width):
    n=2*width
    full=(1<<n)-1
    left=3
    right=3<<(n-2)
    edges=[(j,j+1,2,5) for j in range(0,n,2)]+[(j,j+2,3,4) for j in range(n-2)]
    def bits(mask):
        return [1<<k for k in range(n) if mask>>k&1]
    def neighbors(x):
        return [j for j in range(n) if x>>j&1]
    @lru_cache(None)
    def law(allowed,wires=()):
        bonds=[e for e in edges if allowed>>e[0]&1 and allowed>>e[1]&1]
        counts=Counter()
        for assignment in product((0,1),repeat=len(bonds)):
            parts=bits(allowed)
            def wire(x):
                active=[b for b in parts if b&x]
                if active:
                    for b in active: parts.remove(b)
                    parts.append(sum(active))
            for W in wires: wire(W)
            weight=1
            for status,(a,b,p,q) in zip(assignment,bonds):
                if status: wire((1<<a)|(1<<b))
                weight*=p if status else q
            counts[tuple(sorted(parts))]+=weight*(1<<len(parts))
        return counts,sum(counts.values())
    def hit(allowed,W,A,B):
        P,Z=law(allowed,W)
        return Q(sum(p for clusters,p in P.items() if any(C&A and C&B for C in clusters)),Z)
    def corr(allowed,A,B):
        return hit(allowed,(A,B),A,B)
    def sections(i):
        return [[3<<(2*i)],[1<<(2*i),2<<(2*i)]]
    G=corr(full,left,right)
    cuts=0
    for i in range(1,width-2):
        for j in range(i+1,width-1):
            for U,V in product(sections(i),sections(j)):
                top=middle=high=Q()
                for A in U:
                    p=hit(full,(left,right),left,A)
                    q=corr(full^left,right,A)
                    top+=p*q
                    for B in V:
                        b=hit(full^left,(A,right),right,B)
                        v=corr(full^left^right,A,B)
                        assert v<=corr(full,A,B)
                        middle+=p*b*v
                        high+=p*b*corr(full,A,B)
                assert G<=top<=middle<=high
                cuts+=1
    print('width',width,'two-cut examples',cuts,'wired pair',G)
    P,Z=law(full)
    def average(f):
        return sum(p*f(part) for part,p in P.items())/Z
    masks=[3<<(2*i) for i in range(width)]
    def loads(C): return [(C&D).bit_count() for D in masks]
    for C in range(1,full+1):
        z=loads(C)
        s=sum(z)
        a=sum(x*x for x in z)
        b=sum(x**4 for x in z)
        N=sum(x>0 for x in z)
        assert a**3<=s*s*b
        assert s**4<=N**3*b
        assert s<=N+b
    def fs(x): return (x+1/x)/2
    # Sum spins directly and compare with cluster formula.
    for t in [[0,1]+[0]*(width-2), list(range(width)),[2]*width]:
        field=[Q(6,5)**v for v in t]
        def power(C):
            return prod(h**x for h,x in zip(field,loads(C)))
        R=average(lambda part:prod(fs(power(C)) for C in part))
        T=average(lambda part:max(fs(power(C)) for C in part))
        den=num=Q()
        for spins in product((0,1),repeat=n):
            weight=prod((1+Q(p,q) if spins[i]==spins[j] else Q(1)) for i,j,p,q in edges)
            den+=weight
            num+=weight*prod(field[i//2]**(2*x-1) for i,x in enumerate(spins))
        assert T<=R==num/den
    from math import factorial
    # Root averaging used with the quadratic total over clusters.
    f=lambda part:Q(sum(C.bit_count()**2 for C in part))
    for j in (2,3,4):
        assert average(lambda part:f(part)**j)<=prod(range(1,2*j,2))*average(f)**j
    assert all(Q(1,16)*k**4-Q(1,256)*k**3>0 for k in range(1,50))
    print("  cluster tilt identities, Holder, summed moments and density bounds PASS")

ladder(4)
ladder(5)

