"""Exact checks of the finite FK operations in the susceptibility argument.

Python 3 standard library. Edges carry the FK weight exp(2K)-1. Cluster masks
allow conditioning on an entire component, including its vacant cut.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod


def run(n, edges, targets):
    vertices = (1 << n)-1
    def sites(S):
        return [u for u in range(n) if S>>u & 1]

    @lru_cache(None)
    def partitions(V):
        # Map ordered component memberships to probabilities, use zero when deleted.
        bonds = [(u, v, p, q) for u, v, p, q in edges if (V>>u)&(V>>v)&1]
        out = Counter()
        for mask in range(1 << len(bonds)):
            C = [V & (1 << i) for i in range(n)]
            w = 1
            for k, (i, j, p, q) in enumerate(bonds):
                if mask>>k & 1:
                    w *= p
                    S = C[i] | C[j]
                    for r in sites(S):
                        C[r] = S
                else:
                    w *= q
            out[tuple(C)] += w * 2**len(set(C)-{0})
        z = sum(out.values())
        return {cs:Q(w,z) for cs,w in out.items()}

    @lru_cache(None)
    def cluster(V,x):
        if not V>>x & 1:
            return {}
        d = Counter()
        for cs,p in partitions(V).items():
            d[cs[x]] += p
        return d

    @lru_cache(None)
    def reach(V,x,P):
        return sum((p for C,p in cluster(V,x).items() if C&P),Q())

    def g(x,y):
        return reach(vertices,x,1<<y)

    @lru_cache(None)
    def pinned(V,P):
        # Conditional law given all signs plus on P.
        A = sites(P & V)
        z = Q()
        m = [Q()]*n
        R = [[Q()]*n for _ in range(n)]
        for cs,p in partitions(V).items():
            w = p/2**len({cs[x] for x in A})
            z += w
            for x in sites(V):
                if cs[x]&P:
                    m[x] += w
                for y in sites(V):
                    if cs[x]==cs[y] or cs[x]&P and cs[y]&P:
                        R[x][y] += w
        return [v/z for v in m],[[v/z for v in row] for row in R]

    # Ordered pair of disjoint clusters as obtained by the two possible
    # exploration orders. Includes freely disconnected residual regions.
    V = vertices
    pairs = 0
    for i in sites(V):
        for C,p in cluster(V,i).items():
            for y in sites(V^C):
                for D,q in cluster(V^C,y).items():
                    assert p*q==cluster(V,y)[D]*cluster(V^D,i)[C]
                    pairs += 1
    print("FK vertices",n,"edges",len(edges),"disjoint exchanges",pairs)
    triples = joints = 0
    largest = Q()
    largest_upper = Q()
    for P in targets:
        m,R = pinned(V,P)
        u = [reach(V,x,P) for x in sites(V)]
        for x in sites(V):
            assert u[x] <= m[x]
            for a in sites(V):
                single = sum(p for C,p in cluster(V,x).items() if C&P and C>>a & 1)
                three = g(x,a)*u[x]*u[a]
                assert single**2 <= 4*three
                if three:
                    largest = max(largest, single**2/three)
                triples += 1
                two = sum(p*reach(V^C,a,P) for C,p in cluster(V,x).items() if C&P)
                assert two <= u[x]*u[a]
                assert two <= R[x][a]-g(x,a) <= m[x]*m[a]
                joints += 1
        # Sum version used with nonconstant row weights. L^2 Schur test.
        b = max(sum(g(i,j) for j in sites(V)) for i in sites(V))
        for z in sites(P):
            h = [g(i,z) for i in sites(V)]
            lh = sum(h[i]*p*C.bit_count() for i in sites(V)
                     for C,p in cluster(V,i).items() if C&P)
            rh2 = 4*b*sum(t*t for t in h)*sum(u)**2
            assert lh*lh <= rh2
            if rh2:
                largest_upper = max(largest_upper,lh*lh/rh2)
        # Second moment lower estimate of free hitting by site count.
        for x in sites(V):
            t1 = sum(g(x,a) for a in sites(P))
            t2 = sum(p*(C&P).bit_count()**2 for C,p in cluster(V,x).items())
            assert t1*t1 <= t2*u[x]
    print("LMX triples",triples,"largest squared ratio excluding 2",largest)
    print("wiring joint bounds",joints,"Schur maximum squared fraction",largest_upper)

    # The separator cut must use F on the near side and F-C on the far side.
    # C need not have positive probability in the independent copy used in the cut.
    def expand(B):
        return B | sum(1<<x for x in sites(V^B)
                       if any((x==i and B>>j&1) or (x==j and B>>i&1)
                              for i,j,_,_ in edges))
    ct=ties=0
    worst=Q()
    for i in sites(V):
        for C in cluster(V,i):
            if C.bit_count() > 5:
                continue
            D=C
            for step in range(2):
                T=expand(D)^D
                if not T:
                    break
                for y in sites(V^(D|T)):
                    for chunks in ([T], [1<<z for z in sites(T)],
                                   [p for p in (T & 0x555555,T & 0xAAAAAA) if p]):
                        rhs=sum(reach(V,i,P)*pinned(V^C,P)[0][y] for P in chunks)
                        assert g(i,y)<=rhs
                        ties+=g(i,y)==rhs
                        if rhs:
                            worst=max(worst,g(i,y)/rhs)
                        ct+=1
                D |= T
    print("cuts",ct,"ties",ties,"max fraction",worst)


if __name__ == "__main__":
    run(7,[(i,i+1,(i%3)+1,2) for i in range(6)],list(range(1,128)))
    run(8,[(i,i+1,i+2,4) for i in [0,1,2,4,5,6]]+
        [(i,i+4,3,5-i) for i in range(4)],[1,2,6,17,24,54,85,90,170,204,255])
    run(8,[(i,i^(1<<a),1+i%2,2+a) for i,a in product(range(8),range(3))
            if not i>>a & 1],[1,3,5,7,15,24,90,150,170,255])

