"""Exact finite checks for directed cut lists, flows and tritter inequalities."""
from fractions import Fraction as Q
from itertools import product, permutations, combinations
from math import prod
def checkmatrix():
    def det(M):
        n=len(M)
        return sum((-1)**sum(a>b for a,b in combinations(perm,2))*prod(M[i][perm[i]] for i in range(n))
             for perm in permutations(range(n)))
    for v in product((0,1),repeat=3):
        A=[]
        for i in range(3):
            r=[Q(3,2),Q(2)][::(-1)**v[i]]
            r.insert(i,Q(0))
            A.append(r)
        T=[[Q(25,2)*int(a==b)-sum(w[a]*w[b] for w in A) for a in range(3)] for b in range(3)]
        assert all(det([r[:d] for r in T[:d]])>0 for d in (1,2,3))
    eta=Q(31,50)
    assert eta+eta**2>1 and (1-2*eta**3)**2>Q(25,2)*eta**4*(1-eta)**2
    print("8 extreme local matrices and the rational transmission test passed")
# Use the K(3,3) incidence graph. Each occupied count can go up or down
# within {0,1,2}. Fix margin 3 on both sides. All primitive changes are
# supported on the directed graph of individually allowed signs.
def test():
    configs=[p for p in product(range(3),repeat=9)
             if all(sum(p[3*i:3*i+3])==sum(p[i::3])==3 for i in range(3))]
    E=list(product(range(3),range(3,6)))
    checked=cycles=cuts=0
    for x in configs:
        adj=[[] for i in range(6)]
        for j,(a,b) in enumerate(E):
            if x[j]>0:adj[a].append(b)
            if x[j]<2:adj[b].append(a)
        def extend(P):
            for i in adj[P[-1]]:
                if i==P[0] and len(P)>2:yield P
                elif i>P[0] and i not in P:yield from extend(P+(i,))
        loops=[p for i in range(6) for p in extend((i,))]
        k=max([2]+list(map(len,loops)))
        cycles+=len(loops)
        for off in range(6):
            trees={}
            def dfs(v,P):
                W={v}
                trees[v]=(W,set(P[-k:]))
                for b in (adj[v] if off%2==0 else adj[v][::-1]):
                    if b not in trees:W.update(dfs(b,P+[v]))
                return W
            for root in range(off,off+6):
                if root%6 not in trees:dfs(root%6,[])
            for W,P in trees.values():
                cut=[i for i,(a,b) in enumerate(E) if (a in W)!=(b in W)]
                for C in loops:
                    if W.intersection(C) and set(C)-W:assert P.intersection(C)
                cuts+=1
                for y in configs:
                    edges={}
                    for j,(a,b) in enumerate(E):
                        if x[j]!=y[j]:
                            e=(a,b) if x[j]>y[j] else (b,a)
                            assert e[1] in adj[e[0]]
                            edges[e]=abs(x[j]-y[j])
                    def support(C):
                        return list(zip(C,C[1:]+C[:1]))
                    def present(C):
                        return all(edges.get(e,0) for e in support(C))
                    for C in loops:
                        while not P.intersection(C) and present(C):
                            for e in support(C):edges[e]-=1
                    for j in cut:
                        a,b=E[j]
                        assert edges.get((a,b),0)-edges.get((b,a),0)==x[j]-y[j]
                    # Compute the packing maximum independently over vertex masks.
                    disjoint={0}
                    for C in loops:
                        if present(C):
                            assert P.intersection(C)
                            z=sum(1<<v for v in C)
                            disjoint|={b|z for b in disjoint if b&z==0}
                    cover=max(b.bit_count() for b in disjoint)
                    assert sum(edges.values())<=3*cover
                    checked+=1
    print("configurations",len(configs),"cycles",cycles,"cuts",cuts,"flow checks",checked)
if __name__=='__main__':
    checkmatrix()
    test()
