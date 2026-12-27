"""Disagreement color, FK on that color, disjoint crossings and visits.
Finite tests, entirely rational arithmetic.
"""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import product
from math import prod
from functools import cache

def sets(S):
    A=S
    while True:
        yield A
        if not A: break
        A=(A-1)&S

def run(n,edges,B,P):
    V=(1<<n)-1
    bits=tuple(1<<i for i in range(n))
    bonds=[(2**i+2**j,Q(3+(i+3*j)%3,2)) for i,j in edges]
    interior=sum(2**i for i in B)
    shell=0
    for e,t in bonds:
        if e&interior:shell|=e&~interior
    P=sum(2**i for i in P)
    assert not P&shell and P&interior==P
    @cache
    def law(U,j=1):
        rows=[]
        for A in sets(U):
            w=prod((t if A&e in (0,e) else 1/t)**j for e,t in bonds if e&U==e)
            rows.append((A,w))
        return rows
    @cache
    def Z(U,j=1):return Q(sum(w for A,w in law(U,j)),1<<U.bit_count())
    @cache
    def M(U,l):
        if U&l!=l:return Q()
        return sum(w*(-1)**((l&~A).bit_count()) for A,w in law(U))/(Z(U)*(1<<U.bit_count()))
    @cache
    def G(U,x,y):
        return M(U,x^y) if x&U and y&U else Q()
    @cache
    def conn(U,x,y):
        return Z(U)**2*G(U,x,y)-sum(conn(S,x,y)*Z(U^S)**2 for S in sets(U)
                          if S!=U and S&(x|y)==(x|y))
    @cache
    def lawC(x,y):
        res={S:conn(S,x,y)*Z(V^S)**2/Z(V)**2 for S in sets(V) if S&(x|y)==(x|y)}
        assert min(res.values())>=0 and sum(res.values())==G(V,x,y)
        return res
    @cache
    def masses(U):
        return Z(U)**2-sum(masses(S)*Z(U^S)**2 for S in sets(U)
                           if S!=U and S&(U&-U))
    # Check the one-visit tilt. Given z in the marked component, w has
    # probability at least the corresponding one in the xz,empty experiment.
    for x,y,z,w in product(bits,repeat=4):
        lhs=sum(q for U,q in lawC(x,y).items() if U&(z|w)==z|w)
        assert lhs>=G(V,z,y)*G(V,x,w)*G(V,w,z)
    # Gluing and the exact vacuum-component mass.
    glue=0
    for S in sets(V):
        if not S:continue
        assert masses(S)==conn(S,S&-S,S&-S)
        for D in sets(V^S):
            for e,t in bonds:
                if e&S and e&D:
                    # Use any positive even count on the inserted bond in
                    # the first current, weight cosh K - 1.
                    assert masses(S|D)>=( (t+1/t)/2-1)*masses(S)*masses(D)
                    assert Z(V^S^D)*Z(V)>=Z(V^S)*Z(V^D)
                    glue+=1
    def components(T,o):
        C={x:x for x in bits if x&T}
        for j,(e,t) in enumerate(bonds):
            if o>>j&1:
                x=e&-e;y=e^x
                U=C[x]|C[y]
                for z in C:
                    if U&z:C[z]=U
        return C
    group=defaultdict(lambda:[Q(0),Q(0),Q(0)])
    keep=defaultdict(Q)
    Mopen=sum(1<<i for i,(e,t) in enumerate(bonds) if not e&interior)
    z=P&-P
    total=Q(0)
    for T in sets(V):
        den=Z(V^T,2)/(2**n*Z(V)**2)
        U=sum(1<<i for i,(e,t) in enumerate(bonds) if T&e==e)
        for o in sets(U):
            C=components(T,o)
            m=den*Q(2**len(set(C.values())),2**T.bit_count())*prod(
                (t*t-1/(t*t) if (o>>i)&1 else 1/(t*t))
                for i,(e,t) in enumerate(bonds) if T&e==e)
            total+=m
            k=(T&~interior,o&Mopen)
            g=group[k]
            g[0]+=m
            g[1]+=m*any(C[x]&shell for x in C if x&P)
            g[2]+=m*bool(C.get(z,0)&shell)
            for a in C:
                for b in C:
                    if C[a]&b:keep[a,b,C[a]]+=2*m
    assert total==1
    # Ordinary Ising pair of two separately wired sets.
    def wire(D):
        s=t=Q()
        for A,u in law(V):
            if A&D not in (0,D) or A&shell not in (0,shell):continue
            t+=u
            s+=u*(1 if A&(shell|D) in (0,shell|D) else -1)
        return s/t
    h=wire(P);m=wire(z)
    for k,(tot,q,r) in group.items():
        assert q<=tot*2*h/(1+h*h)
        assert r<=tot*m
    # Marked component inclusion for arbitrary sets via the upward closure.
    indices=0
    for a,b in product(bits,repeat=2):
        hist={U:w for (x,y,U),w in keep.items() if x==a and y==b}
        assert sum(hist.values())==G(V,a,b)
        for D in sets(V):
            assert sum(w for S,w in lawC(a,b).items() if S&D==D)<=sum(
                          w for S,w in hist.items() if S&D==D)
            indices+=1
    # Separate exploration, not required for DC1-DC12. Check the
    # conjectured disjoint splitting of simultaneous visits.
    @cache
    def mark(x,y,S):
        return sum(q for U,q in lawC(x,y).items() if U&S==S)
    gain=0
    for x,y,z in product(bits,repeat=3):
        for S in sets(V):
            assert mark(x,y,S|z)<=sum(mark(x,z,A)*mark(z,y,S^A) for A in sets(S))
            gain+=1
    print('disjoint splitting (conjecture), cases',gain,'PASS')
    # Product of two independent spin samples: moments of the overlap sum
    # versus sums of squared component volumes for all subsets.
    def square(U):
        s=Q()
        for C in sets(V):
            if C:s+=masses(C)*(Z(V^C)/Z(V))**2*(C&U).bit_count()**2
        return s
    for U in sets(V):
        assert square(U)==sum(G(V,x,y)**2 for x,y in product(bits,repeat=2) if x&U and y&U)
    print('n',n,'exterior events',len(group),'visits',n**4,'color checks',indices,'gluing',glue,
          'wired bounds',2*h/(1+h*h),m,'PASS')

run(5,[(0,1),(1,2),(2,3),(3,4),(0,3),(1,4)],[1,2,3],[1,2])
run(6,[(i,i+1) for i in range(5)]+[(0,5),(1,4)],[1,2,3,4],[1,3])

