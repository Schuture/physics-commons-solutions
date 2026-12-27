"""Exact marked deletion identities with an arbitrary hit target and signed tests."""
from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import prod

def subs(V):
    S=V
    while True:
        yield S
        if not S:return
        S=(S-1)&V
def det(M):
    if not M:return 1
    return sum((-1)**i*r[0]*det([t[1:] for t in M[:i]+M[i+1:]]) for i,r in enumerate(M))
def one(n,ee):
    V=(1<<n)-1
    X=[1<<i for i in range(n)]
    edges=[((1<<i)|(1<<j),Q(5+(k%3),4)) for k,(i,j) in enumerate(ee)]
    @cache
    def ZG(U):
        weights={S:prod(t if S&e in (0,e) else 1/t for e,t in edges if e&U==e) for S in subs(U)}
        z=sum(weights.values(),Q())
        M=[sum(w*(-1)**((S&I).bit_count()) for S,w in weights.items())/z if not (I&~U) else Q() for I in range(V+1)]
        return (z/2**U.bit_count())**2,M
    def Z(U):return ZG(U)[0]
    def G(U,a,b):return ZG(U)[1][a^b] if U&a and U&b else Q()
    @cache
    def C(U,a,b):
        return Z(U)*G(U,a,b)-sum(C(A,a,b)*Z(U^A) for A in subs(U) if A!=U and A&a and A&b)
    @cache
    def Law(U,a,b):
        if not (U&a and U&b):return {}
        val={A:C(A,a,b)*Z(U^A)/Z(U) for A in subs(U) if A&a and A&b}
        assert sum(val.values())==G(U,a,b) and min(val.values())>=0
        return {A:w for A,w in val.items() if w}
    @cache
    def hit(U,x,S):return sum(v for A,v in Law(U,x,x).items() if A&S)
    def J(x,y,a,b):
        return (G(V,x,y)*G(V,a,b)+G(V,x,a)*G(V,y,b)+G(V,x,b)*G(V,y,a)-ZG(V)[1][x^y^a^b])/2
    H=0
    for x,a,b in product(X,repeat=3):
        for S in subs(V):
            left=sum(w*(G(V,a,b)-G(V^A,a,b)) for A,w in Law(V,x,x).items() if A&S)
            right=sum(w*(hit(V,x,S)-hit(V^A,x,S)) for A,w in Law(V,a,b).items())
            assert left==right>=0
            if S in X:
                assert left<=2*G(V,x,S)*J(x,S,a,b)
            H+=1
    print(n,'vertices',H,'identities passed')
    total=0
    for i,l in product(X,repeat=2):
        def residual(a,b):
            first=G(V,i,l)*J(i,l,a,b)
            second=sum(w*(G(V,i,a)-G(V^A,i,a))*(G(V,i,b)-G(V^A,i,b)) for A,w in Law(V,l,l).items())
            val=first-second
            assert val==sum(w*(G(V,i,l)-G(V^A,i,l))*G(V^A,i,l) for A,w in Law(V,a,b).items())
            assert val==G(V,i,l)*sum(w*G(V^A,a,b) for A,w in Law(V,i,l).items())-sum(w*G(V^A,a,b) for A,w in Law(V,l,l).items() if A&i)
            return val
        R=[[residual(a,b) for b in X] for a in X]
        for S in subs(V):
            assert det([[r[j] for j in range(n) if X[j]&S] for k,r in enumerate(R) if X[k]&S])>=0
            total+=1
    print('residual identities and principal minors',total,'passed on this graph')
    # Gluing the two copies on a site. Test with four arbitrary real signs.
    u=(1,-2,3,-1,2)[:n]
    diffs=[]
    for A,B in zip([0,1,3,7],[1,3,7,15]):
        def var(S):
            # Common signed Hamiltonian on the two copies. Glue by equality.
            wt={p:prod(t if p&e in (0,e) else 1/t for e,t in edges) for p in subs(V)}
            z=y=Q()
            for p,q in product(wt,repeat=2):
                if (p^q)&S:continue
                f=sum(a*((1 if p&x else -1)-(1 if q&x else -1)) for x,a in zip(X,u))
                y+=wt[p]*wt[q]*f*f
                z+=wt[p]*wt[q]
            return y/z
        diffs.append(var(A)-var(B))
    assert min(diffs)>=0
    print('gluing two copies checked',len(diffs))
if __name__=='__main__':
    one(4,[(0,1),(1,2),(2,3),(3,0),(0,2)])
    one(5,[(0,1),(1,2),(0,2),(1,3),(3,4),(2,4),(1,4)])
