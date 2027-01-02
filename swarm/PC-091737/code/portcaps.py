"""Exact verification of the spectator decomposition, including repeated ports."""
from itertools import combinations, combinations_with_replacement,permutations,product
from collections import Counter
from functools import lru_cache
from math import factorial,prod
from fractions import Fraction as Q
from sympy import QQ_I as G
one,zero,i=G(1),G(0),G(0,1)
def bar(z):
    return G(z.x,-z.y)

def norm(I):
    return prod(map(factorial,Counter(I).values()))

def sublists(I):
    c=Counter(I)
    for part in product(*(range(n+1) for n in c.values())):
        yield tuple(u for u,r in zip(c,part) for _ in range(r))

def remove(X,w):
    return tuple(sorted((Counter(X)-Counter(w)).elements()))

def test(U,r):
    m=len(U)
    for a,b in product(range(m),repeat=2):
        assert sum(bar(U[j][a])*U[j][b] for j in range(m))==G(int(a==b))
    @lru_cache(None)
    def amp(I,X):
        # coefficient in the creation polynomial for a list of input photons I
        if len(I)==0:return one
        return sum((U[j][I[-1]]*amp(I[:-1],remove(X,(j,))) for j in set(X)),zero)

    def signed(I):
        c=Counter(I)
        return prod(-1 if a>=r else 1 for a in I)*prod(
            sum((-1)**sum(p[u]>p[v] for u,v in combinations(range(q),2))
                for p in permutations(range(q)) if all(p[a]!=a for a in range(q)))
            for a,q in c.items() if a<r)
    def rowsets(b):
        return list(combinations_with_replacement(range(m),b))

    @lru_cache(None)
    def correction(X,Y):
        return sum((signed(I)*amp(I,X)*bar(amp(I,Y))/norm(I) for I in rowsets(len(X))),zero)

    checks=diag=0
    s=one/11
    for b in range(5):
        for X,Y in product(rowsets(b),repeat=2):
            exact=sum((amp(I,X)*bar(amp(I,Y)) for I in combinations(range(r),b)),zero)
            lift=zero
            for w in sublists(X):
                if Counter(w)<=Counter(Y):
                    lift+=correction(remove(X,w),remove(Y,w))/norm(w)
            assert lift==exact
            checks+=1
    # Port marginal computed by all final counts vs vacuum restriction and insertions.
    # Standard monomial coordinates. The unobserved frame covariance is s U^*R U.
    for nr in range(m+1):
        for A in combinations(range(m),nr):
            F=[a for a in range(m) if a not in A]
            K=[[s*sum((bar(U[j][a])*U[j][b] for j in F),zero) for b in range(r)] for a in range(r)]
            @lru_cache(None)
            def per(S,T):
                if not S:return one
                return sum((K[S[0]][t]*per(S[1:],remove(T,(t,))) for t in T),zero)
            for l in range(r+1):
                for Z in combinations_with_replacement(A,l):
                    exact=insert=zero
                    for b in range(l,r+1):
                        for I in combinations(range(r),b):
                            for Y in combinations_with_replacement(F,b-l):
                                X=tuple(sorted(Y+Z))
                                exact+=s**b*norm(X)*amp(I,X)*bar(amp(I,X))
                            for S,T in product(combinations(I,b-l),repeat=2):
                                insert+=s**l*norm(Z)*bar(amp(remove(I,S),Z))*per(S,T)*amp(remove(I,T),Z)
                    assert insert==exact
                    diag+=1
    return checks,diag

if __name__=='__main__':
    U=[[i**(k*a)/2 for a in range(4)] for k in range(4)]
    v=[one,i,2+i,2-i]
    R=[[G(int(j==a))-2*v[j]*bar(v[a])/sum(x*bar(x) for x in v) for a in range(4)] for j in range(4)]
    print("lift entries and marginal insertions")
    for M,r in [(U,4),(R,3)]:
        print(*test(M,r))
