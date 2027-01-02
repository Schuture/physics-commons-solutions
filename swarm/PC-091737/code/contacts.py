"""Exact independent checks for the unrestricted, tunable result in Section 17."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod

# A finite hard-core gas. Off-diagonal conflicts range from zero to one.
A = tuple(tuple(F(i,7) for i in row) for row in (
    (7, 1, 0, 3), (1, 7, 7, 5), (0, 7, 7, 2), (3, 5, 2, 7)))
L = tuple(range(len(A)))
mu = (F(1,5), F(2,9), F(3,10), F(1,6))


def subsets(T):
    for j in range(len(T)+1):
        yield from combinations(T,j)


@lru_cache(None)
def W(T):
    return prod(1-A[i][j] for i,j in combinations(T,2))


def added(T,Y):
    return W(T)*prod(1-A[i][j] for i in T for j in Y)


def activity(T):
    return prod(mu[i] for i in T)


law = {Y:activity(Y)*W(Y) for Y in subsets(L) if W(Y)}
Z = sum(law.values())


def part(X, S, select=True):
    return tuple(x for j,x in enumerate(X) if (j in S) == select)


def test(X):
    return ((2+sum((i+1)*(x+3) for i,x in enumerate(sorted(X))))**3 % 101)-50


def diff(I, Y):
    return sum((-1)**(len(I)-len(J))*test(Y+J) for J in subsets(I))


@lru_cache(None)
def score(I,Y):
    ans = F()
    for S in subsets(range(len(I))):
        J = part(I,S)
        if len(set(J)) != len(J) or not set(J)<=set(Y):
            continue
        R = part(I,S,False)
        ans += (-1)**len(R)*activity(R)*added(R,Y)
    return ans


@lru_cache(None)
def cover(U,V):
    """Exact cover probability by inclusion-exclusion of uncovered vertices."""
    ans = F()
    for left in subsets(range(len(U))):
        for right in subsets(range(len(V))):
            ans += (-1)**(len(left)+len(right))*prod(
                (1-A[u][v]) for i,u in enumerate(U) for j,v in enumerate(V)
                if i in left or j in right)
    return ans


@lru_cache(None)
def common_gas(I):
    return sum(p*added(I,Y) for Y,p in law.items())


def gram_expansion(I,J):
    ans = F()
    for left in subsets(range(len(I))):
        for right in permutations(range(len(J)),len(left)):
            if tuple(I[i] for i in left)!=tuple(J[i] for i in right):
                continue
            R = part(I,left,False)
            S = part(J,right,False)
            # Like common_gas, except all cross edges R,S are stripped.
            P = part(I,left)
            base = (common_gas(P) if not (R or S) else
                    sum(p*added(P,Y)*added(R,Y+P)*added(S,Y+P) for Y,p in law.items()))
            ans += activity(I)*activity(S)*cover(R,S)*base
    return ans


def gramchecks():
    means = grams = 0
    for k in range(4):
        words = list(combinations_with_replacement(L,k))
        for I in words:
            left = sum(p*score(I,Y)*test(Y) for Y,p in law.items())
            right = activity(I)*sum(p*added(I,Y)*diff(I,Y) for Y,p in law.items())
            assert left == right
            means += 1
            for J in words:
                direct = sum(p*score(I,Y)*score(J,Y) for Y,p in law.items())
                assert direct == gram_expansion(I,J)
                grams += 1
    print("weighted differences",means,"Gram entries",grams)


@lru_cache(None)
def witness_integral(i,Y,w):
    coeff = [F(1)]
    for v in Y:
        if v != w:
            coeff = [a-b*A[i][v] for a,b in zip(coeff+[0],[0]+coeff)]
    return A[i][w]*sum(x/(j+1) for j,x in enumerate(coeff))


def isolated_checks():
    cases = 0
    for length in range(1,5):
        pairs = tuple(combinations(range(length),2))
        for I in combinations_with_replacement(L,length):
            for Y in law:
                probabilities = [1-prod((1-A[i][j]) for j in Y) for i in I]
                assert probabilities == [sum(witness_integral(i,Y,t) for t in Y) for i in I]
                # Partition by touched set. Exact internal edges for the touched
                # set, independent background witnesses for its isolates.
                total = F()
                for touched in subsets(range(length)):
                    T, R = part(I,touched), part(I,touched,False)
                    block = added(R,Y+T)
                    if not block:
                        continue
                    inside = tuple(combinations(touched,2))
                    for E in subsets(inside):
                        val = prod(A[I[i]][I[j]] if (i,j) in E else 1-A[I[i]][I[j]] for i,j in inside)
                        singles = [v for v in touched if not any(v in e for e in E)]
                        total += block*val*prod(probabilities[v] for v in singles)
                assert total == 1
                cases += 1
    print("internal conflicts and background witnesses",cases)


@lru_cache(None)
def match(W,Y):
    if not Y:
        return 1
    i = Y[0]
    return match(W,Y[1:])+sum(W[i][j]*match(W,tuple(v for v in Y[1:] if v!=j)) for j in Y[1:])


def integrated():
    # Include zero and negative unregularized factors.
    Y = tuple(range(5))
    W0 = tuple(tuple(F((-1)**(i+j)*(2*i+3*j+2),7) for j in Y) for i in Y)
    W1 = [list(row) for row in W0]
    W1[0][1] = -1
    weights = tuple(tuple(row) for row in W1)
    E = tuple(combinations(Y,2))
    def edge(e):
        return weights[e[0]][e[1]]
    exact = {S:F() for S in subsets(Y)}
    for B in subsets(E):
        coefficient = sum((-1)**(len(B)-len(J)) for J in subsets(B)
                          if len(set(v for e in J for v in e))==2*len(J))
        S = tuple(sorted(set(v for e in B for v in e)))
        exact[S] += coefficient*prod(edge(e) if e in B else (1+edge(e)) for e in E)
    for S in subsets(Y):
        computed = sum((-1)**(len(S)-len(R))*match(weights,R)*
                       prod(1+edge(e) for e in E if not set(e)<=set(R)) for R in subsets(S))
        assert computed == exact[S]
    assert sum(exact.values()) == match(weights,Y)
    print("incidence truncation",len(exact),"subsets")


if __name__ == '__main__':
    gramchecks()
    isolated_checks()
    integrated()
