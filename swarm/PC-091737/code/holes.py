"""Channel on squarefree occupations via environment sums versus hole marginals."""
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict


def subsets(U, r=None):
    return [frozenset(x) for k in (range(len(U)+1) if r is None else (r,)) for x in combinations(U,k)]


def dilation(N,I,J,t):
    P, Q = N-I, N-J
    D = defaultdict(F)
    for lost in subsets(P&Q):
        D[(P-lost,Q-lost)] += (1-t)**len(lost)*t**(len(P)-len(lost))
    return D


def expansion(N,I,J,t):
    D = defaultdict(F)
    for H in subsets(I&J):
        X,Y = I-H,J-H
        # Sum B_Y^+ B_X^- acting on all Bernoulli occupations.
        for L in subsets(N):
            if X<=L and not (L-X)&Y:
                D[((L-X)|Y,L)] += (-1)**len(X&Y)*t**len(L)*(1-t)**(len(N)-len(L)-len(I))
    return D


def check():
    count=entries=0
    for n in range(1,7):
        N = frozenset(range(n))
        for k in range(1,n+1):
            for I in subsets(N,k):
                for J in subsets(N,k):
                    for t in [F(1,7),F(3,5)]:
                        D=dilation(N,I,J,t)
                        E=expansion(N,I,J,t)
                        for u in D.keys()|E.keys():
                            assert D[u]==E[u]
                            entries+=1
                        count+=1
    print("hole loss:", count, "matrix units at specified transmissions,", entries, "entries")


if __name__=="__main__":
    check()
