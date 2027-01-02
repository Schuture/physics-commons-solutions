"""Check cyclic joining with repeated constraints and logarithmic polarization."""
import itertools as it
import math
from functools import lru_cache
import numpy as np
import sympy as s


def tree(n, E):
    marked = {0}
    for _ in range(n-1):
        marked |= {i for e in E if marked.intersection(e) for i in e}
    return len(marked) == n


def check_tours():
    rng = np.random.default_rng(479)
    N = 2
    k = 4
    mats = rng.integers(-3,4,size=(k,N,N))
    diag = rng.integers(-4,5,size=(k,N))
    signs = list(it.product([-1,1],repeat=N))
    cases = 0
    # Contiguous cycles on k slots, all trees, all choices of attachment slots
    for mask in range(1<<(k-1)):
        cuts = [0]+[i for i in range(1,k) if mask & (1<<(i-1))]+[k]
        cycles = [list(range(i,j)) for i,j in zip(cuts,cuts[1:])]
        t = len(cycles)
        succ = {a:b for c in cycles for a,b in zip(c,c[1:]+c[:1])}
        for E in it.combinations(it.combinations(range(t),2),t-1):
            if not tree(t,E):
                continue
            options = [it.product(cycles[a],cycles[b]) for a,b in E]
            for labels in it.product(*options):
                # D at vertex j, M_j on the edge entering j
                direct = 0
                for X in it.product(range(N), repeat=k):
                    if all(X[i]==X[j] for i,j in labels):
                        direct += math.prod(int(diag[j,X[j]])*int(mats[j,X[i],X[j]]) for i,j in succ.items())
                new = succ.copy()
                for i,j in labels:
                    new[i],new[j]=new[j],new[i]
                order = [0]
                while new[order[-1]]:
                    order.append(new[order[-1]])
                assert len(order)==k
                got = 0
                for row in it.product(signs,repeat=t-1):
                    d = diag.copy()
                    for (i,j),sig in zip(labels,row):
                        d[i]*=sig
                        d[j]*=sig
                    P = np.eye(N,dtype=np.int64)
                    for i in order:
                        j = new[i]
                        P = (P @ mats[j])*d[j]
                    got += int(np.trace(P))
                assert got == direct*len(signs)**(t-1)
                cases += 1
    print("cycle merging with independent signs:",cases)


def polarized():
    # Each direction is an output row. Split a rational complex unitary's
    # first row to allow a nontrivial parallel pair.
    a,b = s.Rational(3,5),s.Rational(4,5)
    J=s.I
    U=s.Matrix([[a,J*b,0],[J*b,a,0],[0,0,1]])*s.Matrix([[1,0,0],[0,b,a],[0,-a,b]])
    V=s.Matrix.vstack(a*U[0,:],b*U[0,:],U[1:,:])
    h=[(V[i,:]*V[i,:].H)[0,0] for i in range(4)]
    P=[V[i,:].H*V[i,:]/h[i] for i in range(4)]
    z=s.symbols("x:4")
    # Derive logarithm of the EGF of factorial moments via set partitions,
    # using direct squarefree matrix products as an independent comparator.
    def per(M):
        return sum(math.prod(M[i,j] for i,j in enumerate(p)) for p in it.permutations(range(M.rows)))
    @lru_cache(None)
    def moment(tup):
        v = sum(per(V[list(tup),S])*s.conjugate(per(V[list(tup),S]))
                for S in it.combinations(range(3),len(tup)))
        return s.expand(v/math.prod(h[i] for i in tup))
    @lru_cache(None)
    def cumul(tup):
        ret = moment(tup)
        for m in range(len(tup)-1):
            for subset in it.combinations(range(1,len(tup)),m):
                ret -= cumul((tup[0],)+tuple(tup[j] for j in subset))*moment(
                        tuple(tup[j] for j in range(1,len(tup)) if j not in subset))
        return ret
    X = s.expand(per(s.eye(3)+sum((z[i]*P[i] for i in range(4)),s.zeros(3)))-1)
    pol = s.Poly(sum((-1)**(d-1)*X**d/d for d in range(1,5)),*z)
    for r in [3,4]:
        tests = 0
        for tup in it.combinations_with_replacement(range(4),r):
            powers = [tup.count(j) for j in range(4)]
            assert cumul(tup)==pol.nth(*powers)*math.prod(math.factorial(j) for j in powers)
            tests += 1
        print("polarization at degree",r,"passed for",tests,"symmetric entries")


if __name__ == '__main__':
    check_tours()
    polarized()
