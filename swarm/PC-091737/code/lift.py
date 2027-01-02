"""Small exact checks for the spin lift and the active-position calculation."""
from fractions import Fraction as F
from itertools import combinations, permutations, product, combinations_with_replacement
from functools import cache
from math import comb, factorial, prod
import sympy as sp

# Check the lift in a sector with some unmasked repeated indices.
# Identical unit row on one distinguished site and a uniform tail.
# Work in the two-dimensional orthonormal basis headed by the distinguished site.
def check_thin_tail(L,eps,s):
    assert L>16*s*s
    # Probabilities A and 1-A on the site and the uniform tail.
    A = 1/(1+eps**2)
    b=1-A
    assert A>F(1,2)
    # First leverage round removes the large site. No second removal.
    assert b/L<F(1,16*s*s) and F(1,L)<F(1,16*s*s)
    def prob(r):
        return factorial(r)**2 * (comb(L,r)*(b/L)**r+
                                  A*comb(L,r-1)*(b/L)**(r-1))
    assert prob(1)==1
    K=s+2
    # Start with a leaf. Only the two diagonal entries are needed after masking.
    d0,d1=A,b
    for r in range(2,s+1):
        q=prob(r)/prob(r-1)
        lam=q/(100*K*K*r*r)
        d0=2*(d0+A)/(2*(d0+A)+lam)
        d1=2*(d1+b)/(2*(d1+b)+lam)
        total=factorial(r)*(b**r + r*A*b**(r-1))/prob(r)
        assert 1 < total <= 2
        weighted=factorial(r)*((b/d1)**r + r*(A/d0)*(b/d1)**(r-1))/prob(r)
        assert total <= weighted <= 4
    return s-1
print("partial masks",sum(check_thin_tail(L,F(1,den),d)
                  for L in (4096, 10**7) for den in (1+1,10**6,10**40) for d in (2,4,8,12)))

# Exact rational recursive G and the energy at each marked slice,
# including rows whose two-photon norm tends to zero.
def val(t,a):
    return sum(prod(rows[i][j] for i,j in zip(t,pi)) for pi in permutations(a))
@cache
def weight(t):
    return sum(val(t,a)**2 for a in combinations(range(n),len(t)))
@cache
def matrix(t):
    if len(t)==1:
        x=sp.Matrix(rows[t[0]])
        return x*x.T/weight(t)
    s=len(t)
    L,R=t[:-1],t[-1:]
    M=matrix(L)+matrix(R)
    # Full exception mask on this small dense example.
    M=2*n*sp.diag(*M.diagonal())
    q=weight(t)/(weight(L)*weight(R))
    lam=q/(100*6**2*s**2)
    return M*(M+lam*sp.eye(n)).inv()
def test_list(t):
    s=len(t)
    G=matrix(t)
    # All tensor entries distinct for this example. Factor columns by scaling axes.
    assert G.is_diagonal()
    count=0
    for r in range(1,s+1):
        def w(J):
            return sum(val(t,x+J)**2/prod(G[c,c] for c in x)
                  for x in permutations(set(range(n))-set(J),r))/(factorial(s)*weight(t))
        H=sum(w(J) for J in permutations(range(n),s-r))
        assert 0<H<=4
        for h in range(s-r):
            for j in permutations(range(n),h):
                assert sum(sum(w(j+(i,)+q) for q in permutations(set(range(n))-set(j)-{i},s-r-h-1))
                           for i in set(range(n))-set(j)) == sum(
                               w(j+q) for q in permutations(set(range(n))-set(j),s-r-h))
        count+=1
    return count
n=4
total=0
for den in (2,10**7):
    rows=tuple(tuple(F(1,2) if x==y else F((x+1)*(y+1),den*128) for y in range(n)) for x in range(n))
    weight.cache_clear()
    matrix.cache_clear()
    for d in range(2,5):
        for t in combinations_with_replacement(range(n),d):
            total+=test_list(t)
print("marked energies",total)

# Collect terms of D by the number of pairs not internal and unmarked.
# First sum each signed collision partition on all active slots.
# Then compare to a formula with inactive slots contracted in advance.
def permsign(pi):
    return (-1)**sum(a>b for i,a in enumerate(pi) for b in pi[i+1:])
def edges(groups):
    sizes=tuple(map(len,groups))
    l=sum(sizes)
    part=tuple(i for i,s in enumerate(sizes) for _ in range(s))
    fs=prod(map(factorial,sizes))
    total=[F(0)]*(l+1)
    small=[F(0)]*(l+1)
    positions=range(l)
    @cache
    def T(a):
        out=F(1)
        for j,t in enumerate(groups):
            X=tuple(a[i] for i in positions if part[i]==j)
            if len(set(X))<len(X):
                return F(0)
            out*=val(t,X)
        return out
    @cache
    def reduced(j,A,B):
        t=groups[j]
        r=len(A)
        if len(set(A))<r or len(set(B))<r:
            return F(0)
        return sum(val(t,A+J)*val(t,B+J) for J in
                   permutations(set(range(n))-set(A)-set(B),len(t)-r))
    for pi in permutations(positions):
        for tie in permutations(positions):
            marked=[j for j in positions if part[j]!=part[pi[j]] or tie[j]!=j]
            h=len(marked)
            for a in product(range(n),repeat=l):
                if any(a[j]!=a[tie[j]] for j in positions):
                    continue
                b=tuple(a[pi.index(j)] for j in positions)
                total[h]+=permsign(tie)*T(a)*T(b)
            for x in product(range(n),repeat=h):
                a=dict(zip(marked,x))
                if any(a[j]!=a[tie[j]] for j in marked):
                    continue
                b={pi[j]:a[j] for j in marked}
                small[h]+=permsign(tie)*prod(reduced(j,
                        tuple(a[i] for i in sorted(a) if part[i]==j),
                        tuple(b[i] for i in sorted(b) if part[i]==j))
                        for j in range(len(sizes)))
    assert total==small
    den=fs**2*prod(weight(t) for t in groups)
    assert total[0]==den
    assert sum(small)==fs**2*weight(sum(groups,()))
    return len(total),sum(v!=0 for v in total)
data=[edges(groups) for groups in [((0,1),(2,)),((0,0),(1,)),((0,1),(2,3)),
                   ((1,2,2),(3,)),((2,),(2,),(0,1))]]
print("active-order checks",sum(a for a,b in data),"nonzero",sum(b for a,b in data))
