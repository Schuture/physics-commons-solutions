"""Exact checks of §35. Gaussian integers, no random draws."""
from itertools import product,permutations,combinations
from math import factorial,prod
from collections import defaultdict
from functools import cache
from sympy import QQ_I,Matrix,I,eye,kronecker_product,Rational,zeros
G=QQ_I
one,zero=G(1),G(0)
def fact(v):
    return prod(factorial(a) for a in v)
@cache
def occ(r,d):
    return tuple(x for x in product(range(d+1),repeat=r) if sum(x)==d)
def repeated(v):
    return tuple(i for i,b in enumerate(v) for _ in range(b))
def perm(U):
    # Laplace on rows, permanent of a matrix stored as tuples.
    @cache
    def sub(S):
        if not S:return one
        return sum((U[len(U)-len(S)][i]*sub(S[:j]+S[j+1:]) for j,i in enumerate(S)),zero)
    return sub(tuple(range(len(U))))
def test(r,p):
    n=r+p
    T=[[G((a*13+b*5+a*b)%7-3,(a+b*3+a*a*b)%5-2) for b in range(n)] for a in range(n)]
    U=[[x+int(a==b) for b,x in enumerate(row)] for a,row in enumerate(T)]
    p0=perm([q[r:] for q in U[r:]])
    assert p0
    # Direct expansion of the second-quantized full matrix, with p single ordinary inputs.
    rows=[tuple([*repeated(x),*range(r,n)]) for x in occ(r,r)]
    original={(a,b):perm([[U[i][j] for j in J] for i in I0]) for a,I0 in zip(occ(r,r),rows) for b,J in zip(occ(r,r),rows)}
    # Independently expand a polynomial in s and two sets of r variables.
    z=(0,)*r
    def plus(x,i):
        return tuple(b+int(k==i) for k,b in enumerate(x))
    def extend(poly,constant,coeffs):
        result=defaultdict(lambda:zero)
        for (x,y),c in poly.items():
            result[x,y]+=c*constant
            for a,b in product(range(r),repeat=2):
                result[plus(x,a),plus(y,b)]+=c*coeffs[a][b]
        return {k:v for k,v in result.items() if v}
    kernels=defaultdict(lambda:zero)
    for perm0 in permutations(range(r,n)):
        h={(z,z):one}
        for a,b in enumerate(perm0,r):
            R=[[T[i][b]*T[a][j] for j in range(r)] for i in range(r)]
            h=extend(h,U[a][b],R)
        for (x,y),c in h.items():
            assert sum(x)==sum(y)
            kernels[x,y]+=c/factorial(sum(x))
    assert kernels[z,z]==p0
    k=dict(kernels)
    for j in range(1,r+1):
        k=extend(k,zero,T)
        k={q:c/j for q,c in k.items() if sum(q[0])<=r}
        for q,c in k.items(): kernels[q]+=c
    for (a,b),expected in original.items():
        v=zero
        for (x,y),c in kernels.items():
            u=tuple(i-j for i,j in zip(a,x))
            if min(u)<0 or u!=tuple(i-j for i,j in zip(b,y)): continue
            v+=c*fact(a)*fact(b)/fact(u)
        assert v==expected
    # Also check the bound on the sum of moments using exact squared inequalities.
    for j in range(r+1):
        assert sum(factorial(j)//fact(x) for x in occ(r,j))==r**j
    return len(original)
def block():
    # Orthonormal bases with rational and imaginary entries, rescaled by 1/sqrt(2).
    u=[Matrix([1,0]),Matrix([0,1]),Matrix([3*I,4])/5,Matrix([4,3*I])/5]
    A=[x*x.H/2 for x in u]
    C=Matrix.vstack(*(Matrix.hstack(*(y*x for y in A)) for x in A))
    assert C==C.H
    assert sum((x*x for x in A),zeros(2))==eye(2)/2
    aa=sum((kronecker_product(x,x) for x in A),zeros(4))
    # The Kronecker bound controls the directional fourth moment.
    bound=Rational(1,2)
    assert (bound*eye(4)-aa).is_positive_semidefinite
    assert (bound*eye(8)/2-C*C).is_positive_semidefinite
    checks=0
    for j in range(4):
        f={x:Matrix([i+2*I,2+i*i*I]) for i,x in enumerate(occ(4,j))}
        g=defaultdict(lambda:zeros(2,1))
        moves=defaultdict(lambda:zeros(8,1))
        for x,y in f.items():
            for i in range(4):
                z=list(x)
                z[i]+=1
                g[tuple(z)]+=A[i]*y
                if x[i]:
                    z[i]-=2
                    moves[tuple(z)][2*i:2*i+2,:]+=x[i]*y
        energy=lambda f:sum(fact(x)*(y.H*y)[0] for x,y in f.items())
        assert (energy(g)-energy(f)/2-sum(fact(x)*(y.H*C*y)[0] for x,y in moves.items())).expand()==0
        assert (energy(moves)-j*energy(f)).expand()==0
        checks+=len(g)
    return checks
if __name__=='__main__':
    print('source entries',sum(test(r,p) for r in range(1,4) for p in (1,2,3)))
    print('raised Hermite coefficients',block())
