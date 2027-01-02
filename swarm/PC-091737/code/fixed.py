"""Exact checks of Fourier extremizers and pair survival formula.
The comparison of matrix operator norms at the end is numerical only.
"""
from itertools import product, combinations, combinations_with_replacement
from math import comb, prod, sqrt
import sympy as sp
import numpy as np

def ideals():
    Z = sp.symbols('Z:3')
    w=(-1+sp.I*sp.sqrt(3))/2
    tests=0
    for d in (2,3):
        for weights in ([(1,-1)] if d==2 else [(1,0,-1),(0,1,-1)]):
            # Omit common overall normalization d^(-k/2) on both sides.
            U=sp.Matrix(d,d,lambda i,j: sp.expand((w if d==3 else -1)**(i*j)))
            A=(U.conjugate().T*sp.diag(*weights)*U/d).applyfunc(sp.expand)
            L=list(U.T*sp.Matrix(Z[:d]))
            for bits in product([0,1],repeat=d):
                k=sum(bits)
                wave=sp.Poly(prod(L[i] for i,b in enumerate(bits) if b),*Z[:d])
                rhs=0
                for i,j in product(range(d),repeat=2):
                    if bits[i] and i!=j:
                        bits2=list(bits)
                        bits2[i]-=1
                        bits2[j]+=1
                        # A repeated creation has a second sqrt(2) denominator
                        # from the norm of the raw monomial.
                        rhs+=A[j,i]*prod(l**b for l,b in zip(L,bits2))/bits2[j]
                theo=sp.Poly(sp.expand(rhs),*Z[:d])
                for y in product(range(k+1),repeat=d):
                    if sum(y)!=k: continue
                    s=sum(a*b for a,b in zip(weights,y))
                    f=s if k<=1 else sp.Rational(s,2)
                    if d==3 and k==2:
                        f=sp.Rational(3*s,4) if max(y)==2 else 0
                    assert sp.expand(wave.coeff_monomial(y)*f-theo.coeff_monomial(y))==0
                    tests+=1
    print("exact Fourier array entries",tests)

def pairs():
    num=0
    for n in range(2,13):
        for d in range(1,n//2+1):
            counts=[0]*(n+1)
            for A in range(1<<n):
                if all((A>>(2*i))&3 for i in range(d)):
                    counts[A.bit_count()]+=1
            for b,count in enumerate(counts):
                assert count==sum(comb(d,i)*2**i*comb(n-2*d,n-b-i)
                                   for i in range(min(d,n-b)+1))
                num+=1
    print('exact sizes and pair survival checks',num)

def matrix(n,pi):
    p,q=pi.sum(1),pi.sum(0)
    C=np.zeros_like(pi)
    for a,b in product(range(n+1),repeat=2):
        if pi[a,b]:
            C[a,b]=pi[a,b]/sqrt(p[a]*q[b])*sqrt(comb(n,b)/comb(n,a))/comb(a,b)
    count=0
    def all_blocks(j,s):
        bits=list(product([0,1],repeat=n-j))
        return np.array([[C[j+sum(a),j+sum(b)]*sqrt(prod(1+t for t,x,y in zip(s,a,b) if x>y))
                          if all(x>=y for x,y in zip(a,b)) else 0. for b in bits] for a in bits])
    subsets=list(range(1<<n))
    inc=np.array([[C[a.bit_count(),b.bit_count()] if a&b==b else 0.
                   for b in subsets] for a in subsets])
    X=np.array([[float(a.bit_count()==j)/sqrt(comb(n,j)) for j in range(n+1)] for a in subsets])
    bounds=[0]
    for d in range(1,n//2+1):
        idx=[a for a in subsets if all((a>>(2*i))&3 for i in range(d))]
        value=np.linalg.norm(inc[np.ix_(idx,idx)],2)
        bounds.append(value)
        v=np.linalg.norm(all_blocks(d,[1]*d+[0]*(n-2*d)),2)
        assert abs(v-value)<1e-10
        count+=1
    centered=inc-X@(X.T@inc@X)@X.T
    assert np.linalg.norm(centered,2)<=bounds[1]+1e-10
    for j in range(1,n+1):
        # spare coordinate stands for all positive units on vacuum sites
        for s in combinations_with_replacement(range(j+1),n-j):
            if sum(s)>j: continue
            v=np.linalg.norm(all_blocks(j,s),2)
            assert v<=bounds[min(n//2,j)]+1e-10
            count+=1
    return count+1

def numerics():
    rng=np.random.default_rng(412)
    count=0
    for n in range(2,8):
        pi=np.zeros((n+1,n+1))
        for a in range(n+1):
            for b in range(a+1):
                pi[a,b]=1
                count+=matrix(n,pi)
                pi[a,b]=0
        for _ in range(3):
            pi=np.tril(rng.random(pi.shape))
            count+=matrix(n,pi/pi.sum())
    print("numerical block norm tests",count)
if __name__=='__main__':
    ideals()
    pairs()
    numerics()
