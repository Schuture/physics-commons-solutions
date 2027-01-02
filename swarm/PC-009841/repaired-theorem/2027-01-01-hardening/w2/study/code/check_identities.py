#!/usr/bin/env python3
"""Independent finite identities used by M and the growing-degree extension.

All scalar results in the tests are integer or Fraction. No floating
threshold determines a pass. This checks examples, not an asymptotic proof.
"""
from fractions import Fraction as Rat
from math import comb, factorial, prod
from functools import lru_cache
from itertools import product
from random import Random
import time
import argparse


@lru_cache(None)
def occ(B, n):
    """Occupations of sum n in B modes."""
    if B == 1:
        return ((n,),)
    return tuple((a,)+c for a in range(n+1) for c in occ(B-1,n-a))


@lru_cache(None)
def fact(v):
    return prod(factorial(x) for x in v)


@lru_cache(None)
def transfers(v):
    return [(a,sum(a),prod(comb(x,i) for x,i in zip(v,a)))
            for a in product(*(range(x+1) for x in v))]


def addto(out, key, val):
    if val:
        out[key] = out.get(key, 0) + val
        if not out[key]:
            del out[key]


def extend(out, source, factor=1):
    for key, val in source.items():
        addto(out, key, val*factor)


def shift(x, k, d):
    return x[:k]+(x[k]+d,)+x[k+1:]


def D(poly):
    ans = {}
    for (x,y),v in poly.items():
        for a,(u,w) in enumerate(zip(x,y)):
            if u*w:
                addto(ans,(shift(x,a,-1),shift(y,a,-1)),v*u*w)
    return ans


def P(poly):
    ans = {}
    for (x,y),v in poly.items():
        for a in range(len(x)):
            addto(ans,(shift(x,a,1),shift(y,a,1)),v)
    return ans


def repeat(f, k, p):
    for _ in range(k):
        p = f(p)
    return p


def harmonic(f, B, i, j):
    out = dict(f)
    c = Rat(1)
    for l in range(1,min(i,j)+1):
        c /= -l*(B+i+j-l-1)
        f = D(f)
        extend(out,repeat(P,l,f),c)
    assert not D(out)
    return out


def pair(x,y):
    # These tests use real coordinates. For general complex matrices
    # the first coefficient would be conjugated.
    return sum((u*y.get((a,b),0)*fact(a)*fact(b)
                for (a,b),u in x.items()),Rat(0))


def rising(b, q):
    return prod(b+i for i in range(q))


def dim(B,r):
    return comb(B+r-1,r) if r >= 0 else 0


def decompose(x,B,r,s):
    # Ordinary polynomial entries of X have been divided by sqrt(a! b!).
    # The bidegree (i,j) unprojected trace equals D^l X / l!.
    raw = x
    H = {}
    reconstructed = {}
    for l in range(min(r,s)+1):
        i,j = r-l,s-l
        f = {key:Rat(val,factorial(l)) for key,val in raw.items()}
        h = harmonic(f,B,i,j)
        H[i,j] = h
        lift = repeat(P,l,h)
        extend(reconstructed,lift,Rat(1,rising(B+i+j,l)))
        if h:
            assert pair(lift,lift) == factorial(l)*rising(B+i+j,l)*pair(h,h)
        raw = D(raw)
    assert reconstructed == x
    return H


def physical_trace(a, b, B, r, s):
    """Expand the color action on occupations, independent of lowerings.
    Trace ((A tensor B*) Gamma([[1,u],[v,1]])) on both colors.
    Output key is the pair of off-diagonal powers.
    """
    ans = {}
    for c in occ(B,s):
        for f in occ(B,r):
            for nu,j,mul1 in transfers(c):
                for mu,i,mul2 in transfers(f):
                    if s-j+i != r:
                        continue
                    x = tuple(v-y+z for v,y,z in zip(c,nu,mu))
                    y = tuple(v-z+t for v,z,t in zip(f,mu,nu))
                    term = a.get((x,c),0)*b.get((f,y),0)
                    addto(ans,(i,j),term*fact(x)*fact(y)*mul1*mul2)
    return ans


def ladder_trace(a, b, B, r, s):
    ans = {}
    inner = Rat(0)
    for (i,j),h in a.items():
        l = r-i
        assert l == s-j
        p = pair(b[i,j],h)
        inner += p/dim(B+i+j,l)
        for k in range(l+1):
            addto(ans,(i+k,j+k),p*Rat(comb(l,k)**2,dim(B+i+j,k)))
    return ans,inner


def make_matrix(B,r,s,seed):
    rng = Random(seed)
    return {(x,y):val for x in occ(B,r) for y in occ(B,s)
            if (val:=rng.randint(-3,3))}


def rectangular_checks(full):
    cases = [(2,0,0),(3,3,0),(3,0,4),(2,1,2),(2,4,1),
             (2,2,2),(2,2,4),(3,4,2),(3,3,5),(4,3,3)]
    if full:
        cases += [(3,6,6),(4,6,4),(4,4,6),(5,4,4),(5,6,2)]
    for B,r,s in cases:
        x = make_matrix(B,r,s,B*100+r*10+s)
        y = make_matrix(B,r,s,B*100+r*10+s+1234)
        hx,hy = decompose(x,B,r,s),decompose(y,B,r,s)
        for other,h in [(y,hy),(x,hx)]:
            a = physical_trace(x,other,B,r,s)
            b,c = ladder_trace(hx,h,B,r,s)
            assert a == b, (B,r,s,a,b)
            assert c == pair(other,x)
            if other is x:
                assert all(v >= 0 for v in a.values())
    print(f"Rectangular cases passed = {len(cases)}", flush=True)


def legendre_weights(t, n):
    """Invert sum_l t_l u^l(1+u)^(n-l) = sum_J p_J P_J(1+2u)."""
    arr = [sum(t.get(l,0)*comb(n-l,b-l) for l in range(b+1))
           for b in range(n+1)]
    p = [Rat(0)]*(n+1)
    for J in range(n,-1,-1):
        p[J] = Rat(arr[J],comb(2*J,J))
        for b in range(J):
            arr[b] -= p[J]*comb(J,b)*comb(J+b,b)
    assert sum(p) == t.get(0,0)
    return p


def positive_transfer(n,h):
    # Stars and bars grouping by the support of the transfer multi-index.
    denom = comb(n-1,h-1)**2
    t = {0:Rat(1)}
    for l in range(1,n+1):
        t[l] = Rat(sum(comb(h,w)*comb(l-1,w-1)*comb(n+w-1,h+l-1)**2
                        for w in range(1,min(l,h)+1)),denom)
    return t


def ph(n,h):
    return [Rat(dim(h,n+J)*dim(h,n-J)-dim(h,n+J+1)*dim(h,n-J-1),
                dim(h,n)**2) for J in range(n+1)]


def solve(mat, rhs):
    # All Gram matrices here are strictly positive definite.
    a = [[Rat(x) for x in row+[val]] for row,val in zip(mat,rhs)]
    for i in range(len(a)):
        f = a[i][i]
        assert f > 0
        a[i] = [x/f for x in a[i]]
        for k in range(len(a)):
            if k != i:
                v = a[k][i]
                a[k] = [x-v*y for x,y in zip(a[k],a[i])]
    return [row[-1] for row in a]


def score_gram(h,n,j):
    labels = [a[:-1] for a in occ(h,j)]
    def binom(x,b):
        return prod(comb(a,t) for a,t in zip(x,b))
    coords = occ(h,n)
    X = [[binom(x,b) for b in labels] for x in coords]
    Dn, support = dim(h,n), comb(n-1,h-1)
    y = [Rat(Dn if min(a) else 0,support) for a in coords]
    g = [[sum(x[u]*x[v] for x in X) for u in range(len(labels))]
         for v in range(len(labels))]
    rhs = [sum(x[u]*t for x,t in zip(X,y)) for u in range(len(labels))]
    coeff = solve(g,rhs)
    return {a:sum(c*w for c,w in zip(coeff,x)) for a,x in zip(coords,X)}


def equal_count_checks(full):
    cases = [(2,2),(3,2),(4,3),(5,3),(6,4),(8,3)]
    if full:
        cases += [(9,4),(10,5),(10,3),(16,2)]
    for n,B in cases:
        x = {(a,a):Rat(1,fact(a)*comb(n-1,B-1))
             for a in occ(B,n) if min(a)}
        H = decompose(x,B,n,n)
        projected = {}
        t = positive_transfer(n,B)
        p = legendre_weights(t,n)
        weights = ph(n,B)
        assert all(z >= 0 for z in p)
        if n <= 6:
            assert physical_trace(x,x,B,n,n) == {(l,l):q for l,q in t.items() if q}
        retained = {}
        for j in range(n+1):
            h = H[j,j]
            retained[j,j] = h
            extend(projected,repeat(P,n-j,h),Rat(1,rising(B+2*j,n-j)))
            if n <= 6 or (j <= 3 and n <= 10):
                ref = score_gram(B,n,j)
                for a,val in ref.items():
                    assert projected.get((a,a),0)*fact(a)*dim(B,n) == val
            transform,_ = ladder_trace(retained,retained,B,n,n)
            pj = legendre_weights({l:q for (l,k),q in transform.items()},n)
            vals = [a/b for a,b in zip(pj,weights)]
            abscissa = [J*(J+1) for J in range(n+1)]
            differences = vals
            for k in range(1,j+2):
                differences = [(v-u)/(abscissa[i+k]-abscissa[i])
                               for i,(u,v) in enumerate(zip(differences,differences[1:]))]
            assert all(x == 0 for x in differences)
            for k in range(j+1):
                assert sum((a-b)*y**k for a,b,y in zip(p,pj,abscissa)) == 0
            if j == 0:
                assert pj == weights
            if j == n:
                assert projected == x and pj == p
    print(f"Equal-count cases passed = {len(cases)}", flush=True)


def flat_checks():
    cases = 0
    for l in range(7):
        for k in range(8):
            for b in [1,2,3,7,19]:
                g = [Rat(comb(l,i)*comb(k,i),dim(b,i)) for i in range(min(l,k)+1)]
                h = [Rat(l*k,b)]
                for n in range(1,14):
                    q = -(l+k-n)*h[n-1]
                    q -= sum(h[i]*h[n-1-i] for i in range(n))
                    q += sum(h[i]*h[n-2-i] for i in range(n-1))
                    h.append(q/(b+n))
                for n in range(len(h)):
                    assert sum(g[j]*h[n-j] for j in range(min(n+1,len(g)))) == (
                        (n+1)*g[n+1] if n+1 < len(g) else 0)
                cases += 1
    print(f"Flat recurrence cases passed = {cases}",flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true")
    opt = ap.parse_args()
    start = time.perf_counter()
    flat_checks()
    rectangular_checks(opt.full)
    equal_count_checks(opt.full)
    print(f"All exact checks passed in {time.perf_counter()-start:.3f} s")
