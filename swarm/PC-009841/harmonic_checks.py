"""Exact finite diagnostics for rectangular §§1–2, packetspin (12) and
packetcost §1. Python 3.9+, standard library. See harmonic_checks.md.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial as fact, prod


@lru_cache(None)
def occ(n,m):
    if m == 1:
        return ((n,),)
    return tuple((a,)+b for a in range(n+1) for b in occ(n-a,m-1))


@lru_cache(None)
def mf(x):
    return prod(map(fact,x))


def check(x,y):
    if x!=y:
        raise ArithmeticError((x,y))


def shift(v,j,t):
    return v[:j]+(v[j]+t,)+v[j+1:]


def clean(d):
    return {a:b for a,b in d.items() if b}


def plus(d,a,q=1):
    b=defaultdict(int,d)
    for t,v in a.items():
        b[t]+=v*q
    return clean(b)


def scaled(d,a):
    return clean({i:v*a for i,v in d.items()})


def adj(a):
    return {(y,x):c for (x,y),c in a.items()}


def pair(a,b):
    return sum(c*b.get((y,x),0)*mf(x)*mf(y) for (x,y),c in a.items())


def raise_poly(a,k=1):
    for _ in range(k):
        c=defaultdict(int)
        for (x,y),w in a.items():
            for h in range(len(x)):
                c[shift(x,h,1),shift(y,h,1)]+=w
        a=clean(c)
    return a


def lower_poly(a,k=1):
    for _ in range(k):
        c=defaultdict(int)
        for (x,y),w in a.items():
            for h in range(len(x)):
                if x[h]*y[h]:
                    c[shift(x,h,-1),shift(y,h,-1)]+=w*x[h]*y[h]
        a=clean(c)
    return a


def rise(x,n):
    return prod(range(x,x+n))


def harmonic(a,r,s,m):
    # Direct trace-subtraction formula, as in packetcost §4.
    c=Q(1)
    h=a
    for j in range(min(r,s)):
        c/=-(j+1)*(m+r+s-j-2)
        h=plus(h,raise_poly(lower_poly(a,j+1),j+1),c)
    check(lower_poly(h),{})
    return h


def decompose(a,r,s,m):
    out={}
    total={}
    for l in range(min(r,s)+1):
        i,j=r-l,s-l
        h=harmonic(lower_poly(a,l),i,j,m)
        div=fact(l)*rise(m+i+j,l)
        term=scaled(raise_poly(h,l),Q(1,div))
        check(lower_poly(term,l),h)
        check(lower_poly(term,l+1),{})
        out[i,j]=term
        total=plus(total,term)
    check(total,a)
    return out


def raw2(x,h,y,g):
    # Ordinary polynomial substitution in two colors. The color matrix is
    # [[1,u],[v,1]]. Inputs x,h, outputs y,g.
    if any(a+b!=c+d for a,b,c,d in zip(x,h,y,g)):
        return {}
    p={(0,0):1}
    for a,b,c in zip(x,h,y):
        t=defaultdict(int)
        for j in range(max(0,a-c),min(a,a+b-c)+1):
            i=c-a+j
            for (l,k),v in p.items():
                t[l+i,k+j]+=v*comb(a,j)*comb(b,i)
        p=t
    return p


def color(a,b):
    out=defaultdict(int)
    for (x,y),v in a.items():
        for (h,g),w in b.items():
            for ij,p in raw2(x,h,y,g).items():
                out[ij]+=v*w*p*mf(y)*mf(g)
    return clean(out)


def reduced(a,b,r,s,r1,s1):
    c={}
    for i in range(min(r,s1)+1):
        j=i+r1-r
        if 0<=j<=min(s,r1):
            x=lower_poly(a,r-i)
            y=lower_poly(b,s-j)
            c[i,j]=pair(x,y)*Q(1,fact(r-i)*fact(s-j))
    return clean(c)


def ladder(v,i,j,r,s,m):
    return clean({(i+k,j+k):v*Q(comb(r-i,k)*comb(s-j,k)*fact(k),
                               rise(m+i+j,k))
                  for k in range(min(r-i,s-j)+1)})


def example(m,r,s,h):
    return clean({(x,y):((j+2)*(k+5)*(h+1)+3*j*j-7*k+h*j*k*k+h)%17-8
                  for j,x in enumerate(occ(r,m)) for k,y in enumerate(occ(s,m))})


def sample(m,r,s,r1,s1,swap):
    a=example(m,r1,r,1)
    b=adj(a) if swap else example(m,s1,s,4)
    f=color(a,b)
    check(f,reduced(a,b,r,s,r1,s1))
    a1=decompose(a,r1,r,m)
    b1=decompose(b,s1,s,m)
    total={}
    pieces=matches=0
    for (j,i),x in a1.items():
        for (i1,j1),y in b1.items():
            pieces+=1
            g=color(x,y)
            if (i1,j1)!=(i,j):
                check(g,{})
                continue
            matches+=1
            base=g.get((i,j),0)
            check(g,ladder(base,i,j,r,s,m))
            total=plus(total,g)
            if swap:
                l=r-i
                h=scaled(lower_poly(x,l),Q(1,fact(l)))
                check(base,pair(h,adj(h)))
                check(pair(x,adj(x)),base/Q(comb(m+i+j+l-1,l)))
    check(f,total)
    return pieces,matches


if __name__=="__main__":
    cases=swaps=pieces=matches=0
    for m,bound,cap in [(2,6,10),(3,4,7),(4,3,5)]:
        for r,s,r1 in product(range(bound+1),repeat=3):
            s1=r+s-r1
            if not 0<=s1<=bound or r+s>cap:
                continue
            for swap in range(1+int(r1==s)):
                p,t=sample(m,r,s,r1,s1,swap)
                cases+=1
                swaps+=swap
                pieces+=p
                matches+=t
    print("Exact block comparisons",cases)
    print("Swapped adjoint cases",swaps)
    print("Harmonic pairs",pieces)
    print("Matching labels",matches)
    print("Mismatched labels with zero transform",pieces-matches)

