#!/usr/bin/env python3
"""Free-field check of the whole radial system, with exact coefficients.

For five index orderings enumerate all Wick graphs, expand the reduced
four-point function in the symmetric frame, and extract the Gram weights
of primary multiplets by triangular elimination. The free theory has an
extra relevant odd scalar. This is a calibration, not an input.
"""
from math import factorial, prod
from functools import lru_cache
from itertools import product
from flint import fmpq as Q, fmpq_poly as P
from radial import require
from audit_blocks import evaluate_levels

ETA=P([0,1])
PAIRS=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))


@lru_cache(None)
def binomial(sign,p,N):
    """[r^n](1+2 sign eta r+r^2)^p, from the log derivative."""
    v=[P([1])]
    for n in range(1,N+1):
        b=v[n-1]*ETA*(2*sign*(p+1-n))
        if n>=2:b+=v[n-2]*(2*p+2-n)
        v.append(b/n)
    return v


def wick(m,N):
    # strip the factors |x12|^(-(m1+m2)/2) |x34|^(-(m3+m4)/2)
    # for normal-ordered fields of degree m=1,2, normalized by sqrt(m!).
    half=Q((m[0]+m[1])%2,2)
    out=[P() for n in range(N+1)]
    for edges in product(*(range(min(m[i],m[j])+1) for i,j in PAIRS)):
        if any(sum(n for ij,n in zip(PAIRS,edges) if i in ij)!=m[i] for i in range(4)):continue
        a,b,c,d,e,f=edges
        w=Q(2**(m.count(2)//2),prod(map(factorial,edges)))
        w*=2**(sum(m)//2-a-f)
        n=Q(m[0]+m[1],2)-a-half
        require(n>=0 and n==int(n),'power')
        n=int(n)
        if n>N:continue
        plus=binomial(1,-Q(b+e,2),N-n)
        minus=binomial(-1,-Q(c+d,2),N-n)
        for i,v in enumerate(plus):
            for j in range(N-n-i+1):
                out[n+i+j]+=w*v*minus[j]
    return out


@lru_cache(None)
def legendre(ell):
    if ell==0:return P([1])
    if ell==1:return ETA
    return ((2*ell-1)*ETA*legendre(ell-1)-(ell-1)*legendre(ell-2))/ell


def extract(poly):
    """Coefficients of the Legendre expansion by exact elimination."""
    ans={}
    while poly:
        k=poly.degree()
        value=poly[k]/legendre(k)[k]
        poly=poly-legendre(k)*value
        ans[k]=value
        require(poly.degree()<k,'normalization')
    return ans


@lru_cache(None)
def multiplet(ell,n,odd,N):
    if N==0:return [legendre(ell)]
    Delta=Q(n)+Q(odd,2)
    d=Q(odd,2)
    terms=evaluate_levels(ell,Delta,d,N)
    require(all(v>=0 for row in terms for v in row.values()),'descendant sign',ell,n,odd)
    return [sum((v*legendre(j) for j,v in row.items()),P()) for row in terms]


def decompose(F,odd):
    N=len(F)-1
    f=[x for x in F]
    data={}
    if not odd:
        require(f[0]==P([1]),'identity')
        f[0]=P()
    for n in range(N+1):
        for ell,w in extract(f[n]).items():
            D=Q(n)+Q(odd,2)
            require(D>=Q(1,2) and (ell==0 or D>=ell+1),'unitarity')
            require(odd or ell%2==0,'Bose symmetry')
            require(not odd or ell==0 or D>ell+1,'short spinning')
            require(w>0,'weight')
            data[n,ell]=w/(4**n*2**odd)
            for k,H in enumerate(multiplet(ell,n,odd,N-n)):
                f[n+k]=f[n+k]-w*H
        require(not f[n],'elimination')
    return data


def audit(N):
    even=[decompose(wick(m,N),0) for m in ((1,1,1,1),(1,1,2,2),(2,2,2,2))]
    for k in set().union(*even):
        a,b,c=[u.get(k,0) for u in even]
        require(a>=0 and c>=0 and a*c>=b*b,'even Gram',k)
    reflected=wick((2,1,1,2),N)
    alternating=wick((1,2,1,2),N)
    for p,q in zip(reflected,alternating):
        require(p(-ETA)==q,'pair reversal')
    odd=decompose(reflected,1)
    def gram(n,ell):return [u.get((n,ell),0) for u in even]
    require(gram(1,0)==[2,4,8],'light matrix')
    require(gram(3,2)==[Q(1,4),Q(1,2),1],'stress normalization')
    require(odd[0,0]==2 and odd[1,0]==3,'odd OPE')
    require(all(gram(n,l)[1]==2*gram(n,l)[0] for n,l in set().union(*even)),'mixed Wick weight')
    print('five Wick orders through',N,'integer and',Q(N)+Q(1,2),'half-integer energies OK')
    print('nonzero multiplet totals per channel',list(map(len,even)),len(odd))
    print('even Gram including determinant OK, light',gram(1,0),'stress',gram(3,2))
    print('odd light squared',odd[0,0],'extra dimension 3/2 squared',odd[1,0])
    print('odd descendant weights and alternating signs OK')
    return even,odd


if __name__=='__main__':
    import sys
    audit(int(sys.argv[1]) if sys.argv[1:] else 14)
