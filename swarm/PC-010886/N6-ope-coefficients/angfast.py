"""Apply the same triangular transforms to single-state Taylor jets."""
from math import lcm,gcd
from radial import moment,require,indices
from separable import triangular,change
from functools import lru_cache

@lru_cache(None)
def fastangular(L):
    n=L+1
    e,G=triangular(L)
    s=(L+1)//2
    den=lcm(*(v.denominator for k in range(0,n,2) for v in moment(k)))
    mom={k:[int(v*den) for v in moment(k)] for k in range(0,n,2)}
    g=max(sum(map(abs,row)) for row in G)
    bound=max(max(map(abs,row)) for row in mom.values())*g*g*2**(s+L)
    d=(bound.bit_length()+8)//8
    shift=8*d
    half=1<<(shift-1)
    offset=int.from_bytes(half.to_bytes(d,'little')*(n*n),'little')
    source={}
    for k,row in mom.items():
        v=sum(b<<(shift*j*n) for j,b in enumerate(row))
        for a in range(n-k):
            source[a,k]=v<<(shift*a)
    data=change(L,G,source,s)
    scale=den*(e*e)*(1<<s)
    tables=[]
    for v in data:
        raw=(v+offset).to_bytes(d*n*n,'little')
        h={}
        for k in range(n*n):
            t=int.from_bytes(raw[k*d:(k+1)*d],'little')-half
            if t:
                b,a=divmod(k,n)
                require(a+b<=L,'state total degree')
                h[a,b]=t
        tables.append(h)
    # Keep the minimal scale, also used by the direct algorithm.
    mult=gcd(scale,*(v for h in tables for v in h.values()))
    if mult>1:
        tables=[{k:v//mult for k,v in h.items()} for h in tables]
    return scale//mult,tables
