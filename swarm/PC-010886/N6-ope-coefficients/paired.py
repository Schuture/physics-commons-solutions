"""A faster outward enclosure of mixed primary sums on small external boxes.

Uses lower-degree Bernstein polynomials for the h,z dependence plus a
coefficientwise bound on the remainder. D dependence stays exact.
"""
from math import lcm, comb
from functools import lru_cache
from radial import require, zero_matrix, mul, transpose, block_jets
from compact import reduced_jets, down, mixed_digits
from positive import UNIT, SQ, lows, bern, check_curve, screen_one


@lru_cache(maxsize=80)
def local_controls(m,a,b,d):
    """Return M,R,T. On [a,b], T*x^i differs by at most R[i] from
    the degree-d Bernstein curve with controls given by column i of M."""
    require(0<=a<=b and d>=0,'local curve')
    mid=(a+b)/2
    rad=(b-a)/2
    t=lcm(mid.denominator,rad.denominator)
    v=int(mid*t)
    f=int(rad*t)
    G,sc=bern(d,-1,1)
    P=zero_matrix(d+1,m+1)
    R=[]
    for i in range(m+1):
        U=[comb(i,k)*v**(i-k)*f**k*t**(m-i) for k in range(i+1)]
        for j in range(min(i,d)+1):
            P[j][i]=U[j]
        R.append(sc*sum(U[d+1:]))
    return mul(G,P),R,t**m*sc


def abs_matrix(A):
    return [list(map(abs,v)) for v in A]


def short_legs(L,h,od,d):
    A,R,_=local_controls(L,*h,d)
    # Twice C' followed by twice F, with the same leg polynomials.
    T=[[u+v for u,v in zip(a,b)]+[u-v for u,v in zip(a,b)] for a,b in zip(*od)]
    return mul(A,T),mul([R],abs_matrix(T))


# Process-local cache. Only values from build_table can be inserted.
tables={}


def table(L,ko,ell):
    key=L,ko,ell
    if key not in tables:
        tables[key]=build_table(key)
    return tables[key]


def build_table(key):
    L,ko,ell=key
    from focus import focused,shortened,ORDER
    if focused(L,ko,ell):
        return shortened(L,ko,ell,ORDER)[:2]
    S,fac,jets=block_jets(L,ell,ko,True)
    S1,F1,alt=block_jets(L,ell,ko,True,True)
    require(S==S1 and fac==F1,'odd scaling')
    W=[p+q for p,q in zip(jets,alt)]
    return fac,reduced_jets(W,digits=mixed_digits(L,ell))


def lower(L,ko,ell,odx,zx):
    """Lower controls in h,z for each coefficient of the cleared D-polynomial."""
    fac,jets=table(L,ko,ell)
    from focus import focused,ORDER
    n=ORDER if focused(L,ko,ell) else ko
    W=down(odx,jets,digits=mixed_digits(L,ell))
    Z,err,_=zx
    P=L+len(fac)+1
    rows=[]
    for r in W:
        require(len(r)==P*(n+1),'mixed polynomial size')
        byq=[r[i:i+P] for i in range(0,len(r),P)]
        zz=mul(Z,byq)
        ww=mul([err],abs_matrix(byq))[0]
        rows.extend([[a-e for a,e in zip(p,ww)] for p in zz])
    return transpose(rows)


def reduced_check(L,ko,ell,a,b,odx,zx,test=screen_one):
    P=lower(L,ko,ell,odx,zx)
    G,_=bern(len(P)-1,a,b)
    # D>=0. Rounding each coefficient down preserves a lower bound.
    # Long D polynomials can have large amplification at high spin.
    # Retain more bits before multiplying by powers of D in those cases.
    bits=440 if L<39 else 650+32*(L-39)
    q=max(0,max(max(map(abs,r)) for r in P).bit_length()-bits)
    if q:P=[[x>>q for x in r] for r in P]
    return check_curve(mul(G,P),test,('odd pair',ell))
