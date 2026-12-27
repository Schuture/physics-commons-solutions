"""Quantitative version of omission of one open interval.

All bounds use the normalization in Eq. (1). The rational output is a
lower bound on the sum of squared couplings in the indicated interval.
"""
from flint import fmpq as Q, fmpq_poly as P, arb as A, arb_mat as Mat
from radial import require
from certify import wedge
from basis import radius,powershift
from tiles import convert,affine
from fractions import Fraction
from functools import lru_cache
from math import comb

def denominators(ell,N,even):
    """Denominator at the regular origin, with any endpoint zero cancelled."""
    X=P([ell+1 if ell else 3,1])
    f=P([1])
    for i in range(1,N+1):
        f*=X+ell+i-1
        if i%2==0:f*=2*X-3+i
        if i<=ell and not(even and i==1):f*=X-ell-2+i
    return f

def compact(m,a,b):
    """Power coefficients after x=a+(b-a)t/(1+t), clearing (1+t)^m."""
    require(0<=a<b)
    S=Mat([[comb(m-j,i-j)*(b-a)**j if j<=i else 0 for j in range(m+1)] for i in range(m+1)])
    return S*powershift(m,a)

def loose(y):
    return A(y).lower().fmpq()

def eigen_lower(row):
    if len(row)==1:return loose(row[0])
    x,y,z=row
    a,b=loose(x),loose(z)
    c=abs(y).upper().fmpq()
    d=A((a-b)**2+c*c).sqrt().upper().fmpq()
    require(d>=0 and d*d>=(a-b)**2+c*c)
    return (a+b-d)/2

def light_margin(p):
    """Bound I plus retained light terms from below, over the entire box."""
    require(p.ends and p.direction and p.ope is None and p.direction[0]==p.direction[2]==1)
    M,box=p.mod,p.box
    require(box.sc-box.sw>Q(1,2))
    # All six controls in light directions. The Bernstein coefficients of
    # I+v^tH v divided by a^2 carry the common positive factor D.
    p.identity=sum(p.even(M.unit),Mat(1,box.length))
    rows=[z.entries() for w in p.ends for z, in wedge(p.light(shift=(0,w)),p.direction)]
    tr=convert(box.t)
    light=(Mat(rows)*tr).tolist()
    d=box.mul(box.den(M.den,'s'),box.den(M.den,'e'))
    coeff=box.mul(d,box.exponent(4*radius(),0,-1))
    controls=(Mat([coeff])*tr).entries()
    # Both arrays are on exactly the same tensor Bernstein basis.
    # P/a^2 uses the same two endpoints of u=1/a^2 and the same three
    # copies in r. Take ratios of corresponding controls before taking
    # a minimum. This avoids losing the variation in the denominator.
    require(all(z>0 for z in controls))
    require(len(light)==6 and all(len(row)==len(controls) for row in light))
    values=[]
    for j,row in enumerate(light):
        a=p.ends[j//3]
        for z,d in zip(row,controls):
            t=loose(z)
            u=d.upper().fmpq() if t>=0 else loose(d)
            values.append(t*a*a/u)
    return min(values)


def orthogonal(row,box):
    """c with M >= c v v^t, v=(e,-s)/sqrt(e^2+s^2)."""
    l,t,h,u=box.sc-box.sw,box.sc+box.sw,box.ec-box.ew,box.ec+box.ew
    require(0<l<=t<h<=u)
    x,y,z=row
    a,b=loose(x),loose(z)
    c=abs(y).upper().fmpq()
    det=a*b-c*c/4
    require(a>0 and b>0 and det>0)
    Y=y.upper().fmpq()
    d=max(b*e*e+a*s*s+Y*s*e for s in (l,t) for e in (h,u))
    require(d>0)
    return (l*l+h*h)*det/d

def interval_bound(p,window,parts=1,physical=False,orth=False):
    """Lower eigenvalue. With physical=True prove a positive bound
    including (4R)^Delta using a secant for its reciprocal.
    """
    charge,l,lo,hi=window
    u=l+1 if l else 3
    a,b=Q(lo)-u,Q(hi)-u
    M=p.mod
    require(0<=a<b and parts>=1)
    even=charge=='even'
    require(not orth or (physical and even and l==2))
    N=max(1,M.K-2-l) if l else M.K-1
    den=denominators(l,N,even)
    H=p.even(M.even[l]) if even else [p.odd(M.odd[l],l)]
    if l==0 and M.scalar_shift is not None:
        H=[M.scalar_shift*x for x in H]
    n=H[0].nrows()-1
    require(n==den.degree()+M.L,'degree',n,den.degree(),M.L)
    B=[q*affine(p.box.t) for q in H]
    f=Mat([[den[i]] for i in range(n+1)])
    bound=None
    for j in range(parts):
        l0=a+(b-a)*j/parts
        h0=a+(b-a)*(j+1)/parts
        S=compact(n,l0,h0)
        ds=(S*f).entries()
        data=[(S*e).tolist() for e in B]
        if physical:
            # If g=1/(4R)^Delta then g<= (g_l+tg_h)/(1+t).
            # Use the secant on the denominator and multiply the
            # numerator by 1+t. Require a positive lower eigenvalue.
            gl=(4*radius())**(-u-l0)
            gh=(4*radius())**(-u-h0)
            ds=[x*gl+y*gh for x,y in zip(ds+[A(0)],[A(0)]+ds)]
            def degree_up(X):
                z=[A(0)]*len(X[0])
                return [[x+y for x,y in zip(row,col)] for row,col in zip(X+[z],[z]+X)]
            data=[degree_up(X) for X in data]
        require(len(ds)==n+1+int(physical) and all(len(X)==len(ds) for X in data))
        for d,cols in zip(ds,zip(*data)):
            require(d>0,'positive denominator control')
            h=min(orthogonal(t,p.box) if orth else eigen_lower(t) for t in zip(*cols))
            g=h/(d.lower().fmpq() if h<0 else d.upper().fmpq())
            bound=g if bound is None else min(g,bound)
    if physical:require(bound>0,'nonpositive interval bound')
    return bound

def lower(p,window,parts=1):
    x=light_margin(p)
    y=interval_bound(p,window,parts)
    return from_bounds(x,y,window)

def from_bounds(x,y,window):
    require(x>0>y,'mass signs',window,x,y)
    total=x/(-y)
    fmax=((4*radius())**Q(window[2])).upper().fmpq()
    require(0<fmax<1)
    return total/fmax

def decimal(q,precision=5,upper=False):
    """Outward decimal with the indicated number of significant digits."""
    n=0
    require(q>0)
    while q<10**(precision-1):
        q*=10
        n+=1
    x=int(q.ceil() if upper else q.floor())
    s=str(x).zfill(n+1)
    return s[:-n]+'.'+s[-n:] if n else s
