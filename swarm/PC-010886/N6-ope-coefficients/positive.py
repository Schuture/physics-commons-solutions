"""Exact and outward integer Bernstein calculations for the N6 proof."""
from math import isqrt, comb, gcd, lcm, factorial
from fractions import Fraction as F
from functools import lru_cache
from radial import (zero_matrix, mul, transpose, product, times_linear, require,
                    state_jets, block_jets, leg, indices)

BITS = 320
UNIT = 1<<BITS
SQ = isqrt(2*UNIT*UNIT)
SQ_HI = SQ+1


def lows(a,b):
    return a*UNIT + b*SQ + min(b,0)


def highs(a,b):
    return a*UNIT + b*SQ + max(b,0)


def mono(d,a,b,s=1):
    """Scaled Bernstein coefficients of powers D^i for D in [a,b].
    b=None maps 0<=u<1 to D=a+s*u/(1-u), multiplying by (1-u)^d.
    Returns numerator matrix indexed (control i, power k), common scale.
    """
    a=F(a)
    if b is None:
        require(s>0,'nonpositive projective scale')
        b=F(s)
        finite=False
    else:
        b=F(b)
        require(a<=b,'empty box')
        finite=True
    t=lcm(a.denominator,b.denominator)
    a,b=int(a*t),int(b*t)
    fac=lcm(*(comb(d,k) for k in range(d+1)))
    C=zero_matrix(d+1,d+1)
    p=[1]
    for k in range(d+1):
        # (a+bX)^k * (1+X)^(d-k) for finite intervals,
        # (a+bX)^k for compactification. X=u/(1-u).
        q=product(p,[comb(d-k,j) for j in range(d-k+1)]) if finite else p
        f=t**(d-k)
        for i,v in enumerate(q):
            C[i][k]=v*f*(fac//comb(d,i))
        p=times_linear(p,a,b)
    return C,t**d*fac


@lru_cache(maxsize=256)
def bern(d,a,b,s=1):
    return mono(d,a,b,s)


def div2(A):
    """Split a degree d univariate Bernstein curve with vector controls A.
    Both results have a common extra factor 2^d.
    """
    d=len(A)-1
    left=[]; right=[]
    for i in range(d,-1,-1):
        left.append([v<<i for v in A[0]])
        right.append([v<<i for v in A[-1]])
        A=[[u+v for u,v in zip(a,b)] for a,b in zip(A,A[1:])]
    return left,right[::-1]


def psd(a,b,c):
    """b is the coefficient of xy in ax^2+bxy+cy^2."""
    return a>=0 and c>=0 and b*b<=4*a*c


def pd(a,b,c):
    return a>0 and c>0 and b*b<4*a*c


class Reject(Exception):
    pass


def check_curve(A,test,tag,maxdepth=20):
    """Test the whole vector polynomial using the convex hull property.
    Failure is inconclusive. Termination is not needed for soundness.
    """
    count=0
    def one(A,n):
        nonlocal count
        count+=1
        if count>2048:
            raise Reject((tag,'budget'))
        if not test(A[0]) or not test(A[-1]):
            raise Reject((tag,'endpoint',n))
        if all(test(a) for a in A[1:-1]):
            return
        if n>=maxdepth:
            raise Reject((tag,'depth'))
        for B in div2(A):
            one(B,n+1)
    one(A,0)
    return count


def scale_poly(v,n):
    return [x*n for x in v]


def sum_poly(u,v,s=1):
    return [x+s*y for x,y in zip(u,v)]


def common_bern(L,box):
    """Same positive denominator in all three external variables x,h,y."""
    x0,x1,y0,y1=box
    b=[bern(L,a,c) for a,c in [(x0,x1),((x0+y0)/2,(x1+y1)/2),(y0,y1)]]
    D=lcm(*(s for A,s in b))
    return [[scale_poly(row,D//s) for row in M] for M,s in b]


def pack_cos(A,B):
    """Evaluate a linear expression in sqrt(2) at both bracketing rationals.
    Rows are vector controls for the scalar, matrix, or tensor to check.
    """
    return [[x*UNIT+y*h for x,y in zip(a,b)]
            for a,b in zip(A,B) for h in (SQ,SQ_HI)]


def screen(v):
    """v concatenates controls for a,b,c. Independent hulls in external h."""
    m=len(v)//3
    a=min(v[:m])
    if a<0:
        return False
    c=min(v[2*m:])
    if c<0:
        return False
    b=max(max(v[m:2*m]),-min(v[m:2*m]))
    return psd(a,b,c)


def screen_one(v):
    return min(v)>=0


def merge(rows):
    """Rationally bracket sqrt(2) and collect one or three columns of polynomials.
    Each input item stores the two components of A+B sqrt(2), both matrices
    of shape (number of parameter controls, number of polynomial terms).
    Output rows correspond to polynomial terms.
    """
    m=[]
    for a,b in rows:
        m.extend(pack_cos(a,b))
    return transpose(m)


def make_legs(L,cols):
    """Input order is sigma, epsilon, mixed, alternating.
    Output is (sigma, mixed, epsilon) and two odd-sector spin parities.
    """
    U,V,W,Z=cols
    pairs=indices(L)
    require(all(len(r)==len(pairs) for r in cols),'functional vector lengths')
    for alpha in (U,V,Z):
        require(all((m+n)%2 or not a for (m,n),a in zip(pairs,alpha)),
                'even derivative on a crossing difference')
    O=[a*(1 if (m+n)%2 else -1) for (m,n),a in zip(pairs,W)]
    return [leg(L,v) for v in (U,W,V)], [leg(L,sum_poly(O,Z,p)) for p in (1,-1)]


def contract(jets,legs):
    return [[mul(T,A) for A in jets] for T in legs]


def externalize(P,trans):
    return [[mul(T,A) for A in V] for T,V in zip(trans,P)]


def specialize(U,J):
    """U in [J^b E^a] order. Evaluate J, retaining polynomial in E."""
    return [[sum((J**b)*u[b] for b in range(len(u))) for u in zip(*V)] for V in U]


def state_ray(P,L,J):
    """P is the transposed matrix of the spin and energy polynomials."""
    d=L+1
    rows=[]
    for a in range(d):
        v=P[L*d+a]
        for b in range(L-1,-1,-1):
            v=[J*u+w for u,w in zip(v,P[b*d+a])]
        rows.append(v)
    return rows


@lru_cache(maxsize=64)
def infinity_basis(L,J):
    """Transforms monomials E^a j^b for E=J+1/2+R, j=J+wR.

    Each row group gives the w-Bernstein controls of one power R^k,
    up to a positive factor common to that group.
    """
    A=[]
    for k in range(L+1):
        f=lcm(*(comb(k,i) for i in range(k+1)))
        C=zero_matrix(k+1,(L+1)**2)
        for b in range(L+1):
            for a in range(L-b+1):
                if a+b<k:
                    continue
                for t in range(max(0,k-a),min(k,b)+1):
                    # t from j, k-t from E, clear 2^L
                    e=a-(k-t)
                    g=(comb(b,t)*J**(b-t)*comb(a,k-t)*(2*J+1)**e
                       *(1<<(L-e))*(f//comb(k,t)))
                    for i in range(t,k+1):
                        C[i][b*(L+1)+a]+=g*comb(i,t)
        A.append(C)
    return A


def check_state_rays(P,L,first,even,H,Jstar,stats,single=False,correlated=None):
    """P holds vector-valued coefficients of E^a j^b.
    first is the least spin in the chosen parity.
    """
    matrix=even and not single
    require(len(P[0])>0 and len(P[0])%(6 if matrix else 2)==0,'state control count')
    test=(correlated or screen) if matrix else screen_one
    tag='even' if even else 'odd'+str(first)
    require(Jstar>=max(4,H),'spin threshold too small')
    for j in range(first,Jstar,2):
        if H:
            lo=max(F(H),j+F(1,2))
        else:
            if j==0:
                lo=3
            elif even and j==2:
                lo=5
            else:
                lo=j+1
        B=state_ray(P,L,j)
        M,_=bern(L,lo,None,6)
        stats[0]+=check_curve(mul(M,B),test,(tag,j))
    for k,M in enumerate(infinity_basis(L,Jstar)):
        stats[1]+=check_curve(mul(M,P),test,(tag,'tail',k))


def state_check(L,box,ev,od,H,Jo,stats,single=False,correlated=None):
    """At H=0 check state thresholds. For H>0 check E>=H, E>=J+1/2."""
    M=common_bern(L,box)
    jets=state_jets(L)[2]
    e=contract(jets,ev[:1] if single else ev)
    P=merge(externalize(e,M))
    from joint import even_screen
    check_state_rays(P,L,0,True,H[0],Jo,stats,single,
                     even_screen(box) if L>=17 else None)
    if not single:
        for p in (0,1):
            o=contract(jets,[od[p]])
            P=merge(externalize(o,[M[1]]))
            check_state_rays(P,L,p,False,H[1],Jo,stats)
