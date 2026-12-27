"""Exact polynomial construction for (B10) and (B12). Standard library only."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb as C, factorial as fac, gcd, lcm, isqrt
if not __debug__: raise RuntimeError("assertions required")

def add(t,k,a):
    if a: t[k]=t.get(k,0)+a

def pairs(k):
    return [(m,d-m) for d in range(1,k+1,2) for m in range(d//2+1,d+1)]

@cache
def f(k):
    """4^k k! f_k, in (sqrt(2) s, p)."""
    if k==0: return {(0,0):1}
    t={}
    for (i,j),v in f(k-1).items():
        add(t,(i,j+1),-2*v)
        add(t,(i,j),-4*(k-1)*v)
    for a in range(k):
        c=2*C(2*a,a)*fac(k-1)//fac(k-1-a)
        for (i,j),v in f(k-1-a).items():
            add(t,(i+1,j),c*v)
    return t

def lin(v,a,b):
    return [a*v[0]]+[a*v[i]+b*v[i-1] for i in range(1,len(v))]+[b*v[-1]]

@cache
def twod(a,h):
    """(2a)! coefficient of t^(2a) in (cosh(t)-1)^h."""
    if not h: return int(a==0)
    return sum(C(2*a,2*k)*twod(a-k,h-1) for k in range(1,a+1))

@cache
def moment(a,r):
    """E[(sqrt(2)b)^(2a)] in J=j(j+1), times the common 2^r r!^2."""
    ans=[0]*(a+1)
    rising=[1]
    for h in range(a+1):
        c=(1<<(r+a-h))*(fac(r)//fac(h))**2*twod(a,h)
        for i,v in enumerate(rising):
            ans[i]+=v*c
        rising=lin(rising,-h*(h+1),1)
    return ans

@cache
def angular(u,v,r):
    """Average (X+sqrt(2)b)^u (X-sqrt(2)b)^v, same scale as moment.
    Returned tuples (power of X, power of J, coefficient)."""
    ans=[]
    for a in range((u+v)//2+1):
        c=sum((-1)**j*C(v,j)*C(u,2*a-j) for j in range(max(0,2*a-u),min(2*a,v)+1))
        for j,q in enumerate(moment(a,r)):
            if q*c: ans.append((u+v-2*a,j,q*c))
    return ans

def crossing(row):
    """(B12) row in (X=sqrt(2)d, p, J=j(j+1)), up to a positive constant."""
    k=row['k']
    order=pairs(k)
    co={}
    W=row["weights"]
    assert len(W) in (1,2) and all(len(t)==len(order) for t in W)
    for r,t in enumerate(W):
        # Allow linear interpolation of endpoint functionals.
        sign=[1] if len(W)==1 else ([row["b"],-10**6] if r==0 else [-row["a"],10**6])
        for (m,n),(num,den) in zip(order,t):
            w=Q(num,den*4**(m+n)*fac(m)*fac(n))
            for i,x in enumerate(sign):
                add(co,(m,n,i),x*w)
    scale=lcm(*(v.denominator for v in co.values()))
    # First keep exponents of the two arguments of f separate.
    A={}
    for (m,n,h),w in co.items():
        x=int(w*scale)
        for (u,y),a in f(m).items():
            for (v,z),b in f(n).items():
                add(A,(u,v,y+z+h),x*a*b)
    B={}
    for (u,v,j),a in A.items():
        for i,h,b in angular(u,v,k//2):
            add(B,(i,j,h),a*b)
    div=gcd(*B.values())
    assert div>0 and all(i+2*h<=k for i,j,h in B)
    return {key:x//div for key,x in B.items() if x},Q(scale*(2**(k//2))*fac(k//2)**2,div)

def spins(l,t):
    return range(max(0,l-2*t),l+2*t+1,2)

def times_coord(v):
    """Multiply a Legendre series by cos theta."""
    ans=[Q(0)]*(len(v)+1)
    for i,a in enumerate(v):
        if i: ans[i-1]+=a*Q(i,2*i+1)
        ans[i+1]+=a*Q(i+1,2*i+1)
    return ans

def less(v,w,fac=1):
    assert len(v)>=len(w)
    return [fac*a-(w[i] if i<len(w) else 0) for i,a in enumerate(v)]

@cache
def source(i,m):
    """Coefficients of d and of 1 in D_m(d) P_i, (B10)."""
    p=[Q(0)]*i+[Q(1)]
    t0,t1=p,times_coord(p)
    u0=[Q(0)]
    u1=[i*a for a in t1]
    if i:u1[i-1]-=i
    for _ in range(1,2*m):
        t0,t1=t1,less(times_coord(t1),t0,2)
        u0,u1=u1,less(times_coord(u1),u0,2)
    t1=[4*x for x in t1]
    t1[i]+=2
    return t1,[4*x for x in u1]

def divide(poly,a,b):
    """Test exact division of an integer polynomial by a+b*x, b positive."""
    if len(poly)==1:
        return [0] if poly[0]==0 else None
    z=list(poly)
    div=[0]*(len(z)-1)
    for k in range(len(z)-1,0,-1):
        q,r=divmod(z[k],b)
        if r: return None
        div[k-1]=q
        z[k-1]-=a*q
    return div if z[0]==0 else None

@cache
def numerators(l,M):
    """A common positive denominator and integer numerators in lambda for ALL heights."""
    N={(0,l):[1]}
    D=[1]
    for m in range(1,M+1):
        co={}
        facs={}
        scale=1
        for j in spins(l,m):
            a,b=2*m*(2*m-3)+j*(j+1)-l*(l+1),4*m
            g=gcd(a,b)
            facs[j]=a//g,b//g
            for t,i in N:
                if abs(i-j)>2*(m-t):continue
                x,y=source(i,m-t)
                u,v=x[j]/g,(y[j]+2*t*x[j])/g
                co[t,i,j]=v,u
                scale=lcm(scale,u.denominator,v.denominator)
        new={j:[0]*(len(D)+1) for j in facs}
        for (t,i,j),(v,u) in co.items():
            for r,c in enumerate(lin(N[t,i],int(v*scale),int(u*scale))):
                new[j][r]+=c
        # A successful division means this denominator factor is unnecessary.
        for j in list(facs):
            q=divide(new[j],*facs[j])
            if q is not None:
                assert lin(q,*facs[j])==new[j] or not any(new[j])
                new[j]=q
                del facs[j]
        def lift(v,skip=None):
            for j,(a,b) in facs.items():
                if j!=skip:v=lin(v,a,b)
            return v
        D=lift([scale*x for x in D])
        N={key:lift([scale*x for x in poly]) for key,poly in N.items()}
        N.update({(m,j):lift(poly,j) for j,poly in new.items()})
        assert all(len(u)==len(D) for u in N.values())
        common=gcd(*D,*(a for v in N.values() for a in v))
        D=[a//common for a in D]
        N={k:[a//common for a in v] for k,v in N.items()}
    return N,D

# Put Q(sqrt(2)) coefficients into an integer LOWER polynomial on nonnegative variables.
ONE=1<<768
ROOT=isqrt(2*ONE*ONE)
def down(a,b):
    # ONE*(a + b*sqrt(2)) >= down(a,b)
    return ONE*a+ROOT*b+min(b,0)

@cache
def radial(t,i):
    """r_*^(2t) * sqrt(2)^i in Z[sqrt(2)]."""
    a,b=1,0
    for _ in range(t):a,b=17*a-24*b,17*b-12*a
    for _ in range(i):a,b=2*b,a
    return a,b

def fixed(B,j):
    J=j*(j+1)
    c={}
    for (i,h,r),v in B.items():add(c,(i,h),v*J**r)
    return {k:x for k,x in c.items() if x}

def identity(B):
    return {(h,):v for (i,h,r),v in B.items() if i==r==0}

def block_poly(F,l,M):
    """Full heights 0 to M with the common denominator, in lambda,p."""
    N,D=numerators(l,M)
    ans={}
    # Sum in spin first. The integer polynomials N_{t,j} share one denominator.
    groups=defaultdict(dict)
    for (t,j),coeffs in N.items():
        for (i,h),v in F[j].items():
            a=groups[t,i,h]
            for s,c in enumerate(coeffs):add(a,s,c*v)
    for (t,i,h),w in groups.items():
        a,b=radial(t,i)
        shift=[C(i,s)*(2*t)**(i-s) for s in range(i+1)]
        for n,q in w.items():
            m=down(q*a,q*b)
            for s,v in enumerate(shift):
                add(ans,(n+s,h),v*m)
    return ans

def tail(F,k):
    """d^(-k) times single state in 1/d,p at fixed spin."""
    out={}
    for (i,h),v in F.items():
        a,b=radial(0,i)
        add(out,(k-i,h),down(v*a,v*b))
    return out

def large(B,k):
    """d^(-k) times single state in (j+1)/d, 1/(j+1), p."""
    out={}
    for (i,h,r),v in B.items():
        a,b=radial(0,i)
        assert k-i>=2*r
        for u in range(r+1):
            s=v*C(r,u)*(-1)**u
            add(out,(k-i,k-i-2*r+u,h),down(a*s,b*s))
    return out
