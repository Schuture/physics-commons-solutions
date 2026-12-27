"""Integer intervals for the alternate proof. No floating-point operations.

Every fixed point center and radius uses scale B. Matrix entries can have
one uniform absolute error. For polynomials use one error for the entire
value on the square [-1,1]^2.
"""
from functools import lru_cache
from math import factorial, isqrt
from flint import fmpz_mat as Matrix, fmpq as Q
from equations import ensure

BITS=448
B=1<<BITS
SHIFT=1024
D=1<<SHIFT
ROOT=isqrt(2*D*D)
ensure(ROOT*ROOT<2*D*D<(ROOT+1)**2)


def scale(x):
    """Floor of B*x."""
    if isinstance(x,int):return x*B
    return int((Q(x)*B).floor())


def quad(a,b):
    """Round B*(a+b sqrt(2)) with absolute error at most 2."""
    if not b:return scale(a)
    ensure(B*abs(b)<=D,'increase precision in sqrt bracket')
    return scale(a+b*Q(ROOT,D))


def upper(x):
    """Ceiling of x/B, for integer x."""
    return -((-x)>>BITS)


def maxabs(M):
    return max(abs(int(x)) for x in M.entries())


class Approx:
    """(Z + [-e,e])/B, independently for every entry."""
    def __init__(self,Z,e=2):
        ensure(Z.nrows() and Z.ncols() and e>=0)
        self.Z=Z
        self.e=e
        self.norm=maxabs(Z)

    def __add__(self,T):
        return Approx(self.Z+T.Z,self.e+T.e)

    def __sub__(self,T):
        return Approx(self.Z-T.Z,self.e+T.e)

    def __matmul__(self,T):
        m=self.Z.ncols()
        ensure(m==T.Z.nrows())
        Z=self.Z*T.Z
        err=upper(m*(self.norm*T.e+self.e*(T.norm+T.e)))+1
        return Approx(Matrix(Z.nrows(),Z.ncols(),[v>>BITS for v in Z.entries()]),err)

    def repack(self,rows):
        s=self.Z.nrows()*self.Z.ncols()
        ensure(s%rows==0)
        return Approx(Matrix(rows,s//rows,self.Z.entries()),self.e)

    def only(self,i):
        return Approx(Matrix([[self.Z[i,k] for k in range(self.Z.ncols())]]),self.e)

    def apply(self,forms):
        """Linear combinations of interval polynomials, one per row."""
        A=self.Z
        n=A.nrows()
        m=A.ncols()
        ensure(m<=forms.height)
        Y,T,weight=forms.head(m)
        centers=A*Y
        product=Matrix(n,m,[abs(v) for v in A.entries()])*T
        err=self.e*weight
        width=Y.ncols()
        z=centers.tolist()
        return [Jet(forms.order,[int(v)>>BITS for v in row],width+upper(int(product[i,0])+err))
                for i,row in enumerate(z)]


@lru_cache(None)
def indices(t):
    return [(k-j,j) for k in range(t+1) for j in range(k+1)]


@lru_cache(None)
def slots(t):
    def pos(i,j):
        return (i+j)*(i+j+1)//2+j if i+j<=t else -1
    return [[pos(i+p,j+q) for p,q in indices(t)] for i,j in indices(t)]


class Jet:
    """A bivariate power polynomial plus a pointwise absolute error."""
    __slots__=('t','c','r')
    def __init__(self,t,c,r):
        ensure(len(c)==len(indices(t)) and r>=0)
        self.t=t
        self.c=c
        self.r=r

    def __add__(self,x):
        if isinstance(x,int):
            v=self.c.copy()
            v[0]+=B*x
            return Jet(self.t,v,self.r)
        ensure(x.t==self.t)
        return Jet(self.t,[a+b for a,b in zip(self.c,x.c)],self.r+x.r)
    __radd__=__add__

    def __neg__(self):
        return Jet(self.t,[-v for v in self.c],self.r)

    def __sub__(self,x):
        return self+(-x)

    def times(self,n):
        return Jet(self.t,[a*n for a in self.c],abs(n)*self.r)

    def divide(self,n):
        ensure(n>0)
        return Jet(self.t,[a//n for a in self.c],len(self.c)+(self.r+n-1)//n)

    def norm(self):
        return sum(map(abs,self.c))

    def __mul__(self,x):
        if isinstance(x,int):return self.times(x)
        t=self.t
        ensure(x.t==t)
        z=[0]*len(self.c)
        err=(x.norm()+x.r)*self.r+self.norm()*x.r
        table=slots(t)
        nz=[(j,y) for j,y in enumerate(x.c) if y]
        for i,a in enumerate(self.c):
            if a:
                m=table[i]
                for j,b in nz:
                    v=a*b
                    k=m[j]
                    if k<0:err+=abs(v)
                    else:z[k]+=v
        return Jet(t,[a>>BITS for a in z],upper(err)+len(z))
    __rmul__=__mul__

    def power_list(self,n):
        xs=[constant(self.t,1)]
        for _ in range(n):xs.append(xs[-1]*self)
        return xs


def constant(t,a):
    return Jet(t,[scale(a)]+[0]*(len(indices(t))-1),0 if isinstance(a,int) else 1)


def linear(t,center,u,v):
    c=[scale(center),scale(u),scale(v)]+[0]*(len(indices(t))-3)
    return Jet(t,c,3)


class Forms:
    def __init__(self,seq):
        self.seq=seq
        self.height=len(seq)
        self.order=seq[0].t
        ensure(all(f.t==self.order for f in seq))
        self.memo={}

    def head(self,m):
        if m not in self.memo:
            U=self.seq[:m]
            self.memo[m]=(Matrix([f.c for f in U]),Matrix([[f.r] for f in U]),sum(f.norm()+f.r for f in U))
        return self.memo[m]


def horner(vector,x):
    z=constant(x.t,0)
    for v in reversed(vector):z=z*x+v
    return z


@lru_cache(None)
def log_interval():
    """Enclose log(1/(4R)) = 2 atanh((16 sqrt(2)-15)/41).

    All logarithm arithmetic uses scaled positive integers with directed
    rounding. No library special functions are called.
    """
    lo=B*(16*ROOT-15*D)//(41*D)
    hi=lo+2
    ensure(0<lo<hi and 5*hi<B and 16*B<41*D)
    a,b=lo,hi
    low=high=0
    n=110
    for i in range(n):
        k=2*i+1
        low+=2*a//k
        high+=(2*b+k-1)//k
        a=(a*lo*lo)>>(2*BITS)
        b=upper(upper(b*hi)*hi)
    # Discarded positive terms <= (2/(1-1/25))*(1/5)^(2n+1).
    ensure(50*B<24*5**(2*n+1))
    return low,high+1


def light_factor(e_minus_s):
    """Enclose (4R)^(s-e). Use 106 terms beyond the constant."""
    t=e_minus_s.t
    a,b=log_interval()
    k=Jet(t,[a]+[0]*(len(indices(t))-1),b-a)
    x=e_minus_s*k
    ensure(x.norm()+x.r<=B,'exponential argument')
    n=106
    y=constant(t,1)
    for i in range(n,0,-1):y=1+(y*x).divide(i)
    ensure(factorial(n+1)>3*B,'exponential remainder')
    return Jet(t,y.c,y.r+1)
