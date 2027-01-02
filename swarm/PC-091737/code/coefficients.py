"""Independent power-series checks for the geometric and determinant estimators."""
from itertools import combinations_with_replacement, permutations, product
from fractions import Fraction as Q
from math import factorial, prod, comb
from collections import Counter
import sympy as sp

kmax=6
N=3
# Householder. Signs chosen to break input symmetry.
U=[[Q((1 if i==j else 0)*7-i*j,7) for j in (1,2,3)] for i in (1,2,3)]
z=(-2,3,1)
assert all(sum(U[h][i]*U[h][j] for h in range(N))==(i==j) for i,j in product(range(N),repeat=2))
def permanent(A):
    return sum(prod(A[j][b] for j,b in enumerate(p)) for p in permutations(range(len(A))))
def meix(x,r,nu):
    # c^2 = nu/(1+nu), substitute w=t/c to clear square roots
    return sum((-1)**(r-h)*comb(x,h)*comb(r,h)/nu**h for h in range(min(x,r)+1))
def ray(row,k,nu):
    arr=[Q(1)]+[Q(0)]*k
    for i in range(N):
        old=arr
        arr=[sum(old[d-r]*meix(row.count(i),r,nu)*z[i]**r for r in range(d+1)) for d in range(k+1)]
    return arr[k]
def true_F(n,k,nu):
    out=Q(0)
    for row in combinations_with_replacement(range(N),n):
        per=permanent([[U[i][j] for j in range(n)] for i in row])
        out+=per*per*ray(row,k,nu)/prod(factorial(v) for v in Counter(row).values())
    return out
# Resummed determinant using the occupied subspace at arbitrary nu.
# For a polynomial truncated at t^k, expectation over the bounded angle law
# retains only the constant and linear part per label.
def det(A):
    out=0
    for p in permutations(range(len(A))):
        parity=sum(i<j and p[i]>p[j] for i,j in product(range(len(p)),repeat=2))
        out+=(-1)**parity*prod(A[i][j] for i,j in enumerate(p))
    return out
class Series:
    def __init__(self,data):
        if isinstance(data,(list,tuple)):
            self.a=tuple(map(Q,data))
            assert len(self.a)==kmax+1
        else:
            self.a=(Q(data),)+(Q(0),)*kmax
    def __neg__(self):
        return Series([-x for x in self.a])
    def __add__(self,b):
        if not isinstance(b,Series):b=Series(b)
        return Series([x+y for x,y in zip(self.a,b.a)])
    __radd__=__add__
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return -self+b
    def __mul__(self,b):
        if not isinstance(b,Series):b=Series(b)
        return Series([sum(self.a[i]*b.a[d-i] for i in range(d+1)) for d in range(kmax+1)])
    __rmul__=__mul__
    def inv(self):
        r=[1/self.a[0]]
        for d in range(1,kmax+1):
            r.append(-sum(self.a[i]*r[d-i] for i in range(1,d+1))/self.a[0])
        return Series(r)

def est_F(n,nu):
    V=sp.Matrix(U)[:,:n]
    E=sp.eye(N)-V*V.T/nu
    Z=sp.diag(*z)
    K=sp.zeros(n)
    coeffs=[K]
    for j in range(1,kmax+1):
        coeffs.append(V.T*Z*((-E*Z)**(j-1))*V/nu)
    h=[Series([M[a,a] for M in coeffs]) for a in range(n)]
    A=[[Series([M[a,b] for M in coeffs]) if a!=b else Series(0) for b in range(n)] for a in range(n)]
    t=Series([0,1]+[0]*(kmax-1))
    F0=det([[int(i==j)+t*Q(z[i]*E[i,j]) for j in range(N)] for i in range(N)]).inv()
    g=prod((1+2*r)*(1+r).inv()*(1+r).inv() for r in h)
    # per slot xi, d0 + d1*xi. At fixed t-degree p, xi degree <=p.
    # Enumerate monomials of det(I-AD), then invert by a geometric series.
    D0=[-(1+r).inv() for r in h]
    D1=[(1+r).inv()*(1+2*r).inv() for r in h]
    # Determinant is multiaffine in xi, so use inclusion-exclusion at 0/1
    # to get its coefficients. Drop xi^2 in the inverse, then sum.
    ds={}
    for S in range(2**n):
        d=[D0[a]+D1[a]*((S>>a)&1) for a in range(n)]
        ds[S]=det([[int(a==b)-A[a][b]*d[b] for b in range(n)] for a in range(n)])
    for a in range(n):
        for S in range(2**n):
            if S&(1<<a): ds[S]=ds[S]-ds[S^(1<<a)]
    inv={0:ds[0].inv()}
    for S in range(1,2**n):
        inv[S]=-inv[0]*sum(ds[T]*inv[S^T] for T in range(1,S+1) if T&S==T)
    return list((F0*g*sum(inv.values())).a)
def F_from_log(n,k,nu):
    # trace/log terms checked independently by direct polynomial log and exponential
    T=sp.Symbol('t')
    temp=sp.zeros(n)
    for a,b in product(range(n),repeat=2):
        temp[a,b]=sum(sp.Rational(U[i][a])*sp.Rational(U[i][b])*T*z[i]/(nu*(1+T*z[i])) for i in range(N))
    unnorm=permanent([[int(a==b)+temp[a,b] for b in range(n)] for a in range(n)])
    base=sp.series(sp.cancel(unnorm/prod(1+T*w for w in z)),T,0,k+1).removeO()
    b=[Q(base.coeff(T,i)) for i in range(k+1)]
    ell=[Q(0)]
    for i in range(1,k+1):ell.append(b[i]-sum((j*ell[j]*b[i-j] for j in range(1,i)),Q(0))/i)
    out=[Q(1)]
    for i in range(1,k+1):out.append(sum(j*ell[j]*out[i-j] for j in range(1,i+1))/i)
    return out
def thinning():
    eta=Q(3,5)
    for n in range(1,4):
        nu=Q(n,3)
        for x,r in product(range(8),range(8)):
            val=sum(comb(x,y)*eta**y*(1-eta)**(x-y)*meix(y,r,eta*nu) for y in range(x+1))
            assert val==meix(x,r,nu)
    print('geometric basis thinning: 192 tests passed')
def slots():
    # Exact colors for two modes, one has x=2 and roots 1 +/- sqrt(2)/2.
    # Use variables scaled by 1/c and a'=1/nu in the resulting expression.
    nu=Q(2,3)
    roots=[[1+sp.sqrt(2)/2,1-sp.sqrt(2)/2],[1]]
    for k in range(1,5):
        sums=[0]*(k+1)
        for g in product(range(k),repeat=3):
            X=[[-1+sum(k*weight/nu for h,weight in zip(colors,block) if h==j)
                for j in range(k)] for colors,block in zip([g[:2],g[2:]],roots)]
            for r in range(k+1):
                # Extract all colors, with the factorial normalization.
                v=sum(prod(X[int(i>=r)][p[i]] for i in range(k)) for p in permutations(range(k)))
                sums[r]+=v
        for r,total in enumerate(sums):
            assert sp.expand(total/(k**3*factorial(k))-meix(2,r,nu)*meix(1,k-r,nu))==0
    print('all colorings, counts (2,1), degrees 1 through 4 passed')
if __name__=='__main__':
    for n in range(1,4):
        assert [true_F(n,k,Q(1)) for k in range(kmax+1)]==est_F(n,Q(1))
        nu=Q(n,N)
        assert F_from_log(n,kmax,nu)==est_F(n,nu)==[true_F(n,k,nu) for k in range(kmax+1)]
    print('ray coefficients: both formulas, fillings 1/3, 2/3, 1 and degrees 0 through 6 passed')
    thinning()
    slots()
