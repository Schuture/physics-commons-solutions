"""Finite diagnostics for the two-copy and polynomial formulas.
Exact integer/rational weights throughout. mpmath only at the final display.
"""
from fractions import Fraction as Q
from math import comb, factorial, prod
from functools import lru_cache
import mpmath as mp
mp.mp.dps=60

@lru_cache(None)
def pascal(n,k):
    return comb(n,k)

def mask(n,h):
    # l photons exchanged each way, j positive exchange coordinates.
    # On a marked coordinate, sum_{a>=1} (a choose t) z^a =
    # z^t/(1-z)^(t+1) for t>=1; on unmarked coordinates z/(1-z).
    norm=comb(n-1,h-1)**2
    trans=[norm]
    for l in range(1,n+1):
        trans.append(sum(pascal(h,j)*pascal(l-1,j-1)*pascal(n+j-1,h+l-1)**2
                      for j in range(max(1,l+h-n),1+min(l,h))))
    powers=[sum(trans[l]*pascal(n-l,d-l) for l in range(d+1)) for d in range(n+1)]
    # Triangular elimination with common integer denominator (2n+1)!.
    den=factorial(2*n+1)
    powers=[v*den for v in powers]
    spin=[0]*(n+1)
    for d in range(n,-1,-1):
        val,rem=divmod(powers[d],pascal(2*d,d))
        assert not rem and val>=0
        spin[d]=val
        for l in range(d):
            powers[l]-=val*pascal(d+l,l)*pascal(d,l)
    assert sum(spin)==den*norm
    assert sum(v*j*(j+1)*h for j,v in enumerate(spin))==den*norm*(n*h+n*n)
    return [Q(v,den*norm) for v in spin]

def flat(n,h):
    def dim(l):
        return 0 if l<0 else pascal(l+h-1,l)
    W=[dim(n-j)*dim(n+j) for j in range(n+2)]
    return [Q(a-b,W[0]) for a,b in zip(W,W[1:])]

def inp(n,k):
    # Evaluate C3 on integer double steps.
    N=n//2
    def df(start,cnt):
        return prod(range(start,start+2*cnt,2))
    out=[Q(0)]*(n+1)
    for l in range(N+1):
        J=2*l
        t=N-l
        out[J]=Q(factorial(N)**2*pascal(2*l,l)**2*df(k-1,t)*df(k+2*N,l)*2**t,
                 factorial(J)*factorial(t)*pascal(2*J,J)*df(2*J+3,t)*df(k,N))
    assert sum(out)==1
    return out

def fit(b,p,j):
    # Orthogonalization in unscaled Casimir in rationals.
    def dot(a,c):
        return sum(x*y*z for x,y,z in zip(a,c,p))
    basis=[]
    result=[Q(0)]*len(b)
    for l in range(j+1):
        v=[Q((x*(x+1))**l) for x in range(len(b))]
        for u in basis:
            r=dot(v,u)/dot(u,u)
            v=[x-r*y for x,y in zip(v,u)]
        basis.append(v)
        r=dot(b,v)/dot(v,v)
        result=[x+r*y for x,y in zip(result,v)]
    return result

def show(x):
    if isinstance(x,Q): x=mp.mpf(x.numerator)/x.denominator
    return mp.nstr(x,11)
def sectors(n):
    m=n
    h=m//2
    ph,pf,pm=flat(n,h),flat(n,m),mask(n,h)
    B=[x/y for x,y in zip(pm,ph)]
    def dot(p,q):
        return sum(x*y/z for x,y,z in zip(p,q,pf))
    pi=inp(n,m)
    pi0=inp(n,m//2)
    second=dot(pi,pm)
    var=second-dot(pi,ph)
    var2=second-dot(pi,[a*b for a,b in zip(fit(B,ph,2),ph)])
    assert var>=var2>=0
    print(m, show(second),show(asmp(dot(pi0,pm))/mp.root(m,4)),
          show(m*var),show(m**2*var2),show(mp.sqrt(m)*asmp(pi[0])/mp.sqrt(4/mp.pi)),flush=True)
    pascal.cache_clear()

def asmp(x):
    return mp.mpf(x.numerator)/x.denominator

if __name__=='__main__':
    print('m, open E[L^2], critical E[L^2]/m^.25, open m E|L-L0|^2, open m^2 E|L-L2|^2, spin zero ratio')
    for n in (8,16,32,64,128,256,512): sectors(n)
    mu=Q(7,1296)
    integ=mp.gamma(mp.mpf(1)/4)/(4*mp.root(asmp(mu),4))
    print('limits',show(2/mp.sqrt(3)),show(2*mp.sqrt(2/(3*mp.pi))*integ/3),show(8/(3*mp.sqrt(3))), '---',show(mp.pi/4))

