#!/usr/bin/env python3
"""Exact polynomials and certified dyadic plane-wave matrices for the gap test.

Python integers do the proof work here.  All floating routines propose
coefficients or an approximate inverse.  Neither accuracy nor convergence of
these floating routines is assumed.  Run with assertions enabled.
"""
import math
import itertools as it
from functools import lru_cache
from fractions import Fraction as F
import numpy as np

if not __debug__:
    raise RuntimeError("do not use -O")
choose = math.comb
D = 1 << 46                       # coefficient denominator
PAD = D >> 22                     # dyadic one-sided padding
TOL = F(1, 1 << 18)               # uniform reciprocal polynomial tolerance


def add(a,b):
    return [x+y for x,y in it.zip_longest(a,b,fillvalue=0)]


def mul(a,b):
    out=[0]*(len(a)+len(b)-1)
    for j,x in enumerate(a):
        for l,y in enumerate(b):
            out[j+l] += x*y
    return out


def beta_poly(n,j,c):
    # Numerator over 2**n, for integer c. u in [-1,1].
    assert 0 < j <= n and 1 < c <= 16
    a = [2**n] + [0]*n
    for t in range(j,n+1):
        b=mul([choose(t,i) for i in range(t+1)],
              [(-1)**i * choose(n-t,i) for i in range(n-t+1)])
        a=add(a,[v*(c-1)*choose(n,t) for v in b])
    return a, 2**n


def inverse_candidate(n,j,c,d):
    # Heuristic. Exact test follows.
    import scipy.special as sp
    from scipy.fft import dct
    t=np.arange(d+1)
    u=np.cos(np.pi*(t+.5)/(d+1))
    a=1/(1+(c-1)*sp.betainc(j,n+1-j,(u+1)/2))
    v=dct(a,type=2)/(d+1)
    v[0]*=.5
    w=[int(round(float(x)*D)) for x in v]
    a=[1]
    b=[0,1]
    q=[w[0]]
    for i in range(1,d+1):
        q=add(q,[w[i]*x for x in b])
        a,b=b,add([0]+[2*x for x in b],[-x for x in a])
    return q,D


def uniform_bound(p,den,limit):
    # Test a monomial polynomial on [-1,1] via Bernstein subdivision.
    # Return the number of subintervals certified. Fail if depth is excessive.
    n=len(p)-1
    # substitute u=2t-1
    t=[sum(choose(l,i)*(-1)**(l-i)*p[l] for l in range(i,n+1))*2**i
       for i in range(n+1)]
    # Bernstein coefficients multiplied by n!
    fact=[math.factorial(i) for i in range(n+1)]
    w=[t[i]*fact[i]*fact[n-i] for i in range(n+1)]
    b=[sum(choose(j,i)*w[i] for i in range(j+1)) for j in range(n+1)]
    def rec(h,depth):
        if max(map(abs,h))*limit.denominator <= (den*fact[n]*limit.numerator << (n*depth)):
            return 1
        assert depth < 12, "reciprocal polynomial did not certify"
        left=[];right=[]
        for j in range(n+1):
            left.append(h[0] << (n-j))
            right.append(h[-1] << (n-j))
            h=[x+y for x,y in zip(h,h[1:])]
        return rec(left,depth+1)+rec(right[::-1],depth+1)
    return rec(b,0)


@lru_cache(None)
def trig(n,m):
    # Coefficients [X^((n-m)/2)](1+X)^(n-r)(1-X)^r for r=0,...,n.
    k=(n-m)//2
    assert n>=m>=0 and (n-m)%2==0
    # Krawtchouk recurrence from (1-X^2)g'=(n-2r-nX)g.
    def entry(r):
        a,b=0,1
        for l in range(k):
            num=(n-2*r)*b-(n-l+1)*a
            assert num%(l+1)==0
            a,b=b,num//(l+1)
        return b
    return [entry(r) for r in range(n+1)]


@lru_cache(None)
def power_coeff(n,abc):
    # At sorted nonnegative labels, exact Fourier coefficient of L**n
    # where L = 2*(cos(x+y-z)+cos(x-y+z)+cos(-x+y+z)-cos(x+y+z)).
    if n<abc[2] or any((n-m)%2 for m in abc):return 0
    a,b,c=[trig(n,m) for m in abc]
    vals=[0]*4
    for r in range(n+1):
        vals[r%4]+=choose(n,r)*a[r]*b[r]*c[r]
    re,im=vals[0]-vals[2],vals[3]-vals[1]    # (-i)^r
    x,y=[(1,0),(1,-1),(0,-1),(-1,-1),(-1,0),(-1,1),(0,1),(1,1)][sum(abc)%8]
    assert x*im+y*re==0
    z=x*re-y*im
    assert z%(1<<((n+1)//2))==0
    return z//(1<<((n+1)//2))


def signed_label(v):
    # cos X cos Y cos Z - sin X sin Y sin Z after shifts by pi/4.
    # For cos^(n-r) sin^r at negative m there is a factor (-1)^r.
    # Even r: phase is a multiple of pi/2 or pi/4. For odd # sign flips,
    # conjugate the sum over r before applying the phase.
    a=tuple(sorted(map(abs,v)))
    t=sum(1 for k in v if k<0)
    if t%2==0:
        exponent=sum(a)-sum(v)
    else:
        exponent=-sum(a)-sum(v)
    assert exponent%4==0
    return a,(-1)**(exponent//4 % 2)


def coeff_poly(p,den,abc):
    # Evaluate the desired Fourier coefficient at u=181*L/1024,
    # then round to nearest multiple of 1/D using exact rational arithmetic.
    n=len(p)-1
    z=sum((a*181**t*power_coeff(t,abc)) << (10*(n-t))
          for t,a in enumerate(p) if a)
    return round(F(z*D,den << (10*n)))


def make_tables(modes,n,j,c,degree,verbose=True):
    ep,den=beta_poly(n,j,c)
    ep2=mul(ep,ep)
    q,dq=inverse_candidate(n,j,c,degree)
    err=mul(ep,q)
    err[0]-=den*dq
    parts=uniform_bound(err,den*dq,TOL)
    if verbose: print(f"reciprocal: deg {degree}, |PQ-1| <= {TOL}, {parts} Bernstein leaves",flush=True)
    recipes=[(ep,den),(ep2,den**2),(q,dq)]
    @lru_cache(None)
    def get(a):
        return tuple(coeff_poly(p,d,a) for p,d in recipes)
    @lru_cache(None)
    def signed(v):
        a,s=signed_label(v)
        return tuple(s*z for z in get(a))
    tables=np.array([[signed(tuple(map(int,x-y))) for y in modes] for x in modes],
                     dtype=np.int64).transpose(2,0,1)
    for mat in tables: assert np.array_equal(mat,mat.T)
    if verbose: print("label orbits",get.cache_info().currsize,flush=True)
    return tables


def gram_bounds(modes,mat,c,alpha,verbose=True):
    """dyadic enclosures of B_eff^{-1} from below and P eps^-1 P from above."""
    N=len(modes)
    assert 0<alpha<=1 and N<=2048
    B,S,Q=[v.astype(object) for v in mat]
    I=np.eye(N,dtype=object)
    p,den=alpha.numerator,alpha.denominator
    T=den*D*B+p*(D*S-B@B)
    d=den*D*D
    # T/d approximates M=B_true+alpha*(S_true-B_true^2)
    err=F(N,2*D)
    delta=err*(1+alpha*(1+2*c+err))
    xf=np.linalg.inv(T.astype(float)/float(d))
    X=np.rint((xf+xf.T)*(.5*D)).astype(np.int64).astype(object)
    # CARE: np.int64.astype(object) gives Python ints. Check before arithmetic.
    assert all(type(v) is int for M in (B,S,T,X) for v in M.flat)
    assert np.array_equal(X,X.T)
    # Norm of I-MX controlled by the exact residual of the rounded matrices.
    # T and X are symmetric separately. Their product need not be symmetric.
    def normbound(A):
        H=abs(A)
        return max(max(map(sum,H)),max(map(sum,H.T)))
    res=F(normbound(d*D*I-T@X),d*D)+delta*F(normbound(X),D)
    assert res < F(PAD,D)
    # M>=I => error in inverse at most res.
    lo=X-PAD*I
    assert TOL*D == int(TOL*D) and err < F(PAD,D)
    hi=Q+(int(TOL*D)+PAD)*I
    if verbose: print("inverse residual bound %.8g, padding %.8g"%(float(res),PAD/D),flush=True)
    for m in (lo,hi):
        assert max(map(abs,m.flat)) < 2*D and np.array_equal(m,m.T)
    return np.array(lo,float)/D,np.array(hi,float)/D
