#!/usr/bin/env python3
"""Exact spin-weight and projection checks at the physical transition.

Here k=m/2, v=2 and h=m/2, n=m. Choose small fixed j for finite
diagnostics. These values are not the asymptotic D1 sufficiency cutoffs.
"""
from math import factorial, comb, prod, lcm
from fractions import Fraction as Q
from time import perf_counter
import argparse
from check_identities import dim, legendre_weights, positive_transfer, ph, solve


def symbolic_checks():
    import sympy as sy
    a,v,b,x = sy.symbols('a v b x',positive=True)
    def E(k,v):
        return (k+v)*sy.log(k+v)-k*sy.log(k)-v*sy.log(v)
    F = E(a,v)/2+E(b,v)-E(1,v)
    f = sy.diff(F,v,2)
    assert sy.factor(f+a/(2*v*(a+v))-(1-b)/((b+v)*(1+v)))==0
    poly=(2*(1-b)-a)*v**2+a*(1-3*b)*v-a*b
    assert sy.factor(2*v*(a+v)*(b+v)*(1+v)*f-poly)==0
    center=(2-a*(3+v))/(2*(1+v)*(a+v)*(2+v))
    assert sy.factor(f.subs(b,v/(1+v))-center)==0
    beta=(1+(2-a)*x)/(1+a*x)**2
    assert sy.factor(1-beta-x*(a*(3+a*x)-2)/(1+a*x)**2)==0


def legendre_by_integration(t,n,den):
    # Invert independently by integrating u^b times the Legendre polynomial
    # over u in [-1,0]. Rodrigues and b integrations give the rational factor
    # (-1)^(b-J)(b!)^2/((b-J)! (b+J+1)!) when b>=J, zero otherwise.
    ints = [int(v) for v in t]
    # a[b] is [u^b] in the transform times den.
    a = [0]*(n+1)
    for l,v in enumerate(ints):
        f=v
        for b in range(l,n+1):
            a[b]+=f
            f=f*(n-b)//(b+1-l)
    big=factorial(2*n+1)
    p=[0]*(n+1)
    for b in range(n+1):
        # J=0 coefficient.
        coef=(big//(b+1))*(-1 if b%2 else 1)*a[b]
        for J in range(b+1):
            p[J]+=coef
            coef=-coef*(b-J)//(b+J+2)
    vals=[Q(v*(2*J+1),den*big) for J,v in enumerate(p)]
    assert sum(vals)==1 and min(vals)>=0
    return vals


def integer_transfer(n,h):
    # Sum w>=1 from the exact occupancy formula. Recurrences avoid repeatedly
    # constructing binomials near the center.
    den = comb(n-1,h-1)**2
    t = [den]
    for l in range(1,n+1):
        w0=max(1,h+l-n)
        w1=min(l,h)
        mul=comb(h,w0)*comb(l-1,w0-1)
        f=comb(n+w0-1,h+l-1)
        s=0
        for w in range(w0,w1+1):
            s+=mul*f*f
            mul=mul*(h-w)*(l-w)//(w*(w+1))
            f=f*(n+w)//(n+w+1-h-l)
        t.append(s)
    return t,den


def p_input(n,k):
    N=n//2
    assert k%2==0 and n%2==0
    K=k//2
    # Twice the initial terms of the two half-integer rising products
    # are 2*K-1 and 2*J+3.
    out=[Q(0)]*(n+1)
    base=factorial(N)**2
    den=prod(range(K,K+N))
    for l in range(N+1):
        J=2*l
        s=N-l
        top=base*comb(2*l,l)**2*prod(range(2*K-1,2*K-1+2*s,2))*prod(range(K+N,K+N+l))
        bot=factorial(J)*factorial(s)*comb(2*J,J)*prod(range(2*J+3,2*J+3+2*s,2))*den
        out[J]=Q(top,bot)
    assert sum(out)==1 and min(out)>=0
    return out


def to_int(p):
    d=lcm(*(t.denominator for t in p))
    return [t.numerator*(d//t.denominator) for t in p],d


def moments(p,y,degree):
    scaled,den=to_int(p)
    moments=[]
    for _ in range(degree+1):
        moments.append(Q(sum(scaled),den))
        scaled=[a*b for a,b in zip(scaled,y)]
    return moments


def run(m,degrees):
    start=perf_counter()
    h=k=m//2
    n=m
    t,den=integer_transfer(n,h)
    p=legendre_by_integration(t,n,den)
    flat=ph(n,h)
    inp=p_input(n,k)
    full=ph(n,m)
    if m<=64:
        small=positive_transfer(n,h)
        assert [Q(v,den) for v in t] == list(small.values())
        assert legendre_weights(small,n)==p
    Y=[J*(J+1) for J in range(n+1)]
    degree=min(n,max(degrees))
    tm=moments(p,Y,degree)
    tf=moments(flat,Y,2*degree)
    B=[v/u for v,u in zip(p,flat)]
    # Use integer J0=floor(m^(2/3)) for a reproducible central diagnostic.
    J0=0
    while (J0+1)**3<=m*m:
        J0+=1
    cut=perf_counter()
    for j in degrees:
        if j>n:
            continue
        c=solve([[tf[i+l] for i in range(j+1)] for l in range(j+1)], tm[:j+1])
        cc,denom=to_int(c)
        pol=[Q(sum(a*y**l for l,a in enumerate(cc)),denom) for y in Y]
        assert moments([x*f for x,f in zip(pol,flat)],Y,j)==tm[:j+1]
        ps=max(abs(x) for x in pol)
        envelope=sum(comb(n,i)**2*Q(dim(h,n),dim(h+2*i,n-i)) for i in range(j+1))**2
        assert ps<=envelope
        residual=[u-v for u,v in zip(B,pol)]
        if j==n:
            assert not any(residual)
        if j<=1:
            assert all(v==1 for v in pol)
        # The Haar second-moment residual must be nonnegative, though
        # individual spin residuals can have either sign.
        mse=sum((a*b/d)*r for a,b,d,r in zip(inp,flat,full,residual))
        assert mse>=0
        err=max(abs(x) for x in residual[:J0+1])
        cbits=max(max(abs(x.numerator).bit_length(),x.denominator.bit_length()) for x in c)
        pbits=max(max(abs(x.numerator).bit_length(),x.denominator.bit_length()) for x in p)
        print(f'{m},{j},{J0},{float(err):.7e},{float(ps):.7e},{float(mse):.7e},{pbits},{cbits},{cut-start:.3f},{perf_counter()-start:.3f}',flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--max-m',type=int,default=512)
    args=ap.parse_args()
    symbolic_checks()
    print('# Symbolic curvature, center and beta identities passed')
    print('m,j,J0,central_sup,Pstar,sector_mse,max_p_bits,max_projection_coeff_bits,spin_s,cumulative_s',flush=True)
    for m in (8,16,24,32,64,128,256,512,1024,2048,4096):
        if m<=args.max_m:
            run(m,[0,1,2,4,6,8,12,16])

