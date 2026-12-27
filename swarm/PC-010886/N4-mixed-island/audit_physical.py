#!/usr/bin/env python3
"""Spot checks with the physical normalization and no Arb arithmetic.

This check uses the separate z-series reconstruction and the differential
equation method of forming the derivative functional. It checks finite
sums at rational parameters, independently of the cleared positive
polynomial tests in verify.py. The latter are needed for the proof.
"""
import sys,json,argparse
from time import perf_counter
from math import isqrt
from fractions import Fraction
from pathlib import Path
from functools import lru_cache
from flint import fmpq as Q,ctx
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'alternate'))
from equations import monomials,derivatives,ensure
from dyadic import B,constant,light_factor
from audit_fourier import exact_moments,basis


class I:
    """Rational end points."""
    def __init__(self,a,b=None):
        self.a=Q(a)
        self.b=Q(b) if b is not None else self.a
        ensure(self.a<=self.b)

    def __add__(self,x):
        x=interval(x)
        return I(self.a+x.a,self.b+x.b)

    __radd__=__add__

    def __mul__(self,x):
        x=interval(x)
        data=[a*b for a in [self.a,self.b] for b in [x.a,x.b]]
        return I(min(data),max(data))

    __rmul__=__mul__

    def strict(self,*where):
        ensure(self.a>0,'not strict',where)
        return self


def interval(x):
    return x if isinstance(x,I) else I(x)


def algebraic(a,b):
    """At least 480 bits of absolute precision for a + b sqrt(2)."""
    t=480+max(0,abs(int(b.numerator)).bit_length()-int(b.denominator).bit_length()+1)
    N=1<<t
    k=isqrt(2*N*N)
    ensure(k*k<2*N*N<(k+1)**2 and abs(b)*(1<<480)<=N)
    return I(Q(k,N),Q(k+1,N))*b+a


def power(d):
    """(4R)^d via the integer atanh + exponential calculation."""
    v=light_factor(constant(0,d))
    lo,hi=v.c[0]-v.r,v.c[0]+v.r
    ensure(hi>=lo>0)
    return I(Q(B,hi),Q(B,lo))


@lru_cache(maxsize=24)
def moments(L,d,l,q,N):
    ensure(monomials(L)==basis(L))
    return exact_moments(L,d,l,q,N)


def dot(terms,f,m):
    x,y=Q(0),Q(0)
    ensure(len(f)==len(m)==len(terms))
    for (a,b),w,(u,v) in zip(terms,f,m):
        if a%2:u,v=2*v,u
        x+=w*u
        y+=w*v
    return algebraic(x,y)


def positive(G,*detail):
    x,y,z=G  # middle doubled
    x.strict(*detail)
    z.strict(*detail)
    (x*z*4+y*y*(-1)).strict(*detail)


def wedge(G,ends,*detail):
    a,b,c,d=ends
    x,y,z=G
    for i,j,k,l in [(a,b,a,b),(a,b,c,d),(c,d,c,d)]:
        (x*(i*k)+y*((i*l+j*k)/2)+z*(j*l)).strict(*detail)


class Row:
    def __init__(self,r):
        self.row=r
        self.L=r['L']
        self.K=r['K']
        h=(self.L+1)*(self.L+3)//8
        ensure(len(r['alpha'])==5*h)
        self.terms=monomials(self.L)
        self.F=[derivatives(self.L,r['alpha'][j*h:(j+1)*h],int(j!=4)) for j in range(5)]

    def at(self,s,e,regular=True,threshold=Q(3)):
        r=self.row
        F=[[p(z) for p in v] for v,z in zip(self.F,[s,e]+[(s+e)/2]*3)]
        def apply(i,m):
            return dot(self.terms,F[i],m)
        def even(m):
            return [apply(0,m),apply(2,m)+apply(4,m),apply(1,m)]
        def odd(m,alt,ell):
            return apply(2,m)+apply(4,m)*(-1)+apply(3,alt)*((-1)**ell)
        ident=sum((I(F[j][0]) for j in (0,1,2,4)),I(0))
        J=even(moments(self.L,e,0,Q(0),self.K-1)[0])
        odd_s=odd(*moments(self.L,s,0,e-s,self.K-1),0)
        U=[x*power(e) for x in J]
        U[0]+=odd_s*power(s)
        rays=[Q(w) for w in r.get('wedge',[])]
        if 'ward' in r:
            # P_T = (4R)^3 (s,e) U (s,e)^t, including the retained descendants.
            T=even(moments(self.L,Q(3),2,Q(0),self.K-4)[0])
            positive(T,'Ward multiplet')
            R4=algebraic(Q(12),Q(-8))
            P=(T[0]*(s*s)+T[1]*(s*e)+T[2]*(e*e))*R4*R4*R4
            (ident*Q(str(Fraction(r["ward"])))+P).strict('Ward condition')
        elif 'ends' in r:
            ensure(len(r['ends'])==2 and len(rays)==4)
            for v in r['ends']:
                wedge([U[0]+ident*(1/Q(v)**2),*U[1:]],rays,'joint light',v)
        elif 'ope' in r:
            i,sign,v=r['ope']
            (ident*sign).strict('signed identity')
            U[2*i]+=ident*(1/Q(v)**2)
        else:
            ident.strict('identity')
        if 'ends' not in r:
            if rays:wedge(U,rays,'light')
            else:positive(U,'light')
        if regular:
            for l,d in [(0,threshold),(2,Q(3)),(6,Q(17,2))]:
                n=self.K-1 if l==0 else max(1,self.K-2-l)
                positive(even(moments(self.L,d,l,Q(0),n)[0]),'regular even',l)
            for l,d in [(0,threshold),(1,Q(2001,1000)),(2,Q(13,4))]:
                n=self.K-1 if l==0 else max(1,self.K-2-l)
                odd(*moments(self.L,d,l,e-s,n),l).strict('regular odd',l)
            # Raw state at the start of the omitted region, at both ends
            # of 0 <= J <= K^2, with both sign choices.
            for J in [0,1,self.K*self.K]:
                m=[(Q(self.K**a*J**b),Q(0)) for a,b in self.terms]
                positive(even(m),'tail even',J)
                for l in [0,1]:odd(m,m,l).strict('tail odd',l,J)


def check(label,corner):
    t=perf_counter()
    group,i=label.split('#')
    r=json.loads((HERE/'certificates'/(group+'.jsonl')).read_text().splitlines()[int(i)-1])
    a,b,c,d=[Q(z,10**9) for z in r['box']]
    row=Row(r)
    print(label,'independent derivative polynomials',row.L,row.K,round(perf_counter()-t,2),'s',flush=True)
    row.at((a+b)/2,(c+d)/2)
    print('PASS midpoint, all light tests, six regular multiplets and nine tail tests',
          round(perf_counter()-t,2),'s',flush=True)
    if corner:
        for s in (a,b):
            for e in (c,d):
                row.at(s,e,False)
                print('PASS light test at',s,e,round(perf_counter()-t,2),'s',flush=True)


def tests():
    for n in (-125,0,845):
        x=algebraic(Q(n,11),Q(n,9))
        x0=I(Q(n,11))+I(Q(n,9))*I(1,2)
        ensure(x0.a<=x.a<=x.b<=x0.b)
    p=power(Q(1))
    ensure(0<p.a<p.b<1 and (12-p.a)**2>=128>=(12-p.b)**2)
    for pair in [(I(-2,3),I(-7,-2)),(I(3,7),I(-10,11))]:
        x,y=pair
        z=x*y
        for a in range(int(x.a),int(x.b)+1):
            for b in range(int(y.a),int(y.b)+1):
                ensure(z.a<=a*b<=z.b)
    print('Directed products and (4R) interval OK',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('rows',nargs='+',help='certificate references, file stem and one-based line separated by #')
    parser.add_argument('--corners',action='store_true')
    args=parser.parse_args()
    ctx.threads=1
    tests()
    for label in args.rows:check(label,args.corners)
    print('PHYSICAL POINT AUDIT PASSED',len(args.rows),'rows')
