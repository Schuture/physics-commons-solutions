"""Independent interval cross-check of the final low polynomials at rational points.

This diagnostic has no role in the full replay. The PDE path uses neither
the Legendre recurrence nor the moment interpolation or the verifier's
denominator polynomials. The latter are used only to undo the common scale
on the verifier side of the comparison.
"""
import time
import argparse
import multiprocessing as mp
import io
from contextlib import redirect_stdout
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt,prod,comb,factorial,lcm
from itertools import product
from audit_pde import series
from radial import require

BITS=640
Q=1<<BITS


def floor2(a,b,d=1):
    """Floor Q*(a+b*sqrt(2))/d for integers a,b and d positive."""
    require(d>0,'divisor')
    t=isqrt(2*(b*Q)**2)
    return (a*Q+(t if b>=0 else -t-1))//d


@lru_cache(100)
def power(D):
    """Enclose (12-8*sqrt(2))^D by repeated positive square roots."""
    d=D
    require(0<=D<=3,'power argument')
    c=floor2(12,-8)
    require(0<c<c+1<Q,'power base')
    a,b=c,c+1
    l,r=Q,Q
    for i in range(500):
        z=d.numerator//d.denominator
        for j in range(z):
            l,r=l*a//Q,-((-r*b)//Q)
        d=(d-z)*2
        if d==0:break
        a,b=isqrt(Q*a),isqrt(Q*b)+1
    else:
        # The as yet unprocessed binary fraction has size < 2 bits
        # in units of the last root. Include a possible factor a^2.
        require(0<d<2,'remaining exponent')
        l=l*a*a//(Q*Q)
    require(l>0 and l<=r,'power enclosure')
    return F(l,Q),F(r,Q)


@lru_cache(4096)
def leg_series(L,h,q):
    """Coefficients of (1-a)^h (rho/rho_*)^q in Q(sqrt(2)), then floor.
    G_n stores n! R^n times the exact coefficient. The logarithmic
    derivative multiplied by (1-a^2) is -h(1+a)+q sqrt(2) sqrt(1-a).
    """
    R=4*lcm(h.denominator,q.denominator)
    H,U=int(R*h),int(R*q)
    # sqrt(1-a) = sum C_k (a/R)^k
    C=[1]
    for k in range(1,L+1):
        p=C[-1]*R*(2*k-3)
        require(p%(2*k)==0,'integral series')
        C.append(p//(2*k))
    A,B=[1],[0]
    out=[Q]
    fact=1
    for n in range(L):
        x=y=0
        falling=1
        for j in range(n+1):
            w=C[j]*falling
            x+=A[n-j]*w
            y+=B[n-j]*w
            falling*=n-j
        m=n*R*((n-1)*R-H)
        a=2*U*y-H*A[n]+m*A[n-1]
        b=U*x-H*B[n]+m*B[n-1]
        A.append(a)
        B.append(b)
        fact*=(n+1)*R
        out.append(floor2(a,b,fact))
    return tuple(out)


@lru_cache(30)
def fourier(D,ell,K,d,reverse):
    """Integer matrix within one unit of Q times the Fourier coefficients."""
    a,b=1,0
    roots=[]
    for k in range(K+1):
        roots.append((a,b))
        a,b=3*a-4*b,3*b-2*a
    vals=series(D,ell,K,d)
    m=ell+K+1
    A=[[0]*m for i in range(m)]
    for (i,j),v in vals.items():
        if not reverse:v*=(-1)**(i+j)
        a,b=roots[i+j-ell]
        A[i][j]=floor2(a*v.numerator,b*v.numerator,v.denominator)
    return A


def multiply(A,B):
    C=list(zip(*B))
    return [[sum(x*y for x,y in zip(row,col)) for col in C] for row in A]


@lru_cache(60)
def jet(L,h,D,ell,K,d,reverse=False):
    S=fourier(D,ell,K,d,reverse)
    m=len(S)
    G=[leg_series(L,h,(D-ell)/2+i) for i in range(m)]
    T=list(zip(*G))
    J=multiply(S,G)
    # |(S+dS)(G+dG)-S G| <= |S| 1 + 1 |G| + m
    X=[sum(map(abs,v)) for v in S]
    Y=[sum(map(abs,v)) for v in T]
    R=[[x+y+m for y in Y] for x in X]
    A=multiply(T,J)
    B=multiply([list(map(abs,r)) for r in T],R)
    E=[sum(abs(a)+b for a,b in zip(t,r)) for t,r in zip(zip(*J),zip(*R))]
    return tuple((A[i-j][j],B[i-j][j]+E[j]) for i in range(L+1) for j in range(i//2+1))


def dot(v,W):
    require(len(v)==len(W),'dot product')
    s=sum(a*x for a,(x,r) in zip(v,W))
    e=sum(abs(a)*r for a,(x,r) in zip(v,W))
    return F(s-e,Q**3),F(s+e,Q**3)


def add(*q):
    return tuple(map(sum,zip(*q)))


def times(v,w):
    m=[a*b for a in v for b in w]
    return min(m),max(m)


def scale(x,y):
    require(x>=0,'nonnegative multiplier')
    return (x*y[0],x*y[1])


def low(row,x,y):
    L,ke,ko,*_=row[4]
    A,B,C,Z=row[5]
    H=(x+y)/2
    fields=[(A,x,x*x),(C,H,x*y),(B,y,y*y)]
    I=add(*(dot(v,jet(L,h,F(0),0,0,F(0))) for v,h,w in fields))
    T=add(*(scale(w,dot(v,jet(L,h,F(3),2,ke,F(0)))) for v,h,w in fields))
    W=times(power(F(3)),T)
    X,Y,V=[times(power(y),dot(v,jet(L,h,y,0,ke,F(0)))) for v,h,_ in fields]
    flip=[(-1)**(i+1) for i in range(L+1) for j in range(i//2+1)]
    ordinary=dot([a*b for a,b in zip(flip,C)],jet(L,H,x,0,ko,y-x))
    alternating=dot(Z,jet(L,H,x,0,ko,y-x,True))
    O=times(power(x),add(ordinary,alternating))
    return I,add(X,O),Y,V,W


def reference(row,domain,degree=9):
    """Get controls from the proof code and identify their common scale."""
    from known import low_values,exponential
    from radial import block_jets
    from positive import UNIT,make_legs
    L,ke,ko,*_=row[4]
    extra=len(domain)==10
    I,E,*W=low_values(L,domain[:4],*make_legs(L,row[5]),ke,ko,False,degree=degree,ward=extra)
    data=[[(z,z) for z in I],*E,*W]
    def den(k,x,mix):
        S,f,_=block_jets(L,0,k,mix)
        return S*prod(2*x+c for c in f)
    def weights(t):
        return [comb(degree,k)*t**k*(1-t)**(degree-k) for k in range(degree+1)]
    C=(2**L)*factorial(L)*UNIT**3*exponential()[0]
    def check(u,v):
        a,b,c,d=domain[:4]
        x=a+u*(b-a)
        y=c+v*(d-c)
        w=[s*t for s,t in product(weights(u),weights(v))]
        Z=C*den(ke,y,False)*den(ko,x,True)
        true=low(row,x,y)
        for j,g in enumerate(data):
            ll=sum(p*q[0] for p,q in zip(w,g))/Z
            hh=sum(p*q[1] for p,q in zip(w,g))/Z
            l,r=true[j]
            require(ll<=l<=r,('lower bound',j,u,v,float(ll),float(l)))
            if j>=2:
                require(r<=hh,('upper bound',j,u,v,float(hh),float(r)))
        return len(data)
    return check


def small():
    from sample import jet as simple,dec
    from decimal import Decimal as D
    from random import Random
    rng=Random(772342)
    box=tuple(map(F,('.517','.519','1.412','1.414','1','1.1','1.5','1.6','.9','1')))
    n=0
    for x in (F(1,2),F(13,11),F(3),F(5,4)):
        a,b=power(x)
        require(a**x.denominator<=F(floor2(12,-8),Q)**x.numerator,'power lower')
        require(b**x.denominator>=F(1+floor2(12,-8),Q)**x.numerator,'power upper')
    for L,K in [(7,10),(11,16),(17,22)]:
        c=[[rng.randrange(-500,500) if i%2 or z==2 else 0
            for i in range(L+1) for j in range(i//2+1)] for z in range(4)]
        row=[*map(str,box[:4]),[L,K,K,1,1,20],c]
        chk=reference(row,box)
        for p,q in [(F(0),F(0)),(F(1),F(1)),(F(2,5),F(1,7))]:n+=chk(p,q)
        for j in range(6):
            x=F(7,6)
            y=F(17,13)+j
            p=simple(L,dec(x),dec(y),j)
            w=jet(L,x,y,j,0,F(0))
            require(all(abs(a-D(b)/Q**3)<D('1e-50') for a,(b,r) in zip(p,w)),'jet')
    print('PASS independent low-scale checks',n,'and sample states',flush=True)


def sample_group(group):
    from paired import tables
    from radial import block_jets,levels
    t=time.monotonic()
    key,records=group
    amount=0
    alpha,beta=F('.518148806'),F('1.41262528')
    out=[]
    for (file,tag),row,domain in records:
        check=reference(row,domain)
        a,b,c,d=domain[:4]
        grid=list(product((F(0),F(1)),repeat=2))
        grid.append((F(1,3),F(5,7)))
        if a<=alpha<=b and c<=beta<=d:
            grid.append(((alpha-a)/(b-a),(beta-c)/(d-c)))
        count=sum(check(p,q) for p,q in grid)
        amount+=count
        out.append((tag,count))
    tables.clear()
    levels.cache_clear()
    block_jets.cache_clear()
    jet.cache_clear()
    fourier.cache_clear()
    return key,out,amount,round(time.monotonic()-t,1)


def main():
    from verify import original,no_gap
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=3)
    n=p.parse_args().workers
    require(1<=n<=8,'worker count')
    t=time.monotonic()
    small()
    with redirect_stdout(io.StringIO()):
        proofs=[original([]),no_gap([])]
    groups=defaultdict(list)
    for proof in proofs:
        for job in proof.combination.tasks:groups[tuple(job[1][4][:3])].append(job)
    print('Exact checks of low controls against independent PDE intervals at selected points only.')
    total=0
    with mp.get_context('fork').Pool(n) as pool:
        for key,found,count,elapsed in pool.imap(sample_group,sorted(groups.items(),reverse=True)):
            print('PASS',key,count,'checks',found,'seconds',elapsed,flush=True)
            total+=count
    print('PASS',total,'coefficient checks on the final combinations, seconds',round(time.monotonic()-t,1))


if __name__=='__main__':main()
