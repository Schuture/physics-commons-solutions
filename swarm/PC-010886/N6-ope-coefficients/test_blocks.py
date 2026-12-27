"""Independent small checks of the radial expansion and crossing conventions.

The alternate scalar formula uses the overlap of the pair with a radial
translate of the exchanged primary. Wick contractions test the signs without
using Casimir derivatives. All tests here are exact rational equalities.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product as cartesian
from math import factorial as fact, prod, isqrt, comb

from radial import levels, require, product, moment


def poly(p,x):
    return sum(a*x**i for i,a in enumerate(p))


def evaluated(D,ell,K,d=F(0),mixed=False):
    scale,poles,T=levels(ell,K,mixed)
    den=scale*prod(2*D+c for c in poles)
    require(den>0,'pole in test')
    return {(n,j):poly([poly(p,D) for p in q],d*d)/den
            for n,row in T.items() for j,q in row.items()}


def rising(a,n):
    return prod((a+i for i in range(n)),start=F(1))


def doublefact(n):
    return prod(range(n,0,-2))


def angular_coeff(m,j):
    # Legendre coefficient of eta^m obtained by integration by parts.
    if m<j or (m-j)%2:
        return F(0)
    return F((2*j+1)*fact(m),doublefact(m-j)*doublefact(m+j+1))


@lru_cache(None)
def two_point(p,n):
    # [r^n] (1 - 2 r eta + r^2)^(-p) as a polynomial in eta.
    v=[F(0)]*(n+1)
    for j in range(n//2+1):
        v[n-2*j]=(-1)**j*2**(n-2*j)*rising(F(p),n-j)/(fact(j)*fact(n-2*j))
    return v


def mixed_overlap(D,d,n):
    v=[F(0)]*(n+1)
    for k in range(n+1):
        term=product(two_point((D+d)/2,n-k),two_point((D-d)/2,k))
        v=[u+(-1)**k*t for u,t in zip(v,term)]
    return v


def project(p,j):
    return sum(a*angular_coeff(m,j) for m,a in enumerate(p))


def scalars(K=12):
    cases=[(F(518149,10**6),F(894476,10**6)),
           (F(1412625,10**6),F(0)),(F(11,10),F(-3,7)),
           (F(51,100),F(51,100)),(F(11,4),F(2,5))]
    count=0
    for D,d in cases:
        # A scalar module has exactly one spin j at each admissible (n,j).
        # Its overlap squared divided by the norm is the radial coefficient.
        table=evaluated(D,0,K,d,True)
        for n in range(K+1):
            f=mixed_overlap(D,d,n)
            for j in range(n%2,n+1,2):
                t=project(two_point(D,n),j)
                require(t>0 and table[n,j]==project(f,j)**2/t,'scalar mismatch')
                count+=1
    print('PASS scalar overlap tests',count,'exact coefficients')


def currents(K=12):
    # Free scalar, sigma = phi and epsilon = :phi^2:/sqrt(2).
    # The two-line exchange (removing the leading scalar normalization)
    # has radial coefficients [r^n](1-2 r eta+r^2)^(-1) at even n.
    blocks={j:evaluated(F(j+1),j,K-j) for j in range(0,K+1,2)}
    for n in range(0,K+1,2):
        for j in range(0,n+1,2):
            actual=sum((1 if l==0 else 2)*blocks[l].get((n-l,j),0)
                       for l in range(0,n+1,2))
            require(actual==project(two_point(1,n),j),'conserved family sum')
    print('PASS scalar and conserved current sum through level',K)


def wick(q):
    # q_i counts fields. Edge order 12,13,14,23,24,34.
    a,b,c,d=q
    norm2=prod(fact(v) for v in q)
    norm=isqrt(norm2)
    require(norm*norm==norm2,'Wick normalization')
    for n,m,k in cartesian(range(3),repeat=3):
        e=(n,m,a-n-m,k,b-n-k,c-m-k)
        if min(e)>=0 and sum(e[j] for j in (2,4,5))==d:
            yield e,F(norm,prod(fact(v) for v in e))


def free_H(q,s):
    # r=s^2, collinear radial frame. Dimension of phi is 1/2.
    r=s*s
    distances=(2*r,1+r,1-r,1-r,1+r,F(2))
    return (2**(sum(q)//2)*s**(q[0]+q[1])
            *sum(f/prod(h**n for n,h in zip(e,distances)) for e,f in wick(q)))


def crossing():
    z=[(1,1,1,1),(2,2,2,2),(1,1,2,2),(1,2,1,2),(2,1,1,2)]
    for q in z:
        for i,j,k in [(3,4,5),(5,12,13),(8,15,17)]:
            a,b=F(i,k),F(j,k)
            # z=a^2, 1-z=b^2, crossed pair obtained by interchanging 1 and 3.
            s=a/(1+b)
            h=b/(1+a)
            v=(q[2],q[1],q[0],q[3])
            require(b**(sum(q)//2)*free_H(q,s)==a**(sum(q)//2)*free_H(v,h),
                    'radial crossing')
    print('PASS Wick crossing for all five orderings and three points')


def leading_terms(K=9):
    for q,tgt in [((1,1,1,1),2),((1,1,2,2),4),((2,2,2,2),8)]:
        two=[(e,f) for e,f in wick(q) if q[0]+q[1]-2*e[0]==2]
        require(sum(f for e,f in two)==tgt,'OPE product')
        for e,f in two:
            require(e[2]+e[3] in (0,2),'mixed locations')
        require(sum(f for e,f in two if e[2]+e[3])==F(tgt,2),'orientation')
    # The one-line exchange in each mixed ordering is exactly a single
    # scalar family. Check its angular coefficients with the alternating sign.
    D=F(3,5)
    B=evaluated(D,0,K,D,True)
    for q,reverse in [((2,1,1,2),False),((1,2,1,2),True)]:
        one=[(e,f) for e,f in wick(q) if q[0]+q[1]-2*e[0]==1]
        require(len(one)==1 and one[0][1]==2,'sigma coupling')
        e,f=one[0]
        for (n,j),v in B.items():
            s=(-1)**(n*(e[1]+e[4]))
            require(s*project(two_point(D,n),j)==(-1)**(j*reverse)*v,'odd sign')
    print('PASS products 2,4,8 and relative mixed-ordering signs')


def angles():
    for n in range(0,26,2):
        p=moment(n)
        for j in (0,1,2,6,14,32,83,175):
            t=F(sum(comb(2*i,i)*comb(2*j-2*i,j-i)*(j-2*i)**n for i in range(j+1)),4**j)
            require(poly(p,F(j))==t,'angular power')
    print('PASS angular moments through degree 24, including spins outside interpolation')


if __name__=='__main__':
    scalars()
    currents()
    crossing()
    leading_terms()
    angles()
