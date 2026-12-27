"""Small exact examples and a high-precision check of the analytic enclosures."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import comb, lcm
from random import Random

from continuum import odd_combination
from known import exponential, expand
from local import lowgrid
from paired import local_controls, short_legs, lower
from paving import cover
from positive import (bern, div2, infinity_basis, lows, highs, UNIT, make_legs,
                      check_curve, Reject, screen_one, screen)
from radial import block_jets, indices, require


def bary(d,v):
    return [comb(d,j)*v**j*(1-v)**(d-j) for j in range(d+1)]


def dot(p,q):
    require(len(p)==len(q),'test shape')
    return sum(x*y for x,y in zip(p,q))


def eval2(p,x,y):
    return sum(a*x**i*y**j for i,r in enumerate(p) for j,a in enumerate(r))


def basis():
    for d in (0,3,7,12):
        for b in (None,F(33,7)):
            a=F(11,5)
            Z,T=bern(d,a,b,6)
            C,E=div2(Z)
            for u in (F(0),F(1,5),F(1,2),F(3,4),F(21,22)):
                x=a*(1-u)+b*u if b else a+6*u/(1-u)
                scale=1 if b else (1-u)**d
                for j,col in enumerate(zip(*Z)):
                    val=dot(col,bary(d,u))
                    require(val==T*scale*x**j,'Bernstein conversion')
                    W=C if u<=F(1,2) else E
                    v=2*u if W is C else 2*u-1
                    require(dot([r[j] for r in W],bary(d,v))==val*2**d,'subdivision')
    for L,J in ((3,9),(6,18),(9,21)):
        tables=infinity_basis(L,J)
        for R,w in ((F(0),F(1)),(F(2,7),F(1,6)),(F(101),F(9,11))):
            E=J+F(1,2)+R
            ell=J+w*R
            v=[0]*(L+1)**2
            for k,M in enumerate(tables):
                scale=2**L*lcm(*(comb(k,t) for t in range(k+1)))
                q=bary(k,w)
                v=[a+dot(r,q)*R**k/scale for a,r in zip(v,zip(*M))]
            for a in range(L+1):
                for b in range(L+1-a):
                    require(v[b*(L+1)+a]==E**a*ell**b,'spin tail')
    print('PASS finite and infinite intervals, subdivisions and spin tails')


def reduced():
    rng=Random(917)
    for m in (5,13,27):
        for a,b in ((F(2,7),F(2,7)),(F(1),F(7,4)),(F(0),F(2))):
            M,R,S=local_controls(m,a,b,4)
            for t in (F(0),F(1),F(1,3),F(11,13)):
                x=a+t*(b-a)
                for i,col in enumerate(zip(*M)):
                    require(abs(S*x**i-dot(col,bary(4,t)))<=R[i],'local power')
    def sample(n):
        return [rng.randrange(-100,101) for _ in range(n)]
    for _ in range(75):
        # Two independent settings of the sign of coefficients and the two legs.
        A,B=[[sample(8) for i in range(10)] for _ in range(2)]
        f,g=sample(3),sample(4)
        a,c=F(3,5),F(4,3)
        b,d=a+F(1,100),c+F(1,10)
        M=lowgrid((a,b,c,d),(11,10),[A,B],f,g,6)
        s,t=F(rng.randrange(11),10),F(rng.randrange(11),10)
        x,y=a+s*(b-a),c+t*(d-c)
        u=dot(f,[x**i for i in range(len(f))])*dot(g,[y**i for i in range(len(g))])
        real=eval2(A,x,y)*u
        imag=eval2(B,x,y)*u
        weights=[q*r for q in bary(6,s) for r in bary(6,t)]
        lo,hi=[dot(z,weights) for z in zip(*M)]
        require(lo<=lows(real,imag)*UNIT**2<=highs(real,imag)*UNIT**2<=hi,'local bivariate')
    print('PASS centered powers and 75 bivariate interval tests')


def odd_lower():
    rng=Random(30191)
    L,K=5,7
    h1,h2=F(4,5),F(11,10)
    z1,z2=F(3,8),F(11,12)
    alpha=[[rng.randrange(-200,201) if k==2 or (m+n)%2 else 0
            for m,n in indices(L)] for k in range(4)]
    ev,od=make_legs(L,alpha)
    for ell in (0,1,2):
        A=block_jets(L,ell,K,True)
        B=block_jets(L,ell,K,True,True)
        W=odd_combination(A[2],B[2],od)
        ht=short_legs(L,(h1,h2),od,4)
        zt=local_controls(K,z1,z2,3)
        Q=lower(L,K,ell,ht,zt)
        P=L+1+len(A[1])
        scale=local_controls(L,h1,h2,4)[2]*zt[2]
        for s,t in [(F(0),F(1)),(F(1,2),F(1,3)),(F(5,7),F(4,9))]:
            h,z=h1+s*(h2-h1),z1+t*(z2-z1)
            w=[u*v for u in bary(4,s) for v in bary(3,t)]
            for k in range(P):
                a,b=(eval2([row[k::P] for row in comp],h,z) for comp in W)
                require(dot(w,Q[k])<=scale*lows(a,b),'odd lower control')
            for D0 in (F(2),F(13,4),F(10)):
                v=sum(dot(w,r)*D0**i for i,r in enumerate(Q))
                q=65
                u=sum(dot(w,[x>>q for x in r])*D0**i for i,r in enumerate(Q))
                require((1<<q)*u<=v,'D rounding')
    print('PASS odd-block contractions including alternating terms and D rounding')


def substitution():
    rng=Random(995)
    L,P,K=5,12,4
    M=[[rng.randrange(-99,100) for _ in range((K+1)*P)] for j in range(L+1)]
    for arg in ('x','h','y'):
        for var in ('x','y'):
            Q=expand(L,M,P,arg,var)
            for x,y in ((F(2,3),F(7,5)),(F(1,2),F(9,4))):
                z=(y-x)**2
                h={'x':x,'h':(x+y)/2,'y':y}[arg]
                D0=x if var=='x' else y
                converted=eval2(Q,x,y)
                expected=sum(h**j*z**(k//P)*D0**(k%P)*u for j,r in enumerate(M) for k,u in enumerate(r))
                require(converted==expected*2**L,'known-term substitution')
    with localcontext() as ctx:
        ctx.prec=100
        c=D(12)-D(8)*D(2).sqrt()
        T,B=exponential()
        for j in range(201):
            x=D(3)*j/200
            lo,hi=[sum(D(a)*(x**i if i else 1) for i,a in enumerate(row))/T for row in B]
            require(lo<=c**x<=hi,'numerical exponential')
    print('PASS exact substitutions and numerical exponential at 201 points')


def reject_examples():
    sq=(F(0),F(1),F(0),F(1))
    def hole():
        cover(sq,[(F(0),F(1,3),F(0),F(1)),(F(17,50),F(1),F(0),F(1))])
    # Endpoints positive. Middle value below zero in both examples.
    neg=lambda:check_curve([[1],[-4],[1]],screen_one,'negative quadratic')
    mat=lambda:check_curve([[1,0,1],[1,6,1],[1,0,1]],screen,'indefinite matrix')
    for test in (hole,neg,mat):
        try:
            test()
        except (ArithmeticError,Reject):
            continue
        raise ArithmeticError('missed defect')
    print('PASS rejected an uncovered strip, a negative middle and a non-PSD middle')


if __name__=='__main__':
    basis()
    reduced()
    odd_lower()
    substitution()
    reject_examples()
