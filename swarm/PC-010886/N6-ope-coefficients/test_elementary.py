"""Cross-check the independent and large checkers at and beyond the small orders."""
import elementary as e
from radial import state_jets, require, mul, indices
from positive import make_legs
from test_blocks import evaluated
from fractions import Fraction as F
from math import factorial,comb
from decimal import Decimal,localcontext

def compare_taylor():
    s,_,u=state_jets(e.L)
    v=e.master()[0,0,0][0]
    require(v>0 and indices(e.L)==tuple(e.IND),'constant jet')
    count=0
    for mode,cols in e.load().items():
        E,O=make_legs(e.L,cols)
        for poly,leg in zip(e.polynomials(cols),E+O):
            for t,mat in enumerate(u):
                coeff=mul(leg,mat)
                for h in e.JJ:
                    for a in e.JJ:
                        for b in e.JJ:
                            X=coeff[h][b*(e.L+1)+a]
                            Y=poly.get((a,b,h),(0,0))[t]
                            require(X*v==Y*s*factorial(e.L),'Taylor projection')
                            count+=1
    print('PASS both radical components of the state projections',count)

def compare_blocks():
    count=0
    for k,D,d in [(e.M,F('.5095'),F('-.9705')),(e.M,F(7,11),F(6,7)),
                  (e.M,F(15,8),F(3,17)),(e.K,F('1.26'),0),(e.K,F('1.48'),0)]:
        f=e.overlap(D,d,k)
        den=e.SCALE*e.Q(D,k)
        p=evaluated(D,0,k,F(d),bool(d))
        for index,q in e.inverse_norm(D,k).items():
            require(f[index]**2*q==den*p.get(index,0),'overlap versus recurrence')
            count+=1
    p=evaluated(F(3),2,e.K)
    A=e.tensor()
    for index,v in A.items():
        require(v==p.get(index,0)*A[0,2],'stress')
        count+=1
    print('PASS scalar overlap and tensor comparisons',count)

def numerical():
    with localcontext() as ctx:
        ctx.prec=65
        c=12-8*Decimal(2).sqrt()
        s,U,V=e.exps()
        for j in range(31):
            t=Decimal(j)/10
            require(e.value(U,t)/s<=c**t<=e.value(V,t)/s,'exponential sample')
    print('PASS numerical exponential check at 31 points')

def controls():
    count=0
    for n in (1,3,7,9,17,66):
        for a,b in ((F('0.5095'),F('0.526')),(F(3),None),(F(37,2),None)):
            A=e.control(n,a,b,8000)
            scale=factorial(n)*8000**n
            for t in (F(0),F(1,3),F(7,8)):
                p=[comb(n,i)*t**i*(1-t)**(n-i) for i in range(n+1)]
                x=a+6*t/(1-t) if b is None else a+(b-a)*t
                r=(1-t)**n if b is None else 1
                for k,col in enumerate(zip(*A)):
                    require(e.dot(p,col)==x**k*scale*r,'control identity')
                    count+=1
    print('PASS exact compactification and interval maps',count)
if __name__=='__main__':
    controls();numerical();compare_taylor();compare_blocks()
