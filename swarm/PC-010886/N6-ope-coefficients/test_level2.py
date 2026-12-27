"""Independent checks of the short two-level proof. Run from this directory."""
import level2 as e
from radial import state_jets, require, mul, indices
from positive import make_legs
from test_blocks import evaluated, project, two_point, mixed_overlap
from fractions import Fraction as F
from math import factorial,comb
from decimal import Decimal,localcontext
import json
from pathlib import Path

def cases():
    f=Path(__file__).with_name('level2.json')
    j=json.loads(f.read_text())
    return [j[k] for k in ('slo','sup','elo','eup')]

def compare_taylor():
    s,_,u=state_jets(e.L)
    v=e.master()[0,0,0][0]
    require(v>0 and indices(e.L)==tuple(e.IND),'constant jet')
    require(v==4**e.L * 8**(2*e.L) * factorial(e.L)**5,'master scale')
    count=0
    for cols in cases():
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
    print('PASS coefficient projections against main verifier',count,flush=True)

def compare_blocks():
    count=0
    for D in (F(1,2)+F(1,2**120),F('.5095'),F('.526'),F('1.26'),F('1.48'),F(3)):
        for d in (F(0),F(-9,10),F(17,19),F(3)):
            p=evaluated(D,0,2,d,True)
            q=e.scalar(D,d*d)
            for (n,j),c in q.items():
                u=project(mixed_overlap(D,d,n),j)
                v=project(two_point(D,n),j)
                require(v>0 and c/q[0,0]==p.get((n,j),0)==u*u/v,'low scalar')
                count+=1
    print('PASS explicit weights against recurrence and pair projection',count)

def check_grid():
    """Compare the common scale and the ordering of the low polynomials
    with direct evaluation at points away from the interpolation nodes."""
    q=e.BOX
    tests=0
    for v in cases():
        w=e.polynomials(v)
        p=e.coefficients(list(e.grid(w)))
        for x,y in [(q[0],q[3]),(q[1],q[2]),(F('.51815'),F('1.412625'))]:
            s=x,(x+y)/2,y
            def pair(a,E,J,n):
                P=[sum(z[i]*E**e1*J**j1*a[1]**k for (e1,j1,k),z in a[0].items()) for i in (0,1)]
                return e.mul(P,e.radius(n))
            def total(terms):
                return [sum(c*t[i] for c,t in terms) for i in (0,1)]
            V=list(zip(w[:3],s))
            r=total([(1,pair(a,0,0,0)) for a in V])
            r+=total([(c,pair(a,3,2,0)) for c,a in zip((x*x,x*y,y*y),V)])
            for a in V:
                r+=total([(c,pair(a,y+n,j,n)) for (n,j),c in e.scalar(y,0).items()])
            r+=total([(c,pair((w[3+j%2],s[1]),x+n,j,n))
                      for (n,j),c in e.scalar(x,(y-x)**2).items()])
            scale=2**e.L*factorial(e.L+5)**2
            require(len(r)==len(p)==12,'low count')
            for z,t in zip(r,p):
                require(z*scale==e.value([e.value(v,y) for v in t],x),'low interpolation')
                tests+=1
    print('PASS low polynomials via direct sums',tests,flush=True)

def check_rays():
    n=e.L
    tests=0
    for a in (F(2),F(3),F(7,2),F(5)):
        A=e.control(n,a,None,2)
        for t in (F(0),F(1,7),F(3,5),F(99,100)):
            p=[comb(n,i)*t**i*(1-t)**(n-i) for i in range(n+1)]
            x=a+6*t/(1-t)
            for k,col in enumerate(zip(*A)):
                require(e.dot(p,col)==x**k*factorial(n)*2**n*(1-t)**n,'ray')
                tests+=1
    print('PASS energy rays at selected rational points',tests)

def numerical():
    with localcontext() as ctx:
        ctx.prec=70
        c=12-8*Decimal(2).sqrt()
        d,U,V=e.exps()
        for k in range(31):
            t=Decimal(k)/10
            require(e.value(U,t)/d<=c**t<=e.value(V,t)/d,'exponential')
    print('PASS numerical exponential check at 31 points')

if __name__=='__main__':
    compare_blocks();check_rays();numerical();compare_taylor();check_grid()
