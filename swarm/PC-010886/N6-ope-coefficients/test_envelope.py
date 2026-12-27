"""Exact small examples for joint Bernstein controls and nonnegative sums."""
import envelope as e
from fractions import Fraction as F
from math import comb,prod
from itertools import product
from random import Random

def weights(n,t):
    return tuple(comb(n,k)*t**k*(1-t)**(n-k) for k in range(n+1))

def example(ward):
    rng=Random(9991+int(ward))
    dom=tuple(map(F,['.515','.519','1.412','1.416','1.05','1.06','1.5','1.7']))
    if ward:dom+=tuple(map(F,['.85','1.1']))
    limits=e.axes(dom)
    n=(1+e.DEGREE)**2
    def coef():return [rng.randrange(-777,778) for k in range(n)]
    I,X,Y,Z,W=[coef() for _ in range(5)]
    if not ward:W=[0]*n
    def iv(v):return [(x,x+rng.randrange(7)) for x in v]
    z=e.lower_controls(dom,I,list(map(iv,(X,Y,Z))),iv(W) if ward else None)
    # Direct rational Bernstein product formula, with no denominators cleared.
    v=list(e.coordinates(dom))
    r=[]
    def square(t,j):
        a,b=limits[j:j+2]
        return t*t if t in (a,b) else a*b
    for p in v:
        x,y,t,u=p[:4]
        k=next(j for j,a in enumerate(v) if a[:2]==(x,y))//(18 if ward else 9)
        r.append(I[k]+X[k]*square(t,4)+Y[k]*t*u+Z[k]*square(u,6)+(W[k]*p[4] if ward else 0))
    m=max(map(abs,r))
    assert z==tuple(int(a*e.SCALE//m) for a in r)
    for _ in range(5):
        s=[F(rng.randrange(24),23) for d in e.degrees(dom)]
        q=[a+(b-a)*t for a,b,t in zip(limits[::2],limits[1::2],s)]
        w=[weights(d,t) for d,t in zip(e.degrees(dom),s)]
        wt=[prod(a) for a in product(*w)]
        assert sum(wt)==1 and min(wt)>=0
        assert all(sum(x*p[j] for x,p in zip(wt,v))==b for j,b in enumerate(q))
        ex=[prod(a) for a in product(*w[:2])]
        def value(c):return sum(a*b for a,b in zip(ex,c))
        t,u=q[2:4]
        low=value(I)+value(X)*t*t+value(Y)*t*u+value(Z)*u*u
        if ward:low+=value(W)*q[4]
        assert low==sum(a*b for a,b in zip(wt,r))
        err=low*e.SCALE/m-sum(a*b for a,b in zip(wt,z))
        assert 0<=err<1
    print('PASS',len(z),'joint controls and exact evaluations, Ward',ward)
def certificate():
    # Constraints y<=3/2 and t<=y-1/5 imply t<=13/10. These need both rows.
    domain=tuple(map(F,['.51','.53','1.4','1.6','1','1.4','1.5','1.6']))
    v=list(e.coordinates(domain))
    def scaled(f):return [int(e.SCALE*f(*z)) for z in v]
    grids={0:scaled(lambda x,y,t,u:y-F(3,2)),1:scaled(lambda x,y,t,u:t-y+F(1,5))}
    d=e.direction(5,F('1.30000001'),domain)
    w={0:e.DEN,1:e.DEN}
    e.prove(domain,d,w,grids)
    cases=[(e.direction(5,F('1.30'),domain),w,grids),
           (d,{0:e.DEN},grids),(d,{1:e.DEN},grids),
           (d,{0:e.DEN,1:-e.DEN},grids),(d,w,{0:grids[0][:-1],1:grids[1]})]
    for target,f,g in cases:
        try:e.prove(domain,target,f,g)
        except ArithmeticError:continue
        raise AssertionError('accepted a bad projection')
    z=domain+(F('.9'),F('1'))
    assert e.direction(8,F('.95'),z)[-2:]==(1,F(20,19))
    assert e.direction(9,F('.96'),z)[-2:]==(-1,F(-25,24))
    print('PASS combination, strict inequality, five negative controls and inverse-charge order')

if __name__=='__main__':
    example(False)
    example(True)
    certificate()
