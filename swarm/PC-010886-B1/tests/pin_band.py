"""Finite comparison between a tilted band and pins at its two ends."""
from itertools import product
from fractions import Fraction as Q
from math import prod

def run(width):
    layers=list(product((-1,1),repeat=width))
    L=8
    graph=list(range(-L,L+1))
    def mean(p,t):
        # Each aligned bond gets an extra factor 3. An up spin in the field gets t.
        def row(x,k):
            if abs(k)==p and x!=layers[-1]:return 0
            return (3**sum(i==j for i,j in zip(x,x[1:]))) * (t**(x.count(1) if 3<=abs(k)<=4 else 0))
        def step(A,k):
            return {x:row(x,k)*sum(v*3**sum(i==j for i,j in zip(x,y)) for y,v in A.items()) for x in layers}
        A={x:row(x,-L) for x in layers}
        for k in range(-L+1,0):A=step(A,k)
        mass={x:row(x,0)*sum(v*3**sum(i==j for i,j in zip(x,y)) for y,v in A.items())**2 for x in layers}
        return Q(sum(x[0]*x[1]*v for x,v in mass.items()),sum(mass.values()))
    u=mean(-1,1); upper=mean(3,1)-u; lower=mean(6,1)-u
    assert upper>=lower>0
    print('width',width,'outer / inner %.9g'%float(lower/upper))
    for t in [1,2,3,6,10,100,10000]:
        m=mean(-1,t)-u
        p=mean(6,t)-u
        assert 0<=m<=p<=upper and p>=lower and m>=lower-(p-m)
        print(' tilt factor %d normalized gain %.11g outer pin error %.9g'%(t,float(m/upper),float((p-m)/upper)))
    # Numerical low spectrum proxy for projecting away the complement.
    for s in [0.2,0.05,0.0078125]:
        E=1.4
        V=[(2,E),(-1,1.7),(2.1,3.3)]
        val=sum(v*v*s**(2*l) for v,l in V)/s**(2*E)
        assert 4<=val<=4+5.42*s**.6
        print(' s',s,'scaled squared norm %.9g'%val)
if __name__=='__main__':
    for width in (2,3,4):run(width)
