"""Finite comparison for adding distant boundaries, polynomial continuation."""
from fractions import Fraction as Q
from itertools import product
from math import prod,factorial
def run(rows,cols):
    n=rows*cols
    edges=[(i,j) for i,j in product(range(n),repeat=2)
           if i<j and (i+rows==j or (i//rows==j//rows and i+1==j))]
    G=tuple(range(n))
    H=tuple(range(rows,n-rows))
    P=[i for i in H if i-rows<rows or i+rows>=n-rows]
    D=[i for i in H if not i in P]
    def weights(V,pin=False):
        E=[(i,j) for i,j in edges if i in V and j in V]
        return [(sum(s[i] for i in D),2**sum(s[i]==s[j] for i,j in E))
                    for bits in product((1,-1),repeat=len(V))
                    for s in [dict(zip(V,bits))]
                    if not pin or all(s[i]==1 for i in P)]
    def mean(w,k):
        return sum(y*k**(x+n)*x for x,y in w)/sum(y*k**(x+n) for x,y in w)
    A,B,C=weights(G),weights(H),weights(H,True)
    for k in (Q(1),Q(101,100),Q(4,3),Q(8,5)):
        assert 0<=mean(A,k)-mean(B,k)<=mean(C,k)-mean(B,k)<=mean(C,Q(1))
    print(rows,'by',cols,'boundary derivative comparisons passed')
def interpolate(n):
    # Equally spaced on [-1,1], circle radius 8 at complex t.
    import cmath
    xs=[2*k/n-1 for k in range(n+1)]
    f=lambda z:cmath.exp(z/8)/(1.2+z/8)
    for r in range(51):
        z=cmath.exp(2j*cmath.pi*r/51)
        v=[prod((z-y)/(x-y) for y in xs if y!=x) for x in xs]
        assert sum(abs(y) for y in v)<=6**n
        p=sum(a*f(x) for x,a in zip(xs,v))
        assert abs(p-f(z))<=(8/7)*14*(2/7)**(n+1)
for r in (1,2):run(r,6)
for n in range(1,12):interpolate(n)
print('complex circular interpolation tests passed through degree 11')
