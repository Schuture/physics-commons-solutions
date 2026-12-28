#!/usr/bin/env python3
"""Exact algebra and sign certificates for response.md, using rationals only."""
from fractions import Fraction as Q
from math import comb

# Coefficients are in ascending order.
polys=[
    ([1,-16,14,-6,1],12,[66,67,3126,3127]),
    ([5,-80,85,-44,9],60,[67,68,2496,2497]),
    ([1,-10,10,-5,1],6,[111,112,2560,2561])
]

def evalpoly(p,t):
    return sum(c*t**i for i,c in enumerate(p))

def check(test,msg):
    if not test:raise ValueError(msg)

# For eta=1 all expressions are degree <= 6 in beta. Check seven distinct
# rational points, enough by polynomial identity and homogeneity.
for t in map(Q,[-1,0,1,2,3,4,5]):
    r=1-t
    P=lambda y:y**4/4-r*y**3/3
    pair=-t*r**5/6
    fixed=2*t*P(Q(1))
    # 2 times the integral in X3 after substituting s = beta-u.
    integrate=lambda n:sum(Q(comb(n,j),j+2)*r**(n-j)*t**(j+2)
                         for j in range(n+1))
    flow=fixed-2*(integrate(4)/4-r*integrate(3)/3)
    stat=fixed+t*t*r**4/12
    check(stat-flow==t**4*(15-14*t+4*t**2)/60,"X1 middle")
    for base,(p,k,_) in zip([stat,flow,fixed],polys):
        check(pair-base==t**2*evalpoly(p,t)/k,"comparison")
print("X1-X3 exact coefficients OK")
for p,_,pts in polys:
    check(p[4]>0 and (6*p[3])**2<4*12*p[4]*2*p[2],"not strictly convex")
    values=[evalpoly(p,Q(x,1000)) for x in pts]
    check(all(x*y>0 for x,y in zip(values,[1,-1,-1,1])),"signs")
    print(p,"endpoint evaluations",*values)
