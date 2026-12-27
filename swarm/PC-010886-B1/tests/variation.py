"""Analytic examples for the regular variation, difference and Fourier formulas.
Toy functions, not Monte Carlo data. Uses the Python standard library.
"""
import math, cmath
from math import exp,pi,sqrt,gamma
from itertools import product

def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def norm(x):
    return math.sqrt(dot(x,x))

def finite_differences():
    # Discrete symbols and use of a unimodular basis.
    bas=[(1,0,0),(1,-1,0),(1,0,1)]
    support={x:1/(1+dot(x,x)) for x in product(range(-4,5),repeat=3)}
    def f(x):return support.get(x,0)
    def d(x,v):return f(add(x,v))-f(x)
    samples=list(product(range(-5,6),repeat=3))
    tests=0
    for theta in product((-pi,-1.2,-.5,.02,.6,2.,pi),repeat=3):
        mod=[cmath.exp(1j*dot(v,theta))-1 for v in bas]
        assert max(map(abs,mod))*pi*sqrt(3) >= norm(theta)
        if tests%37==0:
            q=lambda x:cmath.exp(-1j*dot(x,theta))
            fhat=sum(q(x)*f(x) for x in samples)
            for v,m in zip(bas,mod):
                assert abs(sum(q(x)*d(x,v) for x in samples) - m*fhat)<1.e-10
        tests+=1
    print("frequency grid",tests,"symbol and spanning tests passed")

def examples():
    for p in (1.02,1.2,1.45):
        # Relative ratios off axis, with no limiting amplitude.
        def g(r):return (1+r*r)**(-p/2)*math.log(2+r)**.4
        ratios=[]
        for n in (10,1000,10**6,10**20):
            z=math.sqrt(3)*n
            ratios.append(g(z*3)/g(z*2)*(3/2)**p)
        assert abs(ratios[-1]-1)<.005
        def f(x):return dot(x,x)**(-p/2)
        off=[]
        for R in (80,160,320,640):
            a=(1.,.25,.5)
            x=tuple(R*b for b in a)
            lap=0
            for i in range(3):
                for j in (-1,1):
                    e=[0]*3
                    e[i]=j
                    lap+=f(add(x,e))-f(x)
            off.append(lap*R**(2+p)/(p*(p-1)*norm(a)**(-p-2)))
        assert abs(off[-1]-1)<.0002
        print("toy p",p,"relative ratio at 3/2",["%.6g"%r for r in ratios],"scaled Laplacian factor %.7f"%off[-1])
        for r in (p,2*p):
            # Integrate the heat representation directly at |k|=1,
            # using log time. Truncation error matters at r close to 3.
            integral=0.
            for j in range(-1000,90000):
                y=(j+.5)/100
                integral+=exp((r-3)*y/2-.25*exp(-y))
            integral*=pi**1.5/(100*gamma(r/2))
            exact=2**(3-r)*pi**1.5*gamma((3-r)/2)/gamma(r/2)
            err=abs(integral/exact-1)
            assert err<1.e-10
            print("  Riesz power",r,"constant %.9g"%exact,"quadrature relative error %.3g"%err)
if __name__=="__main__":
    finite_differences()
    examples()
