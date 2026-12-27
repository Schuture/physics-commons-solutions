"""Rational checks on scalar constants for the dimer estimates.

These checks are reproducible with Python's integers alone.  For the sums, the first
omitted summand onward has ratio <1/2 (also checked through the initial terms).
"""
import math
from fractions import Fraction as F
def show(expr,x,limit):
    print('%-24s % .10g  < %s' % (expr,float(x),str(limit)))
    assert x < limit
def upper(f):
    for n in range(2,31):
        assert 2*f(n+1) < f(n)
    return sum(f(n) for n in range(2,21))+2*f(21)
def run():
    a=F(1,100); h=5*a/2
    def b(m): return (m+2)*3**m
    def d(m): return (m+2)**2*3**(m+1)
    def s(t): return upper(lambda n:F(t(n-1),math.factorial(n))*h**n)
    def ds(t): return upper(lambda n:F(t(n-1),math.factorial(n-1))*h**(n-1))
    def one(_): return 1
    show('self-map',s(b),a/2)
    show('contraction',ds(b),F(6,25))
    H=F(8,25)
    show('sensitivity',ds(b)/(1-ds(b)),H)
    X=F(19,200); DX=F(18,25); U=F(3,20); DU=F(29,5)
    show('|X|',F(1,12)+a+2*s(one),X)
    show('|X dot|',2*H+2*(1+H)*ds(one),DX)
    show('|U|',F(9,100)+2*s(d),U)
    show('|U dot|',2*(1+H)*ds(d),DU)
    show('offdiag error',8*a+6*a*(1+6*a)+H*(2*a+6*a*(1+6*a)),F(9,50))
    show('diag error',(1+H)*(12*a+F(25,2)*a*a)+(X*DU+DX*U)/2,F(1,2))
    # Constants for multiplier bounds, including the m=0 transverse bound.
    show('exp(1/3)',1+F(1,3)+upper(lambda n:F(1,3**n*math.factorial(n))),F(7,5))
    show('5/(2 pi) upper',F(5,2)/F(314,100),F(81,100))
    show('0.9^2*(2+2.8)',F(81,100)*F(48,10),4)
    show('0.9^2*(6+2.8)',F(81,100)*F(88,10),9)
    # f' bound <= (1.4+m/3), f'' <= (4.4+.94m+m^2/9).
    # Coefficients of sqrt(5)*[2.1*f'+.8*f''] against 3*(m+2)^2, m=1+x.
    a0,a1,a2=[F(9,4)*x for x in
               (F(21,10)*F(7,5)+F(8,10)*F(44,10),
                F(21,10)/3+F(8,10)*F(94,100),F(8,90))]
    show('divided diff. constant',a0+a1+a2,27)
    show('divided diff. linear',a1+2*a2,18)
    show('divided diff. quadratic',a2,3)
    print('All comparisons passed.')
if __name__=='__main__':
    run()
