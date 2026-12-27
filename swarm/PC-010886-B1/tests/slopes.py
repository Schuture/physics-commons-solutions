"""Checks for summation of the trace and control of a Laplace log derivative.
The sequences in this file are mathematical test cases only."""
from math import exp,log
from fractions import Fraction as F
def power_tail():
    q=F(3,4)
    d=[F(5,6)**i for i in range(100)]
    for n in range(100):
        S=sum(q**abs(n-j)*u for j,u in enumerate(d))
        # Split at n/2
        major=sum(d)*q**(n//2) + (1+q)/(1-q)*d[n//2]
        assert S<=major
    for p in (1,2,3,4):
        # T_n=(n+1)^(-1/p), tail control with theta=1/(1+p)
        for n in range(1,100):
            a=n+1
            T=a**(-1/p)
            t=T-(a+1)**(-1/p)
            assert (1/(p*2**(1+1/p)))**(1/(p+1))*T<=t**(1/(p+1))
            assert (T-t)**(-p)-T**(-p) >= p*T**(-p-1)*t
    print('convolution (100 terms, rational) and 4 trial discounted tails passed')

def laplace():
    for gamma in (1.032,2.827,3.5):
        C=lambda r:(1+r)**(-gamma)+(3+r)**(-gamma-.6)
        D=lambda r:-gamma*(1+r)**(-gamma-1)-(gamma+.6)*(3+r)**(-gamma-1-.6)
        DD=lambda r:gamma*(1+gamma)*(1+r)**(-gamma-2)+(gamma+.6)*(gamma+1.6)*(3+r)**(-gamma-2.6)
        slope=lambda r:r*D(r)/C(r)
        for n in range(1,200):
            for i in range(1,12):
                r=n+i/12
                assert r*abs(D(r))<=C(r/2)
                assert r*r*DD(r)<=3*C(r/2)
                assert abs(slope(r)-slope(n))<=30*log(r/n)
                assert abs(slope(r)+gamma)<=6*r**(-.6)
                assert abs(log(C(r)*r**gamma))<=8*r**(-.6)
        print('Laplace slope and integration check for exponent',gamma)
if __name__=='__main__':
    power_tail()
    laplace()
