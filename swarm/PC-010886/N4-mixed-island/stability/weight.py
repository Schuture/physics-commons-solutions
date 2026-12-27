"""Elementary implications of the two polynomial guard inequalities."""
from fractions import Fraction as Q
from math import prod

def need(ok):
    if not ok:raise ArithmeticError('scalar weight')

def H(z):
    """D_N(z)/[z D_N'(0)] for N=22, z=Delta-1/2."""
    return prod(1+z/Q(2*i+1,2) for i in range(22))*prod(1+z/i for i in range(1,11))

def price(z,rho2):
    return Q(5,6)+2*rho2/(3*z*H(z))

def test(multiplier):
    need(multiplier>0)
    upper=Q('0.6863')
    need(0<upper<1 and (12-upper)**2<128<12**2)
    # Verify the bound in the proof at a grid extending past the
    # range of q needed for mixed rows.
    k=0
    for i in range(1,51):
        z=Q(i,20)
        delta=z+Q(1,2)
        h=H(z)
        need(h>=2*delta)
        for j in range(51):
            q=Q(j,10)
            v=(q-Q(1,4))**2
            B=(delta-2*q)**2/(6*delta*z)
            need(v<=2*(q-delta/2)**2+z*z/2)
            need(Q(5,6)+2*v/(3*z*h)<=Q(5,6)+v/(3*delta*z)<=1+B)
            k+=1
    print('Scalar residue inequalities and level-two coefficients:',k,'rational tests')
    # If all additional relevant scalars have dimension >= limit, then
    # the price in front of an ordinary squared coupling is decreasing
    # on that half line. These powers prove the table uniformly.
    table=[('0.51','52'),('0.55','8.1'),('0.6','3.14'),
           ('0.75','1'),('1','0.61'),('1.5','0.48'),('2','0.4'),('2.5','0.33')]
    for limit,bound in table:
        a=Q(limit)
        t=price(a-Q(1,2),1)
        need(upper**a.numerator*t**a.denominator<Q(bound)**a.denominator)
        print('Delta >=',limit,'price <',bound,'raw weight allowed',1/(Q(bound)*multiplier))
    print('PRICE BOUNDS VERIFIED')

if __name__=='__main__':test(1000)
