"""Exact endpoint proof for the angular matrix. Integer bounds on closed intervals.
Run with ordinary Python 3. There are no external dependencies."""
from math import factorial
from fractions import Fraction as F

def need(v):
    if not v: raise ArithmeticError('failed angular certificate')

# pi=16 arctan(1/5) - 4 arctan(1/239), by the tangent addition law.
# The alternating partial sum of 10 terms is a lower bound and 11 an upper.
def ar(n,r):
    return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(r))
pl,pu=3141592,3141593
need(F(pl,10**6)<16*ar(5,10)-4*ar(239,11))
need(F(pu,10**6)>16*ar(5,11)-4*ar(239,10))

X=10**5
U=10**7
V=U**7*factorial(15)
P=[V//(U**j*factorial(2*j+1)) for j in range(8)]
def box(a0,a1,z):
    # x in [a0/X,a1/X], z(x)=z/X+x^2
    lo,hi=z*X+a0*a0,z*X+a1*a1
    r=(3*X**2//10)**2-hi**2
    pi,x=(pl,a1) if r>=0 else (pu,a0)
    t=(r*pi*pi*U)//(4*x*x*X**2*10**12)
    need(t>=-7*U)
    val=P[-1]
    for j in range(6,-1,-1): val=P[j]+t*val
    # S(t/U) >= val/V. Lower bound on pi*z(x)/(2*x) times this.
    n=pl*lo*val
    d=2*10**6*a1*X*V
    need(10000*n>10001*d)
    return (10**6*n)//d
def main():
    for sign,rows in [(1,[(4000,25010,22000),(24990,40010,18500),
                          (39990,50001,18090),(49690,50001,18120)]),
                      (-1,[(4000,9010,4090),(8990,20010,6500),
                           (19990,30010,12000),(29990,40010,16000),
                           (39990,50001,18000)])]:
        for a,b,u in rows:
            low=min(box(i,i+1,25900-sign*u) for i in range(a,b))
            print('sign',sign,'x endpoints',a,b,'u',u,'(units 1e-5), minimum lower bound in millionths',low)
    print('All integer polynomial bounds passed.')
if __name__=='__main__':main()

