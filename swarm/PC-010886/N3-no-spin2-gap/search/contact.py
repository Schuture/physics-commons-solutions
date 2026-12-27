"""Rational checks of the scalar moments in STABILITY.md §8."""
from fractions import Fraction as Q
from math import factorial
from crossed_family import radial, leg, rise, wick


def require(x):
    if not x:
        raise ArithmeticError


def beta_n(s,n):
    h = 2*s-Q(3,2)
    return 2*rise(s,n)**4*rise(h,n)/(rise(2*s,2*n)*factorial(n)**2*rise(h+n,n))


def multiplier(s,n):
    return rise(s,n)**4/(rise(2*s,2*n)*factorial(n)*rise(2*s-Q(1,2),n))


def check(s,N=8):
    h = 2*s-Q(3,2)
    for n in range(N+1):
        f = sum(beta_n(s,k)*multiplier(s+k,n-k) for k in range(n+1))
        require(f == 2*rise(s,n)**4 / (rise(2*s,2*n)*factorial(n)**2))
        require(n == 0 or beta_n(s,n)<0)
        for i in range(n+1):
            u = sum(Q((-1)**(n-j),factorial(n-j)*factorial(j-i))
              / (rise(h+n+j,n-j)*rise(h+2*i+1,j-i)) for j in range(i,n+1))
            require(u == int(n==i))
    for i in range(16):
        def a(q,k):
            return rise(q,k)**2/(factorial(k)*rise(2*q,k))
        u = 2*((i+1)*(i+2)*a(s,i+2)-(i+1)**2*a(s,i+1))
        require(u == s**3*a(s+1,i)/(2*s+1))
    # Compare Taylor expansion in v to the independent radial recurrence at two levels.
    # At radial order 2 the spin-zero part of A_+^(-2s) F_s(v).
    b, d = s/2, rise(s,2)**2/rise(2*s,2)
    state = -2*s + (4*s*(2*s+1) - 32*(1+s)*b + 32*d)/3 + 16*multiplier(s,1)
    require(state == radial(2*s, 0, 2)[2][0])
    g = wick(s,1,0)/16
    require(g == (2*s-1)*s*s/(3*(2*s-Q(1,2))))
    ratio = 3*s*(2*s-Q(3,2))/((2*s+1)*(2*s-1))
    require(beta_n(s,1)/g == ratio)
    print("s",s,"through n",N,"second scalar mass",g,"first moment",beta_n(s,1),"ratio",ratio)


if __name__=="__main__":
    for s in (Q(101,200),Q(259,500),Q(21,40),Q(1081,2000),Q(3,5)):
        check(s)

def constants():
    z = Q(5,8)
    require(1-z*z < Q(4,5)**2)
    lower = Q(9,13)*Q(512,105)/((2-z*z)*Q(4,5)*(1+z)**5)
    c = Q(13,12)
    ratio = Q(3,16)*(Q(3,2)-c)**2/((c+1)**2*(c-Q(1,2))*(c-1))
    require(lower>Q(23,100) and ratio==Q(27,175))
    require(Q(23,100)*Q(49,10)*ratio>Q(1,6))
    print("N1 quadratic comparison",lower,ratio,Q(23,100)*Q(49,10)*ratio)
    for c,p0,p1,l1,l2,target in (
            (Q(6,5),Q(1,30),Q(23,20),Q(7,80),Q(69,2000),Q(1,3)),
            (Q(13,12),Q(3,16),Q(6,5),Q(1,10),Q(1,25),Q(1,2))):
        require(1-8*c/(3*Q(314,100))+(c-1)/2/(c+Q(3,2))>=p0/2)
        require(9/(c+Q(3,2))**2+4/(c+Q(5,2))>=2*p1)
        for j,l in [(1,l1),(2,l2)]:
            val=3/(4*c)*2*factorial(j)/rise(c+Q(3,2),j+1)
            val/=1+(j+1)/(c+Q(5,2)+j)
            require(val>=l)
        require(-p1+8*(l1+l2)+Q(15,8)*l2<0)
        require(p0+Q(5,2)*(l1+l2)>target)
        print("Half-unit shift constants passed", c,target)


if __name__=="__main__":
    constants()
