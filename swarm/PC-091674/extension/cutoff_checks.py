"""Rational checks for B5, B6, B9 and B10. No optical measurements simulated."""
from math import comb, isqrt, factorial
from fractions import Fraction as Q
from functools import lru_cache


def e_upper(x, n):
    return sum(x**k/factorial(k) for k in range(n+1)) + (
        x**(n+1)/factorial(n+1)/(1-x/(n+2)))


def constants():
    terms=[(Q(7,16)**p * Q(isqrt(10**10 * comb(2*p,p))+1,10**5)
            / factorial(p)) for p in range(7)]
    bound=(1+Q(1,56)+Q(1,56)**2)*(sum(terms[:-1])+terms[6]/(1-Q(7,56)))-1
    assert bound<Q(97,100)
    a=e_upper(Q(10,48),9)-1
    assert a<Q(232,1000) and a/(1-a)<Q(31,100)
    assert Q(131,100)**2 - 1 < 1
    b=Q(31,10)
    beta=Q(99,100)
    x=e_upper((b+1/b)/16,5)-1
    assert x<Q(".24") and x/(1-x)<Q(".32")
    assert 6/(7*beta)<1 and 3/beta<=b and Q("1.32")**2 - 1 < 1
    assert e_upper((beta**2+1/beta**2)/4,7)<2
    assert beta*e_upper(Q(20,2500),4)<1
    assert Q(".06")*(1-beta)>Q(".0001")
    print("weighted elimination majorant < 0.24, inverse contraction and decay checked")
    print("elimination majorants strictly below 0.97, 0.232. Contraction < 1")


@lru_cache(None)
def g(i,h):
    # |[x^(i+2h)]| with sign, in integral of exp(ix t)P_i(t) / i^i.
    p=i+2*h
    return Q((-1)**h*2**i*factorial(i+h),factorial(h)*factorial(2*i+2*h+1))


@lru_cache(None)
def product(i,j,p):
    if p<i+j or (p-i-j)%2:
        return 0
    a=(p-i-j)//2
    return sum(g(i,t)*g(j,a-t) for t in range(a+1))


def recurrence():
    count=0
    for i in range(10):
        for b in range(2,20):
            j=i+b
            c=Q(2*i+3,2*j+1)
            for p in range(i+j,i+j+24,2):
                assert product(i,j,p)==(c*product(i+1,j-1,p)
                        -product(i+2,j,p)+c*product(i+1,j+1,p))
                count+=1
    print("spherical Bessel cross products checked coefficientwise", count)


def binomial(x,h):
    v=1
    for k in range(h):
        v=v*Q(x-k,k+1)
    return v


@lru_cache(None)
def coefficient(a,p,q):
    # Fourier coefficient in u,b of T_a(cos u cos b).
    if abs(p)>a or abs(q)>a or (a-p)%2 or (a-q)%2:
        return 0
    if a==0:
        return 1
    v=Q(0)
    for h in range((a-max(abs(p),abs(q)))//2+1):
        k=a-2*h
        v+=Q((-1)**h*a*comb(a-h,h)*comb(k,(k-p)//2)*comb(k,(k-q)//2),
             (a-h)*2**(k+1))
    return v


def window(a,t,q):
    # sin^2(theta)sin^2(phi). Shift by four in p.
    terms=((-2, -1),(0,2),(2,-1))
    return sum(Q(x*y,16)*coefficient(a,t+4-i-k,q-i+k)
               for i,x in terms for k,y in terms)


def ratio(p,q,r):
    # Coefficient at a=p+2r, divided by the leading one at a=p.
    # Work with short products so p can be very large.
    a=p+2*r
    ans=Q(0)
    for h in range(r+1):
        w=Q((-1)**h*a*comb(a-h,h),a-h)
        for k in range(r-h):
            v=p+2*k
            w*=Q((v+2)*(v+1),(k+1)*(v-k+1))
            w*=Q((v+2)*(v+1),(v+q+2)*(v-q+2))
        ans+=w
    return ans


def angular():
    for p in (10,11,30,31,60,61):
        for q in range(p%2,9,2):
            for r in range(8):
                assert ratio(p,q,r)*coefficient(p,p,q)==coefficient(p+2*r,p,q)
                assert window(p-2,p,q)==0
                assert window(p,p,q)==coefficient(p,p,q)/16
    n=0
    for p in (10**12, 10**12+1):
        for q in range(p%2,10,2):
            for r in range(16):
                predicted=sum(binomial(Q(1,2),h)*(-1)**h*binomial(Q(-1,2),r-h)
                              for h in range(r+1))
                assert abs(ratio(p,q,r)-predicted)<Q(1,10**8)
                n+=1
    print("angular generating function, fixed shifts through 30 at orders 10^12 and 10^12+1.",
          n, "normalized ratios within 10^-8")


def check():
    constants()
    recurrence()
    angular()


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    check()

