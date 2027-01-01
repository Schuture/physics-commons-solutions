"""Rational certificates for the two-photon experiment in PAIR_TEST.md.

The only floats are terminal printouts. Computation uses integer arithmetic
and fractions. No data, random draws or fitted distributions are embedded.
"""
from fractions import Fraction as Q
from math import ceil, factorial, comb

D=Q(1,20)
C=(Q(5,4)*(2+Q(64,9))+Q(1,4)*Q(8,3))/4
assert C==Q(217,72)

def check_budget():
    # 355/113 exceeds pi; the text supplies a finite arctangent proof.
    atan=lambda z,n: sum((-1)**i*z**(2*i+1)/(2*i+1) for i in range(n))
    assert (16*atan(Q(1,5),9)-4*atan(Q(1,239),2))<Q(355,113)
    Nmin=(1125-16*Q(355,113)**2)/(C*D**4)
    print("perfect separable necessary pairs",ceil(Nmin))
    print("perfect separable necessary photons (even fixed count)",2*ceil(Nmin))

    v=Q(995,1000)
    v0=(1+v)/2
    # e upper by its series, including a geometric tail
    e=sum(Q(1,factorial(k)) for k in range(20))+Q(21,20*factorial(20))
    K=3*e/4
    N,Nr=14_000_000,11_000_000
    S,Sr=22_000_000,17_300_000
    eta=Q(4,5)
    for want,n in [(N,S),(Nr,Sr)]:
        mean=eta**2*n
        assert mean>want and (mean-want)**2/(2*mean)>100
    q=K/(N*D**2)
    assert 4*K>3/v0**2
    b2=(1-v)/(2*v0)+8*D**2/(15*v0)+D**2/3
    # Covariance bound and end-point maximization over scene variance
    variance=4*(1+D**2/3)*q+4*q**2+5/(v0*N)
    variance+=9*(1-v)*(Q(1,N)+Q(1,Nr))/(2*v0**2*D**4)
    risk=3*(q+(D**2/6)**2)+Q(45,4)*(b2**2+variance)+Q(16,2**100)
    print("HOM risk upper, order 2",float(risk))
    print("charged pairs and photons",S+Sr,2*(S+Sr))
    print("necessary over sufficient",float(Nmin/(S+Sr)))
    assert risk<Q("0.009657") and Nmin>Q("1.30")*(S+Sr)
    return Nmin,risk

def overlap(scale):
    # sinc^2 = averaged cosine over a difference of two uniform frequencies
    arc=lambda i: Q(comb(i,i//2),2**i) if i%2==0 else Q(0)
    p=Q(0)
    for j in range(9):
        i=2*j
        moment=sum(comb(i,k)*arc(k)*arc(i-k) for k in range(i+1))
        unif=Q(2**(i+1),(i+1)*(i+2))
        p+=(-1)**j*(D*scale)**i*moment*unif/factorial(i)
    rem=(4*D*scale)**18/factorial(18)
    return p-rem,p+rem

def weights(rate,cut=600):
    """Interval enclosure for unnormalized Poisson masses times 10^40.
    Returns lower sums, upper sums, upper tail and bounds on the
    normalization constant, all in the same units.
    """
    L,U=rate
    assert 0<=L<=U<cut+2
    lo=[10**40]
    hi=[10**40]
    for k in range(1,cut+1):
        lo.append(lo[-1]*L.numerator//(L.denominator*k))
        hi.append(-((-hi[-1]*U.numerator)//(U.denominator*k)))
    tail=ceil(hi[-1]*U/(cut+1)/(1-U/(cut+2)))
    return lo,hi,tail,sum(lo),sum(hi)+tail

def compare(A,B):
    l,h,t,z,Z=weights(A)
    ll,hh,tt,zz,ZZ=weights(B)
    def win(a,b):
        total=acc=0
        for x,y in zip(a,b):
            total+=x*(2*acc+y)
            acc+=y
        return total
    return (Q(win(l,ll),2*Z*ZZ),
            Q(win(h,hh)+2*(Z*tt+ZZ*t),2*z*zz))

def bin_upper(k,p,n=200):
    """Exact binomial probability of at least k, for rational p."""
    a,b=p.numerator,p.denominator
    return Q(sum(comb(n,i)*a**i*(b-a)**(n-i) for i in range(k,n+1)),b**n)

def check_challenge():
    N=100_000
    v=Q(995,1000)
    eta=Q(7,10)
    extra=Q(1,10000)
    sep=Q("0.740195")
    assert (sep-Q(1,2))**2>(Q(99,200)/4)**2*2*N*C*D**4
    # TV error per pair under the optional finite quadratures
    quad=2*Q(8**64,factorial(64))+4*(2*D)**16/factorial(16)
    assert 200*2*N*quad<Q(1,10**18)
    def count(scale):
        f,F=overlap(Q(scale))
        return tuple(N*(eta**2*(1-v*x)/2+extra) for x in [F,f])
    a,b=count(1),count(Q(1,10))
    l,h=compare(a,b)
    p,q=Q("0.8828912"),Q("0.8828913")
    assert p<l<h<q
    assert bin_upper(168,sep)+200*2*N*quad<Q("0.000515")
    assert bin_upper(168,p)-200*2*N*quad>Q("0.9729")
    assert 1-bin_upper(167,p)<Q(1,40)
    assert bin_upper(186,q)<Q(1,40)
    required=8*(p-Q(1,2))**2/(Q(99,200)**2*C*D**4)
    assert required>Q("2.54")*N
    print("blind ordering, pairs per batch",N)
    print("broad, narrow coincidence means",float(a[0]),float(b[0]))
    print("separable maximum correct <=",float(sep))
    print("HOM probability correct in",float(p),float(q))
    print("necessary separable pairs per batch at this score >=",ceil(required))
    print("200 rounds, 95 percent prediction interval [167,185]")
    print(">=168 wins, null upper, power lower (continuous model)",
          float(bin_upper(168,sep)),float(bin_upper(168,p)))
    print("optional quadrature, total TV upper",float(400*N*quad))

def check():
    check_budget()
    check_challenge()

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled.")
    check()
