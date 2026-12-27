"""Rational constant checks and illustrative radial tests. No Ising exponents are input."""
from fractions import Fraction as Q
from math import factorial
def exact():
    h=Q(1,1000)
    t=Q(1,10**8)
    q=Q(11,5)
    assert sum(q**(2*i)/factorial(2*i+1) for i in range(4))>2
    K=Q(34,10)
    assert K**4>4**4/2
    # Integral from t to 1 of the square of F, via P6
    assert 32*10**4<=10**6
    assert Q(999,1000)**2<1-Q(10**6,10**18)
    # e >= 1.36, e >= .818 c, c >= 1.4
    assert Q(1413,1000)**2<2-2*h
    assert Q(45,1000)**2>2*h+t
    assert Q(999,1000)*(Q(1413-45,1000))/(1+h)**2>Q(136,100)
    assert Q(999,1000)*(Q(1413,1000)-Q(1,10**4))>Q(14,10)
    assert Q(178,1000)**4>h
    assert (1-Q(178,1000)-h/Q(14,10))/(1+h)**2>Q(818,1000)
    a,b=Q(1,8),12
    assert (1-h)**-16*(1+(a/(1-h))**2)**5<Q(1019,1000)**5
    assert 1+((1+h)/b)**2<Q(1007,1000)
    assert (1-t/a)**-16 < Q(1001,1000)**5
    assert 6*Q(1001,1000)**2/(1-Q(10**6,10**18))<Q(61,10)
    # L3 norms in radial measure h_pi(r) r^2 dr
    assert 108**4>8**9
    assert 16*(K**3*108*Q(7,9)+1)<38**3
    assert 24*b*b<16**3
    assert Q(64,3)<(Q(14,10)*2)**3
    assert Q(61,10)*40**3<400000 and Q(61,10)*18**3<40000
    assert (12*K)**4*h**-7<8000000**4
    for M,E in [(400000,Q(75,1000)),(40000,Q(44,1000))]:
        assert (2/Q(14,10))**4*8000000*Q(21,10)*Q(M,10**18)<E**4
    upper=(Q(203,100)**2/2-Q(818,1000))/Q(136,100)+Q(75+44,2000)
    assert upper<1
    print("constant checks passed; final upper bound",upper,"< 1")
    print("dyadic bubble loss 4/10^19 gives a spin power saving > 1/10^19")
    assert Q(4,10**19)>2*Q(1,10**19)

def samples():
    # Mixed powers. A direct quadrature checks a potential, the angular
    # formula, and the bound from the even Taylor series. Midpoint rule.
    from math import sqrt
    for p,v in [(0,0),(.4,.3),(.499,.2),(.5,.1),(.6,.05)]:
        F=lambda r: v+(1-v)*r**-p
        H=lambda r: v*r+(1-v)*r**(1-p)/(1-p)
        C=lambda s,t:(H(s+t)-H(abs(s-t)))/(2*s*t)
        err=0.
        for t in (.3,1.,2.,4.,10.):
            assert 1-1.e-10<=C(t,t)*t/F(t)<=2
            assert H(t)<=4*t*F(t)
            for w in (.01,.12,.25,.6,.85):
                s=w*t
                assert 1-1.e-10<=C(s,t)*t/F(t)<=1+w*w
                N=5000
                M=0.
                for j in range(N):
                    r=sqrt(s*s+t*t-2*s*t*((2*j+1)/N-1))
                    M+=F(r)/r
                err=max(err,abs(M/N/C(s,t)-1))
        print("power parameter",p,"constant component",v,"C(1,1)",format(C(1.,1.),'.8f'),
              "maximum relative quadrature error",format(err,'.2g'))
        assert err<1.e-5
    # D records for synthetic profiles on a log grid
    from math import exp,log
    P=[1.0,1.3,1.49,1.5,1.55]
    for p in P:
        t=[exp(j/64) for j in range(1025)]
        mass=1.
        M=[]
        for j,x in enumerate(t):
            if j: mass+=(x-t[j-1])*x**(2-2*p)
            M.append(mass/x**(3-2*p))
        print("illustrative power",p,"discrete normalized bubble at log radius 16",format(M[-1],'.6g'))
        if p>=1.5:
            assert all(x<=y for x,y in zip(M,M[1:]))
            assert all((x/t[-1])**3*(x/t[-1])**(-2*p)+1.e-12>=1 for x in t)
if __name__=='__main__':
    exact()
    samples()

