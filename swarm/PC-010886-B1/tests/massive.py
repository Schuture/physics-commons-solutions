"""Rational bounds for the massive profile. Then numerical model tests only."""
from fractions import Fraction as Q
from math import factorial, exp, sinh, pi

def constants():
    x=Q(1,100)
    assert 2/(1-x*x)<Q(2001,1000)
    u=Q(11,5)
    assert sum(u**(2*i)/factorial(2*i+1) for i in range(4))>Q(2001,1000)
    assert Q(1000,4002)>Q(6,25)
    assert Q(4002,1000)**25<4**25*2**6
    h=tau=Q(1,10**8)
    D=10**48
    assert (16*Q(25,13))**25*tau**-13<(10**6)**25
    assert Q(999,1000)**2<1-Q(10**6,D)
    assert sum(u**j/factorial(j) for j in range(6))>8
    assert Q(999,1000)*(1-Q(1,10**4))+Q(7,8)/(2*u)>Q(119,100)
    a,b=Q(1,16),16
    assert 2*b*Q(1,10**4)<x
    m=Q(102,100)
    assert (1-h)**-16*(1+m*(a/(1-h))**2)**5<Q(10041,10000)**5
    assert 1+m*((1+h)/b)**2<Q(10041,10000)
    assert Q(121,10000)**25>h**6
    assert (1-Q(121,10000)-h)/(1+h)**2>Q(987,1000)
    assert a**-16<10**20
    assert 3*10**4+3<4*10**4
    assert 4*10**4/(1-tau/b)<5*10**4
    assert 6*3*(5*10**4)**3*Q(4,3)*b**3/(1-Q(10**6,D)) < 2*10**19
    assert 48**25*h**-44 < 10**(16*25)
    assert 2**4*10**16*3*Q(2*10**19,D)<Q(1,100)**4
    bound=(Q(2009,1000)**2/(2*Q(987,1000))-1)/Q(119,100)+Q(1,100)
    assert bound<1
    print("massive shell upper estimate",bound,"< 1")
    assert Q(1,10**60)*D==Q(1,10**12)
    T=60_000_000
    q=Q('0.000612')
    t2=Q(1,10**6)
    assert (1-t2)/2>Q(2,5)
    assert q*Q(2,5)-16*t2>q/4
    # z(1-z^2) >= (15/16) z for z<=1/4, and 4z^3-3z+1 >= 1/4.
    # log(10)<3, log(64)<6 by e>5/2.
    assert Q(5,2)**3>10 and Q(5,2)**6>64
    assert q*t2**2/64>Q(1,10**18)
    assert 3*18+2*(T+15006)<120031000
    print("mass-residue and squared-length gaps exceed exp(-120031000) in the limit")

def check_mixtures():
    # Numerical toy measures to check the spectral algebra and spherical limits.
    # Not purported Ising limits.
    for modes in [[(1.,1.)],[(.5,1.),(.5,2.)],[(.6,1.),(.3,5.),(.1,21.)],
                  [(.95,1.)]+[(.05/10,2.**j) for j in range(1,11)]]:
        H=lambda s:sum(w*exp(-s*z) for w,z in modes)
        F=lambda s:sum(w*z*exp(-s*z) for w,z in modes)
        C=lambda a,b:(H(abs(a-b))-H(a+b))/(2*a*b)
        k=lambda s:F(s)/s
        ratio=sum(w/z**3 for w,z in modes)/sum(w/z for w,z in modes)
        tail=sum(w/z for w,z in modes if z>=4)
        assert ratio>=.75+tail/16-1.e-12 and ratio<=1-15*tail/16+1.e-12
        for s in (1.e-4, .005, .015):
            assert abs(C(s,100)/k(100)-sinh(s)/s)<1.e-9
            assert abs(C(s,100)/k(100)-1)<.0001
            for a in (.1,.5,.9):
                assert 1-1.e-8 <= C(a*s,s)/k(s) <= 1+a*a*(C(s,s)/k(s)-1)+1.e-8
            D=sum(w*v*m*n*(1-exp(-s*(m+n)))/(m+n)
                  for w,m in modes for v,n in modes)/(s*F(s)**2)
            assert D>=1-1.e-9
        print("toy modes",len(modes),"ratio %.8g"%ratio,"weighted tail %.8g"%tail)
    count=0
    for z in [0.001,0.01,0.1,0.7,1.,2.,3.,8.,30.]:
        assert z*z*exp(-z)<1
        for b in [3,10,1000]:
            if z<=1:
                assert 1-exp(-z/b) <= 2*(1-exp(-z))/b
            count+=1
    print("tail cutoff tests",count)

if __name__=="__main__":
    constants()
    check_mixtures()
