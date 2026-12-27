"""Finite checks of analytic interpolation, ratio recovery and the complex saddle.
No fit of Ising data. The exponential example has a nonconstant amplitude.
"""
from math import pi,cos,sin,atanh
import cmath as cm
from fractions import Fraction as Q
from random import Random

def disc():
    # On an upper half disk the harmonic measure of the semicircle
    # is (2/pi) arg((1+z)/(1-z)).
    def angle(z):return 2/pi*cm.phase((1+z)/(1-z))
    assert all(angle(k/32)==0 for k in range(-31,32))
    assert all(abs(angle(cm.exp(1j*pi*k/32))-1)<1.e-13 for k in range(1,32))
    f=lambda z:cm.exp(-6-4j*z)*(1+.25*z**2)
    for i in range(-49,50):
        for j in range(50):
            z=(i+1j*j)/50
            if abs(z)>=.999:continue
            a=angle(z)
            assert abs(f(z))<=1.25*cm.exp(-6+4*a).real+1e-14
    print('harmonic majorant passed')

def rational_test():
    for q in [Q(99,100),Q(1),Q(101,100)]:
        for u in (Q(-1,8),Q(1,8)):
            a=Q(5,6)
            b=Q(1,7)
            F=lambda j:a*q**j+b*u**j
            r=lambda j:F(j+1)/F(j)
            for j in range(1,30):
                d=F(j)*F(j+2)-F(j+1)**2
                assert d==a*b*(q*u)**j*(q-u)**2
                assert r(j+1)-r(j)==d/(F(j)*F(j+1))
                assert abs(r(j)-q)<Q(1,2)**j
                assert abs(F(j)/q**j-a)<Q(1,2)**j
    print('exact determinants, ratios and amplitudes passed')

def analytic_test():
    for j in (6,12,18):
        m=0
        for i in range(100):
            z=.025*cm.exp(2j*pi*i/100)
            q=cm.exp(1-(1-z)**.7)
            a=(1-z)**.05
            F=lambda k:a*q**k+(.53-.25j)*(1+z)**k*.45**k
            err=abs(F(j+1)/F(j)-q)
            m=max(m,err)
            assert err<.75**j
        print('two-mode extraction length and max ratio error',j,'%.3g'%m)
    # Complex saddle in dimension two for P(z,l)=sqrt(d(z)^2-l.l)
    for k in range(30):
        z=.025*cm.exp(2j*pi*k/30)
        d=(1-z)**.7
        for r in (0.,.8,1.,1.4):
            s=(1+r*r)**.5
            l=r*d/s
            root=cm.sqrt(d*d-l*l)
            assert abs(-l/root+r)<1.e-12
            assert abs(root+l*r-d*s)<1.e-12
            H1=d*d/root**3
            H2=1/root
            assert abs(cm.sqrt(H1*H2)-s*s/d)<1e-12
            assert H1.real>.5 and H2.real>.5
    print('complex saddles and analytic square roots passed')

if __name__=='__main__':
    disc()
    rational_test()
    analytic_test()
