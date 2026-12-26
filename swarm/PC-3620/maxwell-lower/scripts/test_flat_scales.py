"""Checks of analytic scales for FLATTEN. Logs for extremely small values."""
import numpy as np
from math import log,pi
for B in [1.e12,1.e15,1.e25]:
    t=log(B)
    u=log(2)-B
    print("B",B,"log(q upper)",u, "log(Delta upper)",u+6000*t)
    assert 1.e6*t < B/100
    assert log(1.e7)+1.5*t<3*t
    assert log(1.e7)+.5*(u+t)<-6002*t
    assert log(1000)+1.5*t < 3*t
    assert 125*B+65*B-.3*B**2.5 < -70*B
    assert .05>B**(-19) and 5.e3<B
    # ODE bootstrap (normalized constants)
    v=B**(-14)
    db=2+2*B**(-4)+v*v
    gain=300*B**(-23)
    assert gain<.01 and db/(1-gain)<3
    bound=4*B**(-4)+v*v+3*gain+B**(-10)
    print("primitive threshold ratio",bound)
    assert bound<1
    # Signing and gauge
    assert log(100)+20*t-1000**2*t/16 < -40000*t
    assert log(100)+60*B-100**2*B/16 < -40000*t
    assert 4*B**(-1.)<1
    assert 3200*t-7000*t+.5*log(2)<-3000*t
    assert 300*t+900*t-3000*t<-100*t
    # local averages and sign sizes
    assert log(2.e28)+u/2+(6000+3)*t<0
    assert (500*60+1)*2+10<1.e5
    assert 1.e10*B**(-4)<1 and 1.e10*B**(-16)<1
    assert log(1.e5)+200*t+.5*u < 0
    # Schur error exponents
    a=u*.5+200*t
    al=u/3-4*log(10)
    y=u/6-2*log(10)
    fast=u/6+500*t
    print("log(a/alpha),log t,log y",a-al,fast,y)
    assert a-al < -7*log(10) and fast < -23*log(10) and y < -log(27)
    assert 3*a-u < -32*log(10)
    assert 2*al+3*fast-u < -30*log(10) and 2*al+2*fast+2*y-u < -13*log(10)
    assert a+al+2*fast-u < -16*log(10)
    assert 4.e8*B**(-100)<.01
    assert 3.e5*np.sqrt(t)<400*np.sqrt(B)
    assert al+2*a-u < -12*log(10) and 4*al-u < -20*log(10)
    assert 2*al+2*fast+a-u < -10*log(10)
    assert 2*al+.5*(u+t)-u < -10*log(10)
assert abs(.5-3*.153)>.04 and .151+.0003<.153
assert 1.e16*1.e-32+1.e7*1.e-12+1.e7*1.e-30+1.e6*1.e-13+1.e8*1.e-16<.001
for x in [1.e12,1.e14,1.e20]:
    h=400+x
    for p,c in [(4,30),(2,14)]:
        Bhi=log(4)+p*x+log(log(h))+c*log(10)
        print("p",p,"log B bound / log h",log(Bhi)/log(h))
        assert np.log(Bhi)<2*log(h)
        assert Bhi<=5*h and Bhi>1.e12
        if p==4:
            assert 3.e5*np.sqrt(2)*1.e-15+6*27*1.e-6*1.e-15<.1/1024**2
            assert 8.e13*1.e30<1.e44
        else:
            assert 3*2.e5*np.sqrt(2)*1.e-7<1
            assert 8.e13*1.e14<1.e28
print("parameter tests passed")

from test_phase import eta,deta
g=np.linspace(-1,1,20001)
e=eta(g)
f=deta(g)
z=np.trapezoid(e*e+f*f,g)/(2*pi)
d=np.trapezoid((g*e)**2+(e+g*f)**2,g)/(2*pi)
print("kernel H1 and differentiated H1 squares, variation bound",z,d,z+2*np.sqrt(z*d))
assert z<2 and d<5 and z+2*np.sqrt(z*d)<10
assert 1.01*(21*2+10*18/100)<50
assert 2*np.sqrt(4*np.pi*50)<60
# Additional envelope, comparison and contrast estimates of (F26).
for B in [1.e12,1.e14,1.e18]:
    u=log(2)-B
    b=log(B)
    assert log(8.e16)-100*b<-1000
    assert log(4.e8)-100*b<-12*log(10)
    assert log(24*8.e16)+400*b+u/6<log(2.e-7)
    assert 30*log(10)+u/6+1500*b<-100
    assert 10**(-9.5)*1.e-16<1.e-21
    v=3.e5*np.sqrt(2)*10**(-9.5)+2.e-100+6*27*1.e-21
    assert v<(1./64)**2
    assert 8.e13*1.e19<1.e33 and .5e-19/1000>=1.e-23
    print("sharper contrast cost divided by available square",v*64**2)
for delta in [.1,.01,.0001]:
    d=delta/64
    assert (1+delta/2)*(1+30*d)<1+delta
    assert (1+delta/2)*(1-30*d)>1
    assert (1-d)*(1-5*d)**3>1-30*d
    assert (1+d+10*d*d)*(1+5*d)**3<1+30*d
assert (1.e12+400)/np.log(1.e12+400)<1.e11
assert 1.e-69/400>1.e-72
assert 1.e-80<=1.e-69/1.e11 and 1.e79*1.e11<=1.e90
print("sharper scales and combined full-range estimate passed")
