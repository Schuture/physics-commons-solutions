"""Sharper constants, the envelope filter, and the four-pole window."""
import numpy as np
from math import log,exp,pi,sqrt
from scipy.integrate import quad

def main():
    c=log(10)
    for x in [log(2),3.,6.,10.,30.,1000.]:
        B=log(2)+65*c+4*x+log(400+x)+1.
        Q=-65*c-4*x-log(400+x)
        if x==log(2):B=161.;Q=-65*c-log(6400)
        y=16*c+Q/3+2.5*log(B)
        a=4*c+Q/2+1.5*log(B)
        al=-4*c+.25*(Q-log(B))
        t=log(.005)+Q/6
        ratios=[B/(5*(400+x)),exp(a-al)*1e5,exp(al+x)*1e20,exp(al+y+2*x)*1e20,
         exp(y)/.04,exp(t)*1e13,24*1600*B*exp(t)/2e-7,1.e8*exp(3*a-Q)/5e-5,
         1e6*exp(2*al+3*t-Q)/1e-8,100*exp(2*al+2*t+2*y-Q)/1.e-3,
         3000*exp(a+al+2*t-Q)/1.e-4,2100*exp(al+2*a-Q)/2.e-4,1,1./B,200*exp(2*al+2*t+a-Q)/1.e-6]
        if x==log(2):print("Worst-case log-q, B and scale ratios",Q,B,np.array(ratios))
        assert max(ratios)<=1+1.e-12
        assert max(ratios[1:12])<.97
    # Congruence polynomials, individual terms of order three or higher
    z=np.array([1.,20.,2000.])
    f=np.array([3.,50.,3000.])
    poly=np.convolve(np.convolve(z,z),f)
    err=np.polyval(poly[3:][::-1],1.e-8)+2e5
    print('discarded terms divided by a^3',err)
    assert err<1.e8
    assert 14*.5+6*1.01*.04<8
    assert 6*9*1.01**2/.63<100
    assert 40*4*8<1500
    assert 2*10*101<2100
    assert 2e-7*10*(1-log(2e-7))<1.e-4
    assert 13*3*1.e-4<.01
    sumr=5e-5+1.e-8+.001+.0001+.0002+300*(400*1e-8+2.e-16)+2.e4*1e-16+1.e-6+2.e-16
    assert sumr<1/250
    print("comparison ratio, upper bound on scaled inverse",sumr,1/(1/26-1/250))
    assert 25*1.01**2<26 and 1/26-1/250>1/30 and 20/1000<1/30
    for t in [2.e-7,1.e-8,1.e-10]:
        # actual sum by finite FFT for a slowly varying signal
        a=t*1.e6
        N=8192
        xx=np.arange(N)*2*pi/N
        v=np.cos(xx)**2+.03*np.cos(23*xx)
        def tri(y):return np.maximum(0.,1.-abs(y))
        g=np.fft.fftfreq(N)*N
        mult=2*tri(12*t*g)-tri(24*t*g)
        y=np.fft.ifft(mult*np.fft.fft(v))
        assert max(abs(y-v))<1.e-12
    # evaluate an envelope with a tail beyond the flat part
    x=np.arange(65536)*2*pi/65536
    g=np.fft.fftfreq(len(x))*len(x)
    v=np.sin(x)+1.e-5*np.cos(7000*x)
    t=1.e-5
    y=np.fft.ifft((2*tri(12*t*g)-tri(24*t*g))*np.fft.fft(v))
    print("filter error on smooth plus weak high mode",max(abs(v-y)))
    assert max(abs(v-y))<1.e-5
def window():
    k=np.arange(1,5)
    c=np.array([14,-14,6,-1])/5
    assert abs(sum(c)-1)<1.e-14 and abs(sum(abs(c))-7)<1.e-14
    for v in np.linspace(-5.,5.,501):
        assert abs(c@(k/(k*k+v*v))-1008/np.prod(v*v+k*k))<2.e-15
    mass=2/pi*(c@np.arctan(1/k))
    print('window central mass',mass)
    assert mass>.5
    h=2.e-4
    assert np.sqrt(-.5625-1j*h).real/2>6.e-5
    assert .1*1008*h**7/.07**8<3.e-15
    assert 100*sqrt(2.e-65*65*log(10))<6.e-30
    assert 1100*6.e-30/(6.e-5)**4<6.e-10
    assert 7*.1*6e-10+3.e-15*1100<1.e-9
    assert 1.e6*sqrt(2.e-65)*(65*log(10))**3<1.e-19
    assert 101*sqrt(3)*1.e-8/sqrt(65*log(10))<1.e-5
    def window(z):
        y=c@(np.arctan((.5625-z)/(h*k))-np.arctan((.25-z)/(h*k)))/pi
        return y
    inner=min(window(z) for z in np.linspace(.32,.48,201))
    outer=max(window(z) for z in np.r_[np.linspace(0.,.16,201),np.linspace(.64,2.,201)])
    print('window inner bound, outer bound and kernel estimate',inner,outer,.1*1008*h**7/.07**8)
    assert inner>.5 and outer<3.e-15
if __name__=="__main__":
    main()
    window()
