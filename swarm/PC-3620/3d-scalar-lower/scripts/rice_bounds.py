"""Check the constants for tilted smoothing on a symmetric ramp.
Both the table and the numerical upper bounds are also computed by the
argument in RICE.md. These numerical checks do not replace the proof.
"""
from math import pi,sqrt,sin,cos,log,exp,prod,ceil,acosh
import numpy as np

rmax=[61.7,24.,14.7,10.5,8.1,6.5,5.5,4.7,4.1,3.6]
pmin=[.64,.66,.68,.69,.71,.73,.74,.76,.77,.79]
def weights():
    total=0.
    print('bin, R upper, p lower, isolated variance weight')
    for i in range(10):
        r=.981-.0286*i
        g=.936-.0286*(i+1)
        P=prod(1-(r/(2*d))**2 for d in range(1,21))*exp(-.013)
        R=1.19*prod(1-(r/d)**2 for d in range(1,41))**-1*exp(.026)
        assert P>=pmin[i] and R<=rmax[i]
        p=pmin[i]
        m=rmax[i]
        X=(.047 if i==0 else .049)*p*(g**2)*16*m/(pi**2*(m+1)**2)
        print(i,round(R,8),round(P,8),round(X,9))
        total+=X
    print('variance lower',total)
    assert total>.032
    assert exp(.16)*sqrt(50/49)<1.19
    assert 1/40/(1-1/41**2)<.026 and 1/80/(1-1/42**2)<.013
    assert (.958+.021+.286*41/9500)<.981
    assert pi/300+pi*pi/(4*300**2*9500)<.0105
    assert 1/9500*27<.003
    assert .032*.5*(1-.25**2/6)**2>.0155
    assert .032*.5*(1-.4**2/6)**2>.015
    assert .032*.5*(1-1/6)**2>.011
    for x in [.65,1.3]:
        j=1-x*x/4+x**4/64-x**6/2304+x**8/147456
        k=x/2-x**3/16+x**5/384-x**7/18432+x**9/1474560
        assert j*j+k*k<(.95 if x<1 else .82)**2
    assert .245*.73*.5*1.9*.05/6.5>.00130
    assert .245*.73*.5*1.8*.18/6.5>.0044
    n=9500
    pref=1/(2*sqrt(pi*.0155))+sqrt(n)/pi*(
        .15*exp(-.015*.25**2*n)+.6*exp(-.011*.4**2*n)+
        exp(-.0013*n)+998*exp(-.0044*n))
    print('smoothed density constant',pref)
    assert pref<2.28
    assert 1/(pi*25**3)<.0001
    assert acosh(1/sin(.042*pi/2))*2/pi**2<.695
    assert -4/pi**2*log(sin(.042*pi/2))<1.11

def cutoffs():
    assert 2.28*exp(.08*.2)<2.32
    # q and tilted velocity on support
    print('component probability and curvature coefficients')
    N=9500
    d=.133
    M=.0071
    v=.568
    y=.329
    # size at the threshold, tilt in scaled sum units
    print('y at worst mean',1/3-1/(6*N)-(1+d)*M/2)
    for D in np.linspace(0.,d,60):
        t=y*D/v
        u=y*D
        m=M*D
        # n*u*u/v>=30
        a=v/30
        # A=threshold in unscaled variable; H=1/(nt)<=u/30
        # positive tail bound <= 4.1*(u+m+H)*density/t
        # negative tail bound includes extra square and m
        B=(u+m+u/30)/max(u,1.e-9)
        C=(u*u+2*u*u/30+2*u*u/900)/max(u,1.e-9)
        assert 4.01*B+2*C<4.4
    assert 4.01*(1+.022+.034)+2*.0444*(1.022**2+.070+.003+.035)<4.4
    assert .568/(.558*30)+.022**2<.035
    assert 2.28*exp(.08*.4)/.9999<2.36
    assert 2.28*exp(.08*.3)/.9999<2.34
    assert 2.28*exp(.08*.2)<2.32
    assert 2*2.34/(.059*sqrt(13500))<1.
    print('variation bound',sqrt(4.4*v*2.32*2.36)/.9999)
    assert sqrt(4.4*v*2.32*2.36)/.9999<3.72

def table(d,A,b):
    L=log(2/d)
    B=A+d*d/L
    N=A*L/d**2
    m=.695*log(N/.021)/N
    v=.558612+1.11/N+N*m*m+4.1*pi/300*m
    y=1/3-1/(6*N)-(1+d)*m/(2*d)
    G=.588-2*sqrt(3)*pi/300-15/(300**2*N)
    c=G/((1+d)*B)
    p=exp(A*L*y*y/(2*v))/(300*(N+1))
    print('d A b N m/d v y G c pref ntu')
    print(*map(lambda v:round(v,9),(d,A,b,N,m/d,v,y,G,c,p,A*L*y*y/v)))
    assert c>b and N>9500 and m/d<.0071 and v<.568 and y>.329
    assert p>3.8 and A*L*y*y/v>30 and y*d/v<.08
    for l in np.r_[np.linspace(L,4.,501),np.linspace(4.,220.,100)]:
        z=2*exp(-l)
        n=np.ceil(A*l/z**2)
        mm=.695*log(n/.021)/n
        V=.558612+1.11/n+n*mm*mm+4.1*pi/300*mm
        assert mm/z<m/d+1.e-10 and V<=v+1.e-10
        assert G/((1+z)*n)>=b*z*z/l
        assert log(3.8*300*n)-A*l*y*y/(2*v)<0

if __name__=='__main__':
    weights()
    cutoffs()
    table(.133,63.5,.0076)
    table(.11,59.8,.0083)
    table(.105,58.7,.0085)
