"""Arithmetic and numerical case checks for the extension through delta = 10^-17."""
from math import pi,exp,sqrt,log,sin,cos,ceil
import numpy as np
import mpmath as mp
R=6250000
U=2500
Q=300000
B=3
L0=28.7
L=34
h=1.04e-12
Dmax=10**14
S0=250000
T=900
k=.259

def amplitude():
    for t in np.linspace(17*log(10),20*log(10),1001):
        v=2/3*(t+log(8.5*sqrt(t)))
        assert L0<=v<v+.0001<min(L,.74*t)
        assert pi*exp(-v)<h
    assert 1+4/exp(L0)<1.00001
    assert 2*log(1.e8/pi**2+1)<1.13*L0
    assert .975**2/(4*.0452)>5.25 and 2*exp(-.12*L0)<1
    assert (.975+.00001)/(1-9*pi*pi/1e4)+.007/sqrt(L0*exp(L0))<.99
    assert .99*pi*pi*sqrt(.74)<8.5
    assert 2*.975*sqrt(L0/exp(L0))*.301/(2*.0452)<.0001
    assert 2*.00005**2*exp(L0)/.18**2>14*L0
    assert 2*pi*exp(3*L0)/((pi*exp(-L0))**2*1e-6)+1<exp(6*L0)
    assert 1e11*h*h<1.e-8 and .6*exp(-L0/2)<1.e-6
    for p,w in zip((7,9,11,13),(.0579,.0498,.0443,.0403)):
        assert .191*sqrt(1/p**2+1/(2*p))+.00001<w
    assert 1.000001e-5<.001 and 8.e-6+1.e-7<1.e-5
    assert .0078/(1.+1.e-17)>.00779
    gain=.00779*pi*pi/1.00001**2/8.5**(4/3)
    assert gain>.0044
    t=17*log(10);a=25.682
    lw=.0044*t**(-2/3)*exp(4*(a-t)/3)
    hi=.192*exp(-2*a/3)/(1.001*(201+36*(a+log(2))))
    assert min(lw,hi)>6.1e-12 and .0044/(20*log(10))**(2/3)>1.35e-4
    print('Width factor, ratios at crossover',gain,lw,hi)
    for j in np.linspace(L0,L,100):
        N=exp(j)
        assert .382*(1+j/2+.175)+.3/N<.207*j
        assert 2**(-.25)*(1+j/2)+2<.52*j
        assert .3/N+.6*(1+j/2)+4.5*.3*sqrt(2)*.52*j<2*j
        assert 50<2*j
        assert .207+.245*sqrt(2.e-5)<.21
        assert 2.85*.191/sqrt(2)*(1+j/2+3/16)+4.6*.22<.245*j
    assert .21/3+.245*pi/(2*sqrt(3))+400*h<.30
    assert .21/sqrt(3)+.49+400*h*sqrt(Dmax+3)<.62
    assert .21/sqrt(62500)+.49+400*h*sqrt(Dmax+3)<.5
    assert sqrt(.62*.30)<.5
    assert Dmax*h*h<1.1e-10
    print('Concentration, angular table and annular bounds passed.')

def forward():
    long=.17*(2/R+1.e5*h*2*L)+.0001/R+2*4.6*.0022/U
    assert long*U<.03
    assert 4*L*h*1000*U<.0004
    assert cos(pi/8)+1.e-8+.501*1.001e-6/1e-4<.93
    assert sin(pi/8)>.3
    assert .191*(1+.7*(4*U*h/pi)**2)<.1911
    assert .501+.04+.001<.55
    assert sqrt(1-1.e-5)> .999
    assert 2*sqrt(1.999*(1-.051))*.999>2.6
    assert 2/U+4/2.6*sqrt(R/(R-5))<1.56
    short=1.56*.1911*(1+log(U)/2)
    med=4.03*.1911*(1/U+log(4)/2)
    assert .12-.501*S0/(16*R)-(1/8+S0/(16*R))/3.68>.083 and sqrt(.083*1.89)>.39
    assert 2*.207*L/U<.006
    tail=.20*U*((3*log(2)+12.5)/(16*R)+(3*log(2)+6+12.5)/(8*U))
    assert tail<.52
    assert short+med+tail+.006+.03+.0004<2.6
    print('Forward row short, medium, rest, long',short,med,tail+.006,long*U)

def reverse():
    u=U/2;D=R/4
    assert .4*D*h*h<.0001 and h*sqrt(Dmax)<1.1e-5
    assert 2*k/D+2*(Dmax*h*h)<.0001
    assert (1-.0001-T/D)/2.001>.7**2
    assert (1+.0001+.501+T/D)/1.999<.87**2
    assert (1-.0001-.04)/2.001>.69**2
    assert (1+.0001+.501+.04)/1.999<.88**2
    assert 3.99*.70>2.75 and 3.99*.69>2.7
    assert 4/2.7<1.5
    assert 1/(3*B)+1/(2.999+8*.249)<1/B
    start=1/B+1/(3*(2.999+.498*3))+.5/2.999*log(1+2.999/(.498*3))
    assert start<.592
    assert (2.75-2*T/u)/.501>2.6
    assert 1.9*sqrt(2.6*u)>108
    hits=1/B+2*(1+log(1e7))/108
    assert hits<.651
    sl=2*.1911*(.592+.651*2*sqrt(.17/2.6))
    assert sl<.354
    st=.1911*(1+.5*log(1e7))*(2/T+1.5*(1+log(S0/T))/u)
    assert st<.019
    assert .191*(1+.7/16)<.20
    assert cos(pi/8)-1.e-8>.923>cos(.4)
    assert sin(.4)/.8>.486
    assert 2*cos(pi/8)**2-1.e-8>1.70
    assert 1.05/(8*.923*.486**2)<.61<.79**2
    assert (.70-.04-.001)/2.001>.32
    assert .99*.4>.39
    assert sqrt(Dmax)*h+(.04+.259/D)/(.78)<.053
    assert 1/(.99*sqrt(1-.053**2))<1.03
    assert 1.03*(1+log(S0/B))<15
    assert 1/(.32-1/D)<4
    mid=.20/u*(2*(1.58*u+2)/B+30*(1+log(1e7)))+2*.20*4*16/D
    assert mid<.294
    lng=.17*(2/B+1.e5*h*2*L)+.0001/B+2*4.6*.0022/sqrt(B)
    assert lng<.126
    assert .354+.019+.294+.126<.80
    print('Reverse row first, later midpoints, small terms, remaining short-lag tail, middle, long',
          start,hits,sl,st,mid,lng)
def lift():
    assert R*h<6.6e-6 and (R+B)**2*h*h<4.3e-11
    assert 1+log(2001*R)<L0
    assert 2.001+4.01*.501*300*R*h<2.1*(8*.499*.249*.999)
    assert sin((1000*R+.51)*h/2)/((1000*R+.51)*h/2)>.99999
    assert .99999*(1-.50001/100)/2>.497
    assert 2*cos(1000*R*h)**2-1.e-6>1.9999
    assert 8*.999*.249*.497>.989>1/1.012
    assert 8*.999*.249*.249>2.01/4.1
    assert 4.3*(R+B)**2*h*h+5.e-6*h<1.e-8
    assert 4.1*(R+B)/Q**2<.001
    assert .501*1.012*1.0003<.51
    assert (1.e4*.501*2.001)**2/(4*.02)<2.e9
    assert (1.002*1.001**2*(1/24+1/8)*2*4.11)<1.39
    assert 1.001*1.001**2+1.001**4*Q*.501/(3*R)+1.e-6<1.02
    assert 8.01e-6+2.6*R*Q*Q*h*h<1.e-5
    assert 1.001*Q<R/10
    assert 2.5e7*1.e-12<.0001
    assert (R+B)**2*h*h+4*h*h+5.e-6*h<5.e-11
    print('Geometry, energy error',8.01e-6+2.6*R*Q*Q*h*h)
def norms():
    # Orthogonal input decompositions within the annulus.
    off=8*L*sqrt(10*h)
    hi=.5*L/Dmax**.25
    assert off<.0009 and hi<.0054
    sch=.80*2.6/U+(.5*L)**2/(sqrt(S0)*U)
    top=off+sqrt(hi**2+sch)
    assert top<.0341
    cut=sqrt(.5*L/1250*(.80+.5*L/250))
    low=.251**2*8/7*.5*L/sqrt(1250)
    assert cut+low<.16
    e0=(.53*(R+B)**2*.32+2.e9*4*L)*h*h+5.e-6*h*4*L
    assert e0<7.6e-12
    assert 2.25e7*7.6e-12<.000172
    assert .00204-.000172>.00186
    a=4.2*R/Q;F=1+log(a)
    assert (1+log(2001*R))*2/1.7<1.3*L0
    b=.4/Q*(a/3+1.3*L*F)
    c=1.1*F/Q
    big=2*sqrt(2*b*c)
    assert b<.000362 and c<.0000201
    assert 2*sqrt(2*.000362*.0000201)<.000242
    sm=sqrt(7.5)*L*R**.75*h
    assert sm<.000013
    emb=.301/U+1.e6*sqrt(2)*7.6e-12+.000013+.000242
    assert emb<.00039
    assert (.999*.00186-.00039)/1.001>.00146
    assert (.999-.0341)*1.04>1
    inv=(1+1.04*.0341)**2/(.00146-1.04*.0341**2)
    assert inv<5000
    print('High norm, commutator factor, e0, long indices, second alternative, embedding, inverse',
          top,2*(cut+low),e0,big,sm,emb,inv)
if __name__=='__main__':
    amplitude()
    forward()
    reverse()
    lift()
    norms()

def samples():
    # Small polygon case. Measure actual annular rows, the cost of cutting
    # the high inputs, and a finite submatrix of a rounded convolution.
    for n in [65,129,257,513]:
        h1=pi/n
        r=sqrt(1+k*h1*h1)
        gamma=1.e-6*h1**2
        v=gamma*np.rint(r*np.exp(1j*np.arange(2*n)*h1)/gamma)
        l=np.arange(1,n,2)[:,None]
        j=np.arange(2*n)[None,:]
        q=v[j]+v[(j+l)%(2*n)]
        coeff=.3/(n*np.sin(l*h1/2))
        fwd=back=0.
        for d0 in [0.,.25,8.,25.,60.,-8.,-25.,-60.]:
            if abs(d0)*h1*h1>.04: continue
            for theta in [0.,.1,.4,.5,.6,.9]:
                p=sqrt(1+d0*h1*h1)*np.exp(1j*h1*theta)
                J=3+abs(abs(p-q)**2-1)/h1**2
                if abs(d0)<1.:
                    fwd=max(fwd,float(np.sum(coeff*(J>11)/J)*sqrt(8)))
                else:back=max(back,float(np.sum(coeff*(J<=7)/J)))
        print('Small case, scaled high and reverse rows',n,fwd,back)
        assert fwd<2.6 and back<.8
    # Test transformation of the angular margin and generalized energy.
    for D in np.linspace(-75,75,301):
        b=3+abs(D)
        for E in [.00310,.007,.01090]:
            assert .00205*b+E<=.01705+.00205*abs(D)+1.e-14
            assert .00205*b-E<=.00305+.00205*abs(D)+1.e-14

def local():
    # Test exact geometric changes at large N with high-precision data.
    mp.mp.dps=75
    maxerr=maxeps=maxdelta=mxw=0.
    mind=1.e8
    for n in [4*int(pi/(4*h))+1,4*int(exp(34)/4)+1]:
        H=mp.pi/n
        k=mp.mpf('.259')
        r=mp.sqrt(1+k*H*H)
        gamma=H*H*mp.mpf('1e-6')
        def v(j):return r*mp.exp(1j*H*j)
        def vr(j):return gamma*(mp.nint(v(j).real/gamma)+1j*mp.nint(v(j).imag/gamma))
        def energy(x):return (abs(x)**2-1)/H**2
        def w(x):
            a=mp.mpf('.499999')
            b=mp.mpf('.500001')
            if x<=a:return 1
            if x>=b:return 0
            return mp.cos(mp.pi*(x-a)/(2*(b-a)))
        for d in (0,10,R,-R,R/2,-R/2):
            for t in ('0','.000001','.49999901','.4999995','.5','.5000005','.5000009'):
                p=mp.sqrt(1+d*H**2)*mp.exp(1j*mp.mpf(t)*H)
                weights=[w(abs(p-vr(j))/H) for j in [0,1]]
                mxw=max(mxw,float(abs(sum(u*u for u in weights)-1)))
                x=(p-vr(0))/H
                if abs(x)>.500001:continue
                a=x.imag
                for i,l in [(1,2),(-1,2),(1,2050),(1,-Q),(-1,Q),(3,Q),(-5,Q),
                             (9,Q),(19,Q),(21,-Q),(1255,-956),(211,2000),(1,2000000)]:
                    pp=p-vr(i)-vr(l)
                    D=energy(pp)
                    if abs(D)>R:continue
                    S=max(abs(D),abs(d))+3
                    y=(pp+vr(i+l))/H
                    eps=abs(abs(x)**2-abs(y)**2)
                    allow=(mp.mpf('.53')*S**2+mp.mpf('2e9'))*H**2+mp.mpf('5e-6')*H
                    assert eps<=allow
                    maxdelta=max(maxdelta,float(eps/allow))
                    if abs(l)<=Q:
                        d1=energy(v(0)+x*H)
                        d2=energy(-v(i+l)+y*H)
                        err=abs(d1+d2-2*k-2*(a-i)*(a-l))
                        assert err<1.e-5
                        maxerr=max(maxerr,float(err))
                        maxeps=max(maxeps,float(eps))
        # Hit a chosen outgoing energy at an ideal midpoint before rounding.
        for d in [0,-S0,S0,R/4,-R/4,R,-R,10**10,-10**10,Dmax,-Dmax]:
            a=mp.sqrt(1+d*H**2)
            lags=[1,5,U-1,4*U+1,30001,int(sqrt(abs(d)))|1,int(sqrt(1.98*abs(d)))|1,n//4-1]
            for l in lags:
                beta=l*H/2
                rl=2*r*mp.cos(beta)
                for val in [-S0,-900,0,900,S0,R-5,2*R]:
                    c=rl/(2*a)+(d-val)*H**2/(2*a*rl)
                    if c>1:continue
                    alpha=mp.acos(c)
                    w0=alpha/H
                    p=a*mp.exp(1j*(beta-alpha))
                    actual=energy(p-vr(0)-vr(l))
                    assert abs(actual-val)<1.e-5
                    slope=2*a*rl*mp.sin(alpha)/H
                    if abs(d)<=S0 and l<=U and val>=R-5:
                        mind=min(mind,float(slope/mp.sqrt(val)))
                        assert slope>2.6*mp.sqrt(val)
                    if abs(d)>=R/4 and abs(val)<=min(S0,.04*abs(d)):
                        if l<=sqrt(abs(d)):
                            assert d>0 and .69*sqrt(d)<w0<.88*sqrt(d)
                            assert slope>2.7*sqrt(d)
                        elif l<=n/4:
                            u=abs(w0-l/2)
                            b=abs(p-r)
                            assert .4*abs(d)*H<u<.79*sqrt(abs(d))
                            assert b>.39*abs(d)*H**2
                            assert abs((b*b+(k-val)*H*H)/(2*b*r))<.053
    print('Extreme N tests, max partition deviation, x^2 change, ratio, energy error and min derivative ratio',
          mxw,maxeps,maxdelta,maxerr,mind)
    assert mxw<.001
if __name__=='__main__':
    samples()
    local()


def additional():
    # Disk variant at higher contrast using a dilation by ten in the
    # moment prescription, then the unshifted angular interval.
    assert 2/sqrt(10.5**2-1)<.2
    assert 8.5*sqrt(log(8.e20))<60
    e=.4*4*1.01/pi*60**(2/3)*(1.e-17)**(1/3)+2.e-8
    print('Extra disk bound',e)
    assert e<2.e-5
    assert 2*(.0039-.007*1.e-17)/((1+1.e-17)*(1+.007*h*h))>.00779
    assert 1.35e-4/16>8e-6
    assert (exp(34))**2<1.e30
    print('Extra contrast tests passed.')
if __name__=='__main__':
    additional()
