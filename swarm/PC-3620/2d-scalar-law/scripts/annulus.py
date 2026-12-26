"""Sampling and arithmetic for the additional contrast range (annulus.md).
Run from the project root. No lookup table here is part of either certificate.
"""
from math import pi, sin, cos, sqrt, log, exp, asin, ceil
import numpy as np
import mpmath as mp

R=2.5e8
S=1.e6
T=4096
Dmax=1.e16
Q=80*sqrt(R)
L0=33.4
L1=41.
hmax=1.e-14

def constants():
    t0=20*log(10)
    for t in np.linspace(t0,56,1001):
        L=2/3*(t+log(8.5*sqrt(t)))
        assert L0<L<L+.0001<.73*t and L<40.5
        assert pi*exp(-L)<hmax
    assert pi*exp(-L0)<hmax
    assert .01599*pi*pi/(1.00001**2*8.5**(4/3))>.009
    assert .009/56**(2/3)>.000135
    t=29.92
    ratios=.009/t0**(2/3)*exp(4*(t-t0)/3), .192*exp(-2*t/3)/(1.001*(201+36*(t+log(2))))
    assert min(ratios)>3.18e-13
    assert 2*(1e-9+100*L0*exp(-L0))<1e-8
    assert 2*pi*exp(3*L0)/((pi*exp(-L0))**2*1.e-6)+1<exp(6*L0)
    # Higher-frequency perturbations in the disks construction
    for de,kl,target in [(1.e-20,64,7.e-5),(8*exp(-56),70,7.e-6),(8*exp(-76),234,7.e-6)]:
        assert 14*4*1.01/pi*kl**(2/3)*de**(1/3)+2.e-8<target
    assert 8.5*sqrt(56)<64 and 8*sqrt(76)<70
    print('L at delta=1e-20, width coefficient, extended ratios',
          2/3*(t0+log(8.5*sqrt(t0))),.01599*pi*pi/(1.00001**2*8.5**(4/3)),ratios)
    assert 2*log(1e8/pi**2+1)<.97*L0
    assert .955**2/(4*.0452)>5.04 and 2*exp(-.07*L0)<1
    assert (.955+.0001)/(1-9*pi**2/10000)<.965
    assert .965+.01/sqrt(L0)<.97 and .97*pi*pi*sqrt(.73)<8.5
    assert 2e5*1e6*hmax**2<1e-8
    assert 2*.3/sqrt(exp(L0))<1.e-7
    for L in np.linspace(L0,L1,100):
        N=exp(L);h=pi/N
        assert 2*.00005**2*N/.18**2 > 14*L
        assert 2*(.955*sqrt(L/N)/(2*.0452))*.301<.0001
        assert 2*.191*(1+L/2+.175)+.3/N<.205*L
        assert 2**(-.25)*(1+L/2)+2<.51*L
        assert .3/N+.6*(1+L/2)+4.5*.30*sqrt(2)*.51*L<2*L
        assert 50<2*L
        assert 2.85*.191/sqrt(2)*(1+L/2+3/16)+4.6*.22<.24*L
        assert .205+.24*sqrt(.00002)<.21
        assert .21+.24*pi/2+400*h<.59
        assert .21+.48+400*h*sqrt(Dmax+1)<.70
        assert .21/sqrt(T)+.48+400*h*sqrt(Dmax+1)<.49
    assert sqrt(.70*.59)<.65 and sqrt(.49*.59)<.54
    assert 2*4*L1*sqrt(10*hmax)<.00011
    assert 1000*R*hmax<.003 and 1200*R*hmax<.004
    assert 2.001+4.01*.501*300*R*hmax<2.1*(8*.499*.249*.999)
    assert (R+1)**2*hmax**2<1e-10 and 1+log(2001*R)<L0
    k=.259
    h=hmax
    for u in [1,40,1.e3,2.e6,R+1]:
        for d in (u-1,1-u):
            for b in np.linspace(-.003,.003,11):
                a=sqrt(1+d*h*h);r=sqrt(1+k*h*h)
                chi=4*r*cos(b)**2/(a+r)
                assert 1.999<chi<2.0001
                assert u-1+1.e-5+abs((chi-1)*d-chi*k)<2.01*u
    assert 2.01/(8*.999*.249**2)<4.1
    assert 4.1/80**2<.001
    assert 8.01e-6+40*R*Q**2*hmax**2<1e-5

def bounds():
    # uniform lengths at very long lags
    u=sqrt(R)
    ha=hmax
    assert Dmax*ha**2<=1.e-12
    assert .191*(.5*log(4)+.175+1.e-10)<.17
    assert .43*sqrt(.0001)/2<.0022
    assert cos(pi/8)+1.e-5+.51*1.e-6/.0001<.93
    assert sqrt(1-.93**2)>.3
    # T restricted at 1e-6/h^2
    cut=1e-6/(ha**2)
    for X in (1,R):
        long=(.17*(2/X+1.e5*ha*2*L1)+.0001/X
                +2*4.6*.0022/sqrt(X))
        print('Long lag bound, floor J, normalized',X,long*sqrt(X))
        assert long*sqrt(X)<(.37 if X==1 else .025)
    assert 4*L1*ha*1.e3*u<.0001
    # low row into high
    assert .191*(1+.7/16)<.20
    assert .191*(1+.7*(4*u*ha/pi)**2)<.1911
    assert 2/sqrt(.499*1.999)<2.01
    assert 2.85/sqrt(2*cos(pi/8))<2.2
    assert 2/u+4.02<4.03
    small=4.03*.1911*(1+log(4*u)/2)
    assert small<5.04
    assert (1-cos(pi/8))/(pi/4)**2>.12
    assert .12-.501*S/(16*R)-(1/8+S/(16*R))/3.68>.085
    assert sqrt(.085*(1+.89))>.39
    assert 2/(1.84*.39)<3
    assert 2*2.2*sqrt(8)<12.5
    # integral of (3 log(l^2/(8R))+12.5)/l^2 over l>=4 sqrt R
    mid=.20*u*((3*log(2)+12.5)/(16*R)+(3*log(2)+6+12.5)/(8*u))
    assert mid<.52
    assert 2*.205*L1/u<.002
    assert small+mid+.002+.025+.0001<5.8
    # high row into low
    assert .49*L1/64<.315
    assert .5/1.001>.499
    assert (1-.0001-T/R)/2.001>.7**2
    assert (1.001+.501+T/R)/1.999<.87**2
    assert 3.99*.70>2.75
    assert .249*8>1
    assert .334+1/(8*.249)<1 and 1+(1/9+1/6)/.498<1.56
    assert (2.75-8192/u)/.501>4.4
    assert 1.9*sqrt(4.4*u)>490
    assert 1+2*(1+log(sqrt(Dmax)))/490<1.1
    first=2*.1911*(1.56+1.1*2*sqrt(.17/4.4))
    assert first<.77
    assert cos(.4)<.923 and cos(pi/8)>.923
    assert sin(.4)/.8>.486
    assert 2*cos(pi/8)**2>1.7
    assert 1.01/(8*.923*.486**2)<.59<.77**2
    assert .69/2.001>.34
    assert (1+log(T))*1.02<10
    second=.20/u*(2*(1.54*u+2)+20*(1+log(sqrt(Dmax))))+2*.20*3/R*12
    assert second<.63
    assert .77+.63+.37+.315+.0001<2.10
    print('Low row, short and intermediate lags',small,mid)
    print('High row, short and intermediate lags',first,second)
    # Schur estimates and remainder constants
    assert .54*L1/Dmax**.25<.0023
    radicand=2.1*5.8/u+.49**2*L1**2/(sqrt(S)*u)+.0023**2
    assert sqrt(radicand)+.00011<.029
    assert 2*.65*L1*8/7/R**.25<.49
    e0=4.3*(R+1)**2*ha**2*.49+5e-6*ha*4*L1
    assert e0<1.32e-11
    assert e0*2.25e7<.00030 and .00204-.00030>.00173
    assert 2*(1/Q+1/2)<1.1
    hn=1+log(4.2*R/Q)
    a=.4/Q*(4.2*R/Q+3*L1*hn)
    b=1.1*hn/Q
    assert a<.00057 and b<7.e-6
    assert 2*sqrt(2*.00057*7.e-6)<.00018
    z=sqrt(7.5)*L1*R**.75*ha
    assert z<.000003
    emb=.30*sqrt(2)/sqrt(R)+4e6*sqrt(2)*1.32e-11+.000003+.00018
    assert emb<.00030
    assert (.00173-.00030)/sqrt(2)>.001
    den=.001-1.05*.029**2
    assert (.999-.029)*1.05>1 and (1+1.05*.029)**2/den<1e4
    print('Combined norm, commutator, two index sums, embedding, inverse',
          sqrt(radicand)+.00011,e0*2.25e7,a,b,emb,(1+1.05*.029)**2/den)


def examples():
    # Full shift lists on small polygons. D, S are reduced here.
    rng=np.random.default_rng(6767)
    for N in [65,129,257,513]:
        h=pi/N
        r=sqrt(1+.259*h*h)
        gam=h*h*1e-6
        z=r*np.exp(1j*np.arange(2*N)*h)
        zr=gam*np.rint(z/gam)
        lag=np.arange(1,N,2)[:,None]
        idx=np.arange(2*N)[None,:]
        q=zr[idx]+zr[(idx+lag)%(2*N)]
        mass=.3/(N*np.sin(lag*h/2))
        angles=(idx+lag/2)*h
        assert np.max(np.abs((idx+lag/2)%1-.5))==0
        nlo=nhi=per=clipped=0.
        for sign in [-1,1]:
            for d0 in [0,2,5,16,50]:
                if d0*h*h>.02:continue
                for frac in (0.,.01,.24,.47,.5,rng.random()):
                    alpha=(1+frac)*h
                    a=sqrt(1+sign*d0*h*h)
                    p=a*np.exp(1j*alpha)
                    j1=1+abs((abs(p-q)**2-1)/h**2)
                    if d0<=2:
                        nlo=max(nlo,float((mass*(j1>12)/j1).sum())*sqrt(12))
                    elif d0>=16:
                        nhi=max(nhi,float((mass*(j1<5)/j1).sum()))
                    if d0>2:
                        # Weighted sum in l for a fixed midpoint.
                        cols=(idx+(lag-1)//2)%(2*N)
                        u=np.zeros_like(j1)
                        np.put_along_axis(u,cols,mass*(lag<=sqrt(d0))/j1,axis=1)
                        per=max(per,float(np.max(np.sum(u,axis=0))))
                    qs=z[idx]+z[(idx+lag)%(2*N)]
                    chi=4*r*np.cos(lag*h/2)**2/(a+r)
                    # Formula on a consistent lift of the two endpoint angles.
                    Ip=(idx*h-alpha)
                    Kp=(idx+lag)*h-alpha
                    E=(1-chi)*d0*sign+.259*chi+8*r*a*np.cos(lag*h/2)*np.sin(Ip/2)*np.sin(Kp/2)/h**2
                    assert np.max(abs(E-(abs(p-qs)**2-1)/h**2))<1.e-8
                    clipped=max(clipped,float(np.max(abs(E-np.sign(abs(p-q)-1)*(j1-1)))))
                    assert clipped<2.e-5
        assert nlo<5.8 and nhi<2.1 and per<.31
        print('Small N, scaled low to high, high to low, single midpoint, rounding',N,nlo,nhi,per,clipped)

def angles():
    # Full-scale local patches, avoiding cancellation by extended precision.
    mp.mp.dps=65
    min_sin, min_d, max_d, min_w, min_u, max_u = 2.,1.,0.,1.e10,1.e10,0.
    half=mp.mpf('.5')
    for lg in (33.4,34.,40.,41.):
        N=4*int(mp.exp(lg)/4)+1
        h=mp.pi/N
        g=h*h*mp.mpf('1.e-6')
        k=mp.mpf('.259')
        r=mp.sqrt(1+k*h*h)
        def rv(z):return g*(mp.nint(z.real/g)+1j*mp.nint(z.imag/g))
        for D in (int(R),10**10,10**12,int(Dmax)):
            for sign in [-1,1]:
                a=mp.sqrt(1+sign*D*h*h)
                for frac in (0.,.001,.1,.75,1,1.001,1.5,2,15,1000):
                    l=int(frac*sqrt(D))|1
                    b=l*h/2
                    rl=2*r*mp.cos(b)
                    for val in (-4095,0,4095):
                        mcos=rl/(2*a)+(sign*D-val)*h*h/(2*a*rl)
                        if mcos>1:
                            assert sign<0 and l>0
                            continue
                        alpha=mp.acos(mcos)
                        w=alpha/h
                        assert abs(alpha)<.4
                        # Hit at the prescribed energy for the ideal grid. Round.
                        p=a*mp.exp(1j*(b-alpha))
                        E=(abs(p-rv(r)-rv(r*mp.exp(2j*b)))**2-1)/h**2
                        assert abs(E-val)<1.e-5
                        if l<=sqrt(D):
                            assert sign==1 and .70<float(w)/sqrt(D)<.87
                            der=r*(rl-a*mp.cos(alpha))*mp.sin(b)/(2*b)
                            min_d=min(min_d,float(der))
                            max_d=max(max_d,float(der))
                            min_w=min(min_w,float(2*a*rl*mp.sin(alpha)/(h*mp.sqrt(D))))
                        elif l<=N/4:
                            u=abs(w-l*half)
                            v=abs(w+l*half)
                            min_u=min(min_u,float(u*v/D))
                            max_u=max(max_u,float(u*v/D))
                            assert u<.77*sqrt(D)
                            rho=abs(p-r)
                            assert rho>.99*u*h and rho<2*sqrt(D)*h
                            assert abs((rho**2+(k-val)*h*h)/(2*rho*r))<.001
        for l in [int(4*sqrt(R))|1,10**6+1, N//100|1, N//4|1]:
            b=l*h/2
            rl=2*r*mp.cos(b)
            for d in (0,S,-S):
                a=mp.sqrt(1+d*h*h)
                for val in [0, R,-R,min(l*l/8,1.e-6/h**2),-min(l*l/8,1.e-6/h**2)]:
                    v=rl/(2*a)+(d-val)*h*h/(2*a*rl)
                    min_sin=min(min_sin,float(mp.sqrt(1-v*v)/(l*h)))
    assert min_sin>.39 and .499<min_d<=max_d<.501
    assert min_w>2.75 and .34<min_u<=max_u<.59
    print('At full scale, sine ratio, lag derivatives, angular derivative and index product ratios',
          min_sin,min_d,max_d,min_w,min_u,max_u)

if __name__=='__main__':
    constants()
    bounds()
    examples()
    angles()
    print('Annular estimates passed.')
