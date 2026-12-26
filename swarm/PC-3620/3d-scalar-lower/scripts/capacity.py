"""Tests and elementary exact arithmetic for CAPACITY.md.
No interval inference is made from the floating-point quadratures.
"""
import numpy as np
from fractions import Fraction as Rat
from math import factorial, comb, pi, log, sqrt, sin, cos
from scipy.integrate import quad
from scipy.optimize import brentq
from separable_checks import gamma,halftrace

def exact():
    p=Rat(314159265,10**8)
    # Rational polynomial from the final integral in the proof.
    a=[]
    for j in range(14):
        a.append(p*p/2*Rat((-16)**j,factorial(2*j))*sum(
            (-p*p)**i/(factorial(2*i)*(2*j+2*i+1)*(2*j+2*i+2)) for i in range(14)))
    u=sum(x/(i+1) for i,x in enumerate(a))
    b=[a[j]-(-1)**j*sum(a[i]*comb(i,j) for i in range(j,14)) for j in range(14)]
    v=sum(x*y/(i+j+1) for i,x in enumerate(b) for j,y in enumerate(b))
    # Bernstein coefficients
    d=[sum(a[j]*comb(k,j)/comb(13,j) for j in range(k+1)) for k in range(14)]
    print('Rational checks. Decimal displays of polynomial mean, integral of squared difference, min/max Bernstein coefficient')
    print(float(u),float(v),float(min(d)),float(max(d)))
    assert u>Rat(118119,100000)
    assert v<Rat(787,100000)
    assert min(d)>Rat(99,100) and max(d)<Rat(13,10)
    assert Rat(4**27,factorial(27))<Rat(2,10**12)
    assert 1.18118-.0079/(4*.98)-.00002>1.179
    # Check affine lower bound on D using rational series.
    lo=Rat(314159265,10**8)
    hi=lo+Rat(1,10**8)
    x=Rat(5058,10000)
    t=lo*(1-x)/4
    T=hi*(1-x)/4
    def sine(a,k):
        return sum((-1)**i*a**(2*i+1)/factorial(2*i+1) for i in range(k+1))
    def cosine(a,k):
        return sum((-1)**i*a**(2*i)/factorial(2*i) for i in range(k+1))
    s=sine(T,6)
    b=(1-s)/(1+s)
    D=2*sum(b**(2*i+1)/(2*i+1) for i in range(21))
    d0=lo*cosine(T,5)/(4*sine(T,6))
    d1=hi*cosine(t,6)/(4*sine(t,5))
    print('D lower, derivative enclosure, tangent intercept lower',float(D),float(d0),float(d1),float(D-x*d1))
    assert D>x*d1 and d0>Rat(19208,10000)
    assert .25002*16/9/(16/pi**2*.999*.999*1.9208*1.179*(1.-1.e-10))<.122


def weight(p):
    return pi*pi/8*(np.sinc(.5+2*p/pi)**2+np.sinc(.5-2*p/pi)**2)


def check_weight():
    t=np.linspace(0,1,40001)
    w=weight(np.sqrt(t))
    assert min(w)>.98 and max(abs(np.diff(w))/np.diff(t))<4
    for k in [0.,.012,.5,pi/4,.895,1.9,4.125]:
        s=pi*pi/8*quad(lambda t:(1-t/4)*cos(pi*t/4)*cos(t*k),0,4)[0]
        assert abs(weight(k)-s)<1.e-10
    print('normalized integral of harmonic means',np.trapezoid(2*w*w[::-1]/(w+w[::-1]),t))
    a=(np.arange(1000)+.5)*pi/1000
    f=np.exp(1j*a)*pi/2000
    rand=np.random.default_rng(3351)
    v=rand.uniform(-1.,1.,(1000,1000))
    sharp=np.sign(np.cos(a[None,:]-a[:,None]))
    assert max(abs(v@f))<1
    print('normalized pointwise bound tested on signed cosines, error in midpoint rule',max(abs(sharp@f))-1)
    assert abs(max(abs(sharp@f))-1)<2.e-6


def layers(pieces):
    L=sum(a for a,b in pieces)
    w=max(b for a,b in pieces)
    avg=sum(a*b for a,b in pieces)/L
    k=np.linspace(0,32,320001)
    g=gamma(k,pieces)
    # integrate on the first gaps individually in angular variables
    ix=np.where((g[1:]>0)!=(g[:-1]>0))[0]
    roots=[0.]+[brentq(lambda x:abs(halftrace(x,pieces))-1,k[j],k[j+1]) for j in ix]
    u,v=np.polynomial.legendre.leggauss(110)
    t=.5*pi*(1+u)
    a=np.array(roots[:len(roots)//2*2]).reshape(-1,2)
    lo=a[:,0:1]
    hi=a[:,1:2]
    p=(lo+hi)*.5+(hi-lo)*.5*np.cos(t)
    gp=gamma(p,pieces)
    fac=pi*.25*(hi-lo)*v*np.sin(t)
    semi=np.sqrt((p-lo)*(hi-p))
    # reflected first slit at 0 only strengthens the inequality
    assert np.min(gp+2.e-8-semi)>0.
    ratio=(fac*semi*semi/(gp+1.e-12)).sum(axis=1)/(pi*(hi-lo).ravel()**2/8)
    ratio=ratio[(hi-lo).ravel()>.0001]
    assert max(ratio)<1.001
    mu=16/pi*fac*gp*p*p
    budget=(weight(p)*mu).sum()
    # Fourier correlations via integration of the periodic piecewise-constant function
    j=np.arange(1,5000)
    pos=0.
    coeff=0.
    for l,q in pieces:
        coeff+=q*(np.exp(-2j*pi*j*pos/L)-np.exp(-2j*pi*j*(pos+l)/L))/(2j*pi*j)
        pos+=l
    ref=avg**2+2*abs(coeff)**2@weight(pi*j/L)
    assert ref<=w*avg+1.e-12
    assert abs(budget-ref)<512*w**3
    # Bound on primitive of correlation difference in time
    err=0.
    for t in np.arange(.2,4.01,.2):
        primitive=t*((np.sinc(t*p/pi)*mu).sum()-avg**2-2*abs(coeff)**2@np.sinc(j*t/L))
        err=max(err,abs(primitive))
    assert err<128*w**3
    for R in [1.,4.,20.]:
        J=(mu*R**2/(R**2+p**2)).sum()
        lower=max(0.,avg-w*w/(4*R*R))**2
        assert J>lower-1.e-6
    print('w=%.5g gaps=%d, max ground ratio %.8g, angular moments %.7g %.7g diff/w^3 %.6g, primitive/w^3 %.6g'%
          (w,len(lo),max(ratio),budget,ref,abs(budget-ref)/w**3,err/w**3))


def rearrange(lengths):
    L=sum(lengths)/len(lengths)
    left=[[] for _ in lengths]
    right=[[] for _ in lengths]
    rest=list(lengths)
    a=0.
    while max(rest)>1.e-10:
        active=[j for j in range(len(rest)) if rest[j]>1.e-10]
        n=len(active)
        e=min(rest[j] for j in active)*.5
        for j in active:
            left[j].append((e,a,1))
            right[j].append((e,a+e,-1))
            rest[j]-=2*e
        a+=e
        # Place the extra whole middle intervals one at a time.
        l=L-2*a
        if l<1.e-10:break
        survivors=[j for j in active if rest[j]>1.e-10]
        for _ in range(n-len(survivors)):
            j=np.argmax(rest)
            assert rest[j]+1.e-9>=l
            left[j].append((l,a,1))
            rest[j]-=l
    answer=[l+r[::-1] for l,r in zip(left,right)]
    # Column symmetry h(z)=h(L-z) guarantees continuity.
    d=lambda x:min(x,L-x)
    for row,sz in zip(answer,lengths):
        assert abs(sum(t[0] for t in row)-sz)<1.e-9
        s=0.
        for length,u,sgn in row:
            assert abs(d(s)-d(u))<1.e-9
            s=u+sgn*length
        assert abs(d(s))<1.e-9
    for r in [0.,.13,2.,5.3]:
        f=lambda z:1.+np.cos(2*pi*r*(z/L-.5))
        primitive=lambda z:z+(L*np.sin(2*pi*r*(z/L-.5))/(2*pi*r) if r else z)
        m=sum(sg*(primitive(v+sg*x)-primitive(v)) for row in answer for x,v,sg in row)
        ref=len(lengths)*(primitive(L)-primitive(0))
        assert abs(m-ref)<1.e-8


def periodic_energy(lam):
    c=np.sin(.5*pi*lam)
    G=-log(c)/pi
    t,w=np.polynomial.legendre.leggauss(200)
    x=.5*(1-lam)*t
    F=np.arccosh(np.maximum(1.,np.cos(pi*x)/c))/pi
    area=.5*(1-lam)*(w@F)
    # A separate Dirichlet integral using |grad(B-y)|^2 integrated in y
    # through the horizontal flux on two parallel lines in one cell.
    def flux(y):
        ss=0.
        for a,b in zip([-.5,-.5*(1-lam),.5*(1-lam)],[-.5*(1-lam),.5*(1-lam),.5]):
            th=.5*pi*(t+1)
            z=(.5*(1-np.cos(th))*(b-a)+a)+1j*y
            C=np.cos(pi*z)/c
            b0=np.arccosh(C)
            h=np.real(b0)/pi-y
            d=np.real(-1j*np.sin(pi*z)/c/np.sinh(b0))-1
            ss-=.25*pi*(b-a)*(w@(np.sin(th)*h*d))
        return ss
    val=flux(.000001)-flux(4.)
    assert abs(area-G)<2.e-6
    assert val<=G+1.e-4 and abs(val-G)<.005
    print('lambda=%.3f integral %.7g analytic %.7g, energy with boundary layer omitted %.7g'%(lam,area,G,val))


def geometry():
    rng=np.random.default_rng(4622)
    for n in range(1,50):
        for trial in range(5):
            y=rng.random(n)
            rearrange(y)
            rearrange(1.-y)
    print('rearranged 490 lists of intervals with all column matches')
    for lam in [.025,.1,.25,.4,.61,.83,.95]:
        periodic_energy(lam)
    def D(l):return -np.log(np.sin(.5*pi*l))
    x=np.linspace(1.e-5,.99999,100000)
    assert min(D((1-x)/2)/x)>1.9208
    A=rng.random(100000)
    B=(1-A)*rng.random(100000)
    f=lambda a:np.where(a>.95,0.,np.sqrt(D(a)))
    q=(f(A)+f(B))**2/(4*(1-A-B))
    print('min sampled pair ratio including cutoff',q.min())
    assert min(q)>1.9208
    t=rng.random(100000)
    w=weight(np.sqrt(t));v=weight(np.sqrt(1-t))
    a=rng.random(len(w))*2
    b=2-a
    assert min(w*a*a+v*b*b-4*w*v/(w+v))>=-1.e-12
    for delta in np.geomspace(1.e-100,1.e-60,100):
        tau=1.e-6
        T=1.e-12
        R=delta**.25
        h=20*delta
        eta=1.e-8
        scale=1+log(1/delta)
        G=scale
        assert (4*tau+delta/R**2+R**2/tau+1024*delta)<.00001
        assert ((tau-T)/(tau+T))**1.5>.99999
        assert 300*(4*delta/T+2*eta)<1.e-5
        # cutoff energy penalty
        assert (1+1.e5)*10*h*G*300**2/(T*eta**2)<1.e-5
    print('all localization, cutoff and comparison constants passed')


if __name__=='__main__':
    exact()
    check_weight()
    for layer in [[(1.,0.),(2.7,.05)], [(1.,.011),(4.,0.),(2.,.02)],
                  [(2.,.005),(2.3,.02),(1.,.001),(1.75,.01)]]:
        layers(layer)
    geometry()
