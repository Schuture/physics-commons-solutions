"""Numerical tests for the short Fourier estimates and probability bounds of
PARTNER.md. Lower limits of log ranges and decimal roundings included.
"""
from math import log,pi,sqrt,exp,cos
from scipy.special import ndtr
from flat_search import Orbit
from period_tuning import Spectrum, grid
import numpy as np
rng=np.random.default_rng(6827)

def sample(n):
    # No period correction is needed to test the local identities.
    a,b=grid(n,.872)
    s=Spectrum(a+rng.uniform(-.001,.001,n)/n,b+rng.uniform(-.001,.001,n)/n,60)
    O=Orbit(s,40)
    x=np.arange(3072)*n/1536
    dx=x[1]
    alpha=rng.uniform(0,2*pi,n)+x[:,None]*s.omega
    def data(A):
        q,v,p=O.batched(A,tol=2.e-13)
        y=s.m+.5*s.g*np.cos(p)
        i=np.eye(n)
        diff=y[:,:,None]-s.m
        sq=np.where(i,1.,(diff-.5*s.g)*(diff+.5*s.g)) / (y[:,:,None]-y[:,None,:]+i)**2
        speed=2*np.sqrt(np.prod(sq,axis=2)*y)
        B=-.25*np.sum(speed*s.g*np.sin(p)/y,axis=1)
        f=n*(s.m-y)*np.prod(np.where(i,1.,s.m[:,None]-y[:,None,:])/(s.m[:,None]-s.m+i),axis=2)
        return q,v,p,y,f,B
    q,v,p,y,f,B=data(alpha)
    j=data(alpha+pi)[4]
    H=s.H
    k=np.sqrt(s.m)
    der=(f-j)@H/(2*n)
    err=0
    for w in rng.normal(size=(5,n)):
        h=1.e-5
        approx=(data(alpha[:64]+h*w)[5]-data(alpha[:64]-h*w)[5])/(2*h)
        err=max(err,max(abs(der[:64]@w-approx)))
    print('n',n,'max error in derivative of B',err)
    assert err<1.e-8
    # Moving product majorants, signs and sum by parts
    d=np.abs(np.arange(n)[:,None]-np.arange(n))+np.eye(n)
    assert np.max((abs(H)*k[:,None])*(d+1)*np.sqrt((np.arange(n)+1)/(1+np.arange(n)[:,None])))<30
    u=n*(y-s.m)
    cutoff=np.r_[1,2,5,9,16]
    for i in range(n):
        t=y[:,i]
        ratio=np.abs((t[:,None]-y)/(t[:,None]-s.m))
        ratio[:,i]=1.
        for c in cutoff:
            for v0 in [np.arange(i+c,n),np.arange(i-c,-1,-1)]:
                if not len(v0):continue
                A=np.max(abs(np.cumsum(u[:,v0],axis=1))/np.sqrt(np.arange(len(v0))+1),axis=1)
                denom=n*(t[:,None]-s.m[v0])
                assert np.max(abs(np.sum(u[:,v0]/denom,axis=1))-2.4*A/sqrt(c))<1.e-12
    # Short time Gram and local B derivatives
    norm=lambda A:np.linalg.norm(A,2)
    assert norm(np.exp(2j*x[:1536,None]*k))*sqrt(dx)<=10*sqrt(n)
    amp=rng.normal(size=(n,))+1j*rng.normal(size=(n,))
    slope=rng.normal(size=(n,))
    M=np.exp(2j*x[:1536,None]*k)*(amp+x[:1536,None]*slope)
    assert norm(M)*sqrt(dx)<10*sqrt(n)*(max(abs(amp))+n*max(abs(slope)))
    freq=np.r_[k,np.geomspace(.1,2,18)]
    t=x+dx
    integrals=np.cumsum(B[:,None]*np.exp(2j*x[:,None]*freq),axis=0)*dx
    use=(t[:,None]*freq>=1)&(t[:,None]<=n*freq)
    A=max(1.,max(abs(B))*sqrt(n),np.max(abs(integrals)*np.sqrt(n*freq/t[:,None])*use))
    gr=0.
    for u0 in freq:
        w=t*u0
        h=t/(n*u0)
        idx=(w>=1)&(h<=1)
        P=np.cumsum(der*np.exp(2j*x[:,None]*u0),axis=0)*dx
        a=np.linalg.norm(P,axis=1)/np.sqrt(h)
        gr=max(gr,np.max(a*idx/(1+A*np.sqrt(h))))
        inside=(k>=u0/2)&(k<=2*u0)
        for sign in [-1.,1.]:
            for h0 in t[idx][::31]:
                U=np.minimum(h0,1./np.maximum(abs(k[inside]+sign*u0),1.e-14))
                assert np.sum(U*U)<100*n*u0*h0 and np.sum(U)<100*n*u0*(1+log(n))
    print('short B transform and normalized gradient',A,gr)
    assert gr<10*(1+log(n))

def rotation():
    # Lipschitz bound with free amplitude along a rotated Gaussian path.
    for n in [3,10,30]:
        g,h=rng.normal(size=(2,n))
        t=np.linspace(0,pi/2,3001)
        a=g*np.cos(t[:,None])+h*np.sin(t[:,None])
        speed=h*np.cos(t[:,None])-g*np.sin(t[:,None])
        z=2*pi*ndtr(a)
        dz=speed*sqrt(2*pi)*np.exp(-a*a/2)
        J=np.arange(n)
        S=np.exp(np.outer(2j*pi*J/n,J))
        V=np.sin(z)@S/sqrt(n)
        A=np.max(abs(V),axis=1)
        tests=V+.02*V*V
        deriv=((np.cos(z)*dz)@S)/sqrt(n)*(1+.04*V)
        # The speed estimate on the good part and the L1 error on the rest
        norm=np.sqrt(np.mean(np.cos(z)**2,axis=1))[:,None]*abs(1+.04*V)
        assert np.amax(norm-1-.04*A[:,None])<1.e-11
        use=abs(deriv)>4*norm
        bad=np.max(abs(deriv)*use,axis=1)
        ex=np.trapezoid(bad,t)
        diff=max(abs(tests-tests[0]).max(),max(abs(tests[0]-tests[-1])))
        assert diff<=4*(1+.04*max(A))*pi/2+ex+.001
        print('rotation n',n,'difference, bad cost',diff,ex)

def constants():
    # Products and derivatives
    assert (1-.781**2)**-1*exp(.781**2*(pi**2/6-1)/(1-.781**2/4))<4.2
    assert .437/.561<.781
    assert -4*log(cos(.874*pi/2))/pi**2<.66
    assert .437/.998<.44
    assert 2*14**2/.66-32>550
    assert 160**2/(8*pi)>900
    assert -log(1-.874**2)<2.
    for d in np.arange(1,2000):
        assert .437/(d-.439)<.781/d
        if d>1:
            assert (1-.874/d)>=(1-1/d)**.874
        assert 1./(d-.439)<1.8/d
    print('Gaussian path and product comparisons passed')
    for L in np.geomspace(1160.,1.e10,300):
        l=log(L)
        assert 82*l<=L/2
        assert 150*(1+L)<L**1.75
        assert 7<L**.30
        assert 1+2/.999<3.01
        D=3601*L
        # Far sum estimate using sqrt(d-D+1) <=sqrt(d).
        assert 1.0001*(2+1/D)+1.e-5<2.1
        assert 2*15*2.1/60+20/(3600*L)<=1.06
        assert 8*D**.874*exp(1.06)<L**2.4
        assert .437*exp(.88*(1+log(D))+1.06)<L**2.15
        assert (1.3**2)*(1+1/L)<2
        assert L**1.4/16>600
        # Bootstrap for sup A
        assert 160*sqrt(L)*pi/2<300*sqrt(L)
        assert 500*sqrt(L)<L**1.4
        # X gradient
        assert (2+2*L**(4.1-9))+10*pi/sqrt(L)<4
        assert 2*sqrt(2*pi)*160*10<10000
        assert 300*sqrt(L)*4*L**4.7<.13*L**6.5
        assert 300*sqrt(L)*10000*L**(4.2+1.5-9)<.01
        assert 80*L**(-1.5)<.02
        # Dual derivative estimates on long / short intervals
        assert 4*(pi**2/6)/.2**2+2<200
        assert 2*L**(-1.5)*8*13<.01
        assert 40*sqrt(3201)*sqrt(2)*L**(2.45+9+.5+1.75-15)<.5
        assert 10.5*L**(.2+4-4.6)<.8
        assert 4*sqrt(3200)*L**(4.1+.5+2.15+1.75-15)<.1
        # Excursions, norm concentration and Fourier coefficient
        assert 2*sqrt(3*(1+200*sqrt(l)))<L
        assert 13.85**2/(2*.66)-1>144
        assert 20/sqrt(l)<8
        assert 500*8*L**(.5+4.6-7.5)+L**(-8)<L**(-1.20)
        assert 500*8*L**(.5+4.6-30.5)+L**(-30)<L**(-24.2)
        assert 500*8*exp((.5+15+64)*l-L/2)/sqrt(3200)+1/L<1
        assert 500*L**(.5+15-64+47)/sqrt(3200)<1
        assert 100*L**(1-2.4)<.01*sqrt(l)
        assert 4*L**(1-24.2+23)<1
        # Low energy and concentration scales
        assert 30*sqrt(L)<L
        assert 4*L**(1-1.2)<1
        assert 20*L**(15+1-17)<.1
        assert 20000*L**(17+61-82)<1
        assert 4000*L**(-23+21.7)<1
        assert 1/(1/16-1/100)<20
        assert 3e4*L**(15+4.1-20.8)<.8
        assert 2*L**(20.8-21.7)<.01
        # high energy: translated pair and Fourier sums
        assert 10*L**(1+6.5-9)<.1
        assert 2*100*3200*10*L**(-47+15+1)<.01
        assert 1.e13*3200*L**(-47+2*11+15)<.1
    print('frame, clipping and stability constants passed')
    for d in np.geomspace(580.,1.e190,5000):
        assert log(2001*log(d)/4)<.02*d
        assert 14.06*sqrt(log(2.02*d)/(2000*log(d)))<.333
    assert 3*.872-2-6*.002>.6039 and .603/2001>.0003
    assert .029*log(580)/600>.0003
    assert .0027*log(log(4))/log(4)>.0003
    assert .0027*log(8)/8>.0003
    assert .029*log(8)/28>.0003
    print('full range and scaled contrasts passed')
if __name__=='__main__':
    for n in [2,6,13]:
        sample(n)
    rotation()
    constants()
