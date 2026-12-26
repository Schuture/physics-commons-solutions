"""Direct arcsine gradients, density costs, products and bounds for ARCS.md."""
import numpy as np
from math import log,cos,acosh,exp,sqrt,pi,prod
from flat_search import Orbit
from period_tuning import grid,Spectrum
rng=np.random.default_rng(189735)
def samples(n):
    a,b=grid(n,.872)
    a+=rng.uniform(-.001,.001,n)/n
    b+=rng.uniform(-.001,.001,n)/n
    s=Spectrum(a,b,60)
    orb=Orbit(s,46)
    I=np.eye(n)
    def position(alpha):
        q,dq,phi=orb.valgrad(alpha,tol=2.e-13)
        x=s.m+s.g*np.cos(phi)/2
        dx=-s.g*np.sin(phi)*np.array([s.phi_speed(v) for v in phi])/2
        return q,dq,x,dx,.5*(dx/x).sum(axis=1)
    alpha=rng.uniform(0,2*pi,(18,n))
    q,dq,x,dx,B=position(alpha)
    q2,dq2,y,dy,C=position(alpha+pi)
    assert np.max(abs(B+C))<1.e-10
    grad1,grad2=np.zeros_like(alpha),np.zeros_like(alpha)
    maxS=maxT=err=0
    distance=np.arange(n)[:,None]-np.arange(n)
    far=abs(distance)>12
    for u in s.nodes:
        t=s.m+u*s.g/2
        k=np.sqrt(t)
        assert np.all(np.diff(t)*n>=.998) and np.all(np.diff(k)*n>=.49)
        h=(1-2*(distance<0))*np.sqrt(np.where(I,1.,(t[:,None]-a)*(t[:,None]-b)))
        ratio=(t[None,:,None]-x[:,None,:])/h
        F=n*(t-x)*np.prod(np.where(I,1.,ratio),axis=2)
        G=n*(t-y)*np.prod(np.where(I,1.,(t[None,:,None]-y[:,None,:])/h),axis=2)
        Fp=-F*np.sum(dx[:,None,:]/(t[None,:,None]-x[:,None,:]),axis=2)
        D=(Fp-2*B[:,None]*F)/2
        R=n*n*(t-a)*(t-b)
        err=max(err,np.max(abs(F*G-D*D/t-R)))
        S=abs(F+G)+abs(F-G+2j*D/k)
        assert np.all(S<=3*(abs(F)+abs(G))+.874)
        maxS=max(maxS,np.max(S))
        if np.any(far):
            z=n*(x-s.m)
            rem=abs(np.log(np.maximum(abs(ratio[:,far]),1.e-30))*distance[far]**2+
                    z[:,np.nonzero(far)[1]]*distance[far])
            maxT=max(maxT,np.max(rem))
        grad1+=Fp/k/n/s.quad
        grad2+=(F-G)/k/(2*n*s.quad)
    assert err<1.e-8 and maxT<.6
    v=rng.normal(size=alpha.shape)
    step=2.e-5
    test=(position(alpha+step*v)[-1]-position(alpha-step*v)[-1])/(2*step)
    e1=np.max(abs(dq-grad1))
    e2=np.max(abs(test-(v*grad2).sum(axis=1)))
    assert e1<1.e-8 and e2<1.e-7
    # Exact oscillation majorants by pairs for every consecutive block.
    costmax=0.
    for i in range(n):
        for j in range(i+1,n+1):
            gaps=np.arange(i,j)
            ext=np.r_[0:i,j:n]
            A=a[gaps,None]; B=b[gaps,None]
            cost=.5*np.log(B/A).sum()
            cost+=.5*np.log(abs((A-b[ext])*(B-a[ext])/((A-a[ext])*(B-b[ext])))).sum()*(-1)
            assert cost>=0.
            costmax=max(costmax,exp(cost)/(1+8*(j-i)))
    assert costmax<1.
    print('n',n,'dq dB identity errors, max S, log remainder, density fraction',
          *('%.6g'%z for z in [e1,e2,err,maxS,maxT,costmax]))
for n in (1,3,8,18,39):
    samples(n)

w=.874
for r in [1,3,9,32,125,6000,1000000]:
    x=np.arange(1,r+1,dtype=float)
    wt=np.sqrt(x)/((12+x)*(13+x))
    wt[-1]=np.sqrt(r)/(12+r)
    assert wt.sum()<=pi/(2*sqrt(12)) and wt@x**.2<=1.59
    z=rng.uniform(-.437,.437,r)
    assert abs((z/(12+x)).sum()-wt@(np.cumsum(z)/np.sqrt(x)))<1.e-11
    if r>=10: assert exp(.5*np.log((x+w)/(x-w)).sum())<=3.2*r**w
for a in [1.,2.,5.,12.,19.,1000.]:
    p=np.linspace(-.437,.437,501)
    full=np.sqrt(((a-p+.437)*(a+p+.437))/((a-p-.437)*(a+p-.437)))
    assert full.max()<=sqrt((a+.874)/(a-.874))+1.e-12
print('paired, near and middle products',
      *(prod(sqrt((a+.874)/(a-.874)) for a in range(1,d+1)) for d in (10,12)))
assert pi/sqrt(12)<.91 and (1+.7/.3)*12**(-.3)<1.59
assert .66*5*1.82**2/8<1.37
assert 2*(1+exp(1.37)*9**.2*3.18/.91)<45
assert 6*.874*26*exp(.37)*8+.874<1650
assert 2*9**2/.66>245 and 21**2/2>220
assert -4*log(cos(.874*pi/2))/pi**2<.66
assert 1.3>.437/sqrt(.127)
assert .437*.438/(1-.438/13)+(.437/(1-.438/13))**2/(1-.437/(13-.438))<.6
assert 9.5*4.2*1.0001/sqrt(490)+.001<1.82
assert 9.5*4.2*1.0001/150+.001<.27
assert 2*sqrt(12)/.95+sqrt(12)<12 and 300*sqrt(12)/.95<1200
assert 4*sqrt(3.1)*1650*1.01<12500
assert 2*pi/3200<.128 and pi/3200+pi*pi/(4*3200**2)<.001
assert 2*acosh(1/cos(.872*pi/2))/pi**2<.5
assert -4*log(cos(.872*pi/2))/pi**2<.6529
assert 2*228+log(963*log(228)/4)>463 and log(964*log(228)/4)<.04*228
assert .333*sqrt(963/(1+log(2.04)/log(228)))>9.71
assert (.616-2*sqrt(3)*pi/3200-3*pi*pi/(2*3200**2)-.006)>.606
cs=[.603/964,.02722*log(228)/236,.02722*log(8)/16,.0027*log(8)/8,.0027*log(log(4))/log(4)]
print('uniform coefficient checks',cs)
assert min(cs)>.000625
for L in (463,500,650,1300,2500,10**4,10**7):
    a=6.8
    assert L/(2*log(L))>37.7
    assert 19*sqrt(L)<L
    R=3.2*exp(1.82)*(491*L)**.874
    assert 6*R<L**2.54
    assert 22*1.3*R*sqrt(L*(1+L))<L**3.8
    assert L**10/100000/(1876*L)**1.748>1000*L
    assert .998/4>.24 and 2/.24+2<12 and 1/.24+1<6
    grad=300*(2.1*L**(2.54+1)+12*1650*sqrt(L))/L**4.8
    absorb=300*1200*1650*L**(2-a)
    assert grad<.28 and absorb<.001
    assert 60*L**(1+4.8-a)<.14
    assert 2*L**(3.8+29.6-37.7)<.01
    assert 4*L**(3.8+2.54+.5+14.8-37.7)<1
    band=4*1650*sqrt(6)*(1+156*L**(1+4.8-a))
    full=(band+1)*sqrt(3202*2/3200)+4*L**(2.54+3.8-a)
    assert full<40000
    assert 2.612*L**(69.6-9.559**2/1.306)<1
    smooth=120*.7*13000*L**(-2.5)/sqrt(log(L))
    assert smooth<.10 and sqrt(4/(3*pi))+14*L**(-1.5)<.7
    rms=4*125*13000*L**(.5-29.6/2+12)
    assert rms<4.9
    coeff=125*40000*L**(a+1-34.8+24)
    assert coeff<.9
    assert 11*L**7<L**7.4 and 20*L**(29.6+7.4-37.7)<.28
    assert 7+20*(.001*L**(6-3.8-37.7)+15*L**(6-3.8-12)+4*L**(6+7.4-37.7)+L**(6+3.8-37.7))<10
    low=300*L**(6+3.8-12)+400*L**(2*(6+3.8)+1-37.7)
    assert low<.0005
    assert 20/L<.05 and 70/L<.16 and 30*32000*L**(1-24+6)<.01
    high=32000*36*16*L**(6-24+2*a)
    assert high<.0001
    print('L',L,'gradient, absorption, full, smooth, RMS, Fourier, low, high',
          *('%.7g'%x for x in (grad,absorb,full,smooth,rms,coeff,low,high)))
print('arcsine checks passed')
