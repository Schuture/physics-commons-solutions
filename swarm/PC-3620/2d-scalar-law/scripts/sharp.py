"""Small tests for the sharper upper estimate. No fitted bound enters the proof."""
import numpy as np
from scipy.linalg import expm, norm
from numpy import pi, sin, cos, exp
rng=np.random.default_rng(82649)
def gauss():
    # Bessel bound on translated kernels, weighted Hilbert--Schmidt sampling
    # for phases and commutators. Unit bandwidth, separated centers.
    x=np.linspace(-11,11,1601)
    dx=x[1]-x[0]
    centers=np.arange(-18,19) + rng.uniform(-.1,.1,37)
    kern=exp(1j*centers[:,None]*x-x*x/2)*(1+cos(x[None,:]/3)/4)
    weight=(1+x*x)**(-2)
    print('Separated Kernel Bessel constant',np.linalg.eigvalsh((kern/weight)@kern.conj().T*dx)[-1])
    for f in [exp(1j*x**2),rng.normal(size=len(x)),cos(2*x)]:
        for b in [np.ones_like(x),exp(1j*sin(.4*x))-1]:
            assert norm(kern@(b*f)*dx)**2 < 100*dx*sum(weight*abs(b*f)**2)
    # time separation by mean square differences
    z=np.geomspace(.5,1e6,400)
    assert np.min(2-2*np.sinc(z/pi))>.07
    # normalized spectral projection weight after Fourier mixing
    U=np.linalg.qr(rng.normal(size=(10,10)))[0]
    V=np.linalg.qr(rng.normal(size=(9,9)))[0]
    Z=rng.normal(size=(10,9))
    d=np.arange(10)-5
    e=np.arange(9)-4
    A=U@(d[:,None]*U.T);B=V@(e[:,None]*V.T)
    t=.25
    lhs=norm(expm(1j*t*A)@Z-Z@expm(1j*t*B))**2
    rhs=norm((exp(1j*t*d[:,None])-exp(1j*t*e))*(U.T@Z@V))**2
    assert abs(lhs-rhs)<1e-9
def gauge():
    # Directly check the full corrected residual and the translation identities
    # on a periodic slice, including a spatial cutoff and two different phases.
    n=257
    x=2*pi*np.arange(n)/n
    p=np.fft.fftfreq(n,1/n)
    f=np.cos(4*x)+.3j*sin(3*x)
    def D(v):return np.fft.ifft(p*np.fft.fft(v))
    def P(v):return np.fft.ifft(np.exp(-.09*(p-1)**2)*np.fft.fft(v))
    def S(v,t):return np.fft.ifft(exp(1j*p*t)*np.fft.fft(v))
    u=.17*sin(2*x)
    v=.05*cos(5*x)
    a=.9+.05*cos(3*x)
    F=(1j*D(u+v)).real
    br=.11*cos(x)
    cr=.02*cos(9*x)
    b=br-2*(1j*D(u)).real
    V=br+cr-2*F
    E=exp(1j*(u+v))
    def Q(f):return a*E*P(exp(-1j*u)*f)
    l=Q(f)
    lhs=D(D(l))-l+V*l-Q(2*D(f)-2*f+b*f)
    g=exp(-1j*u)*f
    z=P(g)
    rhs=E*(a*(D(D(z))-2*D(z)+z +2*F*(D(z)-z)+(D(F)+F*F)*z+br*z-P(br*g)+cr*z)
            +2*D(a)*(D(z)+F*z)+D(D(a))*z)
    err=float(abs(lhs-rhs).max())
    assert err<1e-9
    fx=.42*cos(2*x)
    m=-.98
    t=.37
    n0=.995
    # Multiplication in the middle after removing the exterior phases.
    # Here the common direction is 1 and B=.24 cos(x).
    B=.24
    beta=.5*B*(sin(x)-sin(x-2*t))
    p0=np.exp(1j*beta)
    shifted=S(P(p0*p0*fx*P(S(f,-2*t))),2*t)
    ref=P(exp(1j*B*(sin(x+2*t)-sin(x)))*S(fx,2*t)*P(f))
    err2=float(abs(shifted-ref).max())
    assert err2<1e-10
    # Unit transport on the multiplication symbol itself.
    y=exp(1j*B*(sin(x+2*t)-sin(x)))*S(fx,2*t)
    h=1e-6
    def transport(t):return exp(1j*B*(sin(x+2*t)-sin(x)))*S(fx,2*t)
    assert np.max(abs((transport(t+h)-transport(t-h))/(2*h)-1j*(2*D(y)+2*B*cos(x)*y)))<1e-8
    # Replacing shifts 2tn and 2tm by 2te and -2te after centering
    sigma=.001
    theta=.098
    n=np.array([cos(theta),sin(theta)])
    m=np.array([-cos(theta),sin(theta)])
    e=np.array([1.,0.])
    for xx,yy in rng.normal(size=(50,2,2)):
        pp=n+sigma*xx;qq=m+sigma*yy
        z=2*n@pp+2*m@qq-4
        ref=2*e@(pp-qq)-2*e@(n-m)
        assert abs(z-ref)<=2*sigma*theta*(norm(xx)+norm(yy))+1e-13
    print('Corrected differential residual and anti-direction identity max errors',err,err2)
def pairs():
    # Tangent bins. Sampling the monomial scales of the projection overlap.
    maxratio=0.;pairratio=0.
    for N in [128,512,2048,8192]:
        sig=2*pi/N
        for P in [1,2,4,8,16,32,64,128,256,512,1024]:
            if P*sig>1.8: continue
            rows=np.arange(-int(2*P+10),int(2*P+11))
            n=rows[:,None];m=-n+np.arange(-4,5)
            # m is the signed index of *minus* the opposing vector.
            t=abs(2*sin((n-m)*sig/2))
            l=2*cos(n*sig)+2*cos(m*sig)
            ok=(t>=P*sig)&(t<min(2*P*sig,1.81))&(abs((n-m)*sig/2)<=1.3)
            z=np.sort(l[ok]);d=sig**2*P**1.5
            hits=np.searchsorted(z,z+2*d,side='right')-np.arange(len(z))
            pairratio=max(pairratio,len(z)/P)
            maxratio=max(maxratio,np.max(hits,initial=0)/P**.5)
    assert maxratio<500 and pairratio<500
    print('Angular bin count / P, spectral overlap / sqrt(P)',pairratio,maxratio)
def scales():
    maxgrad=0.;maxshift=0.;maxgradslow=0.;maxder=0.
    for N in [512,1024,4096]:
        sig=2*pi/N
        for W in [1,2,4]:
            th=np.arange(0,N,W)*sig+.19
            wt=W*sig
            for R in [W**2,4*W**2,16*W**2]:
                t=1./(sig**2*R)
                for Q in [.00001,.5,1.,2.,3.,8.,32.,128.]:
                    q=sig*Q
                    d=cos(th)*q
                    for D in [R,2*R,8*R,64*R]:
                        if Q>2*D**.5: continue
                        hit=(abs(d)>=sig**2*D)&(abs(d)<2*sig**2*D)
                        grad=wt*sig**3*np.sum((q/(2*d[hit]))**2)
                        maxgrad=max(maxgrad,grad*D**.5/sig**2)
                        if Q>=W:
                            ps=wt*sig**3*np.sum(1/(2*d[hit])**2)
                            maxshift=max(maxshift,ps*D*Q)
                    if Q<=2*W:
                        b=wt*np.sum((t*q*np.sinc(d*t/pi))**2)*sig**3
                        maxgradslow=max(maxgradslow,b/(wt**2/R))
                    if Q<=2:
                        phase=t*np.sinc(d*t/pi)*np.exp(1j*t*d)
                        shift=wt*np.sum(abs(phase-np.roll(phase,1))**2)*sig**3
                        maxder=max(maxder,shift*R**2)
    print('Dyadic gradient, primitive, slow phase and angular difference ratios',
          maxgrad,maxshift,maxgradslow,maxder)
    assert max(maxgrad,maxshift,maxgradslow,maxder)<200
def powers():
    # logs base two, all parameters here are dyadic indices
    eta=.001;alpha=eta/4;lam=alpha/10
    theta=.5-eta;thetaC=theta+lam
    beta=lam/10
    assert (1-beta)*thetaC>theta
    assert eta>alpha>2*lam
    for j in range(100):
        for h in range(j+1):
            for k in [0.,h,2*alpha*h]:
                if k<=2*alpha*h:assert -eta*(j-k)+theta*k<=-(eta-alpha)*j+1e-10
            for L in [0.,j,2*j]:
                # deformation
                e=j*thetaC-L*theta+min(0.,.5*(L-j))-.5*alpha*h
                assert e<=lam*j-.5*alpha*h+1e-10
    for D in range(1,1025):
        for E in [0,.25*D,.5*D,D]:
            if E<.25*D:assert E*.5-D*.25<-.12*D
            else:
                P=D+E;d=.44*P
                assert d>=.54*D
                assert P*.5-1.47*d<-.14*P
                assert -.25*P+.5*d+2*P*eta<-.027*P
    # direct comparison of the two angular-direction gains
    for p in range(128):
        for j in range(257):
            assert eta*j+min(-p*.25,.5*(p-j))<=-.1*p-.08*j+1.e-10
            assert eta*j+min(-.5*p,.5*(p-j))<=-.2*p-.09*j+1.e-10
            assert min(eta*j-.5*p,-theta*j+.5*p)<=-.33*p-.05*j+1.e-10
    for Q in range(-50,51):
        for R in range(0,51):
            for H in (0,R*.5,R):
                W=alpha*H
                # dominant forward term for C or B, respectively
                cap=min(0,Q-W)
                cost=cap+eta*max(R,2*Q)-Q*.5-(eta-lam)*R+thetaC*(H-R)
                assert cost<=-.00007*R-.4*abs(Q-W)+1.e-10
    print('Weight transfer, correction, layer, angular and summation exponents passed.')
if __name__=='__main__':
    gauss();gauge();pairs();scales();powers()

