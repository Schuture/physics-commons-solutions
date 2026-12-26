"""Small-case tests for the variance, energy comparison, and asymptotic constant.
Run from submission/. No part of the proof rests on quadrature accuracy.
"""
from math import pi,sqrt,cos,log,exp
import numpy as np
from scipy.integrate import quad
from period_tuning import Spectrum, grid
from tilt import tilted

r0=.875
rng=np.random.default_rng(872203)


def make(n,sigma=.0005):
    a,b=grid(n,r0)
    return Spectrum(a+sigma*rng.uniform(-1,1,n)/n,b+sigma*rng.uniform(-1,1,n)/n,64)


def periodic(x,r=.876):
    c=cos(.5*pi*r)
    return np.arccosh(np.maximum(1.,np.abs(np.cos(pi*(x+r0/2)))/c))/pi


def comparison():
    # Check the periodic boundary function, its explicit extension
    # and its normal derivative on the open gap.
    for r in [.8,.875,.875002,.876]:
        c=cos(.5*pi*r)
        CL=-log(c)/pi
        a=-r0*.5-r*.5
        b=-r0*.5+r*.5
        mean=quad(lambda t:periodic(t,r),a,b,epsabs=2.e-12)[0]
        assert abs(mean-CL)<5.e-10 and c>.19
        def ext(x,y):
            z=np.cos(pi*(x+.5*r0+1j*y))/c
            return np.real(np.arccosh(z))/pi
        x=rng.random(100000)
        y=x+rng.choice([-1,1],len(x))*np.exp(rng.uniform(-19.,5.,len(x)))
        ratio=abs(periodic(x,r)-periodic(y,r))/np.sqrt(abs(x-y))
        assert max(ratio)<2 and max(periodic(x,r))<1
        errs=[]
        for x in [a+.1,b-.04,.125,.3]:
            for y in [.04,.11,.88,3.]:
                expected=quad(lambda t:periodic(t,r)*np.sinh(2*pi*y)/
                     (np.cosh(2*pi*y)-np.cos(2*pi*(t-x))),a,b,epsabs=1.e-12)[0]
                errs.append(abs(ext(x,y)-y-expected))
            # Poisson integral of the positive real square root
            root=quad(lambda t:2*y*t*t/((t*t-x)**2+y*y)/pi,0,np.inf)[0]
            assert abs(root-np.real(np.sqrt(x+1j*y)))<1.e-9
        for x in np.linspace(a+.02,b-.02,11):
            assert abs((ext(x,1.e-7)-periodic(x,r))/1.e-7)<3.e-5
        assert max(errs)<1.e-8
        print('enclosing width %.6f mean %.9g, max extension error %.3g, Holder ratio %.5g'%(r,mean,max(errs),max(ratio)))
    # Bound on the product error integrand before division by the kernel.
    x=np.exp(rng.uniform(log(.124),log(500),50000))
    d=np.exp(rng.uniform(-16,14,50000))
    t=x+rng.choice([-1,1],len(d))*d
    left=abs((np.sqrt(x)-np.sqrt(np.maximum(t,0)))*(periodic(x)-periodic(t)))
    right=np.where(d<1,2*d**1.5/np.sqrt(x),np.where(d<1+x,d/np.sqrt(x),np.sqrt(d)))
    print('max product error integrand vs piecewise envelope',max(left/right))
    assert np.max(left/right)<1.


def u_measure(s,m=48):
    # x=n E. Returns x, u(x) and quadrature weights dx.
    t,w=np.polynomial.legendre.leggauss(m)
    y,v=np.polynomial.legendre.leggauss(36)
    X=[];U=[];W=[]
    for tk,wk in zip(t,w):
        theta=.5*pi*(tk+1)
        x=s.m+.5*s.g*np.cos(theta)
        u=np.zeros(s.n)
        for yj,vj in zip(y,v):
            q=s.m+.5*s.g*np.cos(.5*(yj+1)*theta)
            u+=.25*theta*vj*(q-s.z)*s.G(q)
        X.extend(x*s.n)
        U.extend(sqrt(s.n)*u)
        W.extend(s.n*.25*pi*s.g*wk*np.sin(theta))
    return np.array(X),np.array(U),np.array(W)


def moments(s):
    n=s.n
    z,v,T,C,dz,logZ=tilted(s,0.)
    m=2*sum(s.m-z)
    var=4*sum(dz)
    tm=sum(s.a**2+s.b**2-2*z**2)
    assert abs(tm-(1.5*var+m*m))<2.e-12
    x,u,w=u_measure(s)
    assert min(u)>0.
    I=(u*w)@np.sqrt(x)
    mass=(u*w)@(1/np.sqrt(x))
    assert abs(m-2*mass/(pi*n))<2.e-12
    diff=abs(8*I/(pi*n*n)-(var+m*m))
    assert diff<2.e-12
    F=periodic(x)
    assert (F>0).all()
    G=-log(cos(.876*pi/2))/pi
    rhs=(w@F)*.5+.25*n*m*(w@(F/x))
    penalty=(12+2*log(2+n))/pi*mass
    assert I<rhs+penalty
    assert rhs+penalty<n*G/2+40*(1+log(n))**2
    assert n*(var+m*m)<=4*G/pi+102*(1+log(n))**2/n
    print('moment n=%3d n Var W=%.9g second moment error=%.3g I/(nG/2)=%.8g'% (n,var*n,diff,2*I/(n*G)))


def phase_integral(s):
    n=s.n
    m=54 if n<4 else 24
    nodes=np.cos(pi*(np.arange(m)+.5)/m)
    t=s.m+s.g*.5*nodes[np.indices([m]*n).reshape(n,-1).T]
    w=t.prod(axis=1)**(-.5)
    for i in range(n):
        for j in range(i):
            w*=(t[:,i]-t[:,j])/np.sqrt((t[:,i]-s.a[j])*(t[:,i]-s.b[j])*(t[:,j]-s.a[i])*(t[:,j]-s.b[i]))
    w/=sum(w)
    W=2*(s.m-t).sum(axis=1)
    Q=(s.a**2+s.b**2-2*t**2).sum(axis=1)
    z,v,T,C,dz,logZ=tilted(s,0.)
    var=4*sum(dz)
    err=max(abs(w@(W**2-Q)),abs(w@(W**2)-(w@W)**2-var),abs(w@W-2*sum(s.m-z)))
    print('full product mesh n=%d moment identities err=%.4g'%(n,err))
    assert err<1.e-9
    assert np.ptp((s.a*s.a+s.b*s.b-2*t*t),axis=0).max()<3.6/n
    for f in [W,Q]:
        g=(f*w).reshape([m]*n)
        ww=w.reshape([m]*n)
        for i in range(n):
            a=g.sum(axis=-1)
            b=ww.sum(axis=-1)
            R=np.ptp(g/ww-(a/b)[...,None],axis=-1)
            assert R.max()<=120./n
            g=a;ww=b


def cut_test(s):
    # Verify the contribution of the negative energy half-axis.
    n=s.n
    x,u,w=u_measure(s,192)
    m=2*sum(s.m-s.z)
    p,q=np.polynomial.legendre.leggauss(220)
    t=np.tan(pi*(p+1)/4)
    y=t*t
    measure=t*(1+y)*pi*.5*q
    c=(w*u)/np.sqrt(x)
    neg=(t[:,None]/(x+y[:,None]))@c/pi
    assert max(neg*2*t/(m*n))<1.
    err=0.
    for a in n*s.m:
        J=measure@(neg/(a+y)**2)/pi
        assert 0<J<n*m/(4*a**1.5)
        for b in [.13,.25,1.4]:
            z=a+1j*b
            hoop=np.imag(np.sqrt(z)/(x-z))@c/pi
            axis=(w*u)@(b/((x-a)**2+b*b))/pi
            axis+=measure@(neg*b/((y+a)**2+b*b))/pi
            err=max(err,abs(axis-hoop))
    print('n=%d two Poisson representations, discrepancy %.4g, negative-axis bound ratio %.6g'%(n,err,max(neg*2*t/(m*n))))
    assert err<1.e-9


def tilt_test(s):
    n=s.n
    a=n*s.a; b=n*s.b
    d2=rel=dr=der=0.
    I=s.I
    for theta in [-2.,-.3,-.02,.0,.02,.3,2.]:
        z,v,T,C,dz,logZ=tilted(s,n*theta)
        Z=n*z; D=n*n*dz
        R=(Z-a)*(b-Z)
        dr=max(dr,max(D/R))
        assert dr<3.2
        eps=2.e-5
        plus=tilted(s,n*(theta+eps))[4]
        minus=tilted(s,n*(theta-eps))[4]
        second=n*n*(plus-minus)/2/eps
        d2=max(d2,max(abs(second)))
        assert max(abs(second))<80.
        # Test the differentiated equation directly by product quadrature.
        x=n*(s.m+.5*s.g*s.nodes[:,None])
        Dens=[];g=[];p=[]
        for y in x:
            k=abs((y[:,None]-Z+I)/np.sqrt((y[:,None]-a+I)*(y[:,None]-b+I)))
            np.fill_diagonal(k,1.)
            Dens.append(np.exp(theta*(y-s.m*n))*k.prod(axis=1)/np.sqrt(y))
            G=D/(y[:,None]-Z+I)
            np.fill_diagonal(G,0.)
            g.append(y-G.sum(axis=1))
            p.append((G*G).sum(axis=1))
        w=np.array(Dens)
        w/=w.sum(axis=0)
        g=np.array(g)
        p=np.array(p)
        assert max(np.ptp(g,axis=0))<=4.2 and max(p.flat)<20.
        ff=(w*(x-Z)*((g-(w*g).sum(axis=0))**2-p)).sum(axis=0)
        assert max(abs(ff)/R)<90.
        eq=second-T@(second/R)*R
        rel=max(rel,max(abs(eq-ff)))
        der=max(der,abs(sum(second)*4/n))
    print('n=%d tilted root tests: D/R %.6g D2 %.6g, derivative n Var %.6g, eq error %.2g'%(n,dr,d2,der,rel))
    assert rel<1.e-6 and der<320.


def constants():
    c=-4*log(cos(pi*.875002/2))/pi**2
    assert c<.66237
    print('leading variance, limiting normalized lower bound',c,.625/(36*(-4*log(cos(pi*.875/2))/pi**2)))
    assert .72/(1-.77)<3.2
    assert 1+3.2*.97<4.2 and 3.2**2*(2*.876**2+2*.35**2*(2/3))<20
    assert 2*(4.2**2+20)/.874<90
    assert .876**2/4*90/.23<80
    assert 2*sqrt(1.001)/.124<17 and 2*1.001*17*.876<32.
    assert 2*1.001*.876*2/.03<120
    assert .3333+164.e-6/8<.33333
    assert .624994/(24.0001*1.000001)>.026
    results=[]
    for L in np.r_[np.linspace(4000,8000,200),np.geomspace(8000,1.e7,50)]:
        l=2*L+log(24*L/4)
        q=2*L+log(25*L/4)
        a=log(5.1e10)+q-.3333**2*24*L/1.325
        b=log(1.e8)+3*q-80**2*24*L/7200
        d=log(102)+2*log(1+l)-l
        results.append([a,b,d])
    print('largest log fail fine/coarse, log variance correction',np.max(results,axis=0))
    assert np.max(results)<-13.
    for n in range(1,51):
        ii=np.indices((n,n,n)).sum(axis=0)
        low=(ii-3.e-6).clip(0)
        hi=ii+3*(.125+1.e-6)
        center=n-.3125
        assert np.min(np.maximum(low-center,center-hi))>=.312497-1.e-11
        assert n-1.e-6-center>=.312497-1.e-11


if __name__=='__main__':
    comparison()
    constants()
    for n in [1,2,3,4,12,48,100,180]:
        s=make(n)
        moments(s)
        if n<=4:phase_integral(s)
        if n<=12:cut_test(s)
        if n<=100:tilt_test(s)
