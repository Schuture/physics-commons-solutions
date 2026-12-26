"""Small-case checks for GROUPS.md. Deterministic interpolation, moments
under conditioning, group norms, shifts of the oscillatory integrals,
and scalar arithmetic at the asymptotic endpoint.
"""
from math import log,pi,exp,sqrt,sin,cos
import numpy as np
from period_tuning import Spectrum,grid
from flat_search import Orbit
from numpy.polynomial.legendre import leggauss

rng=np.random.default_rng(76231)
def init(n):
    a,b=grid(n,.872)
    return Spectrum(a+rng.uniform(-.001,.001,n)/n,b+rng.uniform(-.001,.001,n)/n,60)

def interpolation(n):
    s=init(n)
    a,b=s.a,s.b
    k=np.sqrt(s.z)
    w=1/np.sqrt(np.arange(1,n+1)*n)
    d=np.abs(np.arange(n)-np.arange(n)[:,None])
    assert np.all((s.b**.5-s.a**.5)>.43*w) and np.all((s.b**.5-s.a**.5)<w)
    assert np.all(s.a[1:]**.5-s.b[:-1]**.5>.04*w[:-1])
    v=s.v_max()
    assert np.min(v/w)>.21 and np.max(v/w)<4000
    G=np.array([s.G(s.m+.5*s.g*t)*np.sqrt(np.arange(1,n+1)/n) for t in np.linspace(-1.,1.,18)])
    assert G.min()>.001 and G.max()<2.e6
    H=s.get_B()
    D0=(s.z[:,None]-s.z+s.I)
    R=np.where(s.I,1.,(s.z[:,None]-s.a)*(s.z[:,None]-s.b))
    D=np.prod(np.abs(D0)/np.sqrt(R),axis=1)
    assert np.max(abs(D-k*s.G(s.z)))<2.e-11
    assert np.min(D)>1.e-4
    # Subtract the constant term, which integrates to zero.
    Hp=0.*H
    for y in s.nodes:
        x=s.m+.5*s.g*y
        Hp+=s.G(x)*np.where(s.I,1.,-(x-s.z)**2/(x-s.z[:,None]+s.I)/(s.z-s.z[:,None]+s.I))
    assert np.max(abs(H-Hp/s.quad))<1.e-8
    sc=H*k[:,None]
    assert np.max(abs(sc)*(1+d)**1.5)<1.e10
    norm=np.linalg.norm(sc,2)
    assert norm<1.e11
    print('n, max slit, scaled G ratio, min product, weighted interpolation',n,
          max(v/w),G.max()/G.min(),min(D),norm)
    if n>32:return
    O=Orbit(s,30)
    alpha=rng.uniform(0,2*pi,(32,n))
    def data(t):
        q,dq,p=O.valgrad(t,tol=2.e-13)
        x=s.m+s.g*np.cos(p)/2
        dx=-.5*s.g*np.sin(p)*np.array([s.phi_speed(u) for u in p])
        B=(dx/x).sum(axis=1)/2
        z=s.z
        dist=z[:,None]-x[:,None,:]
        F=n*(z-x)*np.prod(np.where(s.I,1.,dist)/D0,axis=2)
        Fp=-F*np.sum(dx[:,None,:]/dist,axis=2)
        D=(.5*Fp-B[:,None]*F)
        return q,dq,p,B,F,Fp,D
    q,dq,p,B,f,fp,h=data(alpha)
    g=data(alpha+pi)[4]
    err=np.max(abs(dq-fp@H/n))
    der=(f-g)@H/(2*n)
    for l in range(3):
        e=rng.normal(size=n)
        diff=(data(alpha+1.e-5*e)[3]-data(alpha-1.e-5*e)[3])/(2.e-5)
        err=max(err,max(abs(diff-der@e)))
    assert err<1.e-8
    d2=f*g-(h/k)**2
    target=n**2*(s.z-a)*(s.z-b)/D**2
    assert np.max(abs(d2-target))<1.e-8
    print('   interpolation gradient error',err)
    # Product factors, their uniform linearization and reciprocal.
    for u in [a,s.m,s.z,b]:
        for j in range(16):
            mu=s.m+.5*s.g*rng.uniform(-1.,1.,n)
            dv=np.where(s.I,1.,(u[:,None]-a)*(u[:,None]-b))
            ratio=np.where(s.I,1.,abs(u[:,None]-mu))/np.sqrt(dv)
            w=n*(mu-s.m)
            rank=np.arange(n)-np.arange(n)[:,None]
            assert np.max(abs(np.log(ratio)-w/(rank+s.I)*(1-s.I))*d*d)<4.
            assert np.max(abs(np.log(ratio))*2*np.maximum(d,1))<3.
            for r in [1,2,4,8]:
                for i in range(n):
                    ix=np.where((d[i]<=r)&(d[i]>0))[0]
                    if len(ix)==0:continue
                    prod=np.prod(ratio[i,ix])
                    bstar=np.exp(np.sum(w[ix]/rank[i,ix]))
                    assert max(prod/bstar,bstar/prod)<=exp(14)
                    assert max(prod,1/prod)<8.*r**.874

def conditionals(n):
    # Direct tensor quadrature conditional on the roots outside the
    # interval. Check the cost of a prefix and exponential moments.
    s=init(n)
    base=s.m+s.g*rng.uniform(-.5,.5,n)
    worst=0.
    for i in [0,2,n-4]:
        for r in [1,2,3]:
            j=np.arange(i,i+r)
            outside=np.delete(np.arange(n),j)
            z=np.cos((np.arange(20)+.5)*pi/20)
            u=np.array(np.meshgrid(*([z]*r))).reshape(r,-1).T
            x=s.m[j]+s.g[j]*u*.5
            w=1/np.sqrt(np.prod(x,axis=1))
            ref=np.ones(len(x))
            for l,c in enumerate(j):
                fac=abs(x[:,l,None]-base[outside])/np.sqrt((x[:,l,None]-s.a[outside])*(x[:,l,None]-s.b[outside]))
                w*=fac.prod(axis=1)
                other=np.delete(j,l)
                ref/=np.sqrt(np.prod((x[:,l,None]-s.a[other])*(x[:,l,None]-s.b[other]),axis=1))
                if l:ref*=np.prod(x[:,l,None]-x[:,:l],axis=1)
            ref/=ref.sum()
            law=ref*w;law/=law.sum()
            assert np.max(w)/np.min(w)<exp(8)*(r+1)**3
            X=np.sum(n*(x-s.m[j]),axis=1)/sqrt(r)
            for lam in [1.,8.,16.,128.]:
                for sign in [-1.,1.]:
                    A=np.sum(ref*np.exp(lam*sign*X))
                    B=np.sum(law*np.exp(lam*sign*X))
                    worst=max(worst,log(A)/lam**2)
                    assert log(A)<=.66*lam*lam/8
                    assert log(B)<=8+3*log(r+1)+.66*lam*lam/8
                    if lam==8:assert B<exp(86)*(r+1)**(3/16)
            weights=1./np.arange(1,r+1)
            tot=np.sum(np.r_[weights[:-1]-weights[1:],weights[-1]]*np.sqrt(np.arange(1,r+1)))
            assert tot<=2.
            at=np.sum(n*(x-s.m[j])*weights,axis=1)
            assert max(law@np.exp(4*at),law@np.exp(-4*at))<1.e44
    print('conditional moments, largest reference log mgf / squared tilt',worst)

def group(n):
    s=init(n)
    k=np.sqrt(s.z)
    # Synthetic complex envelopes, their frequency-bin synthesis and
    # shifted integral estimates with constant vector gains.
    for h in [1.,8.,.4*n,2.*n]:
        z=rng.normal(size=n)+1j*rng.normal(size=n)
        t=np.linspace(0,h,3001)
        x=np.exp(2j*t[:,None]*k)
        vals=x*z
        gram=np.trapezoid(1.+np.zeros_like(t),t)
        bins=np.floor(k*h).astype(int)
        W=np.max(np.bincount(bins,abs(z)**2))**.5
        op=np.linalg.norm(vals,2)*sqrt(h/(len(t)-1))
        assert op<=20*W*sqrt(h)
        assert max(np.bincount(bins))<100*(n/h+1)
        for u in [1.,2.,4.,8.]:
            det=2*rng.uniform(u/h,2*u/h,n)
            tau=h/(2*u)
            assert np.min(abs(np.exp(1j*tau*det)-1))>.95
            slope=rng.normal(size=n)*.01
            f=np.exp(1j*t[:,None]*det)*(z+t[:,None]*slope)
            val=np.trapezoid(f,t,axis=0)
            cost=2*tau*(np.linalg.norm(z)+(h+tau)*np.linalg.norm(slope))
            cost+=h*tau*np.linalg.norm(slope)
            assert .95*np.linalg.norm(val)<=cost+.0001
    # An auxiliary test of long / short coefficient split.
    p=1.+np.arange(4000)
    delta=1/(1+p)
    y=(rng.normal(size=len(p))+1j*rng.normal(size=len(p)))*delta
    for B in [12,80,320]:
        first=np.sum(abs(y[:B]))
        assert first<=np.linalg.norm(y)*sqrt(B)
        for j in [1,2,4,8,16]:
            ix=(p>=B*j)&(p<2*B*j)
            mul=abs(np.exp(1j*2*pi*p[ix]/(4*B*j))-1)
            assert np.min(mul,initial=2.)>1.41
            assert np.sum(abs(y[ix]))<=sqrt(B*j/2)*np.linalg.norm(y[ix]*mul)+1.e-12
    print('group Fourier and shell checks',n,op/(W*sqrt(h)))

def scalar():
    print('scalar margins at log10(log(2/delta))=100000')
    assert .874/(sqrt(.127)+sqrt(.87))<1
    assert .126/(sqrt(1.13)+sqrt(1.001))>.04
    assert .87/(2*sqrt(1.001))>.43
    assert 2*.04/(.5*.54)>.29
    assert 2*2.01**2/(.126*.998)<80
    assert 160*(1+log(1.e5))/1.e5<.021
    assert pi/(.29-.021)*sqrt(1.e5)<4000
    assert 4*4000/.87*100<2.e6
    assert exp(.5*log(1.001/.127)-log(1-.874**2)+.874**2/(1-.874**2/4)*2/3)<100
    assert .21*4/(pi*.874*100)>.001
    assert .001*sqrt(.127)>.0001
    assert 4*sum(1./j**2 for j in range(1,10001))*2<14
    assert .66*128**2/8/16+.5<86
    for m in [1,2,5,10,55,256,512]:
        z=np.arange(1,m+1)
        p=(1./z-1./(z+1))*np.sqrt(z)
        p[-1]=1/sqrt(m)
        assert p.sum()<=2
        assert (p@(z+1)**(3/16))<10
    # Bound even under conditioning and test the averaging exponent.
    assert (exp(86)*10+1)<1.e40
    assert 1.e40*exp(28)<1.e54
    assert 2*log(8*3601**.874)<21
    assert .874*2+1+1<4
    assert 160*sqrt(2*pi)<500
    # Check log powers without instantiating n.
    for w in [1.e5,1.e7,1.e9]:
        def small(C,a):return log(C)/log(10)<w*a
        assert small(1.e100,.005)
        assert small(1.e95,1.40-.885-.5)
        assert small(1.e95,2.43-2.)
        assert small(1.e20,2.43-1.-1.40)
        assert small(1.e120,2.95-2.43-.5)
        assert small(1.e110,.05)
        assert small(1.e50,9.85-2.95-.5-6.36)
        assert small(1.e20,2.47-2.43)
        assert small(1.e20,6.36-2*2.47-1.1)
        assert small(1.e20,8.7-3.2)
        assert 5.15*sqrt((1+log(2.02)/log(10)/w)/240)<.333
    assert 5.119**2/1.32>19.8
    assert .603/241>.0025
    print('all scalar inequalities passed')
if __name__=='__main__':
    for n in [1,4,8,23,90,270]:interpolation(n)
    conditionals(9)
    group(24)
    scalar()
