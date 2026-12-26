"""Tests of a linearly varying grid and a tilted comparison law with a pole.
Run from submission with OPENBLAS_NUM_THREADS=1. Values are numerical checks.
"""
from energy_tilt import Model,profile,tilted,np,pi
from period_tuning import Spectrum, integrate
from math import sqrt,log,exp,acosh,ceil,cos
from itertools import product
from scipy.integrate import quad
from scipy.optimize import minimize

alpha,beta,sigma=.042,.286,.00001
c=120/sigma

def grid(n,err=0.,rng=None):
    i=np.arange(n)+1.
    a=i-1+alpha+beta*(i-1)/n
    b=i
    if err>0:
        a=a+rng.uniform(-err,err,n)
        b=b+rng.uniform(-err,err,n)
    return a,b

def V(t):
    return -4/pi**2*np.log(np.sin(pi*t/2))

def constant(a,b,s):
    t=pi*(a-2*s)/2
    u=pi*b/2+t
    g=lambda z:z-z*log(z)+z**3/18+.007*z**5/5
    return 4/pi**2*(g(u)-g(t))/(u-t)

def grid_opt():
    def val(a,b,s=0.):
        v=quad(lambda x:V(a-2*s+b*x),0.,1.)[0]
        return v,(1-3*a-b-6*s)/(36*v)
    print('Numerical pilot for the limiting choice of slopes')
    res=minimize(lambda t:-val(*t)[1],[.05,.25],bounds=((.01,.3),(.0,.6)),tol=1.e-12)
    print('optimum in test window',res.x,-res.fun)
    for s in [sigma,0.]:
        v,coef=val(alpha,beta,s)
        u=constant(alpha,beta,s)
        print('s',s,'V integral',v,'upper',u,'coefficient',coef,
              'lower',(1-3*alpha-beta-6*s)/(36*u))
        assert v<u<(.558668 if s else .558612)
    assert .588/(36*.558612)>.029239
    u=np.linspace(1.e-3,.52,10000)
    assert np.min(np.sin(u)/u-1+u*u/6-.0082*u**4)>-1.e-15
    assert 1/72/(1-.52**2/6)-.0082<.007
    assert np.min(np.log(np.sin(u)/u)+u**2/6+.007*u**4)>-1.e-15
    assert acosh(1/cos(pi*.96/2))/pi<1.2
    assert 1+1.2/(pi*.04)<11
    assert V(.04)<1.2
    assert (2*.04/(.48*.52))/pi>.1
    assert 2*1.2**2/pi<1
    assert -log(1-.96**2)<3 and .96**2/(1-.96**2/4)<1.2
    assert .67/4/1.001>.16
    assert 1/.04/.71<36 and 4/1.04/1.71<=2.25
    assert 36/500+4.5*(1+log(500))/500<.137
    assert 2*.04/(.48*.52)-.137>.18
    assert 1.01*pi/(.18*.16)<120
    assert 1.2/(pi*sqrt(.04))<1.91

def majorize(n):
    # Restrict n to moderate values for this direct computation.
    m=ceil(6*sqrt(n))
    v=constant(alpha,beta,sigma)+1.2*m/n+4/pi*(3+1.2*log(n))/m
    grid=np.arange(0,n,m)
    right=np.minimum(grid+m,n)
    riemann=V(alpha-2*sigma+beta*grid/n)@((right-grid)/n)
    assert riemann+4/pi*(3+1.2*log(n))/m<v
    print('block comparison n',n,'m',m,'Riemann sum',riemann,'bound',v)

def constants():
    for n in [2,300,10000,10**6,1250000000,10**10]:
        majorize(n)
    for n in np.geomspace(1.25e9,1.e160,3000):
        def ratio(x):
            return (x+500.96/x+1.91*(1+500.96/x**2))/sqrt(n)
        assert max(ratio(.2),ratio(sqrt(n)))<1.01
        v=.558668+1.2*(6/sqrt(n)+1/n)+4/pi*(3+1.2*log(n))/(6*sqrt(n))
        assert v<.5591
    assert 1.2e7*.00001>119.99
    assert 20.25*28*exp(16)/4>1.25e9
    assert 20.25*.3333**2/(2*.5591)>2.0117
    assert .3333*2/.5591*50/pi<21
    assert 2.01*sqrt(1.00001)/.04<53
    assert .3333+20/(8*500**2)<(1-.5/1.25e9)/3
    assert .58794/(20.251*(1+2*exp(-8)))>.029
    assert 20.25*2/1.2>33
    l=np.r_[np.arange(8.,140.,.01),np.geomspace(140,4000-.00001,100),np.geomspace(4000.,1.e7,500)]
    t=l+20*(l<4000.)
    nlog=2*l+np.log(21*t/4)
    assert max(nlog/l)<2.7
    # Coarse net, with at most twice P n^2 samples and a union over n prefixes.
    coarse=log(400*c)+5*nlog-20.25*2*t/1.2
    fine=log(2000*c)+nlog+.5*np.log(11*(1+21*np.sqrt(21*t)))-2.0117*t
    major=log(2000*c*21/4)+.5*log(11*(1+21*sqrt(21)))+1.25*np.log(t)-.0117*t+2*(l-t)
    assert np.max(fine-major)<1.e-7
    print('largest log failure estimates on coarse and fine nets',max(coarse),max(fine),max(major))
    print('upper effect for L=4000',major[l==4000.])
    assert max(major)<-5 and max(coarse)<-100

def check_variable(n,rng):
    a,b=grid(n,sigma,rng)
    actual=Model(a,b,.5)
    ref=Model(a,b,0.)
    inv=Model(a,b,1.)
    y=np.log(ref.z/np.sqrt(a*b)).sum()
    assert 0<y<log(11)
    assert min(ref.z-actual.z)>-1.e-11
    assert abs(sum(np.log(inv.z/np.sqrt(a*b))))<2.e-10
    J=pi*sum(tilted(ref,0.)[4])
    I0=I1=0.
    # A deliberately small block length exposes the cross terms.
    m=max(1,int(sqrt(n)))
    d=np.abs(np.arange(n)[:,None]-np.arange(n))+np.eye(n)
    for i in range(0,n,m):
        sub=Model(a[i:i+m],b[i:i+m],0.)
        z=pi*sum(tilted(sub,0.)[4])
        bound=len(sub.a)*pi/4*V(alpha+beta*i/n-2*sigma)
        assert z<=bound
        I0+=z
        ii=np.arange(n)
        mask=(ii[:,None]>=i)&(ii[:,None]<i+m)&(ii[None,:]>=i+m)
        I1+=np.sum(-np.log(1-(.96/d[mask])**2))
        # independent integral of kernel over these actual rectangles
        # Cross ratio for I_i=[a,b], I_j=[c,d]: log((c-a)(d-b)/((c-b)(d-a))).
        q=np.sum(np.log((a[None,:]-a[:,None])[mask]*(b[None,:]-b[:,None])[mask]/
                ((a[None,:]-b[:,None])[mask]*(b[None,:]-a[:,None])[mask])))
        assert q<=np.sum(-np.log(1-(.96/d[mask])**2))+1.e-11
    assert J<=I0+2/pi*1.2**2*I1+1.e-10
    assert I1<=(ceil(n/m)-1)*(3+1.2*log(n))+1.e-10
    assert 4*J/pi/n<=1.2
    worst=0.
    for r in [-3.,-.5,-.02,.2,1.2]:
        x,*_,t=tilted(ref,r)
        x1,*_,t1=tilted(inv,r)
        x2,*_,t2=tilted(actual,r)
        h=np.prod(x1/np.sqrt(a*b))
        assert h>0
        assert abs(t1-t+log(h))<1.e-10
        assert 1/h<1+50/pi*sqrt(n)*abs(r)
        assert t2<=t+.5*(y-log(h))+1.e-10
        assert t<=J*r*r/(2*pi)+1.e-11
        bound=J*r*r/(2*pi)+.5*log(11*(1+50/pi*sqrt(n)*abs(r)))
        assert t2<bound
        if n<=6:
            grids,v,Js,w,f,err=profile(inv,x1,r,120,pole=True)
            assert err<1.e-8
            assert .1*np.sum(f*v*v)<=h*np.sum(f*v/grids)
            assert np.sum(f*v*v)<2500*h*h
            assert 0<Js/h<50*sqrt(n)
            worst=max(worst,err)
    # Check the row, speed and negative-cut estimates at the unscaled edges.
    s=Spectrum(a/n,b/n,100)
    J0,J1=s.get_jac()
    w=1/(np.arange(1.,n+1)+500.)
    assert np.min((s.M@w)/w/n)>.18
    z=s.z*n
    assert max((s.B@np.ones(n))*np.sqrt(s.z)/(1+1.91/np.sqrt(z)))<=1.000001
    assert min(np.r_[s.Ka,s.Kb]*np.tile(np.arange(1.,n+1),2))>.16
    assert min(J1.ravel())>-1.e-9
    assert max(J1.sum(axis=1))<120/pi
    for m in range(30):
        phi=rng.random(n)*2*pi
        speed=s.phi_speed(phi)
        assert max(abs(speed))<53*n
        u=s.m+.5*s.g*np.cos(phi)
        Q=sum(s.a+s.b-2*u)
        T=sum(s.a**2+s.b**2-2*u**2)
        S=np.cumsum(s.a+s.b-2*u)
        assert abs(T)<=4*max(abs(S))+2/n
        assert abs(np.sum(s.g*np.sin(phi)*speed))<53*n
        assert abs(np.sum(2*u*s.g*np.sin(phi)*speed))<107*n
    print('n=%d 4J/(pi*n)=%.7f separated %.7f, cross budget %.7f, pole error %.2g, max speed coefficient %.5g'%
          (n,4*J/pi/n,4*I0/pi/n,4*I1/pi/n,worst,pi*max(J1.sum(axis=1))))

def conditionals(rng):
    for n in [3,6,22,80]:
        a,b=grid(n,sigma,rng)
        for k in range(1,n):
            # log ratio of true conditional law to reference prefix up to normalization.
            u=a[k:]+(b-a)[k:]*rng.random(n-k)
            t=a[:k]+(b-a)[:k]*rng.random((100,k))
            y=-.5*np.log(t).sum(axis=1)
            for j,r in enumerate(u,k):
                y+=np.log((r-t)/np.sqrt((a[j]-t)*(b[j]-t))).sum(axis=1)
            assert np.ptp(y)<log(50*(k+1))
        print('conditional range tested at all prefix lengths n',n)
    n=3
    a,b=grid(n,sigma,rng)
    x=(a+b)/2+(b-a)/2*np.cos(pi*(.5+np.array(list(product(range(24),repeat=n))))/24)
    density=np.ones(len(x))
    for i in range(n):
        density/=np.sqrt(x[:,i])
        for j in range(n):
            if j>i:density*=x[:,j]-x[:,i]
            if j!=i:density/=np.sqrt((x[:,i]-a[j])*(x[:,i]-b[j]))
    density/=density.sum()
    S=np.cumsum(a+b-2*x,axis=1)
    for k in range(1,n+1):
        for u in [.01,.3,.7,1.]:
            p=np.sum(density*(abs(S[:,k-1])>=u))
            assert p<100*(k+1)*exp(-u*u/(2.4*k))
    print('prefix probability and conditional change of law checked')

def exclusion(rng):
    for n in [2,4,9,33]:
        A,B=grid(n,sigma,rng)
        lo=np.r_[0.,B]
        hi=np.r_[A,np.inf]
        bound=1-3*alpha-beta-6*sigma
        for i,j,k in product(range(n+1),repeat=3):
            mid=n-(1-3*alpha-beta)/2
            assert max(mid-hi[i]-hi[j]-hi[k],lo[i]+lo[j]+lo[k]-mid)>=bound/2-1.e-12
        a,b=grid(n)
        s,turns,err=integrate(a/n,b/n,c*n,quad=72)
        assert err<1.e-9 and max(abs(np.r_[a-n*s.a,b-n*s.b]))<sigma
        print('threefold exclusion n',n,'period shift',max(abs(np.r_[a-n*s.a,b-n*s.b])),'frequency error',err)

if __name__=='__main__':
    rng=np.random.default_rng(13815)
    grid_opt()
    constants()
    conditionals(rng)
    exclusion(rng)
    for n in [1,3,6,12,40,90,240]:
        check_variable(n,rng)
