"""Numerical experiments with the auxiliary law on energy gaps."""
from period_tuning import Spectrum, grid, np, pi
from tilt import tilted
from math import log,exp,sqrt,cos
from numpy.polynomial.legendre import leggauss

class Model(Spectrum):
    def __init__(self,a,b,alpha):
        self.alpha=alpha
        super().__init__(a,b,96)
    def base(self,x):
        return super().base(x)*x**(.5-self.alpha)

def profile(s,z,r,m=80,pole=False):
    # All energies have been multiplied by n. PV against the arcsine law.
    nodes,w=leggauss(m)
    theta=(1.+nodes)*pi/2
    x=s.m+.5*s.g*np.cos(theta[:,None])
    d=.5*s.g*np.sin(theta[:,None])
    def numerator(x):
        d=x[:,:,None]-s.m+s.I
        base=(1-((1-s.I)*.5*s.g/d)**2)**(-.5)
        u=(z-x)*np.prod(base*np.where(s.I,1.,(x[:,:,None]-z+s.I)/d),axis=-1)
        return u/x if pole else u
    f=numerator(x)
    g=0*x
    for y,u in zip(nodes,w):
        t=.5*theta[:,None]*(1.+y)
        q=s.m+.5*s.g*np.cos(t)
        g-=.5*theta[:,None]*u*numerator(q)*np.exp(r*(q-x))
    assert min(g.ravel())>0,(s.n,r,min(g.ravel()),z,theta[np.where(g<0)[0][0]])
    def pv(v):
        # v is arcsine numerator. Self contribution singular diagonal
        # evaluated using the independent 2m grid.
        nn,ww=leggauss(m+21)
        tt=.5*pi*(1.+nn)
        td=.5*s.g*np.sin(tt[:,None])
        y=s.m+.5*s.g*np.cos(tt[:,None])
        if v is f: a=numerator(y)
        else:
            a=0*y
            for yy,u in zip(nodes,w):
                q=s.m+.5*s.g*np.cos(.5*tt[:,None]*(1.+yy))
                a-=.5*tt[:,None]*u*numerator(q)*np.exp(r*(q-y))
            a*=td
        b=0*v
        for z0,j,row in zip(y,ww,a):
            b+=.5*j*np.sum((row-v[:,:,None]*s.I)/(x[:,:,None]-z0),axis=-1)
        return b
    hg=pv(f)
    hv=pv(g*d)
    weights=.5*pi*w[:,None]*d
    I=np.sum(weights*g)
    skew=np.sum(weights*g*hv)
    norm=np.sum(weights*g*(hg-r*hv))
    if pole:
        h=np.prod(z/np.sqrt(s.a*s.b))
        error=max(np.max(abs(hg-h/x)),abs(skew),abs(h*np.sum(weights*g/x)-norm),
                  abs(pi*(h-1)-r*I))
    else:
        error=max(np.max(abs(hg-1)),abs(skew),abs(I-norm),abs(pi*np.sum(z-s.m)-r*I))
    return x,g,I,hg-r*hv,weights,error

def test(n,ratio,err,rng,full=False):
    a,b=grid(n,ratio)
    a=a*n+rng.uniform(-err,err,n)
    b=b*n+rng.uniform(-err,err,n)
    ref=Model(a,b,0.)
    actual=Model(a,b,.5)
    inv=Model(a,b,1.)
    alpha=ratio+2*err
    G=-log(cos(pi*alpha/2))/pi
    V=4*G/pi
    H0=ref.z/np.sqrt(a*b)
    assert abs(sum(np.log(inv.z/np.sqrt(a*b))))<1.e-10
    assert np.prod(H0)>=1.
    assert np.prod(H0)<=1+1./(pi*a[0])
    I0=pi*sum(tilted(ref,0.)[4])
    assert I0<=n*G
    if full:
        t0,w0,I00,l0,wt,err0=profile(ref,ref.z,0.)
        assert abs(I0-I00)<1.e-10
    vmax=logmax=drift=high=worst=0
    for r in [-5.,-2.,-.5,-.15,.1,.5,2.,5.]:
        u,v,T,C,dz,lr=tilted(ref,r)
        a1,v1,T1,C1,dz1,lr1=tilted(inv,r)
        a2,v2,T2,C2,dz2,lr2=tilted(actual,r)
        I=pi*sum(u-ref.m)/r
        assert I<=I0+1.e-11
        assert lr<=n*V*r*r/8
        assert lr2<=lr+.5*(sum(np.log(H0))-sum(np.log(a1/np.sqrt(a*b))))+1.e-11
        assert abs((lr1-lr)+sum(np.log(a1/np.sqrt(a*b))))<1.e-10
        vmax=max(vmax,I/I0)
        logmax=max(logmax,8*lr/(n*V*r*r))
        drift=max(drift,sum(np.log(inv.z/a1))/abs(r))
        high=max(high,lr2-lr)
        if full:
            t,g,J,l,w,eps=profile(ref,u,r)
            worst=max(worst,eps)
            assert eps<3.e-9
            assert abs(I-J)<3.e-10
            assert np.sum(w*(g-w0)*(l-l0))>=-1.e-10
            assert abs(np.sum(w*w0*l)-I)<1.e-10
    print('n=%3d r=%.4g I0/(nG)=%.6g max I/I0=%.6g logMGF/bound=%.6g H0=%.6g tilt drift=%.6g log bias=%.6g pv error=%.3g'%
          (n,ratio,I0/(n*G),vmax,logmax,np.prod(H0),drift,high,worst))

if __name__=='__main__':
    rng=np.random.default_rng(498278)
    for r,e in [(.79,.005),(.85,.0025),(.875,.0005),(.91,.0005)]:
        for n in [1,3,6,12,35,90]:
            test(n,r,e,rng,n<8)
