"""Parameter, Fourier filter and endpoint geometry checks. Work in log10 for
the very small construction scales. Constants printed are upper bounds or probes.
"""
import numpy as np
from scipy.integrate import quad
log=np.log10
lg=np.log(10)
def budget():
    for v in [.30103,1.,12,1000,1.e6,1.e30]:
        h=1.e4+v*lg
        m=1800+4*v+12*log(h)
        lq=-m
        B=(m+.4)*lg
        a=70+lq/2+3*log(B)
        f=-250-6*log(B)
        alpha=210+lq/2+6*log(B)
        err=3*alpha-lq
        alpha_over=-690+6*log(B/h) # avoid cancellation for v=1e30
        small=55+lq/2+2*log(B)
        print("log10(1/delta)",v,"B/h",B/h,"log10 alpha^3/q",err,
              "log10 alpha/delta^2",alpha_over,"log10 bottom Riccati scale",small)
        assert B<5*h and err<-190 and small<-300 and alpha_over<-650
        if v<1.e6:
            assert abs(2*a-2*alpha-f+30)<1.e-8
            assert abs(2*f+2*alpha-lq+80)<1.e-8
        assert 50+log(8)+1800<1851
    for p in (4.00001,4.01,4.1,5.):
        x=np.linspace(0,1.e7,100000)
        # power conversion via max h^12 exp(-xi*x)
        ratio=12*np.log((1.e4+x)/max(1.e4,12/(p-4)))-(p-4)*x
        assert max(ratio)<1.e-8
    print("geometric constants:")
    print("arcsine smooth factor ratio bound",np.sqrt(1/.049)*(1+.91/.09))
    assert np.sqrt(1/.049)*(1+.91/.09)<60
    n=10**4
    loss=(26+56*(1+np.log(n)))/n
    margin=.04/.75**2-loss
    print("height maximum lower margin",margin)
    assert margin>.01 and np.pi/.04*100<1.e4
    i=np.arange(2,100000)
    assert max((np.sqrt(i-.049)-np.sqrt(i-1-.051))*np.sqrt(i))<.75
    assert max((np.sqrt(i-.049)-np.sqrt(i-1+.049))*np.sqrt(i))<1
    assert min((np.sqrt(i-1+.049)-np.sqrt(i-1-.049))*np.sqrt(i))>.04
    assert min((i-.902)/(2*i))>.27
    assert .05-400*1.e-6>.04
    assert .89/(60*4*np.pi)>1.e-3
    assert 1.e-7/(60*np.pi)>1.e-10
    assert .005**2*1.e-20/2>1.e-26
    assert 1e7*np.log(2+1e12)/(1+1e12)<.5
def filter_check():
    def f(x):return np.sinc(x/np.pi)**4
    def inte(k):
        return 2*quad(lambda x:f(x)*k(x),0,1000,limit=4000,epsabs=2e-9)[0]
    c=inte(lambda x:1.)
    m=inte(lambda x:x*x)
    print("truncated kernel mass",c,"normalized second moment",m/c)
    assert c>.5 and m/c<8
    for y in (.01,.2,1,3,4.2,7.):
        v=inte(lambda x:np.cos(y*x))/c
        print("frequency",y,"transform",v)
        assert (abs(v)<1.e-8 if y>4 else abs(1-v)<4*y*y)
    r=np.random.default_rng(123)
    maximum=0.
    for _ in range(5000):
        nu=r.normal(size=3);nu*=r.uniform(1,4)/np.linalg.norm(nu)
        t=r.uniform(.001,.02)
        p=r.normal(size=3);p*=r.uniform(0,.2)/t/np.linalg.norm(p)
        G0=-np.outer(nu,nu)/(nu@nu)
        G1=-(np.outer(nu,p)+np.outer(p,nu)+2*(nu@p)*G0)/(nu@nu)
        z=nu+t*p
        G=(t*t*np.eye(3)-np.outer(z,z))/(z@z-t*t)
        maximum=max(maximum,np.linalg.norm(G-G0-t*G1,2)/(t**2*(1+p@p)))
    print("max normalized shifted residual",maximum)
    assert maximum<100
if __name__=="__main__":
    budget()
    filter_check()

