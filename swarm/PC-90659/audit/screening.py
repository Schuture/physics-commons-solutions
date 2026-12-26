"""Numerical checks of the pressure and structure consequences of the two comparisons."""
from math import pi, sqrt, log
import numpy as np
from scipy.integrate import quad
from scipy.special import erfc, roots_hermitenorm, roots_legendre
from graph import close
rng=np.random.default_rng(100120394)

def entropy():
    # A finite two-mode determinant polynomial, normalized relative
    # to the free white field and to the screened Gaussian.
    # D(0)=1 and log |D(x)|^2=-chi*x^2/2+O(x^4).
    a,w=roots_hermitenorm(90)
    w=w/sqrt(2*pi)
    xx,yy=np.meshgrid(a,a)
    weights=np.outer(w,w)
    n=0
    for i in range(25):
        b,c=rng.uniform(.1,.75,2)
        d=1.-.28*(b*xx)**2-.38*(c*yy)**2+1j*(.15*b*xx+.17*c*yy)**3
        f=abs(d)**2
        mass=np.sum(weights*f)
        phase=abs(np.sum(weights*d**2))/mass
        assert phase<=1.+1.e-13
        prob=weights*f/mass
        chi=np.array([1.12*b*b,1.52*c*c])
        r=np.log(f)+.5*(chi[0]*xx**2+chi[1]*yy**2)
        Z=np.log(mass)+.5*np.log1p(chi).sum()
        H=np.sum(prob*r)-Z
        var=np.array([np.sum(prob*xx**2),np.sum(prob*yy**2)])*(1+chi)
        assert np.sum(var-1-np.log(var))<=2*H+1.e-10
        assert np.sum(abs(var-1))<=2*H+2*sqrt(2*H)+1.e-11
        n+=1
    print("tilt entropy, marginal variances and phase checks",n)
    L=rng.normal(size=5000)
    d=10**rng.uniform(-1,0,5000)
    amp=10**rng.uniform(0,2,5000)
    # The extra coefficient from a positive cell gain in the pressure inequality
    # is the product of the following factors.
    g=10**rng.uniform(-3,-.1,5000)
    x=g**80
    ratio=1/((1.+g**50)*(1-6*x)**3)
    assert np.all(ratio>=.5)
    assert np.all(d*d/4+L*d-amp <= d*d*3/8+2*L*L-amp+1.e-11)

def kernel():
    # Dimensionless average erfc and Gaussian split. Ratios t>1 use u=t*s.
    def avg(t):
        if t<1:
            return quad(lambda s:64*s**63*erfc(t*s),0,1,epsabs=2.e-14)[0]
        return quad(lambda u:64*u**63*erfc(u),0,min(20,t),epsabs=2.e-14)[0]/t**64
    vals=[avg(x)*max(1,x)**64 for x in (.01,.3,.8,1.,1.2,3.,7.,10.,100.)]
    assert min(vals)>=erfc(1.)-1.e-13
    print("averaged erfc divided by min(1,t^-64), min and max",min(vals),max(vals))
    close(4*quad(lambda x:x*avg(x),0,18,points=[1])[0],64/62)
    # Equivalent radial kernel in spectral and position variables.
    x,w=roots_legendre(220)
    t=1.+.55*x
    weights=w*.55
    eta=np.maximum(1-x*x,0)**6*np.cos(7*t)
    g=.01
    for r in (.1,1.,3.,70.,301.):
        a=2*g/(pi*r)*np.sum(weights*eta*np.sin(t*r*sqrt(g))/t)
        b=2*g**1.5/pi*np.sum(weights*eta*np.sinc(t*r*sqrt(g)/pi))
        close(a,b)
        assert abs(a) <= (2*g/(pi*r))*np.sum(weights/t)
    # Point charges of both signs and an independent angular average.
    c=np.array([1.,1.,1.,-.5,-1.,-1.5])
    cloud=rng.normal(size=len(c))*5.
    q=sqrt(g)*t
    F=np.exp(1j*np.einsum('i,j,k->ijk',q,cloud,x))
    S=abs(np.einsum('ijk,j->ik',F,c))**2 @ w/2
    r=cloud[:,None]-cloud[None,:]
    W=2*g**1.5/pi*(weights*eta)@np.sinc(np.outer(q,r.ravel())/pi)
    close(.5*c@W.reshape(r.shape)@c,g**1.5/pi*(eta*weights)@S)
    print("physical radial normalization and self term included")

def response():
    # Taylor remainder for the ring functional when perturbing a radial shell,
    # the sea exchange and retained point self term, and the resulting free moment.
    x,h=roots_legendre(250)
    t=1.5+.8*x
    eta=np.cos(7.*t)*(1.-x**2)**4
    w=.8*h
    u=(1.+x)/(1.-x)
    du=h*2/(1.-x)**2
    f=1.-u*np.arctan(1./u)
    hi=u>60
    f[hi]=np.sum([(-1.)**(k+1)*u[hi]**(-2*k)/(2*k+1) for k in range(1,7)],axis=0)
    close(du@f,pi/4)
    s0=4*f[None,:]/(pi*t[:,None]**2)
    S=3*t/pi*((f/(1+s0))@du)
    assert np.all(S>0) and np.all(S<3*t/4)
    for g in (.05,.001,.00001):
        r=t*sqrt(g)
        sea=3*r/4-r**3/16
        close(1-sea,(4+r)*(2-r)**2/16)
        J=g**1.5/pi*(eta*sea)@w
        for sign in (-1.,1.):
            tau=sign*sqrt(g)
            y=tau*eta[:,None]
            raw=(np.log1p(y*s0/(1+s0))-y*s0)
            rem=raw+y*s0**2/(1+s0)
            assert np.max(abs(rem)-(y*s0)**2)<=1.e-13
            delta=tau*J+3*g*g/(4*pi)*(t**3*w)@(raw@du)
            lin=tau*g*g/pi*(eta*w)@S
            print("g,tau and excess over screened derivative in units of g^3",g,tau,(delta-lin)/g**3)
            assert abs(delta-lin)<.2*g**3
    for t0 in (.05,.2,1.,3.,12.):
        print("dimensionless radius, screened, free",t0, 3*t0/pi*du@(f/(1+4*f/(pi*t0*t0))),.75*t0)
    # Frequency-independent interaction change and its screened counterpart.
    U,chi=rng.uniform(0.,2.,(2,1000))
    d=U*rng.uniform(-.2,.2,1000)
    dw=(U+d)/(1+(U+d)*chi)-U/(1+U*chi)
    close(dw,d/((1+U*chi)*(1+(U+d)*chi)))
    assert np.all(abs(d-dw)<=3.*U*chi*abs(d)+1.e-13)
    print("screened variation checks",len(d))

if __name__=='__main__':
    entropy()
    kernel()
    response()
    print("PASS (numerical only)")
