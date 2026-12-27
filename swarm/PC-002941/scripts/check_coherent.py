"""Checks for the kinetic coherent field and power, Sections 59-60.
Validate the angular inversion and Fourier recursions, including the
imaginary lag correction for a process with two-bit memory.
"""
import numpy as np
from scipy.integrate import quad
from check_pressure import theta,d,e,S

def f(y):return (1-y*np.tanh(y))/np.cosh(y)
def rho(u):
    h=.5*np.pi*u
    return .25*np.pi*u*np.tanh(h)/np.cosh(h)
def power(L):
    if L==0:return 1.
    # Scale y to keep the formula regular at the origin
    return 2*np.exp(-.5*L)/np.sqrt(2*np.pi)*quad(
       lambda t:t*t*np.exp(-.5*t*t)/np.cosh(t*np.sqrt(L)),0.,15.)[0]
def coefficients(u,mu,angles=384):
    # Fourier series in the projective circle. mu is the ratio of
    # internal to external effective admittance.
    t=np.pi*np.arange(angles)/angles
    norm2=np.cos(t)**2/mu+np.sin(t)**2*mu
    ff=np.fft.fft(norm2**(-.5*(1-1j*u)))/angles
    return ff
def response(L,D,phi,mu,Lm=40):
    # mu may be above or below one
    R=((mu-1)/(mu+1))**2
    j=np.arange(Lm+1)
    c=(1-R)*sum(R**j*np.exp(1j*(2*j+1)*phi-
             (2*j*j+2*j+1)*L-(2*j+1)**2*D/2))
    damping=np.exp(-2*j**2*(L+D))*np.cos(2*j*phi)
    def inn(u):
        a=abs(coefficients(u,mu)[:len(j)])**2
        return 2*rho(u)*np.exp(-.5*(1+u*u)*L)*(a[0]+2*a[1:]@damping[1:])
    return c,quad(inn,0.,35.,epsabs=1.e-12,limit=120)[0]
def check_angular():
    for x in [.2,1.,2.,4.,6.]:
        m=524288 if x<=4 else 4194304
        t=np.arange(m)*np.pi/m
        y=np.log(np.hypot(np.exp(x)*np.sin(t),np.exp(-x)*np.cos(t)))
        a=np.mean(np.exp(-y)*f(y))
        tru=1/np.cosh(x)**2
        print('x, angular power, true, error',x,a,tru,a-tru)
        assert abs(a-tru)<1.e-10
    for y in [0.,1.,2.,4.,6.2]:
        assert abs(2*quad(lambda u:rho(u)*np.cos(u*y),0,35,epsabs=1e-12)[0]-f(y))<1.e-10
    for L in [0.,.05,.5,1.2,3.6,11.,45.]:
        c,a=response(L,2*L,.43,1.)
        p=power(L)
        print('L, matched quadrature, positive integral, asymptotic quotient',L,a,p,
                  p*L**1.5*np.exp(L/2)/(np.pi/2)**2.5)
        assert abs(a-p)<1e-10
    for mu in [.63,2.7,5.]:
        # no scattering, deterministic phase shift
        phi=2.342
        z=2/(2*np.cos(phi)-1j*(mu+1/mu)*np.sin(phi))
        c,p=response(0.,0.,phi,mu,100)
        ff=coefficients(3.,mu)
        print('mu, deterministic t error, power error, Fourier norm',mu,abs(c-z),p-abs(z)**2,np.linalg.norm(ff))
        assert abs(c-z)+abs(p-abs(z)**2)<1e-8 and abs(np.linalg.norm(ff)-1)<1.e-11
def step(m,eps,a,x,u=None):
    # collocation of the unitary operator in the angular variable z
    b=d*x+e*a
    h=.72*x+.17*a
    alpha=np.sqrt(1+eps**2*(abs(b)**2-h*h))+1j*eps*h
    t=2*np.pi*np.arange(m)/m
    z=np.exp(1j*t)
    den=(eps*b.conjugate()*z+alpha.conjugate())*np.exp(-1j*theta)
    out=np.exp(1j*theta)*(alpha*z+eps*b)/den
    mult=1/den if u is None else abs(den)**(-1+1j*u)
    delta=.5*(np.angle(out)[:,None]-t[None,:])
    return .5*mult[:,None]*(1+2*sum(np.cos(2*l*delta)
                          for l in range(1,(m+1)//2)))/m
def test_matrix(m,n,eps,u):
    T=np.block([[step(m,eps,a,x,u) for x in [-1,1]] for a in [-1,1]])
    p=np.linalg.matrix_power(T,n)
    N=2 if u is None else 0
    f=np.tile(np.exp(2j*np.pi*np.arange(m)[:,None]*np.arange(-2+N,3)[None,:]/m),(2,1))
    return (f.conj().T@(p@f))/(2*m)
def check_rates():
    c=S/2
    om=np.imag(np.exp(2j*theta)*e.conjugate()*d)
    h=(.72+.17)**2
    print('lag phase, c, h',om,c,h)
    for u in [None,1.75]:
        for eps in [.16,.08,.04,.02]:
            n=round(.15/(c*eps**2))
            a=test_matrix(41,n,eps,u)
            b=test_matrix(83,n,eps,u)
            diff=np.max(abs(a-b))
            j=np.arange(0 if u is None else -2,3)
            t=n*eps**2
            phi=n*theta-t*om
            if u is None:
                pred=np.exp(1j*(2*j+1)*phi-t*((2*j*j+2*j+1)*c+(2*j+1)**2*h/2))
            else:
                pred=np.exp(2j*j*phi-t*((1+u*u)*c/2+2*j*j*(c+h)))
            err=np.max(abs(b-np.diag(pred)))
            phase_err=np.max(abs(np.diag(b)-pred))
            print('u, eps,n, two grid diff, diagonal and overall errors',u,eps,n,diff,phase_err,err)
            if eps==.02: assert err<.01 and diff<1.e-5
if __name__=='__main__':
    check_angular()
    check_rates()
