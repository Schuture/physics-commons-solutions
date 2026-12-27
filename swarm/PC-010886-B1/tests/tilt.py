"""Model computations for arbitrary directions, Fourier inversion and time averaging.
These are tests, not a test of critical parameters or of the Ising scaling law.
"""
import os
for nm in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[nm]='1'
from math import pi,sqrt,cos,sin,exp,cosh,sinh,asinh,log
from cmath import exp as cexp
from random import Random
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

def marks():
    rng=Random(81)
    for _ in range(500):
        # Cancellation of a consecutive-time kernel away from unit phase
        r=rng.random()
        phase=rng.uniform(.1,2*pi-.1)
        L=rng.randrange(80,700)
        z=r*cexp(1j*phase)
        R=rng.randrange(40,1000)
        slope=rng.uniform(-2,2)
        theta=rng.uniform(-.01,.01)
        x=z*cexp(1j*theta*slope)
        shift=sum(z**j*cexp(1j*theta*round(R*(j-L)*slope)/R) for j in range(2*L,3*L+1))/(L+1)
        assert abs(shift)<=2/((L+1)*abs(1-x))+abs(theta)/R+1e-10
    print('delay average with rounded translations passed')
    for l in [.05,.25,.6,.82,.9]:
        a=sqrt(1-l*l)
        w=l/a
        for j in [8.,16.,128.,8192.]:
            for u in [-1.,0.,1.]:
                y=j*w+sqrt(j)*u
                diff=sqrt(j*j+y*y)-a*j-l*y
                assert -.00001<=diff<=u*u/2+1e-10
        for s in [1.,2.,15.]:
            # radial Yukawa density integrated in two transverse dimensions
            # integrate in radius after angular averaging
            from scipy.special import i0e
            def radial(r):
                z=l*sqrt(max(0,r*r-s*s))
                return exp(z-r)*i0e(z)
            y=quad(radial,s,np.inf,epsabs=1e-15)[0]
            assert abs(y*a*exp(s*a)-1)<1e-7
    print('tilted finite patch and radial transform passed')

def saddle(mu,n,w):
    # Exact nearest-neighbour massive lattice Green function. Choose tilt
    # lambda so the two transverse coordinates of the saddle have slopes w.
    def residual(v):
        return sum(sqrt(1+v*v*q*q)-1 for q in [1.,*w])-2*sinh(mu/2)**2
    v=brentq(residual,0.,2*sinh(mu),xtol=1e-15)
    l=np.arcsinh(v*w)/mu
    a=asinh(v)
    energy=a/mu
    H=mu/v*(np.diag(np.cosh(mu*l))+cosh(a)*np.outer(w,w))
    h=sinh(mu)/v
    amp=h/sqrt(np.linalg.det(H))
    rate=energy+np.dot(l,w)
    assert np.linalg.norm(l)<.91
    # Full Fourier integration on real torus with contour shifted to tilt l.
    N=384
    u=np.arange(N)*2j*pi/N
    A=u[:,None]+mu*l[0]
    B=u[None,:]+mu*l[1]
    E=np.arccosh(cosh(mu)+2-np.cosh(A)-np.cosh(B))
    F=np.exp(-n*(E-a+(u[:,None]*w[0]+u[None,:]*w[1])))*sinh(mu)/np.sinh(E)
    rel=F.mean()*2*pi*n/(mu*amp)
    assert abs(rel.imag)<1e-11
    assert np.min(E.real)>a-1e-12
    return round(float(rel.real),8),round(float(amp),8),round(float(rate),8)

def shells():
    for w in [np.array([0.,0.]),np.array([.5,0.]),np.array([1.,1.]),np.array([1.,-.5])]:
        for mu in [.5,.25]:
            a=saddle(mu,80,w)
            b=saddle(mu,160,w)
            assert abs(b[0]-1)<.003
            assert abs(b[0]-1)<=abs(a[0]-1)+1e-7
            print('tilted lattice integral, tilt scale, relative at n=80/160, amplitude, rate',w,mu,a[0],*b)
def tail():
    # Exact dyadic geometric series for the frequency splitting inequality.
    from fractions import Fraction as Q
    for m in (1,2,8):
        for n in (8,16,32):
            a=Q(1,2)**n
            B=Q(2)**(m*n)
            k=8*(m+1)
            cost=sum(4**j*min(a,B*Q(1,2)**(k*j)) for j in range(10*n))
            assert cost<=8*Q(1,2)**(n//2)
    print('frequency split passed')
if __name__=='__main__':
    marks();shells();tail()
