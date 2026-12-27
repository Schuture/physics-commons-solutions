"""Numerical checks for the real two-parameter continuation in Section 40."""
import numpy as np
from numpy.linalg import eigvalsh,norm
from numpy.polynomial.legendre import leggauss
from scipy.special import comb
rng=np.random.default_rng(402941)
for d in [3,12]:
    h=rng.normal(size=(d,d));h=h.T@h/d
    T,_=np.linalg.qr(rng.normal(size=(d,d)))
    j=(T*rng.uniform(0,1,d))@T.T
    a=np.eye(d)-j
    worst=1.e10
    hi=0.
    for _ in range(500):
        y=rng.uniform(.001,.4)
        x=rng.uniform(-5,5)+1j*y
        b=rng.uniform(-1.96,1.96)
        t=rng.uniform(-3,3)+1j*b*y
        u=np.exp(x-.5*t)
        v=np.exp(x+.5*t)
        g=np.linalg.inv(h-u*a-v*j)
        F=u*g
        worst=min(worst,min(eigvalsh((u*a+v*j).imag))/
                             min(abs(u),abs(v))/(y*(1-abs(b)/2)))
        hi=max(hi,y*(1-abs(b)/2)*norm(F,2))
    print('d, smallest dissipation ratio, largest scaled norm',d,worst,hi)
    assert worst>.8 and hi<40
# A scalar loss with moving singularities.  The sharp cone sweeps the interval (-1,1).
# F(z,t)=(1-z-t/2)^-1+(1+z-t/2)^-1 is real on that interval at t=0.
def fun(z,t):return 1/(1-z-t/2)+1/(1+z-t/2)
for a in [.6,1.37,1.85]:
    r=.975
    b=.035
    D=(r*r+b*b)**.5-b
    phi=lambda z:((r*r+b*b)**.5-np.sqrt(z*z+b*b))/D
    print('deformation, height, slope bound',a,a/D)
    assert a/D<2
    # Split the long sides for accurate Cauchy integration.
    def contour(j):
        vals=[]
        for z0 in [.001j,.31-.002j,0.]:
            total=0.
            s,w=leggauss(j)
            def segment(z1,z2):
                h=(z2-z1)/2
                z=(z1+z2)/2+s*h
                return h*(w@(fun(z,a*phi(z))/(z-z0)))
            height=.012
            for sig in [1,-1]:
                Z=np.linspace(-r,r,201)*sig-1j*sig*height
                for z,zp in zip(Z,Z[1:]):
                    total+=segment(z,zp)
                total+=segment(Z[-1],Z[-1].conjugate())
            vals.append(abs(total/2j/np.pi-fun(z0,a*phi(z0))))
        return max(vals)
    print('  maximum Cauchy error',contour(14))
    assert contour(14)<2.e-12
# Bernstein approximation from below to a Lipschitz witness.
x=np.linspace(0.,1.,301)
f=lambda x: np.maximum(0.,1-5*np.abs(x-.5))
for n in [20,80,320]:
    k=np.arange(n+1)
    B=(x[:,None]**k*(1-x[:,None])**(n-k)*comb(n,k))@f(k/n)
    witness=B-2.5/np.sqrt(n)
    print('degree, sup error, certified direction numerical check, witness at center',
          n,norm(B-f(x),np.inf),max(witness-f(x)),witness[150])
    assert max(witness-f(x))<1.e-12
