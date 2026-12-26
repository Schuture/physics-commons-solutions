"""Tests of the Poisson-kernel substitution and signed polar measures in S7.1."""
import numpy as np
from scipy.integrate import quad
from math import pi,sqrt,cos,sin
from graph import close
rng=np.random.default_rng(906591443)
n=20000
z=rng.normal(size=n)+1j*rng.normal(size=n)
r=10**rng.uniform(-3,2,n)
D=10**rng.uniform(-2,2,n)
x=r*np.exp(2j*pi*rng.random(n))
A=D**2+r**2+abs(z)**2
W=np.sqrt(D**4+2*D**2*(r**2+abs(z)**2)+(r**2-abs(z)**2)**2)
lam=2*r**2/(A+W)
assert np.all(lam*abs(z)<r)
close((r*r-abs(lam*z)**2)/abs(x-lam*z)**2,W/(D**2+abs(x-z)**2),2e-10)
print(n,"Poisson substitutions passed")
for s in (-2.,-.7,-.02,0,.1,.9,1.3):
    for q in (.001,.2,1,2.2,4):
        a,b=1-(s+q/2)**2,1-(s-q/2)**2
        d,t=.8,.5
        def F(r,u):
            return d*d/(d*d+(r*cos(u)-t)**2+(r*sin(u)+.3)**2)
        def disk(p):
            return quad(lambda r:r*quad(lambda u:F(r,u),-pi,pi,epsabs=1e-12,epsrel=1e-12)[0],
                        0,sqrt(max(p,0)))[0]
        def shell(v):
            w=1-s*s-q*q/4+q*s*v
            h=t*t+.09
            return d*d/sqrt(d**4+2*d*d*(w+h)+(w-h)**2) if w>0 else 0.
        pts=[-(1-s*s-q*q/4)/(q*s)] if s else []
        close(disk(b)-disk(a),pi*q*s*quad(shell,-1,1,points=pts)[0],2e-11)
print("35 signed radial comparisons passed")
print("PASS (numerical only)")

