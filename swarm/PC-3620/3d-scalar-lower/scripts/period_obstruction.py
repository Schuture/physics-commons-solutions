"""Numerical checks for the period lower bound in the additive class."""
from math import sqrt,pi
import numpy as np
from separable_checks import gamma,halftrace
from scipy.optimize import brentq


def layers(parts,w,tmax):
    k=np.sqrt(np.linspace(w,tmax,10001))
    disc=abs(halftrace(k,parts))-1.
    idx=np.where((disc[:-1]>0.)!=(disc[1:]>0.))[0]
    cuts=[brentq(lambda t:abs(halftrace(t,parts))-1,k[j],k[j+1])**2 for j in idx]
    cuts.extend([w,tmax])
    cuts.sort()
    gaps=[]
    for left,right in zip(cuts,cuts[1:]):
        if gamma(np.sqrt(.5*(left+right)),parts)>0.:
            gaps.append((left,right))
    L=sum(x for x,y in parts)
    wsum=sum(u-v for v,u in gaps)
    area=sum((u-v)**2/4. for v,u in gaps)
    N=len(gaps)
    print(f'period={L:.6g} gaps={N} counting bound={1+(1+w)*L/pi:.5g} total gap length={wsum:.5g} area bound={2*sqrt(N*area):.5g}')
    assert N<=1+(1+w)*L/pi and wsum<=2*sqrt(N*area)+1.e-12
    assert area<=pi*sqrt(21)*w*w/16


def constants():
    A=pi*sqrt(21)/16
    vals=np.geomspace(1.e-50,.025,400)
    gain=((1-vals)**2/144-2*vals**2)/4.
    print('constant A, 4 sqrt(A)/6 + 8 A/36, minimum cell coefficient',A,4*sqrt(A)/6+8*A/36,gain.min())
    assert 4*sqrt(A)/6+8*A/36<1 and gain.min()>.001
    rng=np.random.default_rng(1677)
    for _ in range(500):
        d=rng.uniform(.001,.5)
        w=2*d*rng.dirichlet([1.,1.,1.])
        E=1+d
        t=w[0]+rng.uniform(0.,(1-d)/2)
        assert E-t-w[1]-w[2]>=(1-d)/2-1.e-12
        assert w[1]**2+w[2]**2<=4*d*d+1.e-12
    print('500 tests of the remaining energy range passed')


if __name__=='__main__':
    layers([(3.4,.12),(5.1,0.)],.12,.6)
    layers([(15.,.045),(11.,.115),(4.1,.02)],.115,.6)
    layers([(15.,.012),(7.,0.),(3.,.002),(8.,.013),(55.,.009)],.013,.5)
    constants()
