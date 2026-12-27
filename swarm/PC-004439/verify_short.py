#!/usr/bin/env python3
"""Independent small numerical checks for the direct reading path in INPUTS."""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
import numpy as np
from numpy.linalg import norm
from verify_hierarchy import unitary, eigen, configs
from verify_sensitivity import spectrum
from math import pi
seed=443954
rng=np.random.default_rng(seed)
print("seed",seed)
for n in (1,2,3):
    x=0
    D=2**n
    h=rng.uniform(-.83,2.4,n)
    g=rng.uniform(.13,.46)
    J=rng.uniform(.14,1.1,n-1)
    S=configs(n)
    A=np.diag(S[:,x])
    base=unitary(h,J,[g]*n)
    # Exact single-parameter change. The common numerator is polynomial of degree <=2n.
    vs=np.arange(-3*n,3*n+1)/(4*n)
    matrices=np.array([unitary(h,J,[2*np.arctan(v)]*n)*(1+v*v)**n for v in vs])
    coeff=np.polynomial.polynomial.polyfit(vs,matrices.reshape(len(vs),-1),2*n)
    residual=np.max(abs(np.polynomial.polynomial.polyval(vs,coeff).T-matrices.reshape(len(vs),-1)))
    assert residual<1e-12
    ntest=1001
    coords=np.zeros(4)
    def U(t):
        return base*np.exp(-1j*t*S[:,x])
    for t in np.arange(ntest)*2*pi/ntest:
        z,W=eigen(U(t))
        V=W.conj().T@A@W
        q=V.diagonal().real
        denom=abs(z[:,None]-z)+np.eye(D)
        part=(abs(V)/denom)*(1-np.eye(D))
        f=1.e-6
        _,wp=spectrum(U(t+f),z)
        _,wm=spectrum(U(t-f),z)
        pp=np.einsum('ia,ja->aij',wp,wp.conj())
        pm=np.einsum('ia,ja->aij',wm,wm.conj())
        dP=(pp-pm)/(2*f)
        normp=norm(dP,axis=(1,2))
        coords[0]=max(coords[0],max(abs(normp-np.sqrt(2)*norm(part,axis=0))/(1+normp)))
        coords[1]+=np.sum(abs(dP.real)+abs(dP.imag))*2*pi/ntest
        coords[2]+=np.sum(abs(q[:,None]-q)/np.sqrt(denom))*2*pi/ntest
        coords[3]=max(coords[3],np.sum(part)/(D*np.sum(normp)))
    assert coords[0]<1e-5 and coords[1]<24*D**5 and coords[2]<40*D**4 and coords[3]<1
    print("n",n,"kick residual, projection derivative error, integrated variation, weighted coarea, entry ratio",
          *("%.3g"%v for v in (residual,*coords)))
