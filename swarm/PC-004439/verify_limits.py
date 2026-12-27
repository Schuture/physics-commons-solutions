#!/usr/bin/env python3
"""Small-matrix and synthetic-distribution tests for thermodynamic-first inequalities.
No simulation here determines the level-statistics hypothesis."""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from scipy.linalg import expm, svdvals
from numpy.linalg import norm, eigvalsh, eigvals
from verify_transfer import make_U, kicked

rng=np.random.default_rng(440912)
print("additional seed 440912 for dimensions, 443903 for kicked samples")
worst=np.zeros(6)
for L in (1,2,4,6):
    A,B=kicked(L,.32,L//2)
    D=len(A)*2
    for t in range(3):
        U=make_U(np.exp(2j*np.pi*rng.random()),A,B,.32)
        Z=np.diag(np.r_[np.ones(D//2),-np.ones(D//2)])
        for n in (1,2,5,25):
            F=np.zeros_like(U)
            v=np.eye(D)
            for _ in range(n):
                F+=v.conj().T@Z@v/n
                v=U@v
            fn=np.mean(np.abs(eigvalsh(F)))
            fn2=np.trace(F@F).real/D
            for h in (.02,.2,.5,1.):
                s=h/n
                C=U@expm(s*Z)
                Y=np.linalg.matrix_power(C,n)
                R=v@expm(h*F)
                evlog=np.abs(np.log(np.abs(eigvals(C)))).mean()/s
                siglog=np.abs(np.log(svdvals(Y))).mean()/h
                taylor=norm(Y-R,2)
                sharp=2*(np.exp(h)-1-h)
                lip=max(np.abs(np.log(svdvals(Y))-np.log(svdvals(R))))
                ratios=[evlog/siglog,siglog/(fn+h*np.exp(2*h)),taylor/sharp,
                        lip/(h*h*np.exp(2*h)),fn/np.sqrt(fn2),
                        evlog/(np.sqrt(fn2)+h*np.exp(2*h))]
                assert max(ratios)<1.00000001
                worst=np.maximum(worst,ratios)
print("max wedge, log/spectral, Taylor, log Lipschitz, trace Cauchy, response ratios")
print(np.round(worst,8))
for _ in range(100):
    A=.01+rng.random()
    rlog=rng.exponential(100,10000)
    rlog[rng.random(len(rlog))<.35]=np.inf
    k0=3
    for k in range(k0,10):
        # Use log distances to avoid exponentiating tiny thresholds.
        u=A*(2**k)
        v=A*(2**k0)
        loss=np.mean(rlog<u)
        base=np.mean(rlog<v)
        shell=sum(np.mean((rlog>=A*2**l)&(rlog<A*2**(l+1))) for l in range(k0,k))
        assert abs(loss-base-shell)<1.e-12
        r_over_s=np.exp(np.minimum(0.,u-rlog))
        assert 1.-r_over_s.mean()+1.e-12>=np.mean(rlog>=u+10.)*(1.-np.exp(-10.))
print("shell and tent checks passed")
