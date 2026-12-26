#!/usr/bin/env python3
"""Illustrate the finite-gap rounding by small Floquet compressions.
Uses much shorter periods than the theorem permits, N=3,5.
These computations check the method only. They are not witnesses for the
all-contrast result or used in the analytical proof.
"""
import os
for key in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
from scipy.integrate import solve_ivp
from check_comb import Comb
def smallcase(N):
    C=Comb(N)
    # permit a continuous period, keeping one component exact
    w=C.omega
    i=np.argmax(abs(w))
    Ps=2*np.pi*np.arange(25,130)/abs(w[i])
    W=np.outer(Ps,w)/(2*np.pi)
    errors=(np.round(W)-W)*(2*np.pi/Ps[:,None])
    k=np.argmin(np.max(abs(errors),axis=1))
    P=Ps[k]
    dw=errors[k]
    assert max(abs(dw))<=np.pi/P+1.e-14
    x0=np.linspace(0,np.pi,N)
    def rhs(s,x):return C.psi(x)+C.Ainvder(x)@dw
    m=2**13
    t=P*np.arange(m+1)/m
    sol=solve_ivp(rhs,(0.,P),x0,method='DOP853',rtol=8.e-12,atol=1.e-12,t_eval=t)
    assert sol.success
    x=sol.y
    residual=la.norm(x[:,-1]-x0-np.round(W[k])*2*np.pi,np.inf)
    U=C.W(x)
    print(f'N={N} h={C.h:.8f}  P={P:.7f}  angular velocity error={np.max(abs(dw)):.5g}')
    print(f'  closure residual={residual:.5g}  max |U|={np.max(abs(U)):.6f}')
    assert residual<1.e-5
    v=np.fft.fft(U[:-1])/m
    # Build compressed kinetic plus convolution matrices for 9 phase samples
    J=int(np.ceil(P*3.6/(2*np.pi)))
    energies=[]
    for count in [J,J+20]:
        n=np.arange(-count,count+1)
        A=v[np.subtract.outer(n,n)]
        spectra=[]
        for phase in np.linspace(0.,.5,9):
            values=la.eigvalsh(A+np.diag((2*np.pi*(n+phase)/P)**2),subset_by_value=(-2.,1.5))
            spectra.extend(values)
        energies.append(np.array(spectra))
    E=energies[-1]
    assert len(energies[0])==len(E)
    err=np.amax(abs(energies[0]-E))
    print(f'  phases=9  modes={len(n)}  sample levels={len(E)}  cutoff change={err:.5g}')
    cells=np.round(E/C.h).astype(int)
    intervals=[]
    for j in sorted(set(cells)):
        sub=E[cells==j]
        intervals.append((sub.min(),sub.max()))
        print(f'  j={j:2d}  observed range=[{sub.min():.8f}, {sub.max():.8f}]')
    observed=max(abs(E-cells*C.h))/C.h
    print(f'  max normalized deviation={observed:.8f}  (comparison 9/64={9/64})')
    # distance of the Minkowski sum of the observed group intervals to 1
    from itertools import product
    for d in [2,3]:
        z=min(max(0.,1.-sum(b for a,b in p),sum(a for a,b in p)-1.)
              for p in product(intervals,repeat=d))
        print(f'  d={d} normalized sum margin={z/C.h:.6f}  (comparison 5/64={5/64})')
        assert z/C.h>5/64
    assert observed<9/64
if __name__=='__main__':
    for n in [3,5]:smallcase(n)
    print('PASS')
