"""Independent check of retained full-mask MI, stratified by photon count.
Uses sequential deletion for the draw. Only evaluates the likelihood once
at the end via the non-vacuum support, using the 192 bit summation throughout.
This is a numerical diagnostic, not a certified floating point computation.
"""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'

from fractions import Fraction as Q
from math import comb,log,log1p,sqrt
from multiprocessing import Pool
import numpy as np
from time import monotonic
from optics import haar,realify,precise
from photon import photons
from truth import logmask
from scipy.stats import binom

m,k,nu,cap=400,8,.8,18
last=24
lam=sqrt(nu/(1+nu))
def prob(n):
    j=n//2
    return comb(j+3,3)*Q(5,9)**4*Q(4,9)**j
def keep(n):
    if not n:return Q(1)
    return Q(sum(comb(m,h)*comb(n-1,h-1) for h in range(1,min(n,cap)+1)),comb(m+n-1,n))
def trial(arg):
    n,j=arg
    rng=np.random.default_rng([71112027,n,j])
    U=haar(rng,m,k)
    cnt,e=photons(rng,U,n)
    assert cnt is not None and cnt.sum()==n
    C=U[cnt>0]
    h=len(C)
    if h>cap:return 0.,0.,h,0.,e
    F=realify(C)
    K=np.eye(2*h)-(F*np.tile([lam,-lam],k))@F.T
    S,A=precise(K)
    assert S>0 and A/S<1e47
    logp=log(S)-k/2*log1p(nu)
    return 1.,(logp-logmask(m,k,nu,h))/m,h,A/S*1.e-57,e

if __name__=='__main__':
    start=monotonic()
    trunc=120
    tail=1-sum(prob(n) for n in range(0,trunc+1,2))
    retained=sum(prob(n)*keep(n) for n in range(0,trunc+1,2))
    missed=tail+sum(prob(n)*keep(n) for n in range(last+2,trunc+1,2))
    assert missed<Q(5,10**8)
    upper=-float(missed)*log(float(prob(18)/comb(m+17,18)))/m
    low=float(missed)*log(float(missed))/m
    print('truncation_mass',float(tail),'retained',float(retained),
          'binomial_probability_35_or_more',binom.sf(34,1200,float(1-retained)))
    print('missed_retained_mass_at_most %.9g lower %.7g upper %.7g'%(float(missed),low,upper))
    print('n trials weight kept_pred kept_obs mean_ll SE max_guard max_drift')
    estimate=variance=inmass=v_mass=0.
    trials=0
    with Pool(6) as workers:
        for n in range(2,last+1,2):
            w=float(prob(n))
            a=max(32,round(8000*w))
            jobs=((n,j) for j in range(a))
            I,L,H,G,E=np.array(workers.map(trial,jobs,chunksize=2)).T
            se=L.std(ddof=1)/sqrt(a)
            print(n,a,'%.8g %.8g %.8g %.8g %.6g %.4g %.4g'%(w,float(keep(n)),I.mean(),L.mean(),se,G.max(),E.max()),flush=True)
            estimate+=w*L.mean()
            variance+=(w*se)**2
            inmass+=w*I.mean()
            v_mass+=w*w*I.var(ddof=1)/a
            trials+=a
    print('retained_mass_through_24 %.9g SE %.7g target %.9g'%(inmass+float(prob(0)),sqrt(v_mass),float(retained+tail-missed)))
    print('retained_MI_through_24 %.8g SE %.6g trials %d seconds %.1f'%(estimate,sqrt(variance),trials,monotonic()-start))
