#!/usr/bin/env python3
"""Separate s-wave box check at k=k'=1 and the first positive Matsubara frequency.
Direct RPA, log transfer and split radii, no W tables, solver matrices or interpolants.
Run from this directory, e.g. OPENBLAS_NUM_THREADS=1 python3 point_check.py.
"""
import argparse
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

alpha = (4/(9*np.pi))**(1/3)
T = 0.01
w0 = np.pi*T
rs = np.array([2., 6.])
def density_error(mu):
    return quad(lambda p: p*p*expit((mu-p*p)/T), 0, 3, points=[1.], epsabs=1e-13,
                epsrel=1e-13)[0] - 1/3
mu = brentq(density_error, 0.95, 1.05, xtol=1e-14)

def q2w(q, nu):
    """Compute q^2 W without interpolation. Keep long-wave screening for large u."""
    x = q/2
    u = abs(nu)/(2*q)
    if abs(nu) < 1e-13:
        x = np.where(x == 1, np.nextafter(1., 0.), x)
        chi = .5 + (1-x*x)/(4*x)*np.log1p(2*np.minimum(1.,x)/np.abs(1-x))
    else:
        chi = (.5 + (1-x*x+u*u)/(8*x)*np.log1p(4*x/((x-1)**2+u*u))
               - .5*u*np.arctan2(2*u, u*u + x*x - 1))
        large = u > 100*np.maximum(1,x)
        y = 1/u[large]**2
        xx = x[large]**2
        chi[large] = y*(1/3 - (xx/3 + 1/5)*y + (xx**2/3 + 2*xx/3 + 1/7)*y*y)
    return (8*np.pi*alpha*rs)/(1+(4*alpha/np.pi)*rs*(chi/q**2)[...,None])

def frequencies(n_exact, n_high, cutoff, exact=False):
    """Exact Matsubara cells through n_exact. Approximate remote midpoint sums by GL."""
    h = 2*w0
    if exact:
        n_exact = int(round(cutoff/h))
    for n in range(-n_exact, n_exact):
        yield (2*n+1)*w0, T
    gx, gw = leggauss(n_high)
    lo = n_exact*h
    while not exact and lo < cutoff:
        hi = min(3*lo, cutoff)
        for x,y in zip(gx,gw):
            val = .5*(hi+lo)+.5*(hi-lo)*x
            weight = (hi-lo)*y/(4*np.pi)
            yield val, weight
            yield -val, weight
        lo = hi

def momenta(npseg, pmax, k):
    # More panels than the full solver. p=1 is approached quadratically from each side.
    g, w = leggauss(npseg)
    a, b = (1+g)/2, w/2
    cuts = [0., .5, .9, .98, 1., 1.02, 1.1, 1.5, 2., 3., 4.5, 7., 12., 20., 40.]
    cuts = sorted({x for x in cuts if x < pmax} | {k,pmax})
    for lo, hi in zip(cuts, cuts[1:]):
        d = hi - lo
        if lo == k or hi == k:
            yield k + (1 if lo == k else -1)*d*a*a, 2*d*b*a
        else:
            yield lo + d*a, b*d

def evaluate(nc, nr=6, n_exact=12, n_high=6, cutoff=60., pmax=4.5, exact=False, k=1.):
    p, dp = (np.concatenate(z) for z in zip(*momenta(nr,pmax,k)))
    # dc/2 = q dq/(2 k p) = q^2 d(log q)/(2 k p), q from |k-p| to k+p.
    lo = np.abs(k-p)
    mid = .5*np.log((k+p)/lo)
    c, w = leggauss(nc)
    qt = lo[:,None]*np.exp(mid[:,None]*(1+c))
    awt = (mid/(2*k*p))[:,None]*w
    ct = 1-(qt**2 - lo[:,None]**2)/(2*k*p[:,None])
    st = np.sqrt(np.maximum(0,1-ct**2))
    u, v = ct[:,:,None], ct[:,None,:]
    x = mu - (p[:,None,None]**2 + 2*k*k*(1+u*v) - 2*k*p[:,None,None]*(u+v))
    b2 = (2*k*k*st[:,:,None]*st[:,None,:])**2
    pref = -dp*p*p/(2*np.pi**2)
    sums = np.zeros((2,len(rs)))
    for om, wt in frequencies(n_exact, n_high, cutoff, exact):
        g1 = pref*wt/(mu - p*p + 1j*om)
        w1 = awt[...,None]*q2w(qt, om-w0)
        w2 = awt[...,None]*q2w(qt, om+w0)
        for i, (shift, wend) in enumerate(((2*w0,w1),(0.,w2))):
            z = x+1j*(om-shift)
            # Principal sqrt has positive real part. Continue from B=0.
            h = np.sqrt(z*z-b2)
            inv = np.copysign(1.,x)/h
            sums[i] += np.einsum('pij,pir,pjr->r',(g1[:,None,None]*inv).real,w1,wend)
    return np.array([nc,nr,n_exact,n_high,cutoff,pmax,int(exact),k,*sums[0],*sums[1],*sums.mean(axis=0)])

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick', action='store_true')
    parser.add_argument('--extra', action='store_true', help='only the additional cutoff, near-shell and Matsubara checks')
    args = parser.parse_args()
    cases = [(n,) for n in ([12,24] if args.quick else [8,12,16,24,32,48,64])]
    if not args.quick:
        cases += [(48,10,12,6,60.),(48,10,24,8,60.),(48,10,24,8,240.),
                  (48,10,24,8,1920.,12.),(48,10,24,8,15360.,20.)]
    if args.extra:
        cases = []
    if not args.quick:
        # kstar for the original compact 12-node grid, lower side of sqrt(mu).
        kstar = np.sqrt(mu)*(.9 + .1*np.sqrt(.6))
        cases += [(48,10,24,8,90.),(48,10,24,8,60.,4.5,False,kstar),
                  (24,6,12,6,60.,4.5,True)]
    print('# mu', format(mu,'.15g'), flush=True)
    print('# nc nr n_exact n_high cutoff pmax exact k plus2 plus6 minus2 minus6 even2 even6',flush=True)
    for case in cases:
        print(' '.join(f'{v:.12g}' for v in evaluate(*case)),flush=True)
if __name__ == '__main__':
    main()
