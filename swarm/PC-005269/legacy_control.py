"""Isolate absorption in the posted H21 illustration.

Use only for the historical comparison in Section 5.2. This keeps the
old transverse scalar detector, ad hoc powers and spin normalization so
that the old lossless numbers can be reproduced. The main run uses the
different source and on-axis vector detection specified in Section 6.2.
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'

import json
from pathlib import Path
import numpy as np
import absorption as ab
import three_color_and_capillary as tune
from maxwell_3d import integrate_slices


def posted_sources(Nz, p, T):
    """Fourier transform of the two posted envelopes on the posted 64² mesh."""
    match = tune.three_color_match(p,T)
    eta, alpha = match['eta'], match['alpha3_mrad']*1e-3
    k = tune.ks(21,p,T,eta)
    z = np.linspace(-.01,.01,Nz)
    w = 300e-6
    x = np.linspace(-3*w,3*w,64,endpoint=False)
    X,Y = np.meshgrid(x,x,indexing='ij')
    r_sq = X**2+Y**2
    dk = 2*np.pi*np.fft.fftfreq(len(x),x[1]-x[0])
    kt2 = dk[:,None]**2+dk[None,:]**2
    R = np.pi*w**2/ab.WAVELENGTH
    cs, ss = np.cos(alpha), np.sin(alpha)
    A = np.empty((Nz,len(x),len(x),2),complex)

    def gaussian(radius_sq,j,t):
        zr = j*R
        wz = w*np.hypot(1,t/zr)
        phase = k[j]*radius_sq*t/(2*(t*t+zr*zr)) - np.arctan(t/zr)
        return w/wz*np.exp(-radius_sq/wz**2+1j*phase)
    for i,t in enumerate(z):
        g1,g4 = gaussian(r_sq,1,t),gaussian(r_sq,4,t)
        gp = gaussian(X**2+(Y*cs-t*ss)**2,3,t)
        gm = gaussian(X**2+(Y*cs+t*ss)**2,3,t)
        # These exponents and the factor 2 reproduce the posted toy model.
        env_a = abs(g1)**3*g1*gp*gm*cs**2*np.exp(1j*match['dk_A']*t)
        env_c = (.05*(1+.3j)*abs(g1)**3*g1**2*g4*(abs(gp)**2+abs(gm)**2)
                 * 2*ss*np.exp(1j*match['dk_B']*t))
        A[i,...,0] = np.fft.fft2(env_a)
        A[i,...,1] = np.fft.fft2(env_c)
    return z,A*(x[1]-x[0])**2,kt2,dk[1]**2,k[21],match


def comparison(p, T, nz, historical_weights=False):
    z,src,kt2,weight,kq,match = posted_sources(nz,p,T)
    ids = (nz-1)*np.arange(1,5)//4
    out = dict(p_bar=p,T_K=T,eta=match['eta'],alpha3_mrad=match['alpha3_mrad'],
               formal_only=p>ab.psat_bar(T),grid=[64,64,nz],L_mm=[5,10,15,20],losses=[])

    def sample(E):
        delta = 4*weight*np.sum((np.conj(E[...,0])*E[...,1]).real,axis=(1,2))
        return dict(dI=delta.tolist(),ratio_to_5mm=(delta/delta[0]).tolist())

    if historical_weights:
        # Old cumulative trapezoid used a full weight at the moving endpoint
        # for every intermediate length, and a half weight at the final one.
        w = np.full(nz,z[1]-z[0])
        w[[0,-1]] *= .5
        phase = np.exp(1j*z[:,None,None]*(kq-np.sqrt(kq**2-kt2)))
        E = np.cumsum(src*(w[:,None,None]*phase)[...,None],axis=0)
        out['as_posted_lossless'] = sample(E[ids])
        del E

    for sigma in (0.,20.,100.,ab.proxy_Mb(21)):
        mu = ab.mu(p,T,match['eta'],sigma)
        # Preserve the posted angular weights and source. Only the axial
        # quadrature and the imaginary part of the output wave number change.
        D = 1j*(kq-np.sqrt((kq+0.5j*mu)**2-kt2))
        E = integrate_slices(z,src,D[...,None])
        out['losses'].append(dict(sigma_Mb=sigma,mu_per_m=mu,**sample(E[ids])))
        del E
    return out


if __name__=='__main__':
    result = dict(
        note='Posted scalar H21 illustration only. Formal cases exceed vapour saturation.',
        formal_coarse=comparison(ab.FORMAL_BAR,ab.FORMAL_K,81,True),
        formal_fine=comparison(ab.FORMAL_BAR,ab.FORMAL_K,321),
        main_coarse=comparison(ab.P_BAR,ab.T_K,81),
        main_fine=comparison(ab.P_BAR,ab.T_K,321))
    for case,r in list(result.items())[1:]:
        if 'as_posted_lossless' in r:
            print('Posted weights',np.round(r['as_posted_lossless']['ratio_to_5mm'],5))
        for loss in r['losses']:
            print(case,loss['sigma_Mb'],np.round(loss['ratio_to_5mm'],5))
    dest = Path(__file__).resolve().with_name('legacy_control.json')
    dest.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
