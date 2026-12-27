#!/usr/bin/env python3
"""Two fixed-prior tail-vs-sinusoid examples for the real D400 mode.

Only the uniform amplitude integral is analytic. Integrate the remaining
parameters by quadrature, with a separate fit for the likelihood ratio.
"""
import json
import math
import os
import numpy as np
from scipy.optimize import minimize
from scipy.special import log_ndtr, logsumexp

import analyze_measurability as am


def marginal(dd, dw, ww, amax):
    """log mean L over [0,amax] from whitened dot products."""
    s = np.sqrt(ww)
    lo = -dw/s
    hi = lo+amax*s
    # Reflect in the positive tail, and subtract in the log domain.
    upper = log_ndtr(np.where(lo>0.,-lo,hi))
    lower = log_ndtr(np.where(lo>0.,-hi,lo))
    logprob = upper+np.log(-np.expm1(lower-upper))
    return (-.5*(dd-dw**2/ww) + .5*np.log(2*np.pi) - np.log(s*amax)+logprob)


def integral(g,x,y):
    top = np.max(g)
    value = np.trapezoid(np.trapezoid(np.exp(g-top),x,axis=1),y)
    return top + np.log(value/((x[-1]-x[0])*(y[-1]-y[0])))


def free_sinusoid(W,dt,data,ref,k=160,phases=128):
    """M1. Uniform omega, log tau and phase. Resolve omega near zero.

    A phase integral is included even at omega=0. Fixed phase at this
    endpoint would change its trapezoidal weight on a finite grid.
    """
    omega = .1*np.linspace(0.,1.,k+1)**2
    lt = np.linspace(math.log(10.),math.log(4000.),k+1)
    phase = (np.arange(phases)+.5)*(2*np.pi/phases)
    cp,sp = np.cos(phase),np.sin(phase)
    full,half = np.empty((k+1,k+1)),np.empty((k+1,k+1))
    dd = data@data
    c0 = ref*np.cos(np.outer(dt,omega))
    s0 = -ref*np.sin(np.outer(dt,omega))
    candidates = []
    for j,logtau in enumerate(lt):
        env = np.exp(-dt[:,None]/math.exp(logtau))
        C = W@(env*c0)
        S = W@(env*s0)
        dw = (data@C)[:,None]*cp+(data@S)[:,None]*sp
        ww = ((C*C).sum(axis=0)[:,None]*cp**2 + (S*S).sum(axis=0)[:,None]*sp**2
              +2*(C*S).sum(axis=0)[:,None]*cp*sp)
        m = marginal(dd,dw,ww,40.)
        full[j] = logsumexp(m,axis=1)-np.log(phases)
        # Alternative phase quadrature at half the density, same period.
        half[j] = logsumexp(m[:,::2],axis=1)-np.log(phases//2)
        a = np.clip(dw/ww,0.,40.)
        fit = (2*dw-a*ww)*a
        i,b = np.unravel_index(np.argmax(fit),fit.shape)
        candidates.append((fit[i,b],omega[i],logtau,phase[b]))

    def loss(x):
        w,logtau,ph = x
        if not (0.<=w<=.1 and lt[0]<=logtau<=lt[-1]):
            return 1.e100
        v = W@(ref*np.exp(-dt/math.exp(logtau))*np.cos(w*dt+ph))
        a = np.clip(data@v/max(v@v,1.e-200),0.,40.)
        r = data-a*v
        return .5*r@r

    opts = []
    for _,w,l,p in sorted(candidates,reverse=True)[:5]:
        sol = minimize(loss,[w,l,p],method='Nelder-Mead',
                       options={'maxiter':900,'xatol':1.e-9,'fatol':1.e-11})
        opts.append(sol)
    best = min(opts,key=lambda s:s.fun)
    return dict(logZ=integral(full,omega,lt),
                logZ_grid_half=integral(full[::2,::2],omega[::2],lt[::2]),
                logZ_phase_half=integral(half,omega,lt),loss=float(best.fun),
                omega=float(best.x[0]),tau=math.exp(best.x[1]),
                phase=float(best.x[2]%(2*np.pi)))


def benchmark(det,M,DL,tp,n=360):
    tc = tp['t_cross']
    t,L = am.record(det,M,tc,900.,n,dense=True)
    ref = am.strain_scale(M,DL,mode='20')*tp['A200']
    # For the real head-on signal the sign of the tail is known here.
    base = (t+tp['c_t'])/(200.+tp['c_t'])
    sign = math.cos(tp['phi_t'])
    data = L.whiten(sign*ref*base**tp['p_t'])
    dd = data@data
    p = np.linspace(-7.,-.5,1301)
    templates = L.W@(sign*ref*base[:,None]**p)
    g = marginal(dd,data@templates,(templates**2).sum(axis=0),10.)
    peak = np.max(g)
    pp = np.exp(g-peak)
    Z = np.trapezoid(pp,p)
    logZ = peak+math.log(Z/6.5)
    logZ_half = peak+math.log(np.trapezoid(pp[::2],p[::2])/6.5)
    pmean = np.trapezoid(p*pp,p)/Z
    psig = math.sqrt(np.trapezoid((p-pmean)**2*pp,p)/Z)
    ds = free_sinusoid(L.W,t-tc,data,ref)
    fi = am.fisher_tail_only(L,t,ref,tp['c_t'],tp['p_t'])
    return dict(detector=det.name,M_det=M,DL_mpc=DL,t_start_M=tc,t_end_M=900.,N=n,
                rho_window=math.sqrt(dd),lnB_tail_noise=logZ+.5*dd,
                lnB_tail_noise_half=logZ_half+.5*dd,
                lnB_tail_freeDS=logZ-ds['logZ'],
                lnB_tail_freeDS_grid_half=logZ_half-ds['logZ_grid_half'],
                lnB_tail_freeDS_phase_half=logZ-ds['logZ_phase_half'],
                dLL_tail_vs_freeDS=ds['loss'],
                best_DS={k:ds[k] for k in ('omega','tau','phase')},
                post_p_mean=pmean,post_p_std=psig,fisher_p_std=fi['sig_p'])


def main():
    dets = am.make_detectors()
    tp = am.extract_clean_tail(*am.load_wf('rad_D400_l2m0'),True)
    out = {}
    for dn,M,DL in [('ET-D-tri',100.,.5),('LISA',1.e6,20.)]:
        out[dn] = benchmark(dets[dn],M,DL,tp)
        print(dn,out[dn],flush=True)
    am.save('exact_bayesian_evidence',out)


if __name__=='__main__':
    main()
