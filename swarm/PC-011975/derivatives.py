"""Fast waveform values and tangents for the convergence reruns.

This is a rearrangement of the demodulated (2,2)+(3,3) kernel in lisa_model.
We difference its *coefficients* and 256-point transfer functions, then use
the chain rule on the full frequency grid. No likelihood bins are discarded.
The original waveform kernel is used for injections and for independent
checks. Only the three deviations used by B and C are supported here.
"""
from functools import lru_cache
import math
import numpy as np
from numba import njit
import lisa_model as lm


@lru_cache(maxsize=12)
def _grid(lo, hi, n, nk):
    f = np.linspace(lo, hi, n)
    knots = np.geomspace(lo, hi, nk)
    knots[0], knots[-1] = lo, hi
    k = np.clip(np.searchsorted(knots, f) - 1, 0, nk-2)
    weight = (f - knots[k]) / (knots[k+1]-knots[k])
    # Power basis for TaylorF2 at f and 2f/3 with u=(f / mHz)^(1/3).
    def basis(freq):
        u = np.cbrt(freq * 1000)
        return np.stack([u**-5, u**-3, u**-2, 1/u, np.ones(n), np.log(u),
                         u, u*np.log(u), u**2, u**-7, u**-5, u**-3,
                         u**-3.5, u**-1.5, u**-2.5], axis=1)
    return knots, k, weight, basis(f), basis((2/3)*f)


@njit(cache=True)
def _features(knots, p, key, dev):
    """First 12 features multiply the phase basis. Others set transition,
    frequency, amplitude and phase of the ringdown and the inspiral scale."""
    a, b, c = (dev if key == 1 else 0.), (dev if key == 2 else 0.), (dev if key == 3 else 0.)
    (M, eta, delta, ch, piM, fm, fm3, q, q0, q3, d, d0, w, w0, p0, p2, p3, p4, p5,
     p6, p6l, p7, psim, dpsi, lor, lor3, amp, am, has_ppe, do_33, si, ip, ix, den3
     ) = lm._demod_coefficients(p[0], p[1], p[2], p[3], p[6], p[7], a, b, 0., c, 0., True)
    v = (.001*piM)**(1/3)
    L = 3/(128*eta)
    scale = amp*.001**(-7/6)
    coef = np.array((
        L*p0/v**5, L*p2/v**3, L*p3/v**2, L*p4/v, L*p5*(1+math.log(v/.2)), L*p5,
        L*v*(p6+p6l*math.log(4*v)), L*v*p6l, L*p7*v*v, L*a/v**7, L*b/v**5, 0.,
        scale, scale*.15*v*v, scale*.85*delta*v*si if do_33 else 0.,
        fm, q, q0, q3, d, .85*am, d/den3,
        psim-dpsi*fm-2*lor, 1.5*(psim-dpsi*fm)-2*lor3, dpsi
    ))
    return coef, M, eta, ch


@njit(cache=True)
def _geometry(knots, p, features):
    coeff, M, eta, chi = features
    ap, ax, ep, ex, tp, tx, kr = lm._demod_geometry(
        knots, M, eta, chi, p[4], coeff[15], p[8], p[9], p[10])
    ip, ix = .5*(1+p[7]**2), -1j*p[7]
    g = np.empty((len(knots), 3), np.complex128)
    for i in range(len(knots)):
        g[i, 0] = ip*ap[i] + ix*ax[i]
        g[i, 1] = ip*ep[i] + ix*ex[i]
        g[i, 2] = ip*tp[i] + ix*tx[i]
    return g, kr / lm.C_LIGHT


@njit(cache=True)
def _partials(knots, p, key, dev, step, jac):
    feat = _features(knots, p, key, dev)
    coef = feat[0]
    g, delay = _geometry(knots, p, feat)
    # Intrinsic parameters 0..3 and optional deviation at index 11.
    m = (11 + (key != 0)) if jac else 0
    dc = np.zeros((m, len(coef)))
    dg = np.zeros((len(knots), m, 3), np.complex128)
    dt = np.zeros((len(knots), m))
    for j in range(m):
        if j == 5 or j == 6:   # analytic phase and log distance derivatives
            continue
        a, b = p.copy(), p.copy()
        va, vb = dev, dev
        h = step[j]
        if j == 11:
            va += h
            vb -= h
        else:
            a[j] += h
            b[j] -= h
        fa, fb = _features(knots, a, key, va), _features(knots, b, key, vb)
        dc[j] = (fa[0] - fb[0])/(2*h)
        if j < 11:
            ga, ta = _geometry(knots, a, fa)
            gb, tb = _geometry(knots, b, fb)
            dg[:, j, :] = (ga - gb)/(2*h)
            dt[:, j] = (ta - tb)/(2*h)
            if j == 4:
                dt[:, j] += 1.0
    return coef, dc, g, dg, delay, dt


@njit(cache=True, inline="always")
def _pn(coef, basis, i, j1, j2):
    v = 0.
    for j in range(j1, j2):
        v += coef[j]*basis[i, j]
    return v


@njit(cache=True)
def _kernel(f, p, key, dev, step, grid, jac):
    knots, indices, frac, b, b3 = grid
    c, dc, g, dg, delay, dt = _partials(knots, p, key, dev, step, jac)
    fm, q, q0, q3, d, ar, ar3, y, y3, slope = c[15:]
    w = 1.65*d
    m = dc.shape[0]
    h = np.empty((3, len(f)), np.complex128)
    J = np.empty((m, 3, len(f)), np.complex128)
    for i, x in enumerate(f):
        k, a = indices[i], frac[i]
        u = 1. - a
        phase = 2*math.pi*x*(p[4] + u*delay[k] + a*delay[k+1]) - math.pi/4
        # Tapers for beyond-GR phase, ringdown phase, and 22 amplitude
        r = x/fm
        r3 = r*(2/3)
        ia = .5*(1-math.tanh((r-.9)/.15))
        ib = .5*(1-math.tanh((r3-.9)/.15))
        wa = .5*(1+math.tanh((r-1)/.12))
        wb = .5*(1+math.tanh((r3-1)/.12))
        wt = .5*(1+math.tanh((x/q0-.88)/.16))
        va = _pn(c,b,i,9,12)
        vb = _pn(c,b3,i,9,12)
        pa = _pn(c,b,i,0,9) + va*ia
        pb = 1.5*(_pn(c,b3,i,0,9) + vb*ib)
        t = (x-q)/d
        t3 = (x-q3)/d
        ya = y + slope*x + 2*math.atan(t)
        yb = y3 + slope*x + 2*math.atan(t3)
        pha = (1-wa)*pa + wa*ya + phase - p[5]
        phb = (1-wb)*pb + wb*yb + phase - 1.5*p[5]
        ca = complex(math.cos(pha), -math.sin(pha))
        cb = complex(math.cos(phb), -math.sin(phb))
        l = (x-q)/w
        lor = math.exp(-.55*max(l,0.))/(1+l*l)
        a0 = c[12]*b[i,12] + c[13]*b[i,13]
        a1 = ar*lor
        g3 = (r3-.9)/.3
        gauss = .5*math.exp(-g3*g3)
        fac3 = 1. / ((x-q3)**2+d*d)
        b1 = ar3*fac3
        b0 = (1-wb)*(1+gauss)+wb*b1
        ha = ((1-wt)*a0 + wt*a1)*ca
        hb = (c[14]*b3[i,14]*b0)*cb
        val = ha+hb
        for s in range(3):
            h[s,i] = (u*g[k,s]+a*g[k+1,s])*val
        for j in range(m):
            dv = 0j
            if j < 4 or j == 11:
                v = dc[j]
                dr = -r*v[15]/fm
                dr3 = dr*(2/3)
                dia = -2*ia*(1-ia)*dr/.15
                dib = -2*ib*(1-ib)*dr3/.15
                dwa = 2*wa*(1-wa)*dr/.12
                dwb = 2*wb*(1-wb)*dr3/.12
                dwt = -2*wt*(1-wt)*(x/q0)*v[17]/(.16*q0)
                dpa = _pn(v,b,i,0,9) + _pn(v,b,i,9,12)*ia + va*dia
                dpb = 1.5*(_pn(v,b3,i,0,9) + _pn(v,b3,i,9,12)*ib + vb*dib)
                dta = -(v[16]+t*v[19])/d
                dtb = -(v[18]+t3*v[19])/d
                dya = v[22] + v[24]*x + 2*dta/(1+t*t)
                dyb = v[23] + v[24]*x + 2*dtb/(1+t3*t3)
                dpha = (1-wa)*dpa + wa*dya + dwa*(ya-pa)
                dphb = (1-wb)*dpb + wb*dyb + dwb*(yb-pb)
                da0 = v[12]*b[i,12]+v[13]*b[i,13]
                da1 = v[20]*lor - a1*(2*l/(1+l*l) + (.55 if l > 0 else 0.))*dta/1.65
                da = (1-wt)*da0 + wt*da1 + dwt*(a1-a0)
                db1 = fac3*(v[21]+2*b1*((x-q3)*v[18]-d*v[19]))
                db0 = (1-wb)*(-2*gauss*g3*dr3/.3) + wb*db1 + dwb*(b1-1-gauss)
                db = b3[i,14]*(v[14]*b0 + c[14]*db0)
                dv = da*ca - 1j*dpha*ha + db*cb - 1j*dphb*hb
            elif j == 5:
                dv = 1j*(ha+1.5*hb)
            elif j == 6:
                dv = -val
            elif j == 7:
                dv = -p[7]/(1-p[7]**2)*hb
            dv -= 2j*math.pi*x*(u*dt[k,j]+a*dt[k+1,j])*val
            for s in range(3):
                J[j,s,i] = ((u*g[k,s]+a*g[k+1,s])*dv
                            + (u*dg[k,j,s]+a*dg[k+1,j,s])*val)
    return h, J


def evaluate(freqs, p, key=None, deviation=0., jac=True, step_scale=1.):
    """Return h and rows of partial h, GR first then optional deviation.
    Requires the uniform grids of experiments B and C and non-extremal eta.
    """
    index = {None: 0, "dphi_m2": 1, "dphi_0": 2, "df_220": 3}[key]
    grid = _grid(float(freqs[0]), float(freqs[-1]), len(freqs), 256)
    steps = np.array([2e-6, 4e-6, 4e-6, 4e-6, .02, 1e-5, 1e-5, 1e-5,
                      1e-5, 1e-5, 1e-5, 1e-6]) * step_scale
    return _kernel(freqs, p, index, float(deviation), steps, grid, jac)
