"""Independent Cartesian integration at the benchmark, using the old q table.

This calculation shares the WW/CSS spectrum with scan_eic_windows.py. It
does not use the polar projection, analytic cut angles or truncated Gaussian
formula of integrate_imbalance.py. It tests precisely the change of measure
and angular cuts in the revision. Run after integrate_imbalance.py.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from cgc_core import (CiBKDipole, build_sudakov_interp, compute_qt_spectrum,
                      precompute_ogata)


BASE = Path(__file__).resolve().parent
P, LOW, HIGH = 4., 3., 5.
QMIN, QMAX = .02, 3.4
WINDOW = .3*math.pi


def rectangle_rule(order):
    """Integrate one quadrant. P is parallel to the positive horizontal axis."""
    x, w = roots_legendre(order)
    t, w = (1+x)/2, w/2
    # q=(u,v). The allowed region is the intersection of the q annulus
    # with the p1<=HIGH disk, outside the excluded p2<LOW disk.
    cross = (4*HIGH**2-4*P**2-QMAX**2)/(4*P)
    end = 2*(HIGH-P)
    nodes = []
    for a, b in [(0., QMIN), (QMIN, cross), (cross, end)]:
        u = a+(b-a)*t[:, None]
        v_low = np.sqrt(np.maximum.reduce([np.zeros_like(u), QMIN**2-u**2,
                                            4*LOW**2-(2*P-u)**2]))
        v_high = np.sqrt(np.minimum(QMAX**2-u**2, 4*HIGH**2-(2*P+u)**2))
        v = v_low+(v_high-v_low)*t
        weight = 4*(b-a)*(v_high-v_low)*w[:, None]*w
        k1x, k2x, ky = P+u/2, -P+u/2, v/2
        q = np.hypot(u, v)
        if (np.max(np.hypot(k1x, ky)) > HIGH or np.min(np.hypot(k2x, ky)) < LOW
                or np.min(q) < QMIN or np.max(q) > QMAX):
            raise ArithmeticError('A Cartesian node violates the cuts')
        angle = math.pi-(np.arctan2(ky, k2x)-np.arctan2(ky, k1x))
        nodes.append((q, (u*u-v*v)/(q*q), angle, weight))
    return tuple(np.concatenate([p[j].ravel() for p in nodes]) for j in range(4))


def detector(angle, sigma):
    if not sigma:
        return np.ones_like(angle), angle**2  # qmax guarantees angle < WINDOW
    # Resolve the angular smearing directly by numerical integration in
    # Gaussian standard deviations. Tails beyond nine sigma are negligible.
    x, w = roots_legendre(48)
    low = np.maximum(-9., (-WINDOW-angle)/sigma)
    high = np.minimum(9., (WINDOW-angle)/sigma)
    size = (high-low)/2
    zeroth, second = np.zeros_like(angle), np.zeros_like(angle)
    for t, weight in zip(x, w):
        z = low + (1+t)*size
        density = size*weight*np.exp(-z*z/2)/math.sqrt(2*math.pi)
        zeroth += density
        second += density*(angle+z*sigma)**2
    return zeroth, second


def benchmark_spectra():
    dip = CiBKDipole()
    qtab = np.geomspace(.02, 8.4, 150)
    k0, w0 = precompute_ogata(0, 600, .015)
    k2, w2 = precompute_ogata(2, 600, .015)
    xg, xb = 68/(.85*90**2), 4/(.85*90**2)
    targets = [dip.build_ww_interpolator(xg, c_nuc=c) for c in (1., 2.67)]
    models = {}
    for ch, options in [('dijet_R04', dict(mode='dijet', R_jet=.4, g_Lambda=.10)),
                        ('dihadron', dict(mode='dihadron', zeta_pair=(.60, .50), pT_frag_sq=.18))]:
        sud = build_sudakov_interp(P, .25, b_max=1.5, g2_np=.84, **options)
        models[ch] = [compute_qt_spectrum(ww, sud, qtab, k0, w0, k2, w2,
                                          90., 4., xb, P, mode=options['mode'])
                      for ww in targets]
    return models


def main():
    ref = json.loads((BASE/'imbalance_results.json').read_text())
    polar = ref['convergence']['rules']['original_ogata']['channels']
    models = benchmark_spectra()
    rows = []
    for n in (48, 96, 192):
        q, c2, angle, weights = rectangle_rule(n)
        if max(angle) >= WINDOW:
            raise ArithmeticError('Unexpected angular range')
        for key, targets in models.items():
            jet = key == 'dijet_R04'
            m0, m2 = detector(angle, .04 if jet else 0.)
            widths = []
            for spectrum in targets:
                yield_xy = np.interp(q, spectrum['q'], spectrum['dN0'])
                if jet:
                    yield_xy += 2*c2*np.interp(q, spectrum['q'], spectrum['dN2'])
                if np.any(yield_xy < 0):
                    raise ArithmeticError('Negative benchmark density')
                rate = weights*yield_xy
                widths.append(math.sqrt(np.sum(rate*m2)/np.sum(rate*m0)))
            p, au = widths
            comparison = polar[key]
            err = abs((au-p)-comparison['d_rms'])
            rows.append(dict(order=n, channel=key, ep_rms=p, eA_rms=au, d_rms=au-p,
                             abs_shift_difference_from_polar=err))
            print(f'{key:12s} n={n:3d}, shift={au-p:+.9f} rad, polar difference={err:.3g} rad')
            if n == 192 and max(err, abs(p-comparison['ep_rms']),
                                abs(au-comparison['eA_rms'])) > 2e-6:
                raise ArithmeticError('Cartesian and polar results disagree')
    out = dict(projection='Cartesian qx,qy, direct Gaussian quadrature, RMS in radians',
               spectrum='Original 150-point Ogata benchmark table, N=600, h=0.015',
               cuts_GeV=dict(P=P, p1_and_p2=[LOW, HIGH], q=[QMIN, QMAX]), results=rows)
    (BASE/'cartesian_results.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
