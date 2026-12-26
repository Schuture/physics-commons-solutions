#!/usr/bin/env python3
"""Independent checks on the small skew-cell model and a short --strain run."""
import argparse
import itertools
import re
from pathlib import Path

import numpy as np

from harmonic_check import make_model, rot_vec, TET, KE_COUL_K
from structure import check_ideal
from summarize_all import analyze, read, close, require


def skew_energy():
    """Slow sum over a box of translations, without image centering or a list."""
    h = np.array([[5.83, 0., 0.], [.25, 5.79, 0.], [-.4, .55, 5.92]])
    pos = np.array([[0,0,0], [0,1,1], [1,0,1], [1,1,0]]) @ h * .5
    q = [[1,0,0,0], [.8,0,.6,0], [.5,.5,.5,.5], [.6,0,0,.8]]
    sites = np.array([np.vstack(([0,0,0], rot_vec(u, TET))) for u in q])
    sigma, eps, charge, rc = make_model(.06)
    types = [0,1,1,1,1]
    s = sigma[np.ix_(types, types)]
    e = eps[np.ix_(types, types)]
    coul = KE_COUL_K*np.outer(charge[types], charge[types])
    # For these positions fractional differences are <= 1/2, so no shift
    # outside this finite box can enter the spherical molecular cutoff.
    require(rc*np.linalg.norm(np.linalg.inv(h), axis=0).max()+.5 < 4., 'extend image box')
    translations = np.array(list(itertools.product(range(-4,5), repeat=3))) @ h
    total = 0.
    for i, x in enumerate(pos):
        for j, y in enumerate(pos):
            d = y-x+translations
            dist = np.linalg.norm(d, axis=1)
            d = d[(dist > 0) & (dist < rc)]
            r = np.linalg.norm(d[:,None,None,:] + sites[j][None,None,:,:] -
                               sites[i][None,:,None,:], axis=-1)
            total += np.sum(4*e*((s/r)**12 - (s/r)**6) + coul/r)
    rho = len(pos)/np.linalg.det(h)
    tail = 8*np.pi*rho*np.sum(e * (s**12/(9*rc**9) - s**6/(3*rc**3)))
    return total/(2*len(pos)) + tail


def verify(log, smoke=None):
    text = log.read_text()
    require('TOTAL FAILS = 0' in text and '=== TEST 7:' in text, 'missing test or failure')
    skew = float(re.search(r'Skew reference U/N including tail = ([-.0-9]+)', text)[1])
    independent = skew_energy()
    close(skew, independent, 1.e-8)
    print(f'Skew U/N (C++, independent NumPy) = {skew:.11f}, {independent:.11f} K')
    print(f'Absolute difference {abs(skew-independent):.3e} K per molecule')
    check_ideal()
    if smoke is not None:
        d = read(smoke)
        r = analyze(d, 'q_r5')
        require(d['strain'] == 1 and sum(d['prod_shape_acc']) > 0, 'no shape moves')
        require(r['rms_nonaffine_A'] > 1e-5, 'untouched fractional coordinates')
        require(d['P'] >= 2 and d['N'] == 36, 'incorrect smoke input')
        print('PASS, nonisotropic TI geometry, molecular centers and block integration')
        # Negative controls. Check that the former behavior would fail this test.
        for mode in ['shape', 'centers']:
            fake = d.copy()
            h0 = np.array(d['input_cell'])
            if mode == 'shape':
                scale = np.cbrt(d['V_pm']*d['N']/np.linalg.det(h0))
                fake['ti_cell'] = (scale*h0).tolist()
            else:
                fake['ti_centers'] = (np.array(d['input_centers']) @
                                     np.linalg.solve(h0, d['ti_cell'])).tolist()
            try:
                analyze(fake, 'q_r5')
            except AssertionError:
                print(f'PASS, rejected input {mode} substituted at TI')
            else:
                raise ValueError(f'failed to detect reverted {mode}')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('log', type=Path, nargs='?', default=Path(__file__).parent/'runs/test_limits.log')
    p.add_argument('smoke', type=Path, nargs='?')
    args = p.parse_args()
    verify(args.log, args.smoke)
