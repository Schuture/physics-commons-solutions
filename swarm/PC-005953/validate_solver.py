"""Check the symmetry-line implementation against the original orbital solver.

The short uniform intervals here are for independent spot checks. The main
scans use the full -0.40 to +0.80 eV interval. Run with --simulate to refresh
the orbital results. Without that flag, use the bundled reference spectra.
"""
import argparse
import json

import numpy as np

from analysis_revision import dump, fit, load, weights
from line_sbe import reference, batched, setting
from run_suite12 import fit_eg_phase


def examples():
    # All three reviewer examples, a weak low-field pass, and an ablation.
    for lam, phi, field, eg, v, dx, times in [
        (1030, 0, .009, 7.8, 1.9, 10, [2., 1.8, 2.2]),
        (1600, 45, .007, 7.8, 1.9, 8, [2.]),
        (1300, 45, .008, 7.8, 1.9, 8, [2.]),
        (1030, 45, .007, 7.8, 1.9, 4, [2.]),
        (1800, 0, .016, 10.5, 2.6, 8, [2.])]:
        r = setting(lam, phi, field, eg, v)
        grid = np.arange(-dx, dx+1)/100
        yield r, grid, times


def save_original():
    refs = []
    for r, grid, times in examples():
        print('Orbital solver', r, flush=True)
        p, obs = reference(r, np.tile(grid,len(times)), np.repeat(times,len(grid)))
        refs.append(dict(point=r, grid=grid.tolist(), template_fs=times, pop=p, spectra=obs.tolist()))
    dump('orbital_examples', refs)


def compare():
    out = []
    refs = load('orbital_examples')
    assert len(refs) == len(list(examples()))
    for (r, grid, times), ref in zip(examples(), refs):
        assert r==ref['point'] and grid.tolist()==ref['grid'] and times==ref['template_fs']
        p0, original = ref['pop'], np.array(ref['spectra'])
        p1, batch = batched(r, np.tile(grid,len(times)), np.repeat(times,len(grid)))
        assert np.array_equal(batch[:,:,0], original[:,:,0])
        amplitude = np.abs(batch[:,:,1:3]-original[:,:,1:3])
        rel = amplitude / original[:,:,1:3].max(axis=1,keepdims=True)
        # Both solvers must agree on every retained harmonic used in a fit.
        mask = np.array([weights(tab)[0] for tab in original])
        assert np.array_equal(mask, np.array([weights(tab)[0] for tab in batch]))
        mask[3:] |= mask[:3].any(axis=0)
        mask[3:] |= mask[3+len(grid)//2]
        phase = np.abs(np.angle(np.exp(1j*(batch[:,:,3]-original[:,:,3]))))
        assert abs(p0-p1)<1.e-9 and rel.max()<1.e-7 and phase[mask].max()<1.e-6
        fits = []
        for j, tt in enumerate(times):
            sl = slice(3+j*len(grid),3+(j+1)*len(grid))
            di = 0 if j==0 else 3+len(grid)//2
            # This call uses the original Python fitter, including its own
            # Fisher difference and independent phase/weight calculations.
            orig = fit_eg_phase(original[di], r['eg0_ev']+grid, original[sl], eg0_ref=r['eg0_ev'])
            new = fit(batch[di], batch[sl,:,3], grid)
            assert orig['resolved'] and not orig['hit_edge']
            assert abs(orig['P']-r['eg0_ev']-new['dP']) < 1.e-7
            assert abs(orig['sigma_F0']-new['sigma']) < 1.e-7
            fits.append(dict(data='full' if j==0 else 'undressed', template_fs=tt,
                             dP_eV=orig['P']-r['eg0_ev'], sigma_eV=orig['sigma_F0'],
                             n=orig['n_harm'], z=abs(orig['P']-r['eg0_ev'])/orig['sigma_F0']))
        out.append(dict(point=r, delta_pop=abs(p0-p1),
                        max_amplitude_difference_over_peak=float(rel.max()),
                        max_phase_difference_rad=float(phase[mask].max()), fits=fits))
        print(r['lam_nm'], r['phi_deg'], r['F0'], f"max dPhi {phase[mask].max():.3g}", fits)
    dump('solver_comparison',out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--simulate', action='store_true', help='regenerate original C data')
    args = ap.parse_args()
    if args.simulate:
        save_original()
    compare()
