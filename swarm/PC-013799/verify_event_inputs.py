"""Cross-check the S0 and S1 inputs by deterministic integration and jackknife.

Run with python3 verify_event_inputs.py after the event simulation. No event
generator is run and no files are written. This deliberately uses the generator
CDF, rather than the additional hard factors/smearing of the analytic jet model.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from cgc_core import CiBKDipole, precompute_ogata
from pythia_fastjet_study import build_isr_ww_sudakov, build_q_cdf

P = 4.
QHI = .85*P
WINDOW = .3*math.pi


def project(q_grid, cdf, order=24):
    """Integrate the piecewise-uniform radial distribution actually sampled.

    np.interp on a linear inverse CDF makes the density in each q interval
    equal to its probability mass divided by its width. Keep all orientations.
    """
    u, w = roots_legendre(order)
    q = q_grid[:-1, None] + .5*(1+u)*np.diff(q_grid)[:, None]
    dq_pdf = np.diff(cdf)[:, None]*(w/2)
    theta = (math.pi/4)*(1+u)
    a = np.arctan2(P*q[:, :, None]*np.sin(theta), P*P-q[:, :, None]**2/4)
    if np.max(a) > WINDOW or np.any(dq_pdf < 0):
        raise ArithmeticError('Unexpected phase space or CDF')
    return math.sqrt(np.sum(dq_pdf*((a*a) @ (w/2))))


def replay(q_grid, cdf, n, seed):
    """Replay paired draws with a dot product and compute all leave-one-out RMSs."""
    rng = np.random.default_rng(seed)
    q = np.interp(rng.random(n), cdf, q_grid)
    delta = rng.uniform(0, 2*math.pi, n) - rng.uniform(0, 2*math.pi, n)
    avg = P*P+q*q/4
    perp = P*q*np.cos(delta)
    p1p2 = np.sqrt((avg+perp)*(avg-perp))
    a2 = np.arccos(np.clip((P*P-q*q/4)/p1p2, -1., 1.))**2
    if np.max(a2) > WINDOW**2:
        raise ArithmeticError('Unexpected out-of-window angle')
    return math.sqrt(a2.mean()), np.sqrt((a2.sum()-a2)/(n-1))


def main():
    events_path = Path(__file__).with_name('pythia_fastjet_results.json')
    events = {d['name']: d for d in json.loads(events_path.read_text())['scenarios']}
    dip = CiBKDipole()
    nodes, weights = precompute_ogata(0, 600, .015)
    for label in ('EIC90_S0_LO_parton', 'EIC90_S1_ISR_parton'):
        row = events[label]
        n = row['parameters']['n_events']
        sud = (build_isr_ww_sudakov(P, .25) if 'S1' in label
               else lambda b: np.ones_like(b))
        leave_one_out, widths = [], []
        for target, exponent in (('ep', 1.), ('eA', 2.67)):
            ww = dip.build_ww_interpolator(68/(.85*90**2), c_nuc=exponent)
            grid, cdf = build_q_cdf(ww, sud, nodes, weights, QHI)
            value = project(grid, cdf)
            if abs(value-project(grid, cdf, order=48)) > 1e-11:
                raise ArithmeticError('Angular quadrature failed to converge')
            widths.append(value)
            sample, omitted = replay(grid, cdf, n, row['seed'])
            if abs(sample-row[target]['parton_dphi']['sigma_rms']) > 1e-12:
                raise ArithmeticError('Input RMS differs on replay')
            leave_one_out.append(omitted)
        jk = math.sqrt(n-1)*np.std(leave_one_out[1]-leave_one_out[0])
        d = row['delta']['parton']
        if abs(jk/d['stat_err']-1) > .001:
            raise ArithmeticError('Paired jackknife and linearized SE disagree')
        predicted = widths[1]-widths[0]
        print(f'{label} (rad)   CDF {widths[0]:.9f} -> {widths[1]:.9f}   '
              f'delta {predicted:+.9f}   MC {d["d_rms"]:+.9f}   '
              f'jackknife {jk:.9f}   paired SE {d["stat_err"]:.9f}')


if __name__ == '__main__':
    main()
