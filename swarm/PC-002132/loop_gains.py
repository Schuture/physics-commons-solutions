#!/usr/bin/env python3
"""Compute the actual parameter-matched signed MF crossing for every survey row."""
import json
import numpy as np

from exact_theory import brunel_linear_stability
from run_experiments import map_configs
from window_audit import DATA, write_csv


def cases():
    for i, (_, _, ce, g, eta, j, d, *_) in enumerate(map_configs(), start=1):
        yield str(i), ce, g, eta, j, d
    yield 'g6_075', 400, 6., .75, .4, 1.8
    yield 'g5_075', 400, 5., .75, .4, 1.8


def old_gains():
    # Use all of (CE,g,eta,J,D) as the key. E.g. the second fast-drive
    # canonical row in the survey actually has D=1.8, not D=1.5.
    th = json.loads((DATA/'theory_hopf.json').read_text())
    lookup = {}
    for grid, ce, j, d in [('hopf_c1000_D15',1000,.1,1.5),
                           ('hopf_c400_D18',400,.2,1.8)]:
        for r in th[grid]:
            lookup[ce, r['g'], r['eta'], j, d] = r['max_re']
    for r in th['fixed_eps_drift']:
        lookup[r['CE'], 5., .9, .2, 1.8] = r['max_re']
    return lookup


def compute():
    old = old_gains()
    rows = []
    for tag, ce, g, eta, j, d in cases():
        kw = dict(g=g, eta=eta, C_E=ce, J=j, D=d/1000.)
        a = brunel_linear_stability(**kw)
        b = brunel_linear_stability(**kw, refine=2)
        G, H = a['max_re'], b['max_re']
        assert np.isfinite(G) and np.isfinite(H)
        key = (ce, g, eta, j, d)
        if key in old:
            assert abs(G-old[key]) < 1e-8, (key, G, old[key])
        row = dict(id=tag, CE=ce, g=g, eta=eta, J=j, D_ms=d, nu0_Hz=a['nu0'],
                   gain=G, crossing_Hz=a['f_crit'], gain_refined=H,
                   crossing_refined_Hz=b['f_crit'], above_one=int(G>1),
                   also_in_theory_hopf=int(key in old), dc_fd=a['L0_fd'],
                   dc_fp=a['L0_fp'], density_norm=a['norm_chk'])
        rows.append(row)
        print(f'{tag:>7}  {G:9.5f}  {H:9.5f}  {a["f_crit"]:6.1f} Hz', flush=True)
    write_csv('loop_gains.csv', rows)
    print('Matched archived gains', sum(r['also_in_theory_hopf'] for r in rows))
    print('Largest grid change', max(abs(r['gain']-r['gain_refined']) for r in rows))
    print('Side changes', [r['id'] for r in rows if r['above_one'] != int(r['gain_refined']>1)])
    return rows


if __name__ == '__main__':
    compute()
