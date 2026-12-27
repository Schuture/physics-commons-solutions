"""Reproduce the near tie in the original BKT ranking and resolve the brackets.

Evaluates the disputed bulk input set directly from the tables, independently
of trajectories_results.json. Hold the production mu fixed when changing
the grid, and also test a re-matched bare n_c=0.56 at nk=40.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np

from datasets import get_bulk_trajectory
from dsb_solver import make_kgrid, mu_for_nc
from run_trajectories import _run_dsb_point, BULK_BISECTION

HERE = Path(__file__).resolve().parent
CASE = 'V_2txz|J_zh8|dz_dmft_static|U_zh|bs1'
OTHER = 'V_2txz|J_se_ve|dz_ch|U_zh|bs1'
GRID = [0., 15., 18., 22., 30., 40., 50., 60., 70., 80.]


def evaluate(nk, pressures, settings, mu_grid=24, *, case=CASE, compare_pressure=18):
    if case not in (CASE, OTHER):
        raise ValueError(case)
    _, exchange, filling, _, _ = case.split('|')
    kg = make_kgrid(nk)
    mu = mu_for_nc(make_kgrid(mu_grid), 0.56)
    tr = get_bulk_trajectory(np.array(pressures))
    points = []
    for i, p in enumerate(pressures):
        pt = _run_dsb_point(tr['t_x'][i], 2 * tr['V_tb'][i], tr[exchange][i],
                            tr['U_zh'][i], tr[filling][i], mu, kg, **settings)
        if not pt['ref_converged'] or pt['BKT_method_8'] != 'root':
            raise ArithmeticError(f"Inspect crossing at nk={nk}, P={p}, {pt}")
        subset = {k: pt[k] for k in ('T_pair_bracket_K', 'bs_eig_lo', 'bs_eig_hi',
                                      'T_pair_K', 'ref_error', 'unconverged_steps',
                                      'BKT_method_8', 'xi2_max_fs')}
        points.append({'P': p, **subset, 'T_BKT_K': pt['T_BKT_K']['8.0']})
    bkt = {r['P']: r['T_BKT_K'] for r in points}
    result = {'nk': nk, 'mu': mu, 'mu_grid': mu_grid, 'settings': settings, 'points': points,
              f'T_BKT_{compare_pressure}_minus_0_K': bkt[compare_pressure] - bkt[0.]}
    if pressures == GRID:
        result['BKT_argmax_GPa'] = max(bkt, key=bkt.get)
    print(nk, mu_grid, settings, {p: round(t, 4) for p, t in bkt.items()}, flush=True)
    return result


def other_switch():
    """Compare the other two pressure samples whose ranking switches."""
    old = dict(tol_rel=0.05, tol_abs=2e-4, bkt_xtol_fraction=1e-4, solver_tol=4e-6)
    primary = dict(**BULK_BISECTION, solver_tol=4e-6)
    fine = dict(tol_rel=1e-5, tol_abs=0., bkt_xtol_fraction=1e-7, solver_tol=4e-7)
    out = {'case': OTHER, 'pressures_GPa': [0., 70.]}
    for name, nk, settings in [('coarse_24', 24, old), ('refined_24', 24, primary),
                               ('tighter_24', 24, fine), ('refined_40', 40, primary)]:
        out[name] = evaluate(nk, out['pressures_GPa'], settings, case=OTHER, compare_pressure=70)
    return out


def main():
    old = dict(tol_rel=0.05, tol_abs=2e-4, bkt_xtol_fraction=1e-4, solver_tol=4e-6)
    primary = dict(**BULK_BISECTION, solver_tol=4e-6)
    floor = dict(old, tol_rel=1e-4)
    fine = dict(tol_rel=1e-5, tol_abs=0., bkt_xtol_fraction=1e-7, solver_tol=4e-7)
    # coarse_24 and pair_only_24 isolate the pairing bracket on the same
    # mesh, with the same inner tolerance and the original BKT root tolerance.
    data = {
        'case': CASE, 'gap_ratio': 8., 'bare_nc': 0.56,
        'coarse_24': evaluate(24, [0., 18.], old),
        'original_floor_24': evaluate(24, [0., 18.], floor),
        'original_floor_40': evaluate(40, [0., 18.], floor),
        'pair_only_24': evaluate(24, [0., 18.], dict(primary, bkt_xtol_fraction=1e-4)),
        'refined_24': evaluate(24, GRID, primary),
        'refined_40': evaluate(40, GRID, primary),
        'tighter_24': evaluate(24, [0., 15., 18.], fine),
        'tighter_40': evaluate(40, [0., 15., 18.], fine),
        'rematched_40': evaluate(40, [0., 15., 18.], primary, mu_grid=40),
        'other_switch': other_switch(),
    }
    (HERE / 'bulk_peak_checks.json').write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
