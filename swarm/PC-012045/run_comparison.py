"""Targeted RISB comparisons for PC-012045.

All models use the submitted two-dimensional hopping convention. The three
one-body changes are sensitivity tests, not the Wannier fit of arXiv:2503.12412.
The density n_gamma_qp integrates the lower eigenvalue of the even 2x2 block.
"""
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from models import (model_luo2023, model_sakakibara2024, local_h0_ba,
                    make_kgrid_2d_irred, build_hk_ba_2d)
from solvers import solve_risb, solve_hf

OUT = Path(__file__).resolve().with_name("risb_comparison.json")


def parameter_sets():
    # Larger epsilon_z - epsilon_x at fixed mean energy. Local scales from
    # Lechermann, Bötzel & Eremin, arXiv:2503.12412v2, Sec. III.1 (Fmmm).
    cf = dict(dE_shift=0.161 - 0.367)
    perp = dict(t_perp_x=-0.008, t_perp_z=-0.783)
    return {
        'L': model_luo2023(), 'S': model_sakakibara2024(),
        'L_cf': model_luo2023(**cf),
        'L_perp': model_luo2023(**perp),
        'L_local': model_luo2023(**cf, **perp),
    }


def band_checks(p, r, nk):
    """Rebuild H_QP-mu, integrate the band and verify the M criterion."""
    kx, ky, w = make_kgrid_2d_irred(nk)
    h = build_hk_ba_2d(p, kx, ky)
    rmat = np.diag(r['R'])
    hloc = local_h0_ba(p)
    if r['solver'] == 'RISB-single':
        hloc = np.tile([p['ex'], p['ez']], 2)
    hqp = rmat @ (h - np.diag(hloc)) @ rmat + np.diag(np.array(r['Lam']) - r['mu'])
    ev = np.linalg.eigvalsh(hqp)
    eg = np.linalg.eigvalsh(hqp[:, :2, :2])[:, 0]
    im = np.argmax(kx + ky)
    assert np.allclose([kx[im], ky[im]], np.pi)
    assert min(r['R']) > 0 and hqp[im, 0, 0] > hqp[im, 1, 1]
    assert abs(eg[im] - r['eM_qp']) < 1.e-9
    assert abs(eg.max() - r['eM_qp']) < 1.e-9
    assert abs(r['Z'][1] * r['eM_phys'] - eg[im]) < 1.e-9
    # Negative derivatives of both diagonals wrt cos(k_j) on the square,
    # and a negative upper bound on the gamma energy on its far edges.
    for m in ('x', 'z'):
        assert 2*p['t1'+m] + 4*abs(p['t2'+m]) < 0
    edge_bound = r['eM_phys'] + 4*p['t1z'] - 8*p['t2z']
    assert edge_bound < 0
    nt = 2 * w @ expit(-r['beta'] * ev).sum(axis=1)
    assert abs(nt - 3.) < 1.e-8
    ng = 2 * w @ expit(-r['beta'] * eg)
    n0 = 2 * w @ expit(-r['beta'] * ev[:, 0])
    return dict(n_lat=float(nt), n_gamma_qp=float(ng), n_lowest_sorted=float(n0),
                gamma_max_qp=float(eg.max()), edge_bound_over_Z=float(edge_bound))


def point(name, p, U, J, dc='none', nk=96, beta=145., mode='dimer', seed=None):
    starts = []
    if seed is not None:
        start = dict(R_init=seed['R'], Lam_init=seed['Lam'])
        if seed['U'] == U and seed['J'] == J and seed['dc_mode'] == dc:
            start['mu_emb_init'] = seed['mu_emb']
        starts.append(start)
    starts.extend([{}, dict(R_init=[.80, .70, .80, .62]),
                   dict(R_init=[.95, .90, .95, .90])])
    for start in starts:
        r = solve_risb(p, U, J, mode=mode, nk=nk, beta=beta, dc_mode=dc,
                       tol=1.e-9, max_iter=12, **start)
        if r['converged'] and r['err'] < 1.e-8:
            break
    if not (r['converged'] and r['err'] < 1.e-8):
        raise RuntimeError(f'No acceptable root: {name} {U} {J} {dc} {nk} {beta}, {r["err"]}')
    r.update(model=name, nk=nk, initial=start, **band_checks(p, r, nk))
    print(f"{name:7} {U:.2f} {J:.3f} {dc:7} {mode} nk={nk} beta={beta:.0f} "
          f"D={r['eM_phys']:+.7f} qp={r['eM_qp']:+.6f} n_gamma={r['n_gamma_qp']:.6f} "
          f"err={r['err']:.2g}", flush=True)
    return r


def main():
    ps = parameter_sets()
    data = dict(parameters=ps, rows=[], single_sweep=[], hartree_fock={})
    cache = {}

    def add(name, u, j, dc='none', nk=96, beta=145., mode='dimer', seed=None):
        key = (name, u, j, dc, nk, beta, mode)
        if key in cache:
            return cache[key]
        r = point(name, ps[name], u, j, dc, nk, beta, mode, seed)
        data['rows'].append(r)
        OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
        cache[key] = r
        return r

    # Same U and J values as the two cluster-RISB cuts in Fig. 4(a,c).
    j0 = add('L', 3., 0.)
    j4 = add('L', 3., .75)
    l_none = add('L', 3.7, .6)
    l_hf = add('L', 3.7, .6, 'hf_sc')
    s_hf = add('S', 3.7, .6, 'hf_sc')
    j37 = add('L', 3.7, .925, seed=j4)
    j40 = add('L', 4., 1., seed=j37)
    j50 = add('L', 5., 1.)   # Hund coupling capped above U=4 in Fig. 4(c)
    add('L', 2.5, 0., seed=j0)
    for name in ['L_cf', 'L_perp', 'L_local']:
        add(name, 3., 0.)
    add('L_local', 3., .75)
    add('L_local', 5., 1.)
    # Same interactions as arXiv:2606.07199, including their smearing scale.
    b40 = add('L', 4., .8, beta=40.)
    b145 = add('L', 4., .8)
    add('L', 4., .8, 'hf_sc', seed=b145)
    add('L', 4., .8, 'hf_bare', seed=b145)
    # arXiv:2605.10101, Fig. 2, alongside the 3.7, 0.6 point above.
    add('L', 2.5, .5)
    add('L', 2.2, .5)
    add('L', 1.5, .3)
    add('S', 3.7, .6)
    add('L', 3.7, .6, 'hf_bare')
    for r in [l_none, l_hf, s_hf]:
        for nk in [40, 48, 64, 128]:
            add(r['model'], r['U'], r['J'], r['dc_mode'], nk=nk, seed=r)
    for r in [j0, j4, j40, j50, b40, b145, cache['L_local', 3., 0., 'none', 96, 145., 'dimer']]:
        add(r['model'], r['U'], r['J'], r['dc_mode'], nk=128, beta=r['beta'], seed=r)
    for r in [j0, j4, j40, j50, l_none, l_hf,
              cache['L_local', 3., 0., 'none', 96, 145., 'dimer']]:
        add(r['model'], r['U'], r['J'], r['dc_mode'], nk=128, beta=1000., seed=r)
    # Separate sensitivity check of our subtraction on those same cuts.
    for u, j in [(3.,0.), (3.,.75), (4.,1.), (5.,1.)]:
        add('L', u, j, 'hf_sc')
    for u in [0., 1.5, 2., 2.5, 3., 3.5, 3.7, 4.18, 4.5, 5.]:
        j = .6 if u == 3.7 else u * (.6 / 3.7)
        data['single_sweep'].append(point('L', ps['L'], u, j, mode='single'))
    data['hartree_fock'] = solve_hf(ps['L'], 3.7, .6, nk=96, beta=145., dc_mode='none', tol=1.e-12)
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
