"""Sensitivity of a *single* thermal update at a stored bath solution.

Hold the input lattice self-energy and hence the density, HF shift and
hybridization target fixed. Compare direct vs parity-resolved resolvents
and vary the even and odd charge state limits and the cutoff on weights.
The spin sectors and the energy cutoff stay as in the production runs.
"""
from pathlib import Path
import argparse
import json

import numpy as np
from models import model_luo2023
from solvers import solve_ed_cdmft, _ed_impurity_green

HERE = Path(__file__).resolve().parent


def test(layout):
    s = json.loads((HERE / f'bath_{layout}.json').read_text())
    assert s['settings']['use_boltzmann'] and s['converged']
    seed = np.array(s['sigma_re']) + 1j*np.array(s['sigma_im'])
    hint = tuple(s['gs_sector'])

    def step(split, states, odd_states=4, weight_cut=1.e-4):
        def impurity(*args, **opts):
            # Continuation step. Include the adjacent odd charges.
            opts.update(sector_hint=hint, odd_states=odd_states, weight_cut=weight_cut)
            return _ed_impurity_green(*args, **opts)

        settings = dict(s['settings'], max_iter=1, split_resolvent=split,
                        k_states=states)
        # The unmixed update sets 'err'. D_M below is after one ordinary
        # mixing step and a fresh chemical potential fit.
        r = solve_ed_cdmft(model_luo2023(), **settings, impurity_solver=impurity,
                           sigma_init=seed, mu_init=s['mu'],
                           bath_init=list(map(np.array, s['bath'])))
        return r

    baseline = step(False, 8)
    output = []
    for split, states, odd, cut in [(False,8,4,1.e-4),(True,8,4,1.e-4),
                                     (True,16,4,1.e-4),(True,16,8,1.e-4),
                                     (True,16,8,1.e-6)]:
        r = baseline if not split else step(split,states,odd,cut)
        for bp1,bp2 in zip(r['_bath_params'],baseline['_bath_params']):
            np.testing.assert_allclose(bp1,bp2,rtol=0,atol=1.e-8)
        diff = np.abs(r['_Sigma'][:,:20]-baseline['_Sigma'][:,:20])
        row = dict(split=split, k_states=states, odd_states=odd, weight_cut=cut,
                   n_active=r['n_active'],
                   gs_sector=list(r['gs_sector']), n_imp=sum(r['n_imp_orb']),
                   residual=r['err'], D_after_step=r['eM_zp_0'],
                   change_vs_baseline=r['eM_zp_0']-baseline['eM_zp_0'],
                   max_delta_unmixed_20=float(diff.max()/s['settings']['mix']))
        output.append(row)
        print(layout,row,flush=True)
    return dict(source=f'bath_{layout}.json', D_input=s['eM_zp_0'], steps=output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('layout', choices=['1212','2121','1111'])
    layout = parser.parse_args().layout
    (HERE/f'thermal_validation_{layout}.json').write_text(
        json.dumps(test(layout),indent=2,allow_nan=False)+'\n')
