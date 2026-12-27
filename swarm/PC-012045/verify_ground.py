"""Check the ground-state speedup against the original unsplit solver.

A fixed test Hamiltonian uses the bath snapshot and final lattice potentials
of the thermal (2,1,2,1) run. This verifies a solver step, not convergence
of the DMFT bath or the thermal approximation.
"""
import json
from pathlib import Path
import numpy as np

from ground_check import GroundState
from models import model_luo2023, local_h0_ba
from solvers import hf_self_energy, _ed_impurity_green

HERE = Path(__file__).resolve().parent


def reference_test():
    s = json.loads((HERE / "bath_2121.json").read_text())
    g = GroundState(s["bath_counts"], (3, 3, 0, 0))
    h = np.zeros((g.m, g.m))
    dc = hf_self_energy(s['n_x'], s['n_z'], s['U'], s['J'])
    h[:4, :4] = np.diag(local_h0_ba(model_luo2023()) - np.tile(dc, 2) - s['mu'])
    i = 4
    for j, bath in enumerate(s["bath"]):
        eps, v = np.split(np.array(bath), 2)
        for e, t in zip(eps, v):
            h[i, i] = e
            h[j, i] = h[i, j] = t
            i += 1
    beta = s['beta']
    iw = 1j*(2*np.arange(s['settings']['n_iw'])+1)*np.pi/beta
    args = (h, g.terms, 4, g.mirror, iw, beta)
    fast, x = g(*args, use_boltzmann=False)
    errs = []
    for op in g.cache.values():
        rebuilt = op.operator(h)
        full = op.b.build_onebody_csr(h) + op.b.build_interaction_csr(g.terms)
        errs.append(float(abs(rebuilt - op.project(full)).max()))
    legacy, y = _ed_impurity_green(*args, use_boltzmann=False, k_states=2,
                                    sector_hint=(3, 3, 0))
    diffs = dict(max_H=max(errs), delta_E=abs(x['E0']-y['E0']),
                 max_n=float(np.max(np.abs(np.subtract(x['n_imp_orb'], y['n_imp_orb'])))),
                 max_G=float(np.max(abs(fast-legacy))))
    assert x['gs_sector'] == y['gs_sector'] and y['n_active'] == 1
    assert max(diffs.values()) < 1.e-6, diffs
    return dict(diffs=diffs, gs_sector=list(y['gs_sector']), n_blocks=len(errs),
                n_iw=len(iw), h=h.tolist())


if __name__ == "__main__":
    out = reference_test()
    print(out["diffs"])
    (HERE / 'ground_validation.json').write_text(json.dumps(out, indent=2) + '\n')
