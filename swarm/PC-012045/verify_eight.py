"""Check Lanczos truncation and the residual after the last Pulay update.

The impurity sector is held fixed for this test. The separate energy scan
in ground_check.py determines whether lower sectors were found.
"""
import argparse
import json
from pathlib import Path
import numpy as np

from ground_check import GroundState
from models import model_luo2023
from solvers import solve_ed_cdmft


def test(s):
    st = s['settings'].copy()
    key = tuple(s['key'])
    h = np.asarray(s['h_final'])
    assert st['bath_counts'] == [2]*4 and not st['use_boltzmann']
    imp = GroundState(st['bath_counts'], key, lanczos=s['lanczos'])
    iw = 1j*np.pi*(2*np.arange(st['n_iw'])+1)/st['beta']
    args = (h, imp.terms, 4, imp.mirror, iw, st['beta'])
    g120, obs = imp(*args, use_boltzmann=False)
    np.testing.assert_allclose(obs['E0'],s['eigenvalue'],rtol=0,atol=1.e-8)
    np.testing.assert_allclose(obs['n_imp_orb'],s['n_imp_orb'],rtol=0,atol=1.e-7)
    imp.lanczos = 200
    g200, _ = imp(*args, use_boltzmann=False)
    # At the same Weiss function, only the inverse impurity G changes
    # the self-energy. Refit its real z+ component at the first 3 points.
    delta_sig = 1/g120 - 1/g200
    shift = np.polyfit(iw[:3].imag**2, delta_sig[1,:3].real, 1)[1]
    print('Fixed Hamiltonian, max G difference', abs(g200-g120).max(),
          'intercept shift',shift,flush=True)
    # Refit the bath at the saved final self-energy. Keeping mix=0 makes
    # this a residual evaluation, not a new converged solution.
    st.update(max_iter=1, mix=0.)
    sig = np.asarray(s['sigma_re'])+1j*np.asarray(s['sigma_im'])
    r = solve_ed_cdmft(model_luo2023(), **st,
                       bath_init=[np.array(a) for a in s['bath']],
                       sigma_init=sig, mu_init=s['mu'], impurity_solver=imp)
    return dict(sector=list(key), lanczos=[s['lanczos'],imp.lanczos],
                max_G_change=float(abs(g200-g120).max()),
                max_sigma_change_20=float(abs(delta_sig[:,:20]).max()),
                intercept_change=float(shift),
                last_unmixed_residual=s['err'],
                residual_after_mixing_200=r['err'],
                filling_after_mixing_200=sum(r['n_imp_orb']),
                mu_recheck=r['mu'], D_recheck=r['eM_zp_0'],
                eigen_residuals=imp.residuals)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--from-1212', action='store_true',
                        help='use the run seeded by the positive six-bath solution')
    suffix = '_from_1212' if parser.parse_args().from_1212 else ''
    here = Path(__file__).resolve().parent
    out = test(json.loads((here/f'ground_2222{suffix}.json').read_text()))
    print(out)
    (here/f'eight_validation{suffix}.json').write_text(
        json.dumps(out,indent=2,allow_nan=False)+'\n')
