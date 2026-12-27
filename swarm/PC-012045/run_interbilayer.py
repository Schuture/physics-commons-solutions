"""Update only the auxiliary 3D sweep using a full body-centered kz period."""
import json
from pathlib import Path
import numpy as np
from models import model_luo2023, local_h0_ba
from solvers import _get_hk_w, solve_risb


def interbilayer_points():
    rows = []
    for u, j, dc in [(3.7, .6, 'none'), (4.18, .63, 'none'), (4.18, .63, 'hf_sc')]:
        for t1, tc in [(0., 0.), (.02, 0.), (.04, 0.), (0., .02), (.02, .02), (.04, .04)]:
            p = model_luo2023(t_ib1_z=t1, t_ibc_z=tc)
            nkz = 0 if (t1, tc) == (0., 0.) else 12
            h, w, _ = _get_hk_w(p, 28, nkz)
            hloc = np.real(np.diag(np.einsum('k,kij->ij', w, h)))
            np.testing.assert_allclose(hloc, local_h0_ba(p), atol=1.e-13, rtol=0)
            r = solve_risb(p, u, j, mode='dimer', nk=28, nkz=nkz, beta=145.,
                           dc_mode=dc, max_iter=18)
            assert r['converged']
            lo, hi = r['eM_phys_range']
            assert abs((hi-lo) - 4*abs(tc)) < 1.e-12
            rows.append(dict(U=u, J=j, dc=dc, tib1=t1, tibc=tc, nk=28, nkz=nkz,
                             eM_kz0=r['eM_phys'], eM_min=lo, eM_max=hi,
                             n_z=r['n_z'], d_sig_z_pm=r['d_sig_z_pm'],
                             err=r['err'], converged=r['converged'],
                             gamma_full_kz=bool(lo > 0), gamma_any_kz=bool(hi > 0)))
            print(u, j, dc, t1, tc, f'[{lo:+.6f}, {hi:+.6f}]', flush=True)
    return rows


if __name__ == '__main__':
    path = Path(__file__).with_name('risb_results.json')
    data = json.loads(path.read_text())
    data['interbilayer_3d'] = interbilayer_points()
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
