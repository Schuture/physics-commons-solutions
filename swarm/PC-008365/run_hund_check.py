"""Recheck the corrected Yi strain and reference film-doping pairing scales.

Keep the original TB occupations and exchange prescription fixed and change
only the momentum grid in the pure SBMF solver. Uses no saved outputs.
"""
from __future__ import annotations

import json
from pathlib import Path

from datasets import (
    EXP_FILM_LU26_DOPING, YI25_TB_STRAIN, bilayer_tb_occupations, yi_strain_exchange,
)
from dsb_solver import EV_TO_K
from hund_sbmf import solve_hund_sbmf

HERE = Path(__file__).resolve().parent
TMIN = 1e-5
GRIDS = (64, 128)


def point(row, oxygen=0.):
    eps, _, tx, tz, txz, tpz, exz = row
    t = abs(tx)
    occ = bilayer_tb_occupations(tx, tz, txz, tpz, exz, n_tot=1.5-oxygen)
    j = yi_strain_exchange(eps)
    temperatures = {}
    for n in GRIDS:
        result = solve_hund_sbmf(J_perp=j/t, n_x=occ['n_x'], nk=n, t=1., gutzwiller=False,
                                 T_min=TMIN)
        temperatures[str(n)] = float(result['T_pair']*t*EV_TO_K)
    print(eps, oxygen, temperatures, flush=True)
    return dict(strain_pct=eps, delta_O=float(oxygen), n_x=occ['n_x'],
                J_yi_eV=j, t_eV=t, Tmin_K=TMIN*t*EV_TO_K, T_pair_K=temperatures)


def main():
    strain = [point(row) for row in YI25_TB_STRAIN]
    reference = next(row for row in YI25_TB_STRAIN if row[0] == -2.)
    zero = next(pt for pt in strain if pt['strain_pct'] == -2.)
    doping = [point(reference, float(o)) if o != 0 else zero for o, *_ in EXP_FILM_LU26_DOPING]
    data = {'nk': GRIDS, 'T_min_over_t': TMIN, 'strain': strain, 'TB_no_gamma_U4': doping}
    (HERE / 'hund_grid_check.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
