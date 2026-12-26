"""Rebuild the strain, lanthanide and doping checks in supplement_checks.json.

No previous supplement is needed. The stoichiometric -2% strain point and
the undoped no-gamma U4 point must agree when t, V, J and both fillings agree.
"""
from __future__ import annotations

import json
from pathlib import Path

from datasets import (
    EXP_FILM_OS26_LN_AP, EXP_FILM_LU26_DOPING, RIXS_BULK_AP_JPERP_S12,
    RIXS_STRAIN_RATIO, YI25_TB_STRAIN, bilayer_tb_occupations, yi_strain_exchange,
)
from run_trajectories import _run_dsb_point, NK_PROD, FILM_BISECTION, make_kgrid, mu_for_nc

HERE = Path(__file__).resolve().parent
U_FILM = 3.16


def temperatures(pt):
    return {'Tp_K': pt['T_pair_K'], 'T03_K': pt['T_0p3_K'],
            'TBKT_K': pt['T_BKT_K']['8.0'], 'BKT_method_8': pt['BKT_method_8'],
            'ref_converged': pt['ref_converged']}


def lanthanide_checks(kg, t, txz, jrx, jyi):
    """Use n_x + (1 - delta_z) = 1.5 for these undoped tests."""
    ln_series = []
    for ln, tc, c in EXP_FILM_OS26_LN_AP:
        factor = (20.51 / c) ** 7
        shift = -0.06 + 0.08 * (20.73 - c) / (20.73 - 19.85)

        def pair(j, dz):
            return _run_dsb_point(t, txz, j * factor, U_FILM, dz,
                                  mu_for_nc(kg, 0.5 + dz), kg, compute_bkt=False)['T_pair_K']

        row = {'Ln': ln, 'c_A': c, 'Tc_exp_K': tc, 'J_rx_p7': jrx * factor,
               'J_yi_p7': jyi * factor, 'dz_shift': shift,
               'Tp_dz_m006_K': pair(jrx, -0.06), 'Tp_dz_shift_K': pair(jrx, shift),
               'Tp_Jyi_dz_p006_K': pair(jyi, 0.06)}
        ln_series.append(row)
        print(ln, row, flush=True)

    return ln_series


def main():
    kg = make_kgrid(NK_PROD)
    j0 = RIXS_BULK_AP_JPERP_S12[0]
    strain = []
    for eps, _, tx, tz, txz, tpz, exz in YI25_TB_STRAIN:
        oc = bilayer_tb_occupations(tx, tz, txz, tpz, exz, n_tot=1.5)
        nx, dz = oc['n_x'], oc['delta_z']
        mu = mu_for_nc(kg, nx)
        row = {'strain_pct': eps, 'dz_tb': dz, 'n_x_tb': nx,
               'J_yi_eV': yi_strain_exchange(eps),
               'J_rixs_eV': j0 * RIXS_STRAIN_RATIO[eps][0] if eps in RIXS_STRAIN_RATIO else None}
        for jname in ('J_yi', 'J_rixs'):
            j = row[jname + '_eV']
            if j is None:
                continue
            for vname, v in [('V_txz', txz), ('V_2txz', 2 * txz)]:
                pt = _run_dsb_point(abs(tx), v, j, U_FILM, dz, mu, kg)
                row[f'{jname}|{vname}'] = temperatures(pt)
        strain.append(row)
        print(eps, row['J_yi_eV'], row['J_yi|V_txz'], flush=True)

    # The only Yi anchor for the c-axis scenarios is the -2% film value.
    _, _, tx, tz, txz, tpz, exz = next(r for r in YI25_TB_STRAIN if r[0] == -2.0)
    jrx = j0 * RIXS_STRAIN_RATIO[-2.0][0]
    jyi = yi_strain_exchange(-2.0)
    ln_series = lanthanide_checks(kg, abs(tx), txz, jrx, jyi)

    def doping_curve(j):
        rows = []
        for dh, onset, half in EXP_FILM_LU26_DOPING:
            oc = bilayer_tb_occupations(tx, tz, txz, tpz, exz, n_tot=1.5 - dh)
            mu = mu_for_nc(kg, oc['n_x'])
            pt = _run_dsb_point(abs(tx), txz, j, U_FILM, oc['delta_z'], mu, kg)
            rows.append({'delta_O': float(dh), 'dz': oc['delta_z'], 'n_x': oc['n_x'],
                         'Tc_onset_exp': float(onset), 'Tc_50_exp': float(half),
                         'J_eV': j, **temperatures(pt)})
        return rows

    payload = {
        'meta': {'nk': NK_PROD, 'U_eV': U_FILM, 'bisection': FILM_BISECTION,
                 'strain_and_doping_mu': 'bare n_x from TB', 'Ln_mu': 'bare n_x=0.50+delta_z'},
        'strain_dz_tb': strain, 'Ln_dz_neg006': ln_series,
        'doping_tb_U4_BKT': doping_curve(jrx),
        'doping_tb_U4_Yi_BKT': doping_curve(jyi),
    }
    (HERE / 'supplement_checks.json').write_text(json.dumps(payload, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
