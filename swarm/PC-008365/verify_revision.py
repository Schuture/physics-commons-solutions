"""Fast independent consistency checks on the saved PC-008365 tables.

Use --write to regenerate revision_checks.json. By default also compare with
the saved certificate. No network access, refit or trajectory rerun.
"""
from __future__ import annotations
import argparse
from collections import Counter
from itertools import product, permutations
import json
import math
from pathlib import Path
import numpy as np

from datasets import YI25_JPERP_STRAIN, yi_strain_exchange
from dsb_solver import _fermion_occupation, EV_TO_K

HERE = Path(__file__).resolve().parent
DISPUTED = "V_2txz|J_zh8|dz_dmft_static|U_zh|bs1"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(a, b, tol=1e-7):
    if not math.isclose(a, b, abs_tol=tol, rel_tol=1e-10):
        raise ValueError(f"{a} differs from {b}")


def read(name):
    def reject(token):
        raise ValueError(f"Invalid number in {name}: {token}")

    return json.loads((HERE / name).read_text(), parse_constant=reject)


def compare(a, b):
    if isinstance(a, dict):
        require(a.keys() == b.keys(), "Certificate keys differ")
        for k in a:
            compare(a[k], b[k])
    elif isinstance(a, list):
        require(len(a) == len(b), "Certificate lengths differ")
        for x, y in zip(a, b):
            compare(x, y)
    elif isinstance(a, float):
        close(a, b, 1e-5)
    else:
        require(a == b, f"Certificate mismatch {a} vs {b}")


def check_occupation_sum():
    """Compare the cached real sum to the original complex formula."""
    errors = []
    for T in (0.0035, 0.03, 0.18):
        beta = 1.0 / T
        wn = (2 * np.arange(512) + 1) * np.pi / beta
        sigma = 0.33 / (1j*wn - 0.16)
        real_sum = _fermion_occupation(wn, beta, sigma)
        for energy in (-3.2, -0.11, 0., 0.43, 6.):
            c = energy + sigma[-1].real
            f = 1.0 / (np.exp(np.clip(beta*c, -500., 500.)) + 1.)
            reference = f + (2.0 / beta) * np.real(
                1.0 / (1j*wn - energy - sigma) - 1.0 / (1j*wn - c)).sum()
            errors.append(float(abs(real_sum(energy) - reference)))
    require(max(errors) < 1e-12, "Occupation sum regression")
    return max(errors)


def check_strain(tr, supplement):
    # Interpolate on the two bracketing digitized points directly. No sort
    # and no np.interp, so this tests both the order and the paired values.
    def direct(x):
        for (a, ja), (b, jb) in zip(YI25_JPERP_STRAIN, YI25_JPERP_STRAIN[1:]):
            if min(a, b) <= x <= max(a, b):
                return float(ja + (jb-ja)*(x-a)/(b-a))
        raise ValueError("Unbracketed strain")

    for s, j in YI25_JPERP_STRAIN:
        close(yi_strain_exchange(s), j, 1e-13)

    c = tr['C_strain_and_Ln']['strain']
    e = tr['E_film_doping']
    f = tr['F_hund_sbmf']
    tb = supplement['strain_dz_tb']
    eps = [0., -1.2, -2., -4.1]
    for table in (c, f['strain'], tb):
        require([r['strain_pct'] for r in table] == eps, "Strain grid")
    js = [direct(s) for s in eps]
    for i, s in enumerate(eps):
        for j in (yi_strain_exchange(s), c[i]['J_yi'], f['strain'][i]['J_yi_eV'], tb[i]['J_yi_eV']):
            close(j, js[i], 1e-13)
        close(tb[i]['n_x_tb'], f['strain'][i]['n_x'])
        close(tb[i]['n_x_tb'] + 1 - tb[i]['dz_tb'], 1.5)
        for v, z in product(('V_txz', 'V_2txz'), ('dz0', 'dz006', 'dz014')):
            r = c[i]['J_yi|' + v + '|' + z]
            require(0 <= r['TBKT_K'] <= r['Tp_K'], "Fixed-filling strain temperatures")
        close(c[i]['dz_tb'], tb[i]['dz_tb'])
        close(c[i]['nx_tb'], tb[i]['n_x_tb'])
        for key in ('J_yi|V_txz', 'J_yi|V_2txz'):
            point = tb[i][key]
            require(point['ref_converged'], "Unconverged strain point")
            close(0.3*point['Tp_K'], point['T03_K'])
            require(0. <= point['TBKT_K'] <= point['Tp_K'], "TB strain stiffness")
    close(e['exchange_eV']['J_yi'], js[2], 1e-13)
    for row in supplement['Ln_dz_neg006']:
        close(row['J_yi_p7'], js[2]*(20.51/row['c_A'])**7, 1e-13)

    axis = [r[0] for r in e['exp_Lu26']]
    zero = axis.index(0.)
    hund = [r['Tp_Jyi_K'] for r in f['strain']]
    for x, y in zip(hund, [0.124, 0.663, 1.329, 40.977]):
        close(x, y, 0.00051)
    require(all(x < y for x, y in zip(hund, hund[1:])), "Hund strain order")
    # All 3 orbital partitions, both DSB V choices and all six dopings.
    counts = Counter()
    for m, orbitals in e['partitioning'].items():
        rows = f['doping'][m + '|J_yi']
        require([r['delta_O'] for r in rows] == axis, "Hund doping grid")
        for i, r in enumerate(rows):
            close(r['J_eV'], js[2], 1e-13)
            close(r['n_x'], orbitals[i]['n_x'])
            counts['Hund_points'] += 1
        for v in ('V_txz', 'V_2txz'):
            rows = e['dsb_curves'][m + '|J_yi|' + v]
            require([r['delta_O'] for r in rows] == axis, "DSB doping grid")
            for i, r in enumerate(rows):
                close(r['n_x'] + 1 - r['delta_z'], 1.5-axis[i])
                close(r['n_x'], orbitals[i]['n_x'])
                close(r['delta_z'], orbitals[i]['delta_z'])
                close(0.3*r['T_pair_K'], r['T_0p3_K'])
                require(r['ref_converged'] and not r['unconverged_steps'], "DSB doping convergence")
                if r['T_pair_K']:
                    require(r['bs_eig_lo'] >= 1. > r['bs_eig_hi'], "DSB doping BS bracket")
                    require(r['BKT_method_8'] in ('root', 'low_T_estimate', 'upper_cap'),
                            "Missing calculated stiffness")
                else:
                    require(r['BKT_method_8'] == 'no_pair' and r['bs_eig_Tmin'] < 1.,
                            "No-pair diagnostic")
                counts['DSB_points'] += 1
    require(counts == {'Hund_points': 18, 'DSB_points': 36}, "Yi doping coverage")
    for j, skey in [('J_yi', 'doping_tb_U4_Yi_BKT'), ('J_rixs', 'doping_tb_U4_BKT')]:
        name = 'TB_no_gamma_U4|' + j
        close(f['doping'][name][zero]['T_pair_K'], f['strain'][2]['Tp_'+j.replace('_', '')+'_K'])
        for v in ('V_txz', 'V_2txz'):
            pt = e['dsb_curves'][name + '|' + v][zero]
            point = tb[2][j+'|'+v]
            close(point['Tp_K'], pt['T_pair_K'])
            close(point['TBKT_K'], pt['T_BKT_K']['8.0'])
        rows = e['dsb_curves'][name + '|V_txz']
        for a, b in zip(supplement[skey], rows, strict=True):
            close(a['J_eV'], e['exchange_eV'][j], 1e-13)
            close(a['delta_O'], b['delta_O'])
            close(a['Tp_K'], b['T_pair_K'])
            close(a['TBKT_K'], b['T_BKT_K']['8.0'])
            close(a['T03_K'], b['T_0p3_K'])
    return {'strain_pct': eps, 'Yi_exchange_eV': js, 'Hund_Yi_pair_K': hund,
            'DSB_Yi_TB_pair_K': [r['J_yi|V_txz']['Tp_K'] for r in tb],
            'DSB_Yi_TB_BKT_K': [r['J_yi|V_txz']['TBKT_K'] for r in tb],
            'oxygen_axis': axis, 'Yi_doping_checked': dict(counts),
            'Hund_Yi_pair_U4_doping_K': [x['T_pair_K'] for x in f['doping']['TB_no_gamma_U4|J_yi']],
            'DSB_Yi_pair_U4_doping_K': [x['Tp_K'] for x in supplement['doping_tb_U4_Yi_BKT']],
            'DSB_Yi_BKT_U4_doping_K': [x['TBKT_K'] for x in supplement['doping_tb_U4_Yi_BKT']],
            'DSB_Yi_pair_gamma_doping_K': [x['T_pair_K'] for x in
                                           e['dsb_curves']['TB_gamma_at_EF|J_yi|V_txz']]}


def check_hund_grid(tr, grid):
    require(grid['nk'] == [64, 128], "Hund mesh pair")
    f = tr['F_hund_sbmf']
    for pt, stored in zip(grid['strain'], f['strain'], strict=True):
        close(pt['strain_pct'], stored['strain_pct'])
        close(pt['n_x'], stored['n_x'])
        close(pt['J_yi_eV'], stored['J_yi_eV'])
        close(pt['T_pair_K']['64'], stored['Tp_Jyi_K'])
    for pt, stored in zip(grid['TB_no_gamma_U4'], f['doping']['TB_no_gamma_U4|J_yi'], strict=True):
        close(pt['strain_pct'], -2.)
        close(pt['delta_O'], stored['delta_O'])
        close(pt['n_x'], stored['n_x'])
        close(pt['J_yi_eV'], stored['J_eV'])
        close(pt['T_pair_K']['64'], stored['T_pair_K'])
    return {k: [pt['T_pair_K']['128'] for pt in grid[k]] for k in ('strain', 'TB_no_gamma_U4')}


def check_bracket(pt, settings):
    lo, hi = pt['T_pair_bracket_K']
    require(0. < lo <= hi and hi-lo <= settings['tol_rel']*lo + 1e-10, "Wide bulk bracket")
    require(pt['bs_eig_lo'] >= 1.0 > pt['bs_eig_hi'], "BS bracket does not straddle 1")
    close(pt['T_pair_K'], 0.5*(lo+hi))


def check_bulk(tr, peak):
    a = tr['A_bulk_pressure']
    p = a['P_grid']
    require(all(x < y for x, y in zip(p, p[1:])), "Pressure grid")
    i18 = p.index(18.0)
    keys = ['|'.join(parts) + '|U_zh|bs1' for parts in product(
        ('V_txz', 'V_renorm', 'V_2txz'), ('J_yi', 'J_zh8', 'J_zh4', 'J_se_ve'),
        ('dz_ch', 'dz_dmft_static'))]
    require(len(keys) == 24 and a['core_keys'] == keys, "Core membership")
    table = {}
    all_values = {'T_pair': [], 'T_0p3': [], 'T_BKT': []}
    methods = Counter()
    flags = []
    for k in keys:
        curve = a['curves'][k]
        pts = curve['points']
        require([x['P'] for x in pts] == p, f"Pressure axis {k}")
        pair = [x['T_pair_K'] for x in pts]
        bkt = [x['T_BKT_K']['8.0'] for x in pts]
        scaled = [x['T_0p3_K'] for x in pts]
        for field, y in zip(all_values, (pair, scaled, bkt)):
            all_values[field].append(y)
        for i, pt in enumerate(pts):
            close(scaled[i], 0.3*pair[i])
            methods[pt['BKT_method_8']] += 1
            if pt['unconverged_steps'] or not pt['ref_converged']:
                flags.append([k, p[i], pt['unconverged_steps'], pt['ref_converged']])
            if pair[i]:
                check_bracket(pt, tr['meta']['bulk_bisection'])
            else:
                require(pt['T_pair_bracket_K'] is None, "Zero pair with a bracket")
        for metric, values, criterion in [
            ('Tpair_vs_onset', pair, 'onset'), ('Tpair_vs_mid', pair, 'mid'),
            ('T0p3_vs_mid', scaled, 'mid'), ('TBKT_vs_mid', bkt, 'mid'),
            ('TBKT_vs_zero', bkt, 'zero')]:
            stored = curve['metrics_'+metric]
            close(stored['T_peak_K'], max(values))
            close(stored['P_peak_GPa'], p[values.index(max(values))])
            close(stored['T_0_K'], values[0])
            close(stored['T_80_K'], values[-1])
            close(stored['T80_over_Tpeak'], values[-1]/max(values))
            exp = [row for row in a['exp'][criterion] if row[0] >= 15.]
            se = [(np.interp(row[0], p, values) - row[1])**2 for row in exp]
            close(stored['RMSE_Pge15_K'], math.sqrt(sum(se)/len(se)))
        ip, ib = pair.index(max(pair)), bkt.index(max(bkt))
        require(max(pair) > pair[i18] and max(bkt) > bkt[i18], "Check ranking at 18 GPa: "+k)
        table[k] = {'pair_argmax_GPa': p[ip], 'pair_max_K': pair[ip], 'pair_at_18_K': pair[i18],
                    'BKT_argmax_GPa': p[ib], 'BKT_max_K': bkt[ib], 'BKT_at_18_K': bkt[i18],
                    'pair_max_minus_18_K': pair[ip] - pair[i18],
                    'BKT_max_minus_18_K': bkt[ib] - bkt[i18],
                    'BKT_max_method': pts[ib]['BKT_method_8']}
    for field, array in all_values.items():
        for name, fn in (('min', min), ('max', max), ('med', np.median)):
            vector = a['core_24_envelope'][field+'_'+name+'_K']
            for i, column in enumerate(zip(*array)):
                close(vector[i], fn(column))
    require(peak['case'] == DISPUTED and peak['gap_ratio'] == 8., "Focused curve")
    require(tr['meta']['bulk_bisection']['tol_abs'] == 0.
            and tr['meta']['bulk_bisection']['tol_rel'] == 1e-4, "Bulk tolerance")
    require(peak['coarse_24']['T_BKT_18_minus_0_K'] > 0, "Coarse comparison")
    focused = {}
    for name in ('coarse_24', 'original_floor_24', 'original_floor_40', 'pair_only_24',
                 'refined_24', 'refined_40', 'tighter_24', 'tighter_40', 'rematched_40'):
        run = peak[name]
        mu_grid = 40 if name == 'rematched_40' else 24
        require(run['mu_grid'] == mu_grid and run['nk'] == int(name[-2:]), "Mesh convention")
        if mu_grid == 24:
            close(run['mu'], tr['meta']['mu_q_bulk'])
        values = {pt['P']: pt['T_BKT_K'] for pt in run['points']}
        for pt in run['points']:
            require(pt['BKT_method_8'] == 'root', "Focused stiffness root")
            require(pt['ref_error'] <= run['settings']['solver_tol'], "Inner convergence")
            require(pt['bs_eig_lo'] >= 1 > pt['bs_eig_hi'], "Focused BS bracket")
            if not run['settings']['tol_abs']:
                check_bracket(pt, run['settings'])
        diff = values[18.] - values[0.]
        close(diff, run['T_BKT_18_minus_0_K'])
        require((diff > 0) == (name == 'coarse_24'), "Stiffness ordering")
        focused[name] = {'BKT_0_K': values[0.], 'BKT_18_K': values[18.], 'difference_K': diff}
    for suffix in ('24', '40'):
        run = peak['refined_'+suffix]
        require([pt['P'] for pt in run['points']] == p, "Incomplete focused grid")
        require(run['T_BKT_18_minus_0_K'] < 0, "Refined ordering")
        require(max(run['points'], key=lambda pt: pt['T_BKT_K'])['P'] == 0, "Refined maximum")
        for pt in run['points']:
            check_bracket(pt, run['settings'])
            require(pt['BKT_method_8'] == 'root', "No bracketed BKT root")
        for pt in peak['tighter_'+suffix]['points']:
            check_bracket(pt, peak['tighter_'+suffix]['settings'])
            other = run['points'][p.index(pt['P'])]
            close(pt['T_BKT_K'], other['T_BKT_K'], 0.01)
    for pt, saved in zip(peak['refined_24']['points'], a['curves'][DISPUTED]['points'], strict=True):
        close(pt['T_pair_K'], saved['T_pair_K'])
        close(pt['T_BKT_K'], saved['T_BKT_K']['8.0'])
    # The second close comparison explains the change in the 70 GPa count.
    other = peak['other_switch']
    name = 'V_2txz|J_se_ve|dz_ch|U_zh|bs1'
    require(other['case'] == name, "Other switch")
    margins = {}
    for key in ('coarse_24', 'refined_24', 'tighter_24', 'refined_40'):
        run = other[key]
        pt0, pt70 = run['points']
        require(pt0['P'] == 0. and pt70['P'] == 70., "Pressure comparison")
        close(pt0['T_BKT_K'], peak[key]['points'][0]['T_BKT_K'])
        margin = pt70['T_BKT_K'] - pt0['T_BKT_K']
        close(margin, run['T_BKT_70_minus_0_K'])
        require((margin > 0) == (key in ('coarse_24', 'refined_40')), "Mesh sensitivity")
        if key == 'refined_24':
            for pt in (pt0, pt70):
                saved = a['curves'][name]['points'][p.index(pt['P'])]
                close(pt['T_BKT_K'], saved['T_BKT_K']['8.0'])
        margins[key] = margin
    result = {'core_count': len(table), 'other_switch_BKT_70_minus_0_K': margins, 'BKT_methods': dict(methods), 'focused_comparison': focused,
              'flagged_steps_case_P_count_refOK': flags, 'by_curve': table}
    for kind in ('pair', 'BKT'):
        histogram = Counter(r[kind+'_argmax_GPa'] for r in table.values())
        result[kind+'_minimum_max_minus_18_K'] = min(r[kind+'_max_minus_18_K'] for r in table.values())
        result[kind+'_argmax_counts_GPa'] = {str(int(k)): histogram[k] for k in p}
        result[kind+'_range_K'] = [fn(x for line in all_values['T_'+kind] for x in line) for fn in (min, max)]
    return result


def check_other_sweeps(tr):
    """Check bracket widths and temperature conventions outside the main grid."""
    meta, a = tr['meta'], tr['A_bulk_pressure']
    summary = {}
    auxiliary = [key for key in a['curves'] if key not in a['core_keys']]
    require(len(auxiliary) == 15, "Auxiliary bulk cases")

    def inspect(rows, settings, expected):
        methods, flags = Counter(), []
        for key, index, pt in rows:
            tp = pt['T_pair_K']
            close(pt['T_0p3_K'], .3 * tp)
            methods[pt['BKT_method_8']] += 1
            threshold = 0.625 if 'bs0625' in key else 1.
            if pt['unconverged_steps'] or not pt['ref_converged']:
                flags.append([key, index])
            if tp == 0:
                require(pt['bs_eig_Tmin'] < threshold and pt['BKT_method_8'] == 'no_pair',
                        "Undetected pairing diagnostic")
                close(pt['T_BKT_K']['8.0'], 0.)
                continue
            lo, hi = pt['T_pair_bracket_K']
            close(tp, (hi+lo)*.5)
            require(pt['bs_eig_lo'] >= threshold > pt['bs_eig_hi'], "Bracket threshold")
            require(pt['BKT_method_8'] in ('root', 'upper_cap', 'low_T_estimate'),
                    "Missing stiffness diagnostic")
            limit = settings['tol_rel']*lo
            if settings['tol_abs']:
                # All film hopping energies are at most 0.49842 eV. Recover
                # the actual value from the film pressure table or use E's 0.468.
                t = tr['D_film_pressure']['inputs']['t_P'][index] if 'P' in pt else .468
                limit = max(settings['tol_rel']*lo, settings['tol_abs']*t*EV_TO_K)
            require(0 <= hi-lo <= limit+1e-9, "Temperature width")
        require(sum(methods.values()) == expected, "Missing trajectory points")
        return {'points': expected, 'BKT_methods': dict(methods), 'flags_case_index': flags}

    for key in auxiliary:
        curve = a['curves'][key]
        bkt = [pt['T_BKT_K']['8.0'] for pt in curve['points']]
        peak = curve['metrics_TBKT_vs_mid']
        close(max(bkt), peak['T_peak_K'])
        if max(bkt) > 0:
            close(a['P_grid'][bkt.index(max(bkt))], peak['P_peak_GPa'])
        else:
            require(peak['P_peak_GPa'] is None and peak['T80_over_Tpeak'] is None,
                    "A flat zero trajectory has no assigned peak")
    sensitivity = ((k, i, pt) for k in auxiliary
                   for i, pt in enumerate(a['curves'][k]['points']))
    hoppings = (('t2_t3', i, pt) for i, pt in enumerate(a['realistic_t2t3_check']))
    summary['auxiliary_bulk'] = inspect(sensitivity, meta['bulk_bisection'], 150)
    summary['longer_range_hopping'] = inspect(hoppings, meta['bulk_bisection'], 5)
    for section, data_key, n in [('D_film_pressure', 'curves', 90),
                                 ('E_film_doping', 'dsb_curves', 138)]:
        rows = ((k, i, pt) for k, pts in tr[section][data_key].items()
                for i, pt in enumerate(pts))
        summary[section] = inspect(rows, meta['film_bisection'], n)
    return summary


def check_shapley(tr):
    # Independent from the subset weights in the production code.
    res = []
    a = tr['A_bulk_pressure']
    for key, cases in tr['B_shapley_decomposition'].items():
        ref = a['curves'][key+'|U_zh|bs1']['points']
        for case, start, end in [('rise_15_to_30', 15., 30.), ('fall_30_to_80', 30., 80.)]:
            d = cases[case]
            values = d['T_by_bitmask_K']
            require(len(values) == 32, "Shapley coalition count")
            players = d['players_lsb_first']
            phi = [0.]*5
            for order in permutations(range(5)):
                state = 0
                for j in order:
                    new = state | (1 << j)
                    phi[j] += (values[new]-values[state])/120
                    state = new
            for j, name in enumerate(players):
                close(phi[j], d['shapley_K'][name])
                close(values[1 << j]-values[0], d['single_swap_from_a_K'][name])
            for idx, bound, k in [(0, start, 'T_a_K'), (-1, end, 'T_b_K')]:
                close(values[idx], ref[a['P_grid'].index(bound)]['T_pair_K'])
                close(values[idx], d[k])
            close(values[-1]-values[0], d['Delta_T_K'])
            close(d['sum_shapley_K'], sum(phi))
            res.append(abs(sum(phi)-d['Delta_T_K']))
    require(max(res) < 1e-10, "Attribution residual")
    return {'intervals': len(res), 'permutations_per_interval': 120,
            'max_permutation_sum_error_K': max(res)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate revision_checks.json')
    args = parser.parse_args()
    tr = read('trajectories_results.json')
    require(read('result.json')['verdict'] == 'partial', "Verdict")
    cert = {
        'occupation_complex_vs_real_max_error': check_occupation_sum(),
        'film': check_strain(tr, read('supplement_checks.json')),
        'Hund_nk128_pair_K': check_hund_grid(tr, read('hund_grid_check.json')),
        'bulk': check_bulk(tr, read('bulk_peak_checks.json')),
        'other_sweeps': check_other_sweeps(tr),
        'shapley': check_shapley(tr),
    }
    if args.write:
        (HERE / 'revision_checks.json').write_text(json.dumps(cert, indent=2, allow_nan=False)+'\n')
    else:
        compare(cert, read('revision_checks.json'))
    print("Strain exchanges (eV)", cert['film']['Yi_exchange_eV'])
    print("Hund strain T_pair (K)", cert['film']['Hund_Yi_pair_K'])
    print("All 24 bulk maxima checked. BKT counts by GPa", cert['bulk']['BKT_argmax_counts_GPa'])
    print("Shapley checks", cert['shapley'])
    print("Consistency checks passed.")


if __name__ == '__main__':
    main()
