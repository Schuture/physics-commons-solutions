"""Check stored outputs and build result.json from them with --write.

Uses only Python's standard library. There is no network or hidden input.
This checks internal consistency and numerical regressions, not model validity.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

BASE = Path(__file__).resolve().parent
MODEL_SHA256 = 'b634d93b1bc2f971bf00cd60bde4d1e20ea75d37b5ef3dc34bbcfcef7f2569e5'
CHECKPOINT_URL = ('https://raw.githubusercontent.com/CCNU-CGC-py/CGC-Py-DIS-LO/'
                  '3711d3f09abb64a966b1d87981d34fd922befcff/model_ciBK_best.pt')
CHANNELS = ('dijet_R04', 'dijet_R08', 'dihadron', 'fiducial_deta3')
PRIMARY = ('dijet_R0.4', 'leading_hadrons', 'dihadron_scaled', 'fid_de3.0')


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def close(a, b, tol=1.e-11):
    require(math.isfinite(float(a)) and abs(float(a)-float(b)) <= tol,
            f'{a} disagrees with {b} (absolute tolerance {tol})')


def read_json(name):
    def invalid(value):
        raise ValueError(f'Non-finite number {value} in {name}')
    return json.loads((BASE/name).read_text(), parse_constant=invalid)


def read_csv(name):
    with (BASE/name).open(newline='') as source:
        return list(csv.DictReader(source))


def row_key(r, ch):
    return (float(r['sqrt_s']), float(r['Q2']), float(r['P_T']), ch)


def width_test(r):
    p, a = float(r['ep_rms']), float(r['eA_rms'])
    require(0 < p <= .3*math.pi and 0 < a <= .3*math.pi, 'RMS outside window')
    close(r['d_rms'], a-p)
    if 'rel_pct' in r:
        close(r['rel_pct'], 100*(a/p-1))
    if 'r_rms' in r:
        close(r['r_rms'], a/p)


def audit_grids(finite):
    slices = set()
    for file, name in [('dijet_scan.csv', None), ('dihadron_scan.csv', 'dihadron'),
                       ('fiducial_scan.csv', 'fiducial_deta3')]:
        for r in read_csv(file):
            ch = name or {'0.4': 'dijet_R04', '0.8': 'dijet_R08'}[r['R_jet']]
            key = row_key(r, ch)
            require(key not in slices, f'duplicate slice {key}')
            slices.add(key)
            require(r['selection'] == 'equal_parton_pT_slice', f'unlabelled slice {key}')
            close(r['p1T'], r['P_T'])
            close(r['p2T'], r['P_T'])
            width_test(r)
    require(len(slices) == 724, 'incorrect slice grid size')
    integrated = {}
    skipped = []
    outside = []
    for r in read_csv('imbalance_scan.csv'):
        key = row_key(r, r['channel'])
        energy, q2, P, ch = key
        require(key not in integrated, f'duplicate integrated entry {key}')
        integrated[key] = r
        require(r['selection'] == 'integrated_imbalance', f'unlabelled integral {key}')
        close(r['pT_min'], .75*P)
        close(r['pT_max'], 1.25*P)
        close(r['q_min'], .02)
        close(r['q_max'], .85*P)
        close(r['xg'], (q2+4*P*P)/(.85*energy**2))
        close(r['xB'], q2/(.85*energy**2))
        if r['status'] == 'negative_in_acceptance':
            require(not r['d_rms'] and not r['rel_pct'] and float(r['min_cut_over_peak']) < 0,
                    f'invalid width reported {key}')
            skipped.append(key)
            continue
        require(r['status'] == 'ok' and float(r['min_cut_over_peak']) >= 0,
                f'unchecked positivity {key}')
        if float(r['min_full_over_peak']) < 0:
            outside.append(key)
        width_test(r)
        if (energy, q2, P) == (90., 4., 4.):
            for col in ('ep_rms','eA_rms','d_rms','rel_pct'):
                close(r[col], finite[ch][col])
    require(set(integrated) == slices, 'grid coordinate mismatch')
    require(all(key[-1] == 'dijet_R08' for key in outside), 'unexpected out-of-cut failure')
    extrema = {}
    for ch in CHANNELS:
        viable = [v for k, v in integrated.items()
                  if k[-1] == ch and k[0] <= 90 and v['status'] == 'ok']
        top = max(viable, key=lambda t: float(t['d_rms']))
        extrema[ch] = {k: float(top[k]) for k in ('sqrt_s', 'Q2', 'P_T', 'xg', 'd_rms')}
    return dict(points_per_channel=len(slices)//4,
                equal_parton_pT_slice_rows=len(slices), finite_cut_rows=len(integrated),
                finite_cut_shifts=len(integrated)-len(skipped),
                negative_only_outside_cuts=len(outside),
                withheld_sqrt_s_Q2_P_channel=[list(k) for k in skipped],
                largest_finite_cut_shifts_up_to_90_GeV=extrema)


def event_entry(scenario, k):
    def lookup(t):
        sample = scenario[t]
        special = {
            'parton': 'parton_dphi', 'dijet_R04_sym': 'dijet_R04_sym',
            'dihadron_2609': 'dihadron_2609cut',
            'dihadron_2609_ch': 'dihadron_2609cut_charged',
            'fid_det_3.0': 'fiducial_det_3p0',
        }
        if k in special:
            return sample[special[k]]
        if k.startswith('dijet_R'):
            return sample['dijets'][k[7:]]
        if k.startswith('fid_de'):
            return sample['fiducial'][k[6:]]
        return sample[k]
    p, a = lookup('ep'), lookup('eA')
    d = scenario['delta'][k]
    close(d['d_rms'], a['sigma_rms']-p['sigma_rms'])
    close(d['rel_pct'], 100*(a['sigma_rms']/p['sigma_rms']-1))
    close(d['stat_err_quadrature'], math.hypot(p['stat_err_individual'], a['stat_err_individual']))
    for v in (p, a):
        require(0 < v['sigma_rms'] <= .3*math.pi and v['n'] > 0, f'invalid {k} RMS')
    if 'lT_rms' in p:
        close(d['d_lT_rms'], a['lT_rms']-p['lT_rms'])
        close(d['lT_rel_pct'], 100*(a['lT_rms']/p['lT_rms']-1))
    se = d['stat_err']
    require(abs(a['stat_err']-p['stat_err']) - 1e-12 <= se <=
            a['stat_err']+p['stat_err']+1e-12, f'inconsistent paired errors for {k}')
    return dict(ep_rms=p['sigma_rms'], eA_rms=a['sigma_rms'], n_ep=p['n'], n_eA=a['n'],
                d_rms=d['d_rms'], rel_pct=d['rel_pct'], paired_MC_se=se)


def collect():
    ckpt = (BASE/'model_ciBK_best.pt').read_bytes()
    require(hashlib.sha256(ckpt).hexdigest() == MODEL_SHA256, 'unexpected checkpoint')
    validated = read_json('validation_results.json')
    for key in ('A1_identity_check','A1_LO_identity_check'):
        for ratio in validated['cal_2308'][key]:
            close(ratio, 1.)
    slices = read_json('scan_results.json')
    mid = next(b for b in slices['benchmarks'] if b['label'] == 'EIC_90_midPT')
    controls = {}
    for ch, d in mid['channels'].items():
        r = d['central']
        width_test(r)
        controls[ch] = {k:r[k] for k in ('ep_rms', 'eA_rms', 'd_rms')}
    analytic = read_json('imbalance_results.json')
    finite = analytic['selections']['standard']['channels']
    grid = audit_grids(finite)
    require(len(grid['withheld_sqrt_s_Q2_P_channel']) ==
            len(analytic['positivity_check']['refined_fiducial']), 'unverified withheld rows')
    for group in analytic['selections'].values():
        for entry in group['channels'].values():
            width_test(entry)
    for entry in analytic['equal_slice_with_q_cut'].values():
        width_test(entry)
    for variations in analytic['variations'].values():
        for group in variations.values():
            for entry in group.values():
                if entry['status'] == 'ok':
                    width_test(entry)
                else:
                    require(entry['status'] == 'negative_in_acceptance' and
                            entry['d_rms'] is None and entry['min_cut_over_peak'] < 0,
                            'invalid model variation flag')
    for row in analytic['positivity_check']['refined_fiducial']:
        require(row['result']['status'] == 'negative_in_acceptance', 'refinement changed sign')
        require([row['sqrt_s'],row['Q2'],row['P'],'fiducial_deta3']
                in grid['withheld_sqrt_s_Q2_P_channel'], 'missing fiducial flag')
    for ch, r in finite.items():
        width_test(r)
        close(analytic['convergence']['equal_targets_d_rms'][ch], 0.)
        for k in ('coarse','standard','fine','fine_tables','original_ogata','finer_ogata'):
            test = analytic['convergence']['rules'][k]['channels'][ch]
            close(test['d_rms'], r['d_rms'], 1.e-5)
    cartesian = read_json('cartesian_results.json')
    for ch in ('dijet_R04', 'dihadron'):
        ref = analytic['convergence']['rules']['original_ogata']['channels'][ch]
        tests = [a for a in cartesian['results'] if a['channel'] == ch]
        require([a['order'] for a in tests] == [48,96,192], 'missing Cartesian projection')
        for a in tests:
            width_test(a)
            close(a['abs_shift_difference_from_polar'], abs(a['d_rms']-ref['d_rms']))
        close(tests[-1]['d_rms'], ref['d_rms'], 2e-6)
    events = read_json('pythia_fastjet_results.json')
    scenarios = {d['name']:d for d in events['scenarios']}
    require(len(events['scenarios']) == len(scenarios) == 17, 'incomplete scenario list')
    for scenario in scenarios.values():
        for target in ('ep', 'eA'):
            sample = scenario[target]
            require(sample['n_events'] == scenario['parameters']['n_events'],
                    'inconsistent event count')
            require(0 < sample['n_ok'] <= sample['n_events'], 'invalid generated sample')
        for key in scenario['delta']:
            event_entry(scenario, key)
    for row in events['convergence']:
        close(row['dijet_R04']['d_rms'], row['eA_J04'] - row['ep_J04'])
        for key in ('dijet_R04', 'fid_de3'):
            require(row[key]['stat_err'] > 0, 'missing MC precision')
    require([d['n_events'] for d in events['convergence']] == [5000,15000,30000,60000],
            'incomplete statistics checks')
    full = scenarios['EIC90_S3_FULL_indep']
    for k in ('sqrt_s','Q2','P_T','y'):
        close(full['parameters'][k], mid[k])
    for target in ('ep','eA'):
        require(full[target]['n_events'] == 40000, 'wrong event count')
    primary = {k:event_entry(full,k) for k in PRIMARY}
    central = event_entry(scenarios['EIC90_WS_central'],'fid_de3.0')
    return analytic, controls, grid, primary, central


def summary(analytic, controls, grid, primary, central):
    def reading(k):
        r = primary[k]
        return f"{r['d_rms']:+.5f} +/- {r['paired_MC_se']:.5f} rad"
    finite = analytic['selections']['standard']['channels']
    bench = {
        'settings': analytic['point'],
        'window': 'abs(Delta phi - pi) <= 0.3 pi, no pedestal subtraction',
        'convention': 'RMS and errors in rad, d_rms = Au minus p, rel_pct = 100*d_rms/ep_rms',
        'MC_selection_GeV': {
            'frame': 'photon-target CM, positive axis along the photon',
            'input_q_range': [.02, 3.4],
            'parton_sharing': [.5, .5],
            'dijets': 'leading anti-kT R=0.4 jets with eta>0.2, pT1>2.6, pT2>1.8',
            'fiducial_angle': 'tag as for leading jet, sum visible particles with pT>0.0001 '
                               'and abs(eta-etaJ)<=1.5, subtract tag and require remainder pT>1.2',
            'leading_pair': 'eta>0.5, pT1>1.8, pT2>1.0, final visible hadrons for leading_hadrons '
                            'and all final visible particles for dihadron_scaled',
        },
        'MC_40000_per_target': primary,
        'MC_WS_b_le_3fm_fiducial': central,
        'integrated_effective_partons': {
            k:analytic['selections']['standard'][k] for k in ('pT_range_GeV','q_range_GeV','channels')},
        'equal_parton_pT_slice': controls
    }
    return {
        'verdict': 'partial',
        'claim': (
            'At a matched 90 GeV e+Au/e+p benchmark with Q^2=4 GeV^2, y=0.85 and P_T=4 GeV, '
            'the WW recoil model followed by Pythia 8.319 and FastJet 3.5.2 gives Au-minus-proton '
            f"away-side RMS shifts of {reading('dijet_R0.4')} for R=0.4 dijets and "
            f"{reading('fid_de3.0')} for a jet against the fiducial remainder (Delta eta=3). "
            f"Leading visible hadrons give {reading('leading_hadrons')}. "
            f"The original all-visible pair proxy gives {reading('dihadron_scaled')}. "
            'Errors are paired Monte Carlo statistics only. Experimental distinguishability is open.'),
        'analytic_selection': (
            'Integrating q dq dtheta over 0.02 <= q <= 3.4 GeV at fixed |(k1-k2)/2|=4 GeV '
            'with both effective partons in [3,5] GeV gives '
            f"{finite['dijet_R04']['d_rms']:+.5f} rad for R=0.4 dijets and "
            f"{finite['dihadron']['d_rms']:+.5f} rad for the fixed-fragmentation model. "
            'The original +0.0078 and +0.0080 rad and original scan tables are equal-parton-pT '
            'slices. Neither analytic selection is directly comparable with the event-level cuts.'),
        'benchmark': bench,
        'analytic_grid': grid,
        'closest_prior_result': (
            'Ke et al. (arXiv:2609.04964, Eq. 3) found that global recoil remains sensitive to '
            'nuclear broadening after hadronization at the EIC. Lin and Zhou (2609.02280) '
            'introduced the fiducial construction. Zheng et al. (1403.2413, Table II) identified '
            'initial showers as dominant for e+p away-side dihadron widths. Cassar et al. '
            '(2503.08447) found large initial-shower and fragmentation effects at RHIC. Duan et al. '
            '(2609.03434, Fig. 8) estimated matched dihadron widths. Caucal et al. (2512.21466) '
            'compared forward hadronic widths and areas for proton and nuclear targets. '
            'The contribution here is numerical matched jet and fiducial-recoil angular width differences.'),
        'still_open': (
            'A distinguishable EIC window requires control of target and radiation modeling, '
            'full pair kinematics and other hard channels, target remnants and breakup, '
            'energy loss, higher orders, detector and centrality response, rates and backgrounds.'),
        'weakest_step': (
            'The back-to-back model extends to q/P=0.85. Dipole scaling and nonperturbative '
            'smearing affect the shifts. The analytic fiducial proxy has weak perturbative '
            'suppression at P=4 GeV. Negative spectra inside cuts are flagged in the finite grid.'),
        'searches': (
            'See solution.md section 2 for the closest prior work, section 3 for the '
            'back-to-back calculations (arXiv:2308.00022, 2405.19404), and README.md for the dipole input.'),
        'verification': (
            'Run bash run_all.sh for the calculations and python3 verify_results.py for '
            'offline consistency checks. See imbalance_results.json for cut, quadrature, '
            'target-model and identical-target tests and pythia_fastjet_results.json for MC statistics.'),
        'checkpoint': dict(file='model_ciBK_best.pt', url=CHECKPOINT_URL, sha256=MODEL_SHA256),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='Regenerate result.json from the data.')
    args = parser.parse_args()
    data = summary(*collect())
    if args.write:
        (BASE/'result.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    else:
        require(read_json('result.json') == data, 'result.json is stale, run verify_results.py --write')
    print('Checkpoint, grid selections, RMS shifts, quadrature, null tests, MC summaries and result.json agree.')


if __name__ == '__main__':
    main()
