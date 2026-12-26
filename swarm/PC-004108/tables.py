#!/usr/bin/env python3
"""Render or check the numerical tables without retyping rounded values."""
import argparse
from collections import Counter
import numpy as np
from summarize_all import geometry as block_geometry
from analyze_csp import steinhardt, label_motif
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORDER = ('fm3m', 'flex_fm3m', 'q_r5', 'q_r0', 'st_r0', 'repeat_q_r5')
CONTROL = ('q_r5', 'q_r0', 'st_r0')


def tab(headers, rows):
    lines = ['| ' + ' | '.join(headers) + ' |',
             '|---|' + '---:|'*(len(headers)-1)]
    for row in rows:
        if len(row) != len(headers):
            raise ValueError('missing value')
        lines.append('| ' + ' | '.join(map(str, row)) + ' |')
    return '\n'.join(lines)


def label(s):
    return '`' + s + '`'


def diff(x, se):
    return f'{x:+.2f} ± {se:.2f}'.replace('-', '−')


def f(r):
    return f"{r['f_PFV']:.2f} ± {r['se_groups4']:.2f}".replace('-', '−')



def screen(_):
    rows = []
    for tag, mode, beads, caption in [('q', 'quantum', 4, 'Quantum, 50 K'),
                                       ('st', 'static', 1, 'Quench to 0.5 K')]:
        d = json.loads((HERE/'search'/f'fresh_{tag}.json').read_text())
        cases = d['candidates']
        if (d['mode'], d['qH'], d['T'], d['P_GPa'], d['Trotter_P'],
            d['rc_search'], d['seed']) != (mode, .06, 50, 0, beads, 8.5, 2026):
            raise ValueError('unexpected screen conditions')
        if (len(cases) != 64 or len({r['id'] for r in cases}) != 64
            or Counter(r['Z'] for r in cases if not r['mutated']) != {1:8, 2:12, 4:16, 8:12}
            or any(a['H_pm']>b['H_pm'] for a,b in zip(cases,cases[1:]))):
            raise ValueError('unexpected search sample')
        lab = [label_motif(*steinhardt(r['cell'], r['cent'], 4.8)) for r in cases[:30]]
        count = ' / '.join(str(lab.count(k)) for k in ('FCC', 'HCP', 'BCC'))
        rows.append((caption, beads, count, f"{cases[0]['id']}, {lab[0]}-like",
                     f"{cases[0]['U_pm']:.2f}".replace('-', '−')))
    return tab(('Fresh search', 'Beads', 'Top 30, FCC / HCP / BCC-like',
                'Lowest screen, ID and motif', 'Mean U/N (K)'), rows)


def posted():
    # The withdrawn values used the displayed, two-decimal energies.
    raw = json.loads((HERE/'archive'/'summary.json').read_text())
    def old(k):
        return round(raw['fe_50K_P8_'+k]['f_PFV'], 2)
    return {k: round(old(k)-old('fm3m'), 2) for k in CONTROL}


def estimates(data):
    keys = ('N', 'V_pm', 'F_pm', 'f_PFV', 'se_groups4', 'delta_vs_fm3m',
            'delta_se_groups4', 'delta_vs_flex', 'delta_flex_se_groups4',
            'fixed_minus_flex', 'fixed_minus_flex_se')
    return {k: {name: round(r[name], 2) for name in keys if name in r}
            for k, r in data.items() if k in ORDER}


def energy(data):
    rows = []
    for key in ORDER:
        if key not in data:
            continue
        r = data[key]
        rows.append((label(key), r['N'], f"{r['V_pm']:.2f}", f"{r['F_pm']:.2f}".replace('-', '−'),
                     f(r), 'reference' if key == 'fm3m' else diff(r['delta_vs_fm3m'], r['delta_se_groups4']),
                     'reference' if key == 'flex_fm3m' else diff(r['delta_vs_flex'], r['delta_flex_se_groups4'])))
    return tab(('Start', 'N', 'V/N (Å³)', 'F/N', 'f_PFV', 'Δ vs cubic', 'Δ vs flexible FCC start'), rows)


def counts(g):
    return f"{g['fcc']}/{g['hcp']}/{g['other']}"


def geometry(data):
    rows = []
    for key in ORDER:
        if key not in data:
            continue
        r = data[key]
        g = r['final_shell']
        rows.append((label(key), f"{100*r['max_abs_log_shape']:.2f}", counts(g),
                     f"{g['q4']:.3f}/{g['q6']:.3f}", f"{r['L_mean']:.3f}",
                     f"{r['L_site_max']:.3f}", f"{r['prob_neg']:.3f}"))
    return tab(('Start', '100 S', 'FCC/HCP/other', 'Q₄/Q₆', 'Mean L', 'Max L', 'Pr(c < 0)'), rows)


def constrained(data):
    rows = []
    for key in CONTROL:
        if 'fixed_'+key not in data or key not in data:
            continue
        r = data[key]
        fixed = data['fixed_'+key]
        rows.append((label(key), f'{posted()[key]:+.2f}', f(fixed), diff(fixed['delta_vs_fm3m'], fixed['delta_se_groups4']),
                     diff(r['fixed_minus_flex'], r['fixed_minus_flex_se'])))
    return tab(('Start', 'Withdrawn Δ vs cubic', 'Fixed shape f_PFV', 'Fixed minus cubic FCC', 'Fixed minus relaxed start'), rows)


def halves(data):
    rows = []
    for key in ORDER:
        if key not in data:
            continue
        r = data[key]
        rows.append((label(key), counts(r['first']), counts(r['last']), f"{100*r['half_shape']:.2f}",
                     f"{r['half_rms_nonaffine_A']:.3f}", f"{r['half_delta_V']:+.2f}"))
    return tab(('Start', 'First half', 'Second half', '100 S between halves',
                'Site RMS (Å)', 'Δ(V/N) (Å³)'), rows)


def audit(data, fits):
    items = [k for k in ORDER if k in data] + [k for k in sorted(data) if k not in ORDER]
    rows, shapes, maps, cells, stability = [], [], [], [], []
    def tri(h):
        return ' / '.join(', '.join(f'{x:.3f}' for x in row[:i+1])
                          for i, row in enumerate(h))
    for k in items:
        r = data[k]
        raw = json.loads((HERE/'runs'/f'{k}.json').read_text())
        if k in ORDER:
            cells.append((label(k), tri(raw['input_cell']), tri(raw['ti_cell']),
                          f"{r['rms_nonaffine_A']:.3f}", f"{r['P_inst_GPa']:+.4f}"))
            for a in fits[k]['ti']:
                # Keep the same index, origin and site labels across the two windows.
                sites = np.asarray(a['sites_times_12'])/12 + np.asarray(a['translation'])
                f_pred = sites @ np.linalg.inv(a['matrix'])
                rms = []
                for blocks in [raw['cell_blocks'][:10], raw['cell_blocks'][10:]]:
                    h, x, _ = block_geometry(blocks)
                    rms.append(np.sqrt(np.mean(np.sum((x - f_pred @ h)**2, axis=1))))
                stability.append((label(k), a['lattice'].upper(), f"{rms[0]:.3f}",
                                  f"{rms[1]:.3f}", f"{a['rms_A']:.3f}"))
        accepted, tried = min(zip(r['swap_accepts'], r['swap_attempts']),
                              key=lambda a: a[0]/a[1])
        rows.append((label(k), r['seed'], f"{r['F_se_naive']:.2f}", f"{r['F_se_joint']:.2f}",
                     f"{r['se_pairs']:.2f}", f"{r['se_groups4']:.2f}",
                     f"{r['TI_half_delta']:+.2f}", f"{accepted}/{tried}"))
        shapes.append((label(k), f"{r['npt_eq']} + {r['npt_prod']}",
                       ', '.join(f'{a}/{b}' for a, b in zip(r['shape_accepts'], r['shape_attempts'])) if r['strain'] else 'fixed',
                       counts(r['shell_115']), counts(r['final_shell']), counts(r['shell_125'])))
        for which in ('input', 'ti'):
            for a in fits[k][which]:
                maps.append((label(k), which, a['lattice'].upper(), f"{a['max_log_strain']:.4f}",
                             f"{a['rms_A']:.3f}", f"{a['max_A']:.3f}", label(str(a['matrix']))))
    return '\n\n'.join((
        '# Diagnostics for the 50 K runs',
        'Generated by `tables.py` from `summary.json` and `lattice_fits.json`. '
        'The primary observations and their limitations are in `solution.md`.',
        '## TI sampling',
        'Entries are in K per molecule. The first SE ignores inter-node covariance. '
        'The next three use the weighted sum across simultaneous nodes before estimating the SE '
        'from groups of 1, 2 or 4 blocks. A block is 20 sweeps. The half change is the second '
        'half minus the first half of TI. The last column gives the least successful adjacent '
        'swap count over attempts for that edge, including warm-up. In particular, zero swaps '
        'across an edge preclude a full round trip. No column bounds systematic errors.',
        tab(('Start', 'Seed', 'Naive SE', 'Joint, 1', 'Joint, 2', 'Joint, 4', 'Half change', 'Min swaps'), rows),
        '## Cell sampling and shell sensitivity',
        'Sweeps are equilibration + production. Acceptances cover production only, in the order '
        'two log length changes followed by three shears. Shell counts are FCC/HCP/other on '
        'the TI centers for three cutoff factors multiplying the ideal nearest-neighbor distance.',
        tab(('Start', 'Sweeps', 'Shape accepts/attempts', '1.15', '1.20', '1.25'), shapes),
        '## Cells used for integration',
        'The three direct vectors in Å are separated by slashes, with trailing zeros omitted '
        'above the diagonal. RMS is the distance between the TI sites and the input sites '
        'mapped affinely into the TI cell, averaged in quadrature over molecules. '
        'The last column is a smooth virial diagnostic in GPa. It omits cutoff impulses. '
        'All runs use zero external pressure in the Metropolis acceptance tests.',
        tab(('Start', 'Input rows (Å)', 'TI rows (Å)', 'RMS (Å)', 'Smooth pressure'), cells),
        '## Periodic assignments',
        'A row witnesses one possible assignment to *all* sites. A large strain or residual '
        'indicates a poor fit. Alternative assignments can exist. The search is heuristic, '
        'so an omitted row carries no exclusion. The input for a search record is first fitted '
        'in the deposited small cell. All rows are checked in the tiled periodic cell. '
        'The site indices and translations in `lattice_fits.json` allow verification without a search.',
        tab(('Start', 'Cell', 'Template', 'Max log strain', 'RMS (Å)', 'Max (Å)', 'Integer matrix'), maps),
        '## Stability of the TI site assignment',
        'For each reported fit of a TI geometry, hold the integer assignment and origin '
        'fixed in fractional coordinates and apply the cell of each production half. '
        'Entries are RMS residuals in Å. A good match to the full mean can conceal drift.',
        tab(('Start', 'Template', 'First half', 'Second half', 'Full window'), stability)
    )) + '\n'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--update', action='store_true', help='replace the marked tables and diagnostics')
    args = p.parse_args()
    d = json.loads((HERE/'summary.json').read_text())
    fits = json.loads((HERE/'lattice_fits.json').read_text())
    if set(fits) != set(d):
        raise ValueError('expected fits for each record')
    sol = HERE/'solution.md'
    text = sol.read_text()
    for name, render in [('search', screen), ('energy', energy), ('geometry', geometry), ('halves', halves), ('controls', constrained)]:
        l, r = '<!-- '+name+' -->', '<!-- /'+name+' -->'
        before, body = text.split(l)
        _, after = body.split(r)
        text = before+l+'\n\n'+render(d)+'\n\n'+r+after
    detail = HERE/'diagnostics.md'
    diagnostics = audit(d, fits)
    result = HERE/'result.json'
    record = json.loads(result.read_text())
    record['finite_cell_estimates'] = estimates(d)
    if args.update:
        result.write_text(json.dumps(record, indent=2, ensure_ascii=False, allow_nan=False)+'\n')
        sol.write_text(text)
        detail.write_text(diagnostics)
    elif (text != sol.read_text() or diagnostics != detail.read_text()
          or record != json.loads(result.read_text())):
        raise ValueError('tables differ, check inputs before running tables.py --update')
    print('Tables verified for', len(d), 'runs')


if __name__ == '__main__':
    main()

