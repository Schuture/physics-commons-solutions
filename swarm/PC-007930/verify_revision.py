#!/usr/bin/env python3
"""Independent standard-library checks on the archived inputs and revised analysis.

No simulation or fit code is imported. A one-dimensional profile minimization
repeats the size fit, and raw driven rows are checked against the CSV and JSON.
"""
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'epm_data'
OUT = ROOT / 'analysis_out'


def rows(name):
    for line in (DATA / name).read_text().splitlines():
        if not line.startswith('SUMMARY '):
            continue
        row = {}
        for item in line.split()[1:]:
            key, value = item.split('=')
            if key == 'elapsed':
                continue
            if key == 'mode':
                row[key] = value
                continue
            mean, _, error = value.partition('(')
            row[key] = float(mean)
            if error:
                row[key + '_err'] = float(error.rstrip(')'))
        yield row


def close(a, b, label, tol=1e-10):
    if not math.isclose(a, b, abs_tol=tol, rel_tol=0):
        raise ValueError(f'{label}: {a} differs from {b}')


def fit(data):
    """Analytically optimize amplitude at trial b, then minimize over b."""
    triples = [(r['L'], r['tau'], 1 / r['tau_err']**2) for r in data]

    def objective(b):
        q = sum(w * x**(2*b) for x, y, w in triples)
        a = sum(w * x**b * y for x, y, w in triples) / q
        chi = sum(w * (y - a*x**b)**2 for x, y, w in triples)
        return chi, a

    lo, hi = 0., 1.
    for _ in range(90):
        u = (2*lo + hi)/3
        v = (lo + 2*hi)/3
        if objective(u)[0] < objective(v)[0]:
            hi = v
        else:
            lo = u
    b = (lo + hi)/2
    chi, a = objective(b)
    # Invert J' W J for the nominal errors with absolute weights.
    xx = sum(w * x**(2*b) for x, y, w in triples)
    xy = sum(w * x**(2*b) * a * math.log(x) for x, y, w in triples)
    yy = sum(w * x**(2*b) * (a * math.log(x))**2 for x, y, w in triples)
    det = xx*yy - xy*xy
    return dict(a_pow=a, beta=b, chi2_pow=chi,
                a_pow_err=math.sqrt(yy/det), beta_err=math.sqrt(xx/det))


def check_replay(summary):
    replay = list(rows('02_tau_sb.txt'))
    scan, control = replay[:10], replay[10:]
    # The compact JSON retains physical fields, omitting dummy drive and
    # time fields in the original program's shared output format.
    for group, name in [(scan, 'replay_size_scan'), (control, 'replay_temperature_control')]:
        if len(group) != len(summary[name]):
            raise ValueError(f'Wrong sample count in {name}')
        for raw, compact in zip(group, summary[name]):
            for k, v in compact.items():
                close(raw[k], v, k)
    if [r['L'] for r in scan] != [16,24,32,48,64,96,128,192,256,384]:
        raise ValueError('Unexpected sizes in replay scan')
    if len(control) != 7 or any(r['L'] != 64 or r['nruns'] != 40 for r in control):
        raise ValueError('Unexpected replay temperature control')
    if any(r['T'] != 0 or r['mode'] != 'tau_sb' for r in scan):
        raise ValueError('Wrong protocol for the size fit')
    if any(a['spk'] <= b['spk'] for a, b in zip(scan, scan[1:])):
        raise ValueError('Starting stress did not fall along this size scan')
    calculated = fit(scan)
    heldout = fit(scan[:-1])
    calculated['holdout_384_pow'] = heldout['a_pow'] * 384**heldout['beta']
    for k, v in calculated.items():
        close(v, summary['tau_sb_fit'][k], k, tol=5e-6)
    print(f"Start stress {scan[0]['spk']:.5f} -> {scan[-1]['spk']:.5f}")
    print('Independent replay fit', ' '.join(f'{k}={v:.6f}' for k, v in calculated.items()))


def key(r):
    return (r['mode'], int(float(r['L'])), float(r['T']), float(r['gdot']))


def check_grid(summary):
    raw = list(rows('03_main_grid.txt')) + list(rows('03b_main_tail.txt'))
    grid = {key(r): r for r in raw}
    with (OUT / 'epm_main_grid.csv').open(newline='') as f:
        data = list(csv.DictReader(f))
    if len(grid) != 156 or len(data) != len(grid) or set(grid) != {key(r) for r in data}:
        raise ValueError('Grid coverage differs from the 156 source rows')
    for r in data:
        for name, val in r.items():
            if name != 'mode':
                close(grid[key(r)][name], float(val), name)
        if r['mode'] == 'dyn':
            gd = float(r['gdot'])
            for width, time in [('dgam1090','tau'), ('dgam1090_err','tau_err'), ('med_dg','med_tau')]:
                # Accommodate rounding at 5 and 4 decimal places.
                close(float(r[width]), gd * float(r[time]), width, 5.01e-6 + gd * 5.01e-5)
    fin = summary['finite_size']
    if len(fin['rows']) != 24 or len(fin['endpoint_changes']) != 12:
        raise ValueError('Unexpected size-comparison coverage')
    for r in fin['rows']:
        measured = grid['dyn', r['L'], r['T'], r['gdot']]
        for name, val in r.items():
            close(measured[name], val, name)
    for r in fin['endpoint_changes']:
        lo = grid['dyn', r['L_start'], r['T'], r['gdot']]
        hi = grid['dyn', r['L_end'], r['T'], r['gdot']]
        for name, val in r['percent_change'].items():
            close(100 * (hi[name] - lo[name])/lo[name], val, name)
    print(f'All {len(grid)} grid rows and all driven width/time identities agree.')
    for T in (0, .01):
        for gd in (.03, .01, .003):
            subset = [grid['dyn', L, T, gd] for L in [64, 128, 256, 512]]
            print(f'T={T} rate={gd} L=64,128,256,512')
            for name in ('dsig', 'dgam1090', 'tau', 'pr_p', 'xi', 'nb', 'chi_dis'):
                print(f'  {name}:', ', '.join(str(r[name]) for r in subset))
            print('  L/mean count:', ', '.join(f"{r['L']/r['nb']:.1f}" for r in subset))
    return grid


def check_windows(summary, grid):
    extended = list(rows('06_window_check.txt'))
    sweep = {key(r): r for r in rows('04_highT_steady.txt') if r['mode'] == 'dyn'}
    metadata = [dict(item.split('=') for item in line.split()[1:])
                for line in (DATA / '06_window_check.txt').read_text().splitlines()
                if line.startswith('# ')]
    packed = summary['window_checks']
    if len(extended) != 11 or len(metadata) != 11 or len(packed) != 11:
        raise ValueError('Expected eleven extended strain windows')
    for r, label, pair in zip(extended, metadata, packed):
        which = int(label['seed'])
        if which != pair['seed'] or float(label['gmax']) != pair['extended_gmax']:
            raise ValueError('Mislabeled window check')
        base = (sweep if which == 401 else grid)[key(r)]
        for name in ('L', 'T', 'gdot', 'nruns'):
            close(r[name], pair[name], name)
            close(r[name], base[name], name)
        for row, data in [(base, pair['original']), (r, pair['extended'])]:
            for name, value in data.items():
                close(row[name], value, name)
        # Check the particular unchanged T=0 records discussed in Section 5.4.
        if r['T'] == 0 and r['L'] in (128, 256, 512):
            for name in ('dsig', 'dgam1090', 'pr_p', 'xi'):
                close(base[name], r[name], name)
    print('All eleven strain extensions match the paired original and rerun fields.')


def main():
    summary = json.loads((OUT / 'epm_summary.json').read_text())
    check_replay(summary)
    grid = check_grid(summary)
    check_windows(summary, grid)
    print('Revision checks passed.')


if __name__ == '__main__':
    main()
