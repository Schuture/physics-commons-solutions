#!/usr/bin/env python3
"""Print the numerical tables from the analyses, or check the copy in solution.md."""
import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "analysis_out"


def rounded(x, digits):
    return str(Decimal(str(x)).quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP))


def se(r, key, digits, suffix='_err'):
    """Notation m(e) with e in the last printed digits of m."""
    val = rounded(r[key], digits)
    if r[key + suffix] is None:
        return val  # One particle-glass parent has no estimated standard error.
    error = Decimal(str(r[key + suffix])).scaleb(digits)
    if error == 0:
        return val
    return f"{val}({error.quantize(Decimal(1), rounding=ROUND_HALF_UP)})"


def table(head, values):
    lines = [head, ['---:'] * len(head)] + values
    return "\n".join("| " + " | ".join(str(v) for v in row) + " |" for row in lines)


def tables():
    summary = json.loads((OUT / "epm_summary.json").read_text())
    with (OUT / "epm_main_grid.csv").open(newline='') as stream:
        grid = [r for r in csv.DictReader(stream) if r['mode'] == 'dyn']
    peak, ds, dg, tau = (r'$\sigma_{\rm pk}$', r'$\Delta\sigma$', r'$\Delta\gamma$', r'$\tau$')
    p, xi, nb, gd = ('$P$', r'$\xi$', r'$N_{\rm SB}$', r'$\dot\gamma$')
    result = {}

    def time_cell(r):
        return f"{rounded(r['tau'], 2)} [{rounded(r['med_tau'], 2)}]"

    def measurements(r):
        width = '—' if r['mode'] != 'dyn' else se(r, 'dgam1090', 5)
        return [se(r, 'dsig', 4), width, time_cell(r) if r['mode'] != 'aqs' else '—',
                se(r, 'pr_p', 4), se(r, 'xi', 2)]

    conv = []
    for field in ('dt_conv_T3e-3', 'dt_conv_T0_gd1e-2', 'dt_conv_tau_sb'):
        for r in summary[field]:
            label = 'replay' if r['mode'] == 'tau_sb' else r['gdot']
            conv.append([r['T'], label, r['dt'], int(r['nruns'])] + measurements(r))
    result['dt'] = table(['$T$', gd, r'$\Delta t$', '$n$', ds, dg, tau + ' [median]', p, xi], conv)

    limit = sorted(summary['aqs_limit_L64'], key=lambda r: -r['gdot'] if r['mode']=='dyn' else 0)
    result['aqs'] = table([gd, peak, ds, dg, tau + ' [median]', p, xi],
        [[r['gdot'] if r['mode']=='dyn' else 'AQS', se(r, 'spk', 4)] + measurements(r) for r in limit])

    result['replay'] = table(['$L$', '$n$', r'$\sigma_{\rm start}$', r'$\tau_{\rm SB}$', p, nb],
        [[int(r['L']), int(r['nruns']), se(r, 'spk', 5), se(r, 'tau', 2),
          se(r, 'pr_p', 4), se(r, 'nb', 2)] for r in summary['replay_size_scan']])

    for T in (0, 0.01):
        result[f'sizes_{T}'] = table([gd, '$L$', ds, dg, tau, p, xi, nb],
            [[r['gdot'], int(r['L']), se(r, 'dsig', 5), se(r, 'dgam1090', 5), se(r, 'tau', 2),
              se(r, 'pr_p', 5), se(r, 'xi', 2), se(r, 'nb', 2)]
             for r in summary['finite_size']['rows'] if r['T'] == T])

    # Only measurements with a changed end strain are listed. They do not
    # replace any values in the main tables.
    for label, seed in [('window_grid', False), ('window_sweep', True)]:
        window_rows = []
        for r in summary['window_checks']:
            if (r['seed'] == 401) != seed:
                continue
            ext = r['extended']
            window_rows.append([r['gdot'], r['L'], r['T'], r['nruns'],
                                f"{r['original_gmax']} → {r['extended_gmax']}",
                                se(ext, 'dsig', 5), se(ext, 'dgam1090', 5),
                                rounded(ext['med_tau'], 2), se(ext, 'pr_p', 5), se(ext, 'xi', 2)])
        result[label] = table([gd, '$L$', '$T$', '$n$', r'$\gamma_{\max}$',
                               ds, dg, 'Median ' + tau, p, xi], window_rows)

    head = [gd, '$L$', '$T$', '$n$', ds, dg, 'Median ' + tau, p, xi]
    temp_pairs = []
    for rate, L in [(1e-3, 64), (1e-3, 128), (1e-3, 256), (1e-4, 128)]:
        for T in (0., 0.01):
            r, = [r for r in grid if (float(r['gdot']), float(r['L']), float(r['T'])) == (rate, L, T)]
            temp_pairs.append([rate, L, T, int(float(r['nruns'])), se(r, 'dsig', 5),
                               se(r, 'dgam1090', 5), rounded(r['med_tau'], 2),
                               se(r, 'pr_p', 5), se(r, 'xi', 2)])
    result['paired_T'] = table(head, temp_pairs)

    result['sweep'] = table(['$T$', peak, ds, dg, 'Median ' + tau, p, xi],
        [[r['T'], se(r, 'spk', 4), se(r, 'dsig', 5), se(r, 'dgam1090', 5),
          rounded(r['med_tau'], 2), se(r, 'pr_p', 5), se(r, 'xi', 2)]
         for r in summary['thermal_sweep_L64']])

    glass = json.loads((OUT / "glass_summary.json").read_text())
    fss = {(r['N'], r['gdot']): r for r in glass['T0_fss']}
    particle_rows = []
    for N in (1024, 2048, 4096, 8192):
        row = [N, fss[N, .01]['n']]
        for rate in (.01, .003):
            r = fss[N, rate]
            if r['n'] != row[1]:
                raise ValueError(f'Particle counts differ between rates at N={N}')
            row.extend([se(r, 'pr_dump', 4, '_se'), se(r, 'xi_dump', 2, '_se')])
        particle_rows.append(row)
    result['glass'] = table(['$N$', '$n$', '`pr_dump` at 0.01', '`xi_dump` at 0.01',
                             '`pr_dump` at 0.003', '`xi_dump` at 0.003'], particle_rows)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    content = tables()
    if args.check:
        solution = (ROOT / 'solution.md').read_text()
        for name, body in content.items():
            if body not in solution:
                raise SystemExit(f"Table differs from the data: {name}")
        print(f"{len(content)} tables match solution.md.")
    else:
        for name, body in content.items():
            print(f"\n{name}\n\n{body}\n")


if __name__ == '__main__':
    main()
