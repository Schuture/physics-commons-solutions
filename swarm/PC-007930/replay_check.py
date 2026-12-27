#!/usr/bin/env python3
"""Verify the two AQS-trigger ensembles in epm_data/02_tau_sb.txt.

With --binary, rerun the original commands and write the selected per-run
fields to --samples. Without it, just read the supplied CSV. Times and starting
stresses below are run-level data from the C program's runs= output.
"""
import argparse
import csv
import math
from pathlib import Path
import re
import statistics
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'epm_data' / '02_tau_sb.txt'
SAMPLES = HERE / 'epm_data' / 'replay_samples.csv'
SIZES = [(16, 60), (24, 60), (32, 60), (48, 60), (64, 60), (96, 60),
         (128, 30), (192, 30), (256, 16), (384, 6)]
TEMPS = [0, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 2e-2]
CASES = [(201, L, 0, n) for L, n in SIZES] + [(202, 64, T, 40) for T in TEMPS]
FIELDS = ['seed', 'L', 'T', 'run', 'spk', 'gpk', 'tau']


def normalize(line):
    return re.sub(r' elapsed=\S+', '', line.strip())


def generate(binary, rows):
    samples, summaries = [], []
    # Each attempt writes to scratch space. Never replace packaged samples
    # on a failed rerun.
    with tempfile.TemporaryDirectory(dir=binary.parent) as tmp:
        path = Path(tmp) / 'runs.txt'
        for idx, (seed, L, T, n) in enumerate(CASES):
            args = [binary, 'mode=tau_sb', f'L={L}', 'R=0.08', f'T={T}',
                    'dt=0.05', f'nruns={n}', f'seed={seed}', 'gmax=1.1',
                    f'runs={path}']
            actual = subprocess.check_output(args, text=True)
            summaries.append(actual.strip())
            if rows is not None and normalize(actual) != normalize(rows[idx]):
                raise ValueError(f'Replay summary mismatch.\nActual: {actual}\nExpected: {rows[idx]}')
            with path.open() as f:
                header = next(f).split()[1:]
                for line in f:
                    r = dict(zip(header, line.split()))
                    samples.append([seed, L, T, r['run'], r['sig_pk'], r['gam_pk'], r['tau_1090']])
            print(f'Replayed seed={seed} L={L} T={T} n={n}', flush=True)
    return samples, summaries


def check(samples, rows):
    measurements = {}
    for seed, L, T, run, spk, gpk, tau in samples:
        key = int(seed), int(L), float(T), int(run)
        if key in measurements:
            raise ValueError(f'Duplicate replay sample {key}')
        measurements[key] = tuple(map(float, (spk, gpk, tau)))
    if len(measurements) != sum(case[-1] for case in CASES):
        raise ValueError('Wrong number of replay samples')
    for (seed, L, T, n), summary in zip(CASES, rows):
        vals = [measurements[seed, L, T, i] for i in range(n)]
        if len({v[0] for v in vals}) < 2:
            raise ValueError(f'Expected within-size variation at L={L}')
        if seed == 201 and L == 64:
            stresses = [sample[0] for sample in vals]
            print(f'L=64 size scan, n={n}. Individual AQS trigger stresses '
                  f'range from {min(stresses):.5f} to {max(stresses):.5f}.')
        if seed == 202:
            for i, v in enumerate(vals):
                if v[:2] != measurements[seed, L, 0, i][:2]:
                    raise ValueError(f'Different pre-trigger peak at run={i}, T={T}')
        entries = dict(item.split('=', 1) for item in summary.split()[1:])
        if (int(entries['L']), float(entries['T']), int(entries['nruns'])) != (L, T, n):
            raise ValueError('Protocol mismatch with 02_tau_sb.txt')
        for index, name, decimals in [(0, 'spk', 5), (2, 'tau', 4)]:
            mean, se = map(float, entries[name][:-1].split('('))
            ys = [v[index] for v in vals]
            # Per-run values are rounded to 6 decimal places, summaries to 4 or 5.
            tol = 0.5 * 10**(-decimals) + 5.1e-7
            if (abs(statistics.mean(ys) - mean) > tol or
                    abs(statistics.stdev(ys) / math.sqrt(n) - se) > tol):
                raise ValueError(f'{name} mismatch at L={L}, T={T}, seed={seed}')
    print(f'Replay samples OK. {sum(n for _,n in SIZES)} runs over {len(SIZES)} sizes, '
          f'{len(TEMPS)} temperatures with the same 40 individual L=64 starting peaks.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, help='epm2d binary for optional rerun')
    parser.add_argument('--samples', type=Path, default=SAMPLES, help='per-run CSV')
    parser.add_argument('--summaries', type=Path, help='write new summaries instead of comparing with archived ones')
    args = parser.parse_args()
    if args.summaries:
        if not args.binary:
            parser.error('--summaries requires --binary')
        rows = None
    else:
        rows = [line for line in SOURCE.read_text().splitlines() if line.startswith('SUMMARY ')]
        if len(rows) != len(CASES):
            raise ValueError('Expected the ten sizes followed by the seven temperatures')
    if args.binary:
        samples, fresh = generate(args.binary.resolve(), rows)
        check(samples, fresh)
        if args.summaries:
            args.summaries.write_text('\n'.join(fresh) + '\n')
        with args.samples.open('w', newline='') as out:
            writer = csv.writer(out, lineterminator='\n')
            writer.writerow(FIELDS)
            writer.writerows(samples)
    else:
        with args.samples.open(newline='') as f:
            data = csv.reader(f)
            if next(data) != FIELDS:
                raise ValueError('Unexpected per-run CSV header')
            check(list(data), rows)


if __name__ == '__main__':
    main()
