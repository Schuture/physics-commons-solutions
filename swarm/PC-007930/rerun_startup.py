#!/usr/bin/env python3
"""Compare fresh EPM runs with the archived numerical summaries.

Default: four original spot checks and the 0.003, L=128 drift example.
--review: all 32 driven points tabulated from 03/03b and the 11-run-set T sweep.
The replay series and extended-window runs have their own commands.
"""
import argparse
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
DATA = HERE / 'epm_data'


def archived(fname):
    for line in (DATA / fname).read_text().splitlines():
        if line.startswith('SUMMARY '):
            fields = dict(token.split('=', 1) for token in line.split()[1:])
            key = int(fields['L']), float(fields['T']), float(fields['gdot'])
            yield fields['mode'], key, int(fields['nruns']), line


def driven():
    for file in ['03_main_grid.txt', '03b_main_tail.txt']:
        for mode, key, n, line in archived(file):
            if mode != 'dyn':
                continue
            L, T, gd = key
            if file == '03_main_grid.txt':
                end = 1.25 if gd == .03 else (.98 if T == .01 else 1.15)
            else:
                end = .98 if T == .01 else 1.20
            yield key, (302 if L == 512 else 301), n, end, 600, line
    for mode, key, n, line in archived('04_highT_steady.txt'):
        L, T, gd = key
        if mode == 'dyn' and L == 64 and gd == .001:
            end = {.05: .75, .08: .60, .10: .55}.get(T, 1.)
            yield key, 401, n, end, 500, line


def choose(key, seed, review):
    L, T, gd = key
    if review:
        if seed == 401:
            return True
        if T not in (0., .01):
            return False
        return ((gd in (.03, .01, .003) and L in (64, 128, 256, 512)) or
                (gd == .001 and L in (64, 128, 256)) or
                (gd == .0001 and L == 128))
    return seed == 301 and key in [(64, 0., .001), (64, .01, .001),
                                    (128, 0., .03), (128, 0., .003)]


def check(binary, args, expected):
    print('Checking', ' '.join(args), flush=True)
    actual = subprocess.check_output([binary] + args, text=True)
    def numeric(s):
        return re.sub(r' elapsed=\S+', '', s.strip())
    if numeric(actual) != numeric(expected):
        raise ValueError(f'Summary mismatch.\nArchived: {expected}\nFresh: {actual}')
    print(actual.strip(), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('--review', action='store_true', help='rerun the tabulated startup points')
    args = parser.parse_args()
    binary = args.binary.resolve()
    if not args.review:
        expected, = [line for mode, (L, T, gd), n, line in archived('02_tau_sb.txt')
                     if mode == 'tau_sb' and L == 64 and T == 0 and n == 60]
        check(binary, ['mode=tau_sb', 'L=64', 'R=0.08', 'T=0', 'dt=0.05',
                       'nruns=60', 'seed=201', 'gmax=1.1'], expected)
    cases = [c for c in driven() if choose(c[0], c[1], args.review)]
    if len(set((c[0], c[1]) for c in cases)) != len(cases) or len(cases) != (43 if args.review else 4):
        raise ValueError('Unexpected coverage of startup points')
    # Prioritize the two directly discussed rates, then check the intermediate
    # rate, the thermal sweep and the other thermal comparisons.
    cases.sort(key=lambda c: (c[1] == 401, {0.003: 0, .03: 1, .01: 2}.get(c[0][2], 3),
                              c[0][1], c[0][0]))
    for (L, T, gd), seed, n, end, bins, line in cases:
        check(binary, ['mode=dyn', f'L={L}', 'R=0.08', f'T={T}', f'gdot={gd}',
                       'alpha=1.5', 'dt=0.1', f'nruns={n}', f'seed={seed}',
                       f'gmax={end}', f'nbins={bins}'], line)
    print(f'{len(cases) + int(not args.review)} summaries reproduced (elapsed time ignored).')


if __name__ == '__main__':
    main()
