#!/usr/bin/env python3
"""Run or print complete, serial generation commands from ensembles.csv."""
import argparse
import csv
from pathlib import Path
import shlex
import subprocess


def manifest():
    with Path(__file__).with_name('ensembles.csv').open() as f:
        return {row.pop('glass'): row for row in csv.DictReader(f)}


def command(exe, root, name, settings, replay=None):
    cmd = [str(exe)]
    for key, value in settings.items():
        cmd.extend(['--' + key, str(value)])
    cmd.extend(['--outdir', str(Path(root) / name)])
    if replay is not None:
        cmd.extend(['--from_cfg', str(Path(replay) / name)])
    return cmd


def main():
    pars = argparse.ArgumentParser(description=__doc__)
    pars.add_argument('--exe', default='./gen_aqs')
    pars.add_argument('--out', default='data')
    pars.add_argument('--replay', help='read unloaded snapshots from a separate data directory')
    pars.add_argument('--compare', help='compare each output byte-for-byte with a separate reference directory')
    pars.add_argument('--show', action='store_true', help='print commands without running')
    pars.add_argument('--glass', choices=manifest().keys(), nargs='+')
    pars.add_argument('--start', type=int, help='override starting configuration index')
    pars.add_argument('--count', type=int, help='override count per ensemble')
    pars.add_argument('--step-factor', type=float, default=1., help='factor for strain-step tests')
    args = pars.parse_args()
    rows = manifest()
    if args.replay and Path(args.replay).resolve() == Path(args.out).resolve():
        pars.error('choose a separate output directory for replay')
    if args.compare and Path(args.compare).resolve() == Path(args.out).resolve():
        pars.error('choose a separate reference directory')
    for name in args.glass or rows:
        row = rows[name]
        if args.start is not None:
            row['seed_start'] = str(args.start)
        if args.count is not None:
            row['n_cfg'] = str(args.count)
        if args.step_factor != 1:
            row['dgamma'] = str(float(row['dgamma']) * args.step_factor)
        cmd = command(args.exe, args.out, name, row, args.replay)
        print(shlex.join(cmd), flush=True)
        if not args.show:
            subprocess.run(cmd, check=True)
            if args.compare:
                start = int(row['seed_start'])
                for i in range(start, start + int(row['n_cfg'])):
                    for suffix in ('cfg', 'lbl', 'csv', 'evt'):
                        rel = Path(name) / f'c{i}.{suffix}'
                        if (Path(args.out)/rel).read_bytes() != (Path(args.compare)/rel).read_bytes():
                            raise ValueError(f'reference differs at {rel}')
                print(f"{name} reference comparison passed for n={row['n_cfg']}", flush=True)


if __name__ == '__main__':
    main()
