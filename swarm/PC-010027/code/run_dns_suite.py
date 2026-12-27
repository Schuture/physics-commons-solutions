"""
Driver script to regenerate any or all of the six 3D forced HIT DNS runs
defined in data/dns_run_configs.json using hit_dns_solver.py.

Usage:
  NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 python3 submission/code/run_dns_suite.py \
      --out-dir dns_runs --threads 2
  # Or run specific cases:
  NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 python3 submission/code/run_dns_suite.py \
      --out-dir dns_runs --runs Re14_N64 Re20_N64 --threads 2
"""

import argparse
import json
import os
import time
from hit_dns_solver import run_simulation


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_cfg = os.path.normpath(os.path.join(script_dir, '..', 'data', 'dns_run_configs.json'))

    parser = argparse.ArgumentParser()
    parser.add_argument('--config', default=default_cfg)
    parser.add_argument('--out-dir', default='dns_runs')
    parser.add_argument('--runs', nargs='*', default=None, help='Subset of run names (default: all)')
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--no-fftw', action='store_true', help='Force scipy.fft backend instead of FFTW3')
    args = parser.parse_args()

    spec = json.load(open(args.config))
    common = spec['common']
    run_cfgs = []
    for rc in spec['runs']:
        merged = dict(common)
        merged.update(rc)
        if args.runs is None or merged['name'] in args.runs:
            run_cfgs.append(merged)

    if not run_cfgs:
        raise ValueError(f'No matching runs found for {args.runs}')

    os.makedirs(args.out_dir, exist_ok=True)
    t0 = time.perf_counter()
    metas = {}
    for cfg in run_cfgs:
        run_out = os.path.join(args.out_dir, cfg['name'])
        meta = run_simulation(cfg, run_out, threads=args.threads, use_fftw=(not args.no_fftw), verbose=True)
        metas[cfg['name']] = meta

    total_sec = time.perf_counter() - t0
    print(f'\nCompleted {len(run_cfgs)} DNS runs in {total_sec/60.0:.2f} min.', flush=True)
    summary_path = os.path.join(args.out_dir, 'suite_summary.json')
    with open(summary_path, 'w') as f:
        json.dump(metas, f, indent=2)
    print(f'Saved {summary_path}', flush=True)


if __name__ == '__main__':
    main()
