#!/usr/bin/env python3
"""Recreate the small paired (S,T) records and metadata used for the revision.

Runs are serial. Temporary checkpoints let interrupted simulations resume.
Each compressed .npz contains an integer array (rows are avalanches, columns S,T)
per run and a UTF-8 JSON manifest keyed by run ID. No pickle is required.
"""
import argparse
import json
import time
from pathlib import Path
import numpy as np
import run_experiments as rexp

DATA = Path(rexp.DATA_DIR)
CACHE = Path(rexp.TMP_DIR) / 'revision'
SEEDS = (1, 2, 3, 4, 5)
PARAMS = ('N','CE','g','eta','J','D','dt','T_rec','frac')


def map_jobs():
    for seed in SEEDS:
        for i, (group, *params) in enumerate(rexp.map_configs(), start=1):
            kw = dict(zip(PARAMS, params), T_warm=1500, seed=seed,
                      dt_pop=0.5, save_pop=0, save_spikes=0, jitter=1)
            yield f'm{i:02d}_s{seed}', kw


def check_pair(pair, meta):
    assert pair.shape == (meta['n_av'], 2) and pair.dtype.kind in 'iu'
    assert (pair[:,0] >= pair[:,1]).all() and (pair[:,1] >= 1).all()
    assert int(pair[:,0].sum()) == meta['spikes_rec']
    assert pair.max(axis=0, initial=0).tolist() == [meta['max_S'], meta['max_T']]


def load_pairs(stem):
    with np.load(DATA / (stem + '.npz'), allow_pickle=False) as f:
        meta = json.loads(f['manifest'].item())
        assert set(f.files) == set(meta) | {'manifest'}
        pairs = {key: f[key] for key in meta}
    for key in pairs:
        check_pair(pairs[key], meta[key])
    return meta, pairs


def simulate(stem, jobs, fresh=False):
    rexp.compile_sim()
    CACHE.mkdir(parents=True, exist_ok=True)
    jobs = list(jobs)
    meta, pairs = {}, {}
    for i, (name, kw) in enumerate(jobs, 1):
        t0 = time.monotonic()
        path = CACHE / (name + '.npz')
        if path.exists() and not fresh:
            with np.load(path, allow_pickle=False) as f:
                assert json.loads(f['kw'].item()) == kw, 'Job changed. Run with --fresh'
                m, pair = json.loads(f['meta'].item()), f['pair']
        else:
            prefix, m = rexp.run_sim('rev_' + name, **kw)
            m.pop('wall_sec')
            pair = np.column_stack([np.fromfile(prefix + '_av' + x + '.bin',
                                                dtype=np.int32) for x in 'ST'])
            assert pair.max(initial=0) <= np.iinfo(np.uint16).max
            pair = pair.astype(np.uint16)
            check_pair(pair, m)
            temp = CACHE / (name + '.new.npz')
            np.savez_compressed(temp, kw=json.dumps(kw), meta=json.dumps(m), pair=pair)
            temp.replace(path)
            rexp.cleanup_prefix(prefix)
        check_pair(pair, m)
        meta[name] = m
        pairs[name] = pair
        print(f'{i}/{len(jobs)} {name} {time.monotonic()-t0:.1f}s '
              f"rate={m['rate_all']:.5f} chi={m['chi']:.4f} n_av={m['n_av']}", flush=True)
    assert len(meta) == len(jobs)
    dest = DATA / (stem + '.npz')
    temp = CACHE / (stem + '.npz')
    np.savez_compressed(temp, manifest=json.dumps(meta, allow_nan=False), **pairs)
    temp.replace(dest)
    print('Saved', dest.name, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['map'])
    parser.add_argument('--fresh', action='store_true', help='Ignore temporary checkpoints')
    opt = parser.parse_args()
    if opt.stage == 'map':
        simulate('map_pairs', map_jobs(), fresh=opt.fresh)
