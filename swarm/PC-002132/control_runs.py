#!/usr/bin/env python3
"""Simulations for the higher-gain size series and the matched silence check."""
import argparse
import json
import time
import numpy as np
import run_experiments as rexp
from review_runs import DATA, CACHE, check_pair
import avalanche_stats as avs

SIZES = (4000, 8000, 16000, 32000)
CONTROL_SEEDS = (1, 2, 3)


def higher_jobs(seeds=CONTROL_SEEDS):
    for seed in seeds:
        for n in SIZES:
            yield f'c{n}_s{seed}', dict(N=n, CE=400, g=5., eta=.75, J=.4, D=1.8,
                   dt=.05, frac=.02, T_warm=2000, T_rec=15000, seed=seed,
                   dt_pop=.5, save_pop=1, save_cells=1, save_spikes=1, jitter=1)


def silence_jobs():
    # Same warm-up, drive, duration and seeds as SI_J04_g5_e080 in run_deep_dive.
    for seed in range(200, 208):
        for pulse in (0,1):
            yield f'p{pulse}_s{seed}', dict(N=8000, CE=400, g=5., eta=.8, J=.4, D=1.8,
                   dt=.05, frac=.05, T_warm=1500, T_rec=1500, seed=seed,
                   dt_pop=.5, save_pop=1, perturb_t=800. if pulse else -1.,
                   perturb_dur=50., perturb_deta=1.5, jitter=1)


def check_higher(rec):
    m, pair, spikes, pop, cells = (rec[k] for k in ('meta','pair','spikes','pop','cells'))
    check_pair(pair, m)
    s,t,b = avs.bin_spikes_to_avalanches(spikes)
    np.testing.assert_allclose(b, m['dt_bin'], rtol=1e-9)
    np.testing.assert_array_equal(pair, np.column_stack([s,t]))
    assert np.sum(pop) == m['spikes_E']+m['spikes_I']
    assert cells.shape==(m['n_rec'],3)
    count, tot, sq = cells.sum(axis=0)
    mean = tot/count
    np.testing.assert_allclose(np.sqrt(sq/count-mean**2)/mean, m['cv_rec'], rtol=1e-9)


def convert(f):
    return {k: (json.loads(v.item()) if k in ('meta','kw') else v)
            for k,v in f.items()}


def load_controls(stem):
    with np.load(DATA/(stem+'.npz'), allow_pickle=False) as f:
        out = {}
        for name in sorted({s.split('/')[0] for s in f.files}):
            out[name] = convert({k.split('/')[-1]: f[k] for k in f.files
                                 if k.startswith(name+'/')})
    jobs = list(higher_jobs() if stem=='higher_gain' else silence_jobs())
    assert set(out)=={k for k,_ in jobs}
    for name,kw in jobs:
        assert out[name]['kw']==kw
        if stem=='higher_gain':
            check_higher(out[name])
    return out


def simulate(stem, jobs, fresh=False):
    rexp.compile_sim()
    CACHE.mkdir(parents=True,exist_ok=True)
    cols = {}
    for name, kw in jobs:
        path = CACHE/(name+'.npz')
        if fresh or not path.exists():
            t0 = time.monotonic()
            prefix, m = rexp.run_sim('rev_'+name, **kw)
            m.pop('wall_sec')
            def binary(suffix, dtype):
                return np.fromfile(prefix+'_'+suffix+'.bin', dtype)
            pop = binary('pop_all',np.uint32)
            assert pop.max() < 65536
            record = dict(meta=json.dumps(m), kw=json.dumps(kw), pop=pop.astype(np.uint16))
            if stem=='higher_gain':
                pair = np.column_stack([binary('av'+x,np.int32) for x in 'ST'])
                assert pair.max() < 65536
                record.update(pair=pair.astype(np.uint16), spikes=binary('rec_spikes',np.float64),
                              cells=binary('cells',np.float64).reshape(-1,3))
            temp = CACHE/(name+'.new.npz')
            np.savez_compressed(temp, **record)
            temp.replace(path)
            rexp.cleanup_prefix(prefix)
            print(f"{name} {time.monotonic()-t0:.1f}s rate={m['rate_all']:.4f} "
                  f"chi={m['chi']:.4f} cv={m['cv_rec']:.4f} n_av={m['n_av']}", flush=True)
        with np.load(path, allow_pickle=False) as f:
            rec = convert(f)
            assert rec['kw']==kw, 'Settings changed. Use --fresh'
            if stem=='higher_gain':
                check_higher(rec)
            cols.update({name+'/'+k:v for k,v in f.items()})
    temp = CACHE/(stem+'.npz')
    np.savez_compressed(temp, **cols)
    temp.replace(DATA/temp.name)
    print('Saved', temp.name, flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['higher','silence'])
    parser.add_argument('--fresh', action='store_true', help='Ignore temporary checkpoints')
    args=parser.parse_args()
    if args.stage=='higher':
        simulate('higher_gain', higher_jobs(), fresh=args.fresh)
    elif args.stage=='silence':
        simulate('silence', silence_jobs(), fresh=args.fresh)
