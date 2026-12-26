#!/usr/bin/env python3
"""Finite-window audit for the Brunel survey.

Reproduce the old scan and, on exactly the same candidates, check both sides
of every empirical jump. The published scan used CDFs at observed integers
only. Use these "legacy" values to audit the earlier record, not as an exact KS.
"""
import csv
import json
import numpy as np

import avalanche_stats as avs
from review_runs import DATA, SEEDS, load_pairs, map_jobs

CUTS = (2, 3, 5)
KSLIM = 0.03
MIN_FIT = 200
MIN_RUN = 300
MIN_RATE = 0.05


def write_csv(filename, rows):
    with (DATA / filename).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=tuple(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def write_json(filename, data):
    (DATA / filename).write_text(json.dumps(data, allow_nan=False, indent=2)+'\n')


def grid_ks(vals, counts, alpha, lo, hi):
    """Discrete KS including unobserved integers at either end or in gaps."""
    k = np.arange(lo, hi+1, dtype=float)
    pmf = k ** (-alpha)
    counts_full = np.zeros(len(k))
    counts_full[vals.astype(int)-lo] = counts
    model = np.cumsum(pmf) / pmf.sum()
    empirical = np.cumsum(counts_full) / counts_full.sum()
    return float(np.max(np.abs(empirical - model)))


def candidate(x, lo, hi, require_ks=True, entry=None):
    """Same finite-support fits as compare_distributions, omitting unused TPL."""
    sample = x[(x >= lo) & (x <= hi)]
    n = len(sample)
    if entry is not None:
        entry.update(n_fit=n,exponent=None,ks=None,ks_observed=None,
                     lambda_exp=None,ln_mu=None,ln_sigma=None,R_exp=None,R_ln=None)
    if n < (MIN_FIT if require_ks else 30):
        return None
    vals, cnts = avs._unique_counts(sample)
    pl = avs.fit_discrete_pl(sample, xmin=lo, xmax=hi)
    ks_obs = pl['ks']
    slope = pl['alpha']
    ks = grid_ks(vals, cnts, slope, lo, hi)
    assert ks >= ks_obs - 1e-10
    if entry is not None:
        entry.update(exponent=slope,ks=ks,ks_observed=ks_obs)
    if require_ks and ks_obs > KSLIM:
        return None  # full KS >= observed-only KS
    lam, ll_e, _ = avs._disc_exp_fit(vals, cnts, n, lo, hi)
    (mu, sig), ll_ln, _ = avs._disc_lognorm_fit(vals, cnts, n, lo, hi)
    ll_pl = avs._disc_pl_logpmf(vals, slope, lo, hi)
    re = avs.vuong_llr(ll_pl, ll_e, cnts)[0]
    rl = avs.vuong_llr(ll_pl, ll_ln, cnts)[0]
    if entry is not None:
        entry.update(lambda_exp=lam,ln_mu=mu,ln_sigma=sig,R_exp=re,R_ln=rl)
    return dict(xmax=hi, width=float(np.log10(hi/lo)), n_fit=n, exponent=slope,
                ks=ks, ks_observed=ks_obs, R_exp=re, R_ln=rl, ln_mu=mu, ln_sigma=sig)


def qualifies(fit):
    return fit['R_exp'] > 2.0 and fit['R_ln'] > 2.0


def scan(x, lo, active=True, search=None):
    """Report the widest interval under each rule. Zero width means none.

    Widths shorter than one decade remain in the file, but never count
    as hits. Skipped runs have empty numeric fields and an explicit flag.
    """
    legacy = best = ks_only = None
    x = np.asarray(x, dtype=np.int32)
    hi = int(x.max(initial=0))
    if active and hi > 3*lo:
        grid = np.unique(np.round(np.geomspace(max(lo+2, 2*lo), hi, 22)).astype(int))
        for upper in grid[::-1]:
            # Keep a checkable trace through the first passing decade,
            # or every decade candidate when none passes.
            entry = dict(xmax=int(upper)) if search is not None and upper >= 10*lo else None
            fit = candidate(x, lo, int(upper), entry=entry)
            if entry is not None:
                if entry['n_fit'] < MIN_FIT:
                    outcome='sample'
                elif entry['ks'] > KSLIM:
                    outcome='KS'
                elif not qualifies(entry):
                    outcome='likelihood'
                else:
                    outcome='pass'
                search.append(dict(**entry,outcome=outcome))
            if fit is None:
                continue
            if qualifies(fit) and legacy is None:
                legacy = fit
            if fit['ks'] <= KSLIM:
                if ks_only is None:
                    ks_only = fit
                if qualifies(fit):
                    best = fit
                    break  # descending grid, both maxima have been found
    stats = ('xmax','width','n_fit','exponent','ks','ks_observed','R_exp','R_ln',
             'ln_mu','ln_sigma')
    result = {k: None for k in stats}
    if best:
        result.update(best)
    elif active:
        result['width'] = 0.
    result['hit'] = int(best is not None and best['xmax'] >= 10*lo) if active else None
    for key, fit in [('ks_only', ks_only), ('legacy', legacy)]:
        result[key+'_xmax'] = fit['xmax'] if fit else None
        result[key+'_width'] = fit['width'] if fit else (0. if active else None)
        result[key+'_hit'] = int(fit is not None and fit['xmax'] >= 10*lo) if active else None
    return result


def active_run(m):
    return m['n_av'] >= MIN_RUN and m['rate_all'] >= MIN_RATE


def run_windows(name, m, pair, gain, search=None):
    rows = []
    active = active_run(m)
    for i, label in enumerate('ST'):
        for lo in CUTS:
            trace = [] if search is not None else None
            stats = scan(pair[:,i], lo, active, trace)
            if trace:
                search.extend(dict(run=name,variable=label,xmin=lo,**r) for r in trace)
            params = {k: m[k] for k in ('seed','N','frac','CE','g','eta','J','D',
                                        'dt','T_rec','dt_bin','n_av','rate_all','cv_rec',
                                        'chi','fano1_all','silent1_all')}
            rows.append(dict(run=name, **params, gain=gain, active=int(active),
                             variable=label, xmin=lo, **stats))
    return rows


def filters(rows):
    return {
        'survey': rows,
        'N5000_f0.1': [r for r in rows if r['N']==5000 and r['frac']==.1],
        'gain_above_1': [r for r in rows if r['gain'] > 1.0],
        'gain_below_1': [r for r in rows if r['gain'] < 1.0],
        'bin_over_step_at_least_4.3': [r for r in rows if r['dt_bin']/r['dt']>=4.3],
    }


def tally(rows, rule='hit'):
    # Input active rows only. Count intersections within runs, never pooled fits.
    def ids(label, lo):
        return {r['run'] for r in rows if r['variable']==label and
                r['xmin']==lo and r[rule]}
    n = len({r['run'] for r in rows})
    out = {}
    for lo in (*CUTS, 'all'):
        cuts = CUTS if lo == 'all' else [lo]
        s, t = (set.intersection(*(ids(label,x) for x in cuts)) for label in 'ST')
        out[str(lo)] = dict(n=n, S=len(s), T=len(t), both=len(s & t))
    return out


def summary(rows):
    active = [r for r in rows if r['active']]
    counts = {}
    for group, these in filters(active).items():
        counts[group] = {'combined': tally(these),
                         'by_seed': {str(s): tally([r for r in these if r['seed']==s])
                                     for s in SEEDS}}
    counts['legacy'] = {'combined': tally(active,'legacy_hit'),
                        'by_seed': {str(s): tally([r for r in active if r['seed']==s],
                                                  'legacy_hit') for s in SEEDS}}
    winners = [r for r in active if r['hit']]
    counts['audit'] = {
        'observed_to_grid_changed_hit': sum(r['hit'] != r['legacy_hit'] for r in active),
        'observed_to_grid_changed_xmax': sum(r['xmax'] != r['legacy_xmax'] for r in active),
        'n_winning_intervals': len(winners),
        'winning_ln_mu_near_lower_bound': sum(r['ln_mu'] <= -19.99 for r in winners),
        'n_active_screens': len(active),
    }
    return counts


def state_summary(rows, settings):
    """One row per original setting, including inactive controls."""
    out = []
    for i, rec in enumerate(settings, 1):
        runs = [r for r in rows if r['run'].startswith(f'm{i:02d}_')]
        assert len(runs) == 2*len(CUTS)*len(SEEDS)
        a = [r for r in runs if r['active']]
        row = {'id': i, 'group': rec['group']}
        row.update({k: runs[0][k] for k in ('N','frac','CE','g','eta','J','D','dt','T_rec','gain')})
        row['n_active'] = len(a)//(2*len(CUTS))
        for k in ('dt_bin','rate_all','cv_rec','chi','fano1_all','silent1_all'):
            values = [r[k] for r in runs if r['variable']=='S' and r['xmin']==2]
            row[k+'_s1'] = values[0]
            row[k+'_min'] = min(values)
            row[k+'_max'] = max(values)
        for lo, counts in tally(a).items():
            for k in ('S','T','both'):
                row[f'{k}_{lo}'] = counts[k] if a else None
        out.append(row)
    return out


def read_gains():
    with (DATA/'loop_gains.csv').open() as f:
        return {r['id']:float(r['gain']) for r in csv.DictReader(f)}


def audit_map():
    settings = json.loads((DATA/'phase_map.json').read_text())
    meta, pairs = load_pairs('map_pairs')
    assert list(meta) == [k for k, _ in map_jobs()]
    gains = read_gains()
    rows, search = [], []
    for key, kw in map_jobs():
        m = meta[key]
        assert all(m[k]==v for k,v in kw.items() if k in m)
        i = int(key[1:3])
        these = run_windows(key, m, pairs[key], gains[str(i)], search)
        if m['seed']==1:
            old = settings[i-1]
            assert old['skipped'] == (not active_run(m))
            for field, val in m.items():
                assert val == old['meta'][field], (key, field, val, old['meta'][field])
            for r in these:
                if not r['active'] or r['xmin']==5:
                    continue
                w = old[r['variable']][f"win_x{r['xmin']}_ks03"]
                assert (r['legacy_xmax'] or r['xmin']) == w['xmax_strict'], (key,r,w)
                assert abs(r['legacy_width']-w['decades_strict']) < 1e-12
        rows.extend(these)
        if i == len(settings):
            print('Scanned map seed',m['seed'],flush=True)
    counts = summary(rows)
    states = state_summary(rows, settings)
    write_csv('map_windows.csv', rows)
    write_csv('map_search.csv', search)
    write_csv('map_states.csv', states)
    write_json('map_summary.json', counts)
    print(json.dumps(counts['survey'],indent=1))
    print('Audit',counts['audit'])
    return rows, states, counts


if __name__ == '__main__':
    audit_map()
