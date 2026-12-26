#!/usr/bin/env python3
"""Recalculate finite-size summaries and check the 128k support choices."""
from itertools import combinations
import json

import numpy as np
from scipy.special import gammaln

import avalanche_stats as avs
from window_audit import (CUTS, DATA, candidate, qualifies, scan,
                          write_csv, write_json)

MAIN = 'SI_slow_c400_g5_e080_J04'
OTHER = 'SI_slow_c400_g45_e080'


def matched_expectation(data, m, p):
    """Average linear-interpolation quantile over all m-subsets, without replacement.

    The j-th smallest of an m-subset has rank r in the sorted list of n
    observations with probability C(r-1,j-1)*C(n-r,m-j)/C(n,m).
    """
    x = np.sort(np.asarray(data, float))
    n = len(x)
    if not 1 <= m <= n or not 0 <= p <= 1:
        raise ValueError((n, m, p))

    def logchoose(a, b):
        return gammaln(a+1)-gammaln(b+1)-gammaln(a-b+1)

    def mean_at(j):
        r = np.arange(j, n-m+j+1)
        w = np.exp(logchoose(r-1,j-1)+logchoose(n-r,m-j)-logchoose(n,m))
        assert abs(w.sum()-1.) < 1e-8
        return np.dot(w, x[r-1])/w.sum()

    pos = p*(m-1)
    i = int(pos)
    f = pos-i
    return float((1-f)*mean_at(i+1) + (f*mean_at(i+2) if f else 0.))


def test_matching():
    a = [19, 7, 7, 2, 45, 5, 11]
    for m in (1,4,7):
        for p in (0., .33, .99, .999, 1.):
            exact = np.quantile(list(combinations(a,m)), p, axis=1).mean()
            assert abs(matched_expectation(a,m,p)-exact)<1e-10


def arrays(family, n):
    with np.load(DATA/'fss_histograms'/f'{family}_N{n}.npz') as f:
        return {x:np.repeat(f[x+'_vals'],f[x+'_cnts']).astype(np.int32) for x in 'ST'}


def endpoints(big, hist):
    """All estimates on each support use all marginal observations in it."""
    dec = big['decomp']
    full = dec['crk_full']
    assert full['T_vals'] == [2,3,4,5,6,7,8,9,10,12]
    assert full['T_vals']==[t for t in range(2,full['t_max']+1)
                            if (hist['T']==t).sum()>=20]
    assert full['cnt_S']==[int((hist['T']==t).sum()) for t in full['T_vals']]
    slopes = {}
    for bins in (16,18,20,22):
        _,_,m,sl = avs.local_log_slope(hist['S'], bins)
        slopes[bins] = {'min':float(min(sl)), 'at':m[int(np.argmin(sl))]}
    # Preserve the originally quoted endpoints. The 18-bin sign change
    # is at 230.67, whereas the 20-bin scan has no negative slope.
    s_end = int(slopes[18]['at'])
    t_end = int(round(dec['bump_T']['dip_x']))
    assert (s_end,t_end)==(230,73)
    supports = [(f'fixed_{lo}',lo,s_end,lo,t_end) for lo in CUTS]
    supports.append(('to_max',2,big['compact']['meta']['max_S'],2,big['compact']['meta']['max_T']))
    for name in ('crk_full','crk_flank'):
        c = dec[name]
        supports.append((name,c['s_min'],c['s_max'],c['t_min'],c['t_max']))
    supports.append(('short',round(full['mean_S'][0]),round(full['mean_S'][-1]),
                     full['T_vals'][0],full['T_vals'][-1]))
    fits = {}
    for label, slo, shi, tlo, thi in supports:
        both = {}
        for x,lo,hi in [('S',slo,shi),('T',tlo,thi)]:
            a=candidate(hist[x],lo,hi,require_ks=False)
            hit=bool(hi>=10*lo and a['n_fit']>=200 and a['ks']<=.03 and qualifies(a))
            both[x]=dict(xmin=lo,**a,hit=hit)
        ratio=(both['T']['exponent']-1)/(both['S']['exponent']-1)
        if label.startswith('crk_'):
            assert abs(ratio-dec[label]['gamma_pred'])<1e-8
        print(f"{label:12s} S={slo}:{shi} T={tlo}:{thi} "
              f"tau={both['S']['exponent']:.5f} alpha={both['T']['exponent']:.5f} "
              f"B={ratio:.5f} R(LN)={both['S']['R_ln']:.4f}/{both['T']['R_ln']:.4f}")
        fits[label]=dict(**both, ratio=ratio)
    return dict(fits=fits, size_slope=slopes,
                conditional_full=full, conditional_flank=dec['crk_flank'])


def run():
    test_matching()
    fss = json.loads((DATA/'fss_results.json').read_text())
    dd = json.loads((DATA/'deep_dive.json').read_text())
    big=dd['N128000_J04']
    fss[MAIN].append(big['compact'])
    sizes, windows, search = [], [], []
    for family,runs in fss.items():
        for n in sorted({r['meta']['N'] for r in runs}):
            group = [r for r in runs if r['meta']['N']==n]
            ref = next(r for r in group if r['meta']['seed']==1)
            m = ref['meta']
            h = arrays(family,n)
            assert len(h['S'])==len(h['T'])==m['n_av']
            assert h['S'].sum()==m['spikes_rec']
            row = dict(family=family,N=n,seeds=len(group),frac=m['frac'],dt=m['dt'],
                       seconds=m['T_rec']/1000.,n_av_s1=m['n_av'],bin_ms_s1=m['dt_bin'],
                       rate_mean=np.mean([r['meta']['rate_all'] for r in group]),
                       chi_mean=np.mean([r['meta']['chi'] for r in group]),
                       cv_mean=np.mean([r['meta']['cv_rec'] for r in group]))
            for var,x in h.items():
                assert x.max()==m['max_'+var]
                for p,q in ((.99,'q99'),(.999,'q999')):
                    raw=float(np.quantile(x,p))
                    assert abs(raw-ref[var]['raw_q'][q])<1e-6
                    row[f'{var}_{q}_raw_s1']=raw
                    row[f'{var}_{q}_original_mean']=np.mean([r[var]['matched_q'][q] for r in group])
                    row[f'{var}_{q}_M1000_s1']=matched_expectation(x,1000,p) if len(x)>=1000 else None
                if family in (MAIN,OTHER):
                    for lo in CUTS:
                        trace=[]
                        result = scan(x,lo,search=trace)
                        search.extend(dict(family=family,N=n,seed=1,variable=var,xmin=lo,**r)
                                      for r in trace)
                        if lo in (2,3):
                            published=ref[var][f'win_x{lo}_ks03']
                            assert (result['legacy_xmax'] or lo)==published['xmax_strict']
                        windows.append(dict(family=family,N=n,seed=1,variable=var,xmin=lo,**result))
            row['T_q999_original_ms_mean']=np.mean(
                [r['T']['matched_q']['q999']*r['meta']['dt_bin'] for r in group])
            row['T_q999_raw_s1_ms']=row['T_q999_raw_s1']*m['dt_bin']
            sizes.append(row)
            if family==MAIN:
                print('main',n,*(round(row[f'{v}_q999_{q}'],4) for q in
                                 ('original_mean','raw_s1','M1000_s1') for v in 'ST'),flush=True)
    write_csv('fss_audit.csv',sizes)
    write_csv('fss_windows.csv',windows)
    write_csv('fss_search.csv',search)
    main=[r for r in sizes if r['family']==MAIN]
    trends={}
    for var in 'ST':
        for measure in ('q999_raw_s1','q999_original_mean','q999_M1000_s1','q99_M1000_s1'):
            field=f'{var}_{measure}'
            trends[field]=float(np.polyfit(np.log([r['N'] for r in main]),
                                            np.log([r[field] for r in main]),1)[0])
    audit=endpoints(big,arrays(MAIN,128000))
    audit['log_slopes']=trends
    print('Main slopes',trends)
    write_json('fit_supports.json',audit)
    return sizes,windows,audit


if __name__=='__main__':
    run()
