#!/usr/bin/env python3
"""Quick, read-only check of the reported counts using the Python standard library.

This recomputes screen decisions and within-record width intersections, starting
from individual fits. For refitting the saved histograms use run_all.sh --analysis.
"""
import csv
import json
import math
import statistics as st
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
POINTS = {'A': (.9998,.5,1.3,2.85), 'B': (.999,.1,1.5,2.5),
          'C': (.999,.5,1.5,2.5), 'D': (.999,5.,1.5,2.5)}
STRICT = (.15,.20,.30,.03)
CAL = (.15,.30,.45,.10)
BANDS = {'mean': (1.,), 'near': (.9,.95,1.,1.05,1.1),
         'wide': (.8,.9,.95,1.,1.05,1.1,1.2),
         'all': (.5,.75,.8,.9,.95,1.,1.05,1.1,1.2,1.25,1.5,2.)}
FLAGS = ('strict','cal','pair','win_pair')
METRICS = ('tau_3','alp_2','gam_2_30','ks_s3','ks_d2','tau_w','alp_w','ks_sw','ks_dw')


def number(s):
    if s == '':
        return float('nan')
    try:
        return float(s)
    except ValueError:
        return s


def read(name):
    with (DATA / (name+'.csv')).open(newline='') as f:
        for row in csv.DictReader(f):
            yield {k:number(s) for k,s in row.items()}


def check_value(actual, expected, tol=1.e-7):
    assert math.isclose(actual,expected,rel_tol=1.e-9,abs_tol=tol), (actual,expected)


def screen(r,limits):
    t,a,g,k = limits
    return (1.5-t<=r['tau_3']<=1.5+t and 2-a<=r['alp_2']<=2+a
            and (g=='off' or 2-g<=r['gam_2_30']<=2+g)
            and (k=='off' or (r['ks_s3']<k and r['ks_d2']<k)))


def pair(t,a):
    return 1.35<=t<=1.65 and 1.80<=a<=2.20


def flags(r):
    return dict(strict=screen(r,STRICT), cal=screen(r,CAL),
                pair=pair(r['tau_3'],r['alp_2']), win_pair=pair(r['tau_w'],r['alp_w']))


def check_margins(rows, errors):
    """Check the closest finite score to each screen boundary against the
    maximum disagreement of the two implementations for that column.
    Missingness is checked separately when refitting the histograms.
    """
    edges = dict(tau_3=(1.35,1.65), tau_w=(1.35,1.65),
                 alp_2=(1.7,1.8,2.2,2.3), alp_w=(1.8,2.2),
                 gam_2_30=(1.55,1.7,2.3,2.45), ks_s3=(.03,.1), ks_d2=(.03,.1))
    margins = {k:math.inf for k in edges}
    for r in rows:
        for k, limits in edges.items():
            if math.isfinite(r[k]):
                margins[k] = min(margins[k], *(abs(r[k]-v) for v in limits))
    assert all(errors[k] < margins[k] < math.inf for k in edges), (margins,errors)


def key(r):
    return tuple(r[k] for k in ('m','h','rho','z'))


def counts(records):
    values = [flags(r) for r in records]
    return tuple(sum(v[k] for v in values) for k in FLAGS)


def check_original():
    rows = list(read('summary'))
    obs = [r for r in rows if r['op_mode']=='exact' and r['phase_shift']==0 and r['n_av']>=200
           and r['dt_bins']==max(1,math.floor(r['mean_iei']/r['dt_samp']+.5))]
    core = [r for r in obs if r['group'] not in ('seed_err','len_conv')]
    assert (len(rows),len(obs),len(core))==(214,164,143)
    assert len(set(r['label'] for r in core))==143
    parameters = ('m','h','offspring','filter','tau_f','tau_hp','noise_frac','theta','dt_samp')
    assert len({tuple(r[k] for k in parameters) for r in core})==140
    white = [r for r in rows if r['op_mode']=='white_noise']
    observed = [r for r in rows if r['op_mode'] in ('exact','spitzner','white_noise')]
    assert sum(r['cap_violations'] for r in observed)==0
    assert sum(r['n_av'] for r in observed)==14181162
    assert counts(core)==(0,2,5,5) and sum(pair(r['tau_1'],r['alp_1']) for r in core)==84
    assert len(white)==4 and counts(white)[1]==0
    flagged = {r['label']:r for r in read('core_flags')}
    assert len(flagged)==143
    for r in core:
        for field,ok in flags(r).items():
            assert str(ok)==flagged[r['label']][field]
    print('Original data    strict calibrated pair short-window pair')
    controls = list(read('control_fits'))
    sets = {}
    for name,ds in [('published',rows),('common',controls)]:
        lin = [r for r in ds if r['group']=='true_lineage']
        raw = [r for r in ds if r['group']=='raw_spike_bin']
        assert len(lin)==6 and len(raw)==5
        assert counts(lin)[:2]==(1,6) and counts(raw)[:2]==(1,4)
        sets[name] = dict(lineage=lin,raw=raw,core=core,all_obs=obs,white=white)
    for group,ds in sets['common'].items():
        print(f'{group:10} /{len(ds):3} ', *[f'{x:6}' for x in counts(ds)])
    selected = sets['common']['lineage']
    rounded = [math.ceil(20*max(abs(r[k]-x) for r in selected))/20
               for k,x in [('tau_3',1.5),('alp_2',2.),('gam_2_30',2.)]]
    rounded.append((math.floor(50*max(max(r['ks_s3'],r['ks_d2']) for r in selected))+1)/50)
    assert tuple(rounded)==CAL
    checked=0
    for row in read('sensitivity'):
        limits = tuple(row[k] for k in ('half_tau','half_alpha','half_gamma','KS_lt'))
        for name,ds in sets[row['basis']].items():
            assert row[name]==sum(screen(r,limits) for r in ds), (limits,row,name)
        passed = [r['label'] for r in core if screen(r,limits)]
        assert (row['core_labels']=='|'.join(passed) if passed else math.isnan(row['core_labels']))
        checked+=1
    assert checked==960
    stats = json.loads((DATA/'analysis_results.json').read_text())
    score=stats['pmf_csn_llr']['true_lin_poisson_m0.9990']['D']['xmin_fix']['llr']['vs_lognormal']['z']
    assert round(score,1)==-74.5
    iei=stats['iei_validation']
    assert len(iei)==110
    check_value(st.median(r['iei_sim']/r['iei_pred'] for r in iei),.9972,.00005)
    ref={r['m']:r for r in read('lineage_reference')}
    for m,alpha,ks in [(.99,1.7756,.0573),(.999,1.7432,.0491),(1.,1.7376,.0472)]:
        check_value(ref[m]['alp_2'],alpha,.00005)
        check_value(ref[m]['ks_d2'],ks,.00005)
    for m,tau,ks in [(.95,1.6359,.0407),(.9998,1.4979,.0027),(1.,1.4964,.0021)]:
        check_value(ref[m]['tau_3'],tau,.00005)
        check_value(ref[m]['ks_s3'],ks,.00005)
    assert ref[1.]['alpha_bracket_width']<9.e-7 and ref[1.]['ks_bracket_width']<4.e-7
    print(f'All {checked} sensitivity rows agree. True-lineage duration z_LN = {score:.1f}.')


def check_main(rep):
    groups=defaultdict(dict)
    by_seed=defaultdict(dict)
    seeds=set()
    rows=0
    for i,r in enumerate(read('scan'),1):
        rows+=1
        assert r['id']==i and r['n_steps']==60000000 and r['tau_f']==5
        assert r['dt_bins']==math.floor(r['mult']*r['mean_iei']+.5)
        seeds.add(r['seed'])
        if r['phase']!=0:
            continue
        c=(r['cohort'],key(r))
        b,s=r['mult'],r['seed']
        assert (s,b) not in groups[c]
        groups[c][s,b]=r
        by_seed[c,s][b]=flags(r)
    assert rows==12210 and len(seeds)==97
    assert all(set(x)==set(BANDS['all']) for x in by_seed.values())
    assert len(groups)==288
    cells=0
    for r in read('cells'):
        cells+=1
        g=groups[r['cohort'],key(r)]
        vals=[v for (s,b),v in g.items() if b==r['mult']]
        assert len(vals)==r['n']
        assert counts(vals)==tuple(r[k] for k in FLAGS)
        for k in METRICS:
            sample=[v[k] for v in vals if math.isfinite(v[k])]
            if sample:
                check_value(st.mean(sample),r[k])
            else:
                assert math.isnan(r[k])
            if len(sample)>=2:
                check_value(st.stdev(sample),r[k+'_sd'])
    assert cells==len(groups)*12
    stab={}
    for r in read('stability'):
        c=(r['cohort'],key(r))
        ids={s for s,b in groups[c]}
        result={}
        for label,band in BANDS.items():
            assert r[label+'_n']==len(ids)
            for field in FLAGS:
                ok=sum(all(by_seed[c,s][b][field] for b in band) for s in ids)
                assert r[label+'_'+field]==ok
                result[label+'_'+field]=ok
        stab[c]=(result,len(ids))
    assert set(stab)==set(groups)
    print('Fresh settings   strict    cal   pair   short   both pairs (all seeds and widths)')
    for name,rho in [('fresh',None),('fresh_rho13',1.3),('fresh_rho15',1.5)]:
        sub=[(v,n) for (cohort,p),(v,n) in stab.items() if cohort=='fresh' and (rho is None or p[2]==rho)]
        reference=rep[name]
        assert len(sub)==reference['cells'] and sum(n for v,n in sub)==reference['seed_cells']
        for tag in BANDS:
            unanimous=[]
            for field in FLAGS:
                col=tag+'_'+field
                stats=dict(unanimous=sum(v[col]==n for v,n in sub),
                           majority=sum(2*v[col]>n for v,n in sub),
                           seed_cell_hits=sum(v[col] for v,n in sub))
                assert stats==reference[col]
                unanimous.append(stats['unanimous'])
            if rho is None:
                joint=sum(v[tag+'_pair']==v[tag+'_win_pair']==n for v,n in sub)
                print(f'{tag:9}/{len(sub):3} ', *[f'{x:6}' for x in unanimous+[joint]])
    print('One-IEI averages of individual fits and counts')
    for cohort,k,expected in [('review','A',(4,5,5,0)),('fresh','A',(5,5,5,0)),
                              ('fresh','B',(0,5,0,5)),('fresh','C',(0,0,0,3)),
                              ('fresh','D',(0,0,0,3))]:
        c=(cohort,POINTS[k])
        vals=[r for (s,b),r in groups[c].items() if b==1]
        assert len(vals)==5 and counts(vals)==expected
        if k=='A':
            assert stab[c][0]['near_pair']==5 and stab[c][0]['wide_pair']==0
            assert stab[c][0]['near_strict']==int(cohort=='fresh')
        if k=='B':
            assert stab[c][0]['wide_win_pair']==5
        if k in 'CD':
            assert stab[c][0]['near_win_pair']==0
        print(k,cohort,' '.join(f'{st.mean(v[f] for v in vals):.5f}' for f in METRICS[:7]),expected)
    review=groups['review',POINTS['A']]
    assert not screen(review[777003,1],STRICT)
    check_value(review[777003,1]['ks_s3'],.030346249,1.e-9)
    for d in [rep['max_abs_refit_error'],rep['replication']['max_abs_refit_error']]:
        assert max(d.values())<.000002
    check_margins(read('scan'),rep['max_abs_refit_error'])
    return groups,seeds


def check_windows():
    windows=defaultdict(dict)
    def index(r):
        return tuple(r[k] for k in ('point','cohort','s_lo','s_hi','d_lo','d_hi'))
    for r in read('window_fits'):
        ok=pair(r['tau'],r['alpha'])
        assert str(ok)==r['near']
        windows[index(r)][r['seed'],r['mult']]=ok
    assert len(windows)==35 and all(len(fits)==60 for fits in windows.values())
    for r in read('window_stability'):
        vals=windows.pop(index(r))
        for name,band in BANDS.items():
            assert r[name]==sum(all(vals[s,b] for b in band) for s in {s for s,b in vals})
        if (r['s_lo'],r['s_hi'],r['d_lo'],r['d_hi'])==(3,500,2,30):
            assert r['wide']==(0 if r['point']=='D' else 5)
    assert not windows


def check_length(groups):
    v=list(read('length'))
    assert len(v)==540 and len({(r['seed'],r['n_steps'],r['mode'],r['mult']) for r in v})==540
    for r in v:
        w=r['mean_iei']*r['mult']
        if r['mode']=='rounded':
            check_value(r['width'],math.floor(w+.5))
            if r['n_steps']==60000000:
                src=groups[r['cohort'],POINTS[r['point']]][r['seed'],r['mult']]
                for f in METRICS+('n_ev','n_av','mean_iei','mean_S','mean_D'):
                    check_value(r[f],src[f],1.e-10)
        else:
            check_value(r['width'],w)
    for s in read('length_summary'):
        sample=[r for r in v if all(r[k]==s[k] for k in ('cohort','point','n_steps','mode','mult'))]
        assert len(sample)==5 and counts(sample)==tuple(s[k] for k in FLAGS)
        for field in METRICS:
            good=[r[field] for r in sample if math.isfinite(r[field])]
            if good:
                check_value(st.mean(good),s[field])
            if len(good)>1:
                check_value(st.stdev(good),s[field+'_sd'])
    ex=[r for r in v if r['cohort']=='review' and r['mult']==1 and r['mode']=='exact']
    assert counts(ex)==(3,5,5,0)
    print('Across 0.9, 1 and 1.1 IEIs on the same fresh seed (strict, calibrated, pair, short)')
    for point in POINTS:
        n=240 if point=='A' else 120
        for mode in ('rounded','exact'):
            rows=[r for r in v if r['cohort']=='fresh' and r['point']==point
                  and r['mode']==mode and r['n_steps']==n*1000000]
            ids={r['seed'] for r in rows}
            assert len(ids)==5 and len(rows)==15
            assert all({r['mult'] for r in rows if r['seed']==s}=={.9,1.,1.1} for s in ids)
            passes=tuple(sum(all(flags(r)[f] for r in rows if r['seed']==s)
                             for s in ids) for f in FLAGS)
            print(point, str(n)+'M', mode, passes)


def check_replication(rep,seeds):
    sub=defaultdict(list)
    full=list(read('validation'))
    assert len(full)==1665 and seeds.isdisjoint({r['seed'] for r in full})
    check_margins(full,rep['replication']['max_abs_refit_error'])
    print('All finite screen margins exceed the corresponding refit discrepancies.')
    for r in full:
        assert r['m']==.9995 and r['rho']==1.3 and r['tau_f']==5
        if r['phase']==0 and r['mult'] in BANDS['near'] and 2.7<=r['z']<=3:
            sub[r['h'],r['seed'],r['z']].append(flags(r))
    assert len(sub)==105 and all(len(x)==5 for x in sub.values())
    by_h=defaultdict(list)
    for (h,s,z),rows in sub.items():
        x={f:all(r[f] for r in rows) for f in FLAGS}
        x['joint']=x['pair'] and x['win_pair']
        by_h[h].append((s,z,x))
    assert set(by_h)=={.4,.5,.6}
    for r in read('validation_summary'):
        for field in FLAGS+('joint',):
            assert r[field]==sum(x[field] for s,z,x in by_h[r['h']] if z==r['z'])
    print('Replication over all seven cutoffs and five widths')
    for h in sorted(by_h):
        vals=by_h[h]
        ids={s for s,z,x in vals}
        assert len(ids)==5
        result={f:sum(all(x[f] for s,z,x in vals if s==seed) for seed in ids)
                for f in FLAGS+('joint',)}
        assert result==rep['replication']['all_seven_and_five'][str(h)]
        if h==.5:
            assert result['joint']==5 and result['strict']==0
        print(h,result)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without Python optimization so all checks are active.')
    check_original()
    rep=json.loads((DATA/'revision_results.json').read_text())
    groups,seeds=check_main(rep)
    check_windows()
    check_length(groups)
    check_replication(rep,seeds)
    print('All audit checks passed.')
