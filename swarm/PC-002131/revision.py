#!/usr/bin/env python3
"""Audit the paired scan, classify each replicate and summarize width stability.

All primary numbers average fits across seeds with equal weight. No avalanche
is assumed independent for uncertainty estimates. The optional pooled checks
are labelled separately and only probe support and curve shape.
"""
import csv
import gzip
import json
from pathlib import Path
import sys
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy import special
from calibrate import (add_flags, passed, gamma, OLD, CAL, ROOT, original_rows,
                       discrete_pl_mle_trunc, discrete_pl_mle_untrunc,
                       discrete_pl_ks_untrunc)
from analyze import json_ready

# m, h, rho, z. All exponential filters have tau_f=5.
ANCHORS = {'A':(.9998,.5,1.3,2.85), 'B':(.999,.1,1.5,2.5),
           'C':(.999,.5,1.5,2.5), 'D':(.999,5.,1.5,2.5)}
PARAM = ['m','h','rho','z']
WIDTHS = [.5,.75,.8,.9,.95,1.,1.05,1.1,1.2,1.25,1.5,2.]
FLAGS = ['strict','cal','pair','win_pair']
FITS = ['tau_3','ks_s3','alp_2','ks_d2','gam_2_30','tau_w','ks_sw','alp_w','ks_dw']
# Check both widening the upper limits and moving the lower limits.
WINDOWS = [(3,50,2,30),(3,100,2,30),(3,200,2,30),(3,500,2,30),
           (3,200,2,60),(5,100,3,30),(10,500,5,50)]


def write(df, path):
    df.to_csv(path,index=False,float_format='%.10g')


def labelled(df):
    df = add_flags(df)
    df['point'] = [next((k for k,p in ANCHORS.items() if p==r),'')
                   for r in df[PARAM].itertuples(index=False,name=None)]
    df['width_ratio'] = df.dt_bins/df.mean_iei
    return df


def verify_design(df, baseline, replay):
    """Verify the design, old-seed replays and exact integer bin rounding."""
    assert list(df.id) == list(range(1,len(df)+1))
    assert (df.n_steps==60000000).all() and (df.tau_f==5).all()
    assert (np.floor(df['mult']*df.mean_iei+.5)==df.dt_bins).all()
    assert (df['width_ratio'] - df['mult']).abs().le(.500001/df.mean_iei).all()
    assert df.groupby(['seed','rho','z']).n_ev.nunique().max()==1
    assert df.groupby(['seed','rho','z']).mean_iei.nunique().max()==1
    assert df.groupby(['seed','rho']).size().eq(9*len(WIDTHS)+3).all()
    assert df.groupby('seed').m.nunique().max()==df.groupby('seed').h.nunique().max()==1
    assert not df.duplicated(['seed','rho','z','mult','phase']).any()
    u = df[df.phase==0]
    assert u.groupby(['seed','rho','z'])['mult'].nunique().eq(len(WIDTHS)).all()
    assert list(sorted(u['mult'].unique())) == WIDTHS
    assert len(df)==12210 and df.seed.nunique()==97
    assert set(df.cohort)=={'fresh','review'}
    assert set(df.loc[df.cohort=='fresh','seed'])=={
        810000+100*i+j for i in range(28) for j in range(5 if i<4 else 3)}
    # Construct the design separately from the job list in scan.cpp.
    grid13={(m,h) for m in [.9997,.9998,.9999] for h in [.4,.5,.6]}
    grid13.update({(.999,.5),(.9995,.5),(.9998,.25),(.9998,1.)})
    grid15={(m,h) for m in [.998,.999,.9995,.9998] for h in [.1,.5,5.]}
    grid15.update((.999,h) for h in [.05,.2,.25,1.,2.5,10.])
    replicated={p[:2] for p in ANCHORS.values()}
    for rho,grid,levels in [(1.3,grid13,{2.55,2.70,2.75,2.80,2.85,2.90,2.95,3.,3.15}),
                            (1.5,grid15,{2.20,2.35,2.40,2.45,2.50,2.55,2.60,2.65,2.80})]:
        records=u[(u.cohort=='fresh') & (u.rho==rho) & (u['mult']==1)]
        sets=records.groupby(['m','h']).seed.nunique().to_dict()
        assert sets=={p:(5 if p in replicated else 3) for p in grid}
        assert all(set(g.z)==levels for _,g in records.groupby('seed'))
    shifted=df[df.phase!=0]
    assert (shifted['mult']==1).all() and np.where(shifted.rho==1.3,
                    shifted.z==2.85,shifted.z==2.5).all()
    assert all(set(g.phase)=={i*(int(g.dt_bins.iloc[0])//4) for i in (1,2,3)}
               for _,g in shifted.groupby(['seed','rho']))
    assert set(u.loc[u.cohort=='review','seed'])==set(range(777000,777005))
    assert len(u[(u.cohort=='fresh') & (u['mult']==1)].drop_duplicates(PARAM))==279
    assert len(u[(u.cohort=='fresh') & (u['mult']==1)])==945
    assert u[(u.point!='') & (u['mult']==1)].groupby(['point','cohort']).size().eq(5).all()
    # This is a second extraction implementation. The same generator and
    # original fitting functions are used. Compare at old output precision.
    seen = df[(df.cohort=='review') & (df.point=='A')].sort_values(['seed','dt_bins','phase'])
    old = replay[replay.label.str.startswith('A_')].sort_values(['seed','dt_bins','phase_shift'])
    assert len(old) == len(seen) == 75
    for col in ['seed','dt_bins','n_ev','n_av','max_S','max_D']:
        np.testing.assert_array_equal(old[col],seen[col])
    np.testing.assert_array_equal(old.phase_shift,seen.phase)
    for col in FITS+['mean_S','mean_D','mean_iei','gam_2_10']:
        np.testing.assert_allclose(old[col],seen[col],atol=5.01e-5,rtol=0)
    for seed in [10105,10113,10111]:
        orig = baseline[(baseline.group=='low_snr_cox') & (baseline.seed==seed)]
        check = replay[(replay.seed==seed) & (replay.phase_shift==0)
                       & ((replay.dt_mult-1.).abs()<.01)]
        cols = [c for c in orig.columns if c not in ('group','label')]
        pd.testing.assert_frame_equal(check[cols].reset_index(drop=True),
                                      orig[cols].reset_index(drop=True),
                                      check_dtype=False,check_exact=True)
    assert seen.loc[(seen.phase==0) & (seen['mult']==1),'strict'].sum()==4


def fit_hist(s,d,y):
    """Independent discrete likelihood/KS calculation from the saved counts."""
    x = np.arange(1,len(s)+1)
    t = np.arange(1,len(d)+1)
    a, _, _ = discrete_pl_mle_untrunc(x,s,3)
    b, _, _ = discrete_pl_mle_untrunc(t,d,2)
    ks = discrete_pl_ks_untrunc(x,s,3,a)
    kd = discrete_pl_ks_untrunc(t,d,2,b)
    aw, ksw, _ = discrete_pl_mle_trunc(x,s,3,50)
    bw, kdw, _ = discrete_pl_mle_trunc(t,d,2,30)
    return [a,ks,b,kd,gamma(t,d,y,2,30),aw,ksw,bw,kdw]


def window_rows(info, s,d):
    x, t = np.arange(1,len(s)+1), np.arange(1,len(d)+1)
    for l,h,j,k in WINDOWS:
        a, ks, ns = discrete_pl_mle_trunc(x,s,l,h)
        b, kd, nd = discrete_pl_mle_trunc(t,d,j,k)
        yield dict(**info,s_lo=l,s_hi=h,d_lo=j,d_hi=k,tau=a,alpha=b,KS_S=ks,KS_D=kd,
                   n_s=ns,n_d=nd,near=(1.35<=a<=1.65 and 1.8<=b<=2.2))


def verify_histograms(df, data, prefix='scan'):
    """Audit every stored marginal and conditional size sum. Also independently
    re-fit the nine columns, without relying on the simulator's zeta routine.
    """
    csv.field_size_limit(10000000)
    max_error = np.zeros(len(FITS))
    window = []
    pool = defaultdict(list)
    with gzip.open(data/(prefix+'_hist.csv.gz'),'rt') as f:
        reader = csv.reader(f)
        assert next(reader)==['id','S','D','sumS']
        for r in df.itertuples(index=False):
            record=next(reader)
            assert int(record[0])==r.id and len(record)==4
            s,d,y = [np.fromstring(c,sep=' ',dtype=np.int64) for c in record[1:]]
            assert s.size==r.max_S and d.size==y.size==r.max_D
            assert s.sum()==d.sum()==r.n_av and s[-1]>0 and d[-1]>0
            t = np.arange(1,len(d)+1)
            assert np.arange(1,len(s)+1)@s==y.sum()==r.n_ev
            assert abs((t@d)/r.n_av-r.mean_D)<1.e-8 and abs(r.n_ev/r.n_av-r.mean_S)<1.e-8
            assert s[2:].sum()==r.n_s3 and d[1:].sum()==r.n_d2
            assert s[2:50].sum()==r.n_sw and d[1:30].sum()==r.n_dw
            assert np.all(d*t<=y) and np.all(y<=d*((t*r.dt_bins+1)//2))
            use=t[(t>=2)&(t<=30)&(d>=25)]
            assert len(use)==r.gamma_n and max(use,default=0)==r.gamma_top
            refit=np.array(fit_hist(s,d,y))
            orig=np.array([getattr(r,k) for k in FITS])
            assert np.array_equal(np.isnan(orig),np.isnan(refit)),r.id
            delta=np.nan_to_num(abs(orig-refit))
            max_error=np.maximum(max_error,delta)
            assert np.max(delta)<2.e-6,(r.id,refit,orig)
            if prefix=='scan' and r.point and r.phase==0:
                info = dict(point=r.point,cohort=r.cohort,seed=r.seed,mult=r.mult)
                window.extend(window_rows(info,s,d))
                pool[r.point,r.cohort,r.mult].append((s,d,y))
        assert next(reader,None) is None
    if prefix!='scan':
        return dict(zip(FITS,max_error))
    win=pd.DataFrame(window)
    write(win,data/'window_fits.csv')
    win_summ = win.groupby(['point','cohort','mult','s_lo','s_hi','d_lo','d_hi']).agg(
        n=('seed','size'),tau=('tau','mean'),tau_sd=('tau','std'),alpha=('alpha','mean'),
        alpha_sd=('alpha','std'),KS_S=('KS_S','mean'),KS_D=('KS_D','mean'),
        near=('near','sum'),min_s=('n_s','min'),min_d=('n_d','min')).reset_index()
    write(win_summ,data/'windows.csv')
    # Count seeds that remain in the pair box at *every* width in a band.
    fkeys=['point','cohort','s_lo','s_hi','d_lo','d_hi']
    stability=[]
    for label,lo,hi in [('mean',1,1),('near',.9,1.1),('wide',.8,1.2),('all',.5,2)]:
        subset=win[win['mult'].between(lo,hi)]
        ok=subset.groupby(fkeys+['seed']).near.all()
        stability.append(ok.groupby(level=fkeys).sum().rename(label))
    write(pd.concat(stability,axis=1).reset_index(),data/'window_stability.csv')
    pooled, profiles = [], []
    for (point,cohort,width),triples in sorted(pool.items()):
        def combine(all_counts):
            v=np.zeros(max(map(len,all_counts)),dtype=np.int64)
            for counts in all_counts:
                v[:len(counts)]+=counts
            return v
        s,d,y = [combine(v) for v in zip(*triples)]
        t = np.arange(1,len(d)+1)
        info = dict(point=point,cohort=cohort,mult=width)
        stats=dict(zip(FITS,fit_hist(s,d,y)))
        eligible=t[(t>=2)&(t<=30)&(d>=25)]
        pooled.append(dict(**info,**stats,n_seeds=len(triples),n_av=d.sum(),
                           gamma_n=len(eligible),gamma_top=max(eligible,default=0),
                           gam_2_10=gamma(t,d,y,2,10),gam_5_100=gamma(t,d,y,5,100)))
        if width==1:
            for typ,counts,lower,a in [('S',s,3,stats['tau_3']),('D',d,2,stats['alp_2'])]:
                tail=counts[::-1].cumsum()[::-1]
                for val in range(lower,len(counts)+1):
                    profiles.append(dict(**info,kind=typ,value=val,n=counts[val-1],
                        empirical=tail[val-1]/tail[lower-1],
                        fitted=special.zeta(a,val)/special.zeta(a,lower),
                        mean_S=y[val-1]/d[val-1] if typ=='D' and d[val-1] else np.nan))
    write(pd.DataFrame(pooled),data/'pooled_fits.csv')
    write(pd.DataFrame(profiles),data/'profiles.csv')
    return dict(zip(FITS,max_error))


def scan_tables(df,data):
    # Cell summaries give each trajectory equal weight. Store the number of
    # eligible slopes as well as the denominator for run-level pass counts.
    u = df[df.phase==0]
    keys=['cohort']+PARAM+['mult']
    rules = dict(n=('seed','size'),n_gamma=('gam_2_30','count'),
                 n_av_min=('n_av','min'), n_s3_min=('n_s3','min'), n_d2_min=('n_d2','min'),
                 gamma_n_min=('gamma_n','min'),gamma_n_max=('gamma_n','max'),
                 iei_mean=('mean_iei','mean'),ratio_min=('width_ratio','min'),
                 ratio_max=('width_ratio','max'),mean_S=('mean_S','mean'),mean_D=('mean_D','mean'))
    for col in FITS+['gam_2_10','gam_5_100']:
        rules[col]=(col,'mean')
        rules[col+'_sd']=(col,'std')
    for col in FLAGS:
        rules[col]=(col,'sum')
    cells=u.groupby(keys).agg(**rules).reset_index()
    write(cells,data/'cells.csv')
    centers=u[u.point!='']
    write(centers[['point','cohort','seed','mult','dt_bins','mean_iei','n_av','n_s3','n_d2',
                   'gamma_n','gamma_top']+FITS+FLAGS],data/'centers.csv')
    anchors=centers.groupby(['point','cohort','mult']).agg(**rules).reset_index()
    write(anchors,data/'widths.csv')
    # Changes within a single record isolate bin width from seed scatter.
    cz=centers.set_index(['point','cohort','seed','mult'])
    changes=[]
    for lo,hi in [(.5,2),(.75,1.25),(.8,1.2),(.9,1.1),(.95,1.05)]:
        metrics=FITS+['mean_S','mean_D']
        diff=cz[metrics].xs(hi,level='mult')-cz[metrics].xs(lo,level='mult')
        for (point,cohort),x in diff.groupby(level=['point','cohort']):
            row=dict(point=point,cohort=cohort,low=lo,high=hi,n=len(x))
            for key in metrics:
                row[key]=x[key].mean()
                row[key+'_sd']=x[key].std()
            changes.append(row)
    write(pd.DataFrame(changes),data/'paired_changes.csv')
    phase=df[(df['mult']==1) & (df.point!='')].copy()
    phase['quarter']=phase.phase//(phase.dt_bins//4)
    assert phase.groupby('seed').quarter.nunique().eq(4).all()
    write(phase.groupby(['point','cohort','quarter']).agg(**rules).reset_index(),data/'phases.csv')
    # Joint stability across all widths, *within the same seed*.
    key=['cohort']+PARAM
    stable=[]
    for tag,lo,hi in [('mean',1.,1.),('near',.9,1.1),('wide',.8,1.2),('all',.5,2.)]:
        sub=u[u['mult'].between(lo,hi)]
        ok=sub.groupby(key+['seed'])[FLAGS].all()
        tbl=ok.groupby(level=key).sum().add_prefix(tag+'_')
        tbl[tag+'_n']=ok.groupby(level=key).size()
        stable.append(tbl)
    stab=pd.concat(stable,axis=1).reset_index()
    write(stab,data/'stability.csv')
    return cells,anchors,stab


def historical_checks(df, data):
    ex,core=original_rows(df)
    rows = []
    for (h,z),g in core[(core.group=='regime2_m_conv') & (core.m>=.99)].groupby(['h','z_req']):
        x = -np.log1p(-g.m)
        rows.append(dict(h=h,z=z,n_m=len(g),m_max=g.m.max(),
                         slope_iei=np.polyfit(x,np.log(g.mean_iei),1)[0],
                         slope_size=np.polyfit(x,np.log(g.mean_S),1)[0]))
    write(pd.DataFrame(rows),data/'slopes.csv')
    return {'original_rows':len(df),'core_rows':len(core),'mean_interval_rows':len(ex),
            'core_parameters':len(core.drop_duplicates(['m','h','offspring','filter','tau_f',
                                                        'tau_hp','noise_frac','theta','dt_samp'])),
            'core_strict':int(passed(core,OLD).sum()),'core_cal':int(passed(core,CAL).sum()),
            'core_pair':int(passed(core,(.15,.20,None,None)).sum()),
            'core_win_pair':int(passed(core,(.15,.20,None,None),True).sum())}


def length_tables(df,data):
    checks = add_flags(pd.read_csv(data/'length.csv'))
    assert len(checks)==540 and not checks.duplicated(['seed','n_steps','mode','mult']).any()
    assert set(checks['mode'])=={'rounded','exact'}
    assert set(checks['mult'])=={.9,1.,1.1}
    for (seed,cohort,point),g in checks.groupby(['seed','cohort','point']):
        lengths=([60] if cohort=='review' else [15,30,60,120]+([240] if point=='A' else []))
        assert set(g.n_steps)=={n*1000000 for n in lengths}
        assert len(g)==6*len(lengths) and g.groupby('n_steps').n_ev.nunique().eq(1).all()
    rounded=checks[checks['mode']=='rounded']
    assert (rounded.width==np.floor(rounded.mean_iei*rounded['mult']+.5)).all()
    same=checks[(checks['mode']=='rounded') & (checks.n_steps==60000000)]
    primary=df[(df.point!='') & (df.phase==0) & (df['mult'].isin([.9,1.,1.1]))]
    assert len(same)==len(primary)==75
    for col in FITS+['mean_iei','n_ev','mean_S','mean_D','n_av','gamma_n','gamma_top']:
        np.testing.assert_allclose(same.sort_values(['seed','mult'])[col],
                                   primary.sort_values(['seed','mult'])[col],rtol=0,atol=1.e-9)
    exact = checks[checks['mode']=='exact']
    np.testing.assert_allclose(exact.width,exact.mean_iei*exact['mult'],rtol=1.e-10)
    gb=['point','cohort','n_steps','mode','mult']
    agg=dict(n=('seed','size'),gamma_n_min=('gamma_n','min'),gamma_n_max=('gamma_n','max'),
             n_av_min=('n_av','min'))
    for k in FITS:
        agg[k]=(k,'mean')
        agg[k+'_sd']=(k,'std')
    for key in FLAGS:
        agg[key]=(key,'sum')
    by_length=checks.groupby(gb).agg(**agg).reset_index()
    write(by_length,data/'length_summary.csv')
    compare=checks[checks.n_steps==60000000].pivot(index=['point','cohort','seed','mult'],
                          columns='mode',values=FITS)
    diff=compare.xs('exact',axis=1,level='mode')-compare.xs('rounded',axis=1,level='mode')
    write(diff.reset_index(),data/'rounding_changes.csv')
    return {k:float(v) for k,v in diff.abs().max().items()}


def confirm_region(data, original_seeds):
    """Separate replication of the parameter and width strip in VALIDATION.md."""
    df=labelled(pd.read_csv(data/'validation.csv'))
    assert len(df)==15*111 and set(df.cohort)=={'validation'}
    assert set(df.seed).isdisjoint(original_seeds)
    assert (df.m==.9995).all() and (df.rho==1.3).all() and (df.tau_f==5).all()
    assert (df.n_steps==60000000).all()
    assert set(df.h)=={.4,.5,.6} and df.groupby('h').seed.nunique().eq(5).all()
    assert (df.dt_bins==np.floor(df.mean_iei*df['mult']+.5)).all()
    assert not df.duplicated(['seed','z','mult','phase']).any()
    assert set(df.seed)=={882000+100*i+j for i in range(3) for j in range(5)}
    sub=df[(df.phase==0) & df['mult'].between(.90,1.1) & df.z.between(2.70,3.)]
    assert set(sub.z)=={2.7,2.75,2.8,2.85,2.9,2.95,3.}
    assert set(sub['mult'])=={.90,.95,1.,1.05,1.1}
    assert len(sub)==525
    # The 525 fits are repeated measurements on 15 paths. Report ranges
    # and any failed comparisons without treating these as independent trials.
    miss=sub[~(sub.pair & sub.win_pair)]
    write(miss[['id','seed','m','h','rho','z','mult','dt_bins']+FITS+FLAGS],
          data/'validation_misses.csv')
    bounds={k:[float(sub[k].min()),float(sub[k].max())] for k in FITS}
    g=sub.groupby(['h','seed','z'])
    assert g.size().eq(5).all()
    seeds=g[FLAGS].all()
    seeds['joint']=seeds.pair & seeds.win_pair
    for k in FITS:
        seeds[k+'_min']=g[k].min()
        seeds[k+'_max']=g[k].max()
    seeds=seeds.reset_index()
    write(seeds,data/'validation_seeds.csv')
    criteria=FLAGS+['joint']
    keys=['h','z']
    averages=sub[sub['mult']==1].groupby(keys)
    summary=seeds.groupby(keys)[criteria].sum()
    for k in FITS:
        summary[k]=averages[k].mean()
        summary[k+'_sd']=averages[k].std()
    write(summary.reset_index(),data/'validation_summary.csv')
    all_seven=seeds.groupby(['h','seed'])[criteria].all()
    write(all_seven.reset_index(),data/'validation_joint.csv')
    print('Replication: counts per drive over all 7 cutoffs x 5 widths')
    print(all_seven.groupby(level='h').sum().to_string())
    return {'range':bounds,'failed_joint_rows':int(len(miss)),
            'all_seven_and_five':{str(key):{k:int(n) for k,n in row.items()}
               for key,row in all_seven.groupby(level='h').sum().iterrows()},
            'max_abs_refit_error':verify_histograms(df,data,'validation')}


def summarize_scan(data):
    baseline=pd.read_csv(data/'summary.csv')
    replay=pd.read_csv(data/'replay.csv')
    df=labelled(pd.read_csv(data/'scan.csv'))
    verify_design(df,baseline,replay)
    cells,anchors,stab=scan_tables(df,data)
    fresh=stab[stab.cohort=='fresh']
    print(anchors.loc[anchors['mult']==1,['point','cohort','tau_3','alp_2','gam_2_30',
          'ks_s3','ks_d2','tau_w','alp_w']+FLAGS].round(5).to_string(index=False))
    rep=historical_checks(baseline,data)
    rep.update({'trajectories':df.seed.nunique(),'rows':len(df),
                'review_rows_compared_to_original_driver':75,'replayed_old_centers':3,
                'fresh_cells':len(fresh),'fresh_seed_parameter_combinations':int(fresh.mean_n.sum())})
    for name,sub in [('fresh',fresh),('fresh_rho13',fresh[fresh.rho==1.3]),
                     ('fresh_rho15',fresh[fresh.rho==1.5])]:
        report = dict(cells=len(sub),seed_cells=int(sub.mean_n.sum()))
        for test in ['mean','near','wide','all']:
            for flag in FLAGS:
                col=test+'_'+flag
                report[col]=dict(seed_cell_hits=int(sub[col].sum()),
                         majority=int((sub[col]>sub.mean_n/2).sum()),
                         unanimous=int((sub[col]==sub.mean_n).sum()))
        rep[name]=report
    return df,rep


def finalize(data,df,rep,refit_errors):
    assert set(refit_errors)==set(FITS) and max(refit_errors.values())<2.e-6
    rep['max_abs_refit_error']=refit_errors
    rep['max_abs_rounding_difference_60M']=length_tables(df,data)
    rep['replication']=confirm_region(data,set(df.seed))
    with open(data/'revision_results.json','w') as f:
        json.dump(json_ready(rep),f,allow_nan=False,indent=2)
        f.write('\n')
    print('Maximum refit errors',rep['max_abs_refit_error'])


def main(data):
    df,rep=summarize_scan(data)
    print('Checking all saved histograms against an independent likelihood implementation...',flush=True)
    finalize(data,df,rep,verify_histograms(df,data))


if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'data')
