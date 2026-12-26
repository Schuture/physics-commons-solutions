#!/usr/bin/env python3
"""Summaries of the archived finite-size series, supports and paired controls."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import data_io
from make_figures import rows, save, DATA, INK, BLUE, TEAL, ORANGE, PALE


def fit_scaling(xs,ys):
    x,y=np.array(xs,float),np.array(ys,float)
    use=np.isfinite(x)&np.isfinite(y)&(x>0)&(y>0)
    if use.sum()<3:
        return None,None,None
    lx,ly=np.log(x[use]),np.log(y[use])
    slope,offset=np.polyfit(lx,ly,1)
    rss=np.sum((ly-slope*lx-offset)**2)
    se=np.sqrt(rss/(len(ly)-2)/np.sum((lx-lx.mean())**2))
    return float(slope),float(se),float(1-rss/max(1.e-30,np.sum((ly-ly.mean())**2)))


def load(name):
    return json.loads((DATA/name).read_text())


def statistics():
    archived=load('fss_results.json')
    table=rows('fss_audit.csv')
    archived['SI_slow_c400_g5_e080_J04'].append(load('deep_dive.json')['N128000_J04']['compact'])
    out={}
    for family, records in archived.items():
        data=[r for r in table if r['family']==family]
        ns=[int(r['N']) for r in data]
        chi=[float(r['chi_mean']) for r in data]
        b,e,_=fit_scaling(ns,chi)
        d=dict(Ns=ns, beta_chi=b,se_chi=e,chi_first=chi[0],chi_last=chi[-1],
               chi_sqrtN_first=chi[0]*np.sqrt(ns[0]),chi_sqrtN_last=chi[-1]*np.sqrt(ns[-1]))
        for var in 'ST':
            qs=[float(r[var+'_q999_original_mean']) for r in data]
            d['beta_'+var+'_q999'],d['se_'+var+'_q999'],d['r2_'+var+'_q999']=fit_scaling(ns,qs)
            d['beta_'+var+'_q999_hi3']=fit_scaling(ns[-3:],qs[-3:])[0]
            d['beta_'+var+'_q99']=fit_scaling(ns,[float(r[var+'_q99_original_mean']) for r in data])[0]
        scales=[]
        for n in ns:
            pars=[r['S']['cmp_x2'] for r in records if r['meta']['N']==n]
            valid=[p['tpl_xc'] for p in pars if p.get('tpl_xc') is not None and not p.get('tpl_at_bound')]
            scales.append(float(np.mean(valid)) if len(valid)==len(pars) and valid else None)
        d['beta_S_xc']=fit_scaling(ns,scales)[0]
        out[family]=d
    original=load('phase_map.json')
    good=[r for r in original if not r['skipped']]
    size=[r for r in good if r['S']['win_x2_ks03']['xmax_strict']>=20]
    base=dict(seed=1,xmin=2,n_total=len(original),n_active=len(good),
              n_strict_S_ge_1d=len(size),
              n_strict_T_ge_1d=sum(r['T']['win_x2_ks03']['xmax_strict']>=20 for r in good),
              n_strict_both_ge_1d=sum(r['T']['win_x2_ks03']['xmax_strict']>=20 for r in size),
              n_dip_among_strict_S=sum(min(r['S']['local_slope']['slopes'])<0 for r in size),
              n_crackling_ok95=sum(r['crackling_main'].get('consistent_95') is True for r in good))
    revised=load('map_summary.json')
    with (DATA/'summary_stats.json').open('w') as f:
        data_io.dump(dict(fss_exponents=out,phase_map_summary=base,
                          revised_survey=revised['survey'],window_audit=revised['audit']),f)
    print('Revised counts by lower endpoint',revised['survey']['combined'])


def decoration(ax,title,x,y):
    ax.set_title(title,fontsize=11,loc='left')
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.grid(which='major',alpha=.2)
    ax.set_axisbelow(True)


def fig4(dd):
    big=dd['N128000_J04']['decomp']
    ar=load('fit_supports.json')
    fig,axes=plt.subplots(2,2,figsize=(12,8.8))
    fig.subplots_adjust(left=.081,right=.98,top=.854,bottom=.11,hspace=.44,wspace=.42)
    fig.text(.02,.95,'Bursts and exponent fits at N = 128,000',weight='bold',size=16)
    fig.text(.02,.915,'Fixed indegree 400, g = 5, η = 0.80, J = 0.4 mV and f = 0.02. The diffusion gain is 1.037.',size=10)
    a=axes[0,0]
    template=big['burst_template']
    a.semilogy(template['t_ms'],template['lam'],c=TEAL,lw=1.5)
    a.axhline(1,lw=1,ls='--',color=INK)
    decoration(a,f"A   Average aligned to {template['n_peaks']} population peaks",
               'Time relative to peak (ms)','Rate / mean rate')
    a=axes[0,1]
    for hist,lab,col,style in [(big['real_hist']['S'],'LIF network',TEAL,'o-'),
                              (big['surr_hist']['S_tv'],'Time-varying Poisson',BLUE,'s--'),
                              (big['surr_hist']['S_sr'],'Frozen-rate mixture',ORANGE,'^:')]:
        a.loglog(hist[0],hist[1],style,c=col,lw=1.4,ms=4,label=lab)
    decoration(a,'B   Count distributions','Size (spikes)','Probability per integer')
    a.legend(fontsize=9)
    a=axes[1,0]
    for k,label,col,style in [('crk_full','LIF network',TEAL,'o-'),
               ('crk_time_varying_poisson','Time-varying Poisson',BLUE,'s--'),
               ('crk_slow_rate_const','Frozen-rate mixture',ORANGE,'^:')]:
        ck=big[k]
        a.loglog(ck['T_vals'],ck['mean_S'],style,c=col,lw=1.35,ms=4,
                 label=f"{label}  ({ck['gamma_wls']:.3f})")
    decoration(a,'C   Mean counts and fitted slopes','Duration (bins)','Mean count at fixed duration')
    a.legend(fontsize=9)
    a=axes[1,1]
    keys=['to_max','fixed_2','fixed_3','fixed_5','crk_full','crk_flank','short']
    labels=[]
    c=big['crk_full']
    a.axvspan(*c['gamma_ci95'],color='#d9eeeb',zorder=0)
    a.axvline(c['gamma_wls'],ls='--',lw=1,color=TEAL)
    for i,key in enumerate(keys):
        r=ar['fits'][key]
        labels.append('   '.join(f"{r[k]['xmin']}–{r[k]['xmax']}" for k in 'ST'))
        a.plot(r['ratio'],i,'o',ms=6,color=BLUE if r['S']['hit'] and r['T']['hit'] else ORANGE)
        a.annotate(f"{r['ratio']:.3f}",(r['ratio'],i),xytext=(7,-3),
                   textcoords='offset points',fontsize=9)
    a.set_ylim(len(keys)-.5,-.5)
    a.set_xlim(1.235,1.39)
    a.set_yticks(range(len(keys)),labels,fontsize=9)
    a.set_title('D   Ratio by count and duration supports',fontsize=11,loc='left')
    a.set_xlabel(r'$(\alpha-1)/(\tau-1)$')
    a.grid(axis='x',alpha=.2)
    fig.text(.02,.025,'D   Left labels give S then T. Blue means both supports pass the filters. '
             'The dashed line and band show the conditional slope and its 95% interval alone.',size=9)
    save(fig,'fig4_mechanism.png')


def fig5(dd):
    fig,axes=plt.subplots(2,2,figsize=(11.6,8.8))
    fig.subplots_adjust(left=.08,right=.98,top=.895,bottom=.115,hspace=.42,wspace=.23)
    fig.text(.024,.954,'Numerical checks and first empty bins',weight='bold',size=16)
    a=axes[0,0]
    dc=dd['dt_conv_J04']
    for k,lab,c,m in [('S','Size (spikes)',TEAL,'o-'),('T','Duration (bins)',BLUE,'s--')]:
        a.plot([r['meta']['dt'] for r in dc],[r[k]['matched_q']['q999'] for r in dc],m,c=c,label=lab)
    a.set_xscale('log',base=2)
    a.set_xticks([.0125,.025,.05,.1],['0.0125','0.025','0.05','0.1'])
    a.set_ylim(0,150)
    decoration(a,'A   Step sensitivity at N = 16,000','Integration step (ms)','99.9th percentile')
    a.legend(loc='center',fontsize=9)
    a=axes[0,1]
    fs=dd['frac_sens_J04']
    for k,lab,c,m in [('S','Size (spikes)',TEAL,'o-'),('T','Duration (bins)',BLUE,'s--')]:
        a.loglog([r['meta']['frac'] for r in fs],[r[k]['matched_q']['q999'] for r in fs],m,c=c,label=lab)
    a.set_xticks([.01,.02,.05,.1,.25,.5],['0.01','0.02','0.05','0.1','0.25','0.5'])
    a.minorticks_off()
    decoration(a,'B   Sampling sensitivity at N = 8,000','Recording fraction','99.9th percentile')
    a.legend(fontsize=9)
    a=axes[1,0]
    dec=dd['decomp_J04']+[dd['N128000_J04']['decomp']]
    for k,label,c,m in [('dip_x','Local minimum',TEAL,'o-'),('peak_x','Following peak',BLUE,'s--')]:
        ns=[r['meta']['N']/1000 for r in dec]
        a.plot(ns,[r['bump_T'][k]*r['meta']['dt_bin'] for r in dec],m,c=c,label=label)
    a.set_xscale('log',base=2)
    a.set_xticks(ns,[f'{int(n)}k' for n in ns])
    a.set_ylim(0,9)
    decoration(a,'C   Duration-density features in physical time','Network size','Duration (ms)')
    a.legend(fontsize=9,loc='lower left')
    a=axes[1,1]
    recs=rows('silence.csv')
    x=np.arange(len(recs))
    off=np.array([float(r['no_pulse_ms']) for r in recs])
    on=np.array([float(r['pulse_ms']) for r in recs])
    a.vlines(x,off,on,color='#96a8b1',lw=1.3)
    a.scatter(x,off,c=BLUE,s=38,label='No pulse')
    a.scatter(x,on,c=ORANGE,s=36,label='Pulse',marker='D')
    a.set_xticks(x,[r['seed'] for r in recs])
    a.set_ylim(-3,72)
    decoration(a,'D   First empty 0.5 ms bin at N = 8,000','Seed','Wait from 850 ms (ms)')
    a.legend(loc='upper left',fontsize=9)
    fig.text(.022,.03,'All panels use g = 5, η = 0.80 and J = 0.4 mV. '
             'In panel D the pulse ends at 850 ms. Empty bins also occur without stimulation.',size=9.5)
    save(fig,'fig5_checks.png')


def fig6(records=None):
    if records is None:
        from control_runs import load_controls
        records=load_controls('higher_gain')
    runs=rows('higher_gain_runs.csv')
    ns=sorted({int(r['N']) for r in runs})
    seeds=sorted({int(r['seed']) for r in runs})
    fig,axes=plt.subplots(2,2,figsize=(11.6,8.7))
    fig.subplots_adjust(left=.078,right=.985,top=.86,bottom=.09,hspace=.43,wspace=.22)
    fig.text(.022,.955,'Higher gain at g = 5 and η = 0.75',size=16,weight='bold')
    fig.text(.022,.91,'Fixed sampling fraction 0.02 and 15 s per recording. The diffusion-model gain is 1.110.',size=10.5)
    a=axes[0,0]
    key=f'c{ns[-1]}_s{seeds[0]}'
    x=records[key]['pop'][:600].astype(float)
    a.plot(np.arange(len(x))*.5,x*2000/ns[-1],lw=1.2,c=TEAL)
    decoration(a,'A   First 300 ms at N = 32,000, seed 1','Time from recording start (ms)','Rate per cell (Hz)')
    a=axes[0,1]
    for field,title,color,marker in [('chi','Voltage synchrony',TEAL,'o-'),
                      ('cell_cv_median','Median ISI CV',ORANGE,'s--')]:
        vals=np.array([[float(r[field]) for r in runs if int(r['N'])==n] for n in ns])
        a.plot(ns,vals.mean(axis=1),marker,c=color,lw=1.8,label=title)
        for n,points in zip(ns,vals):
            a.scatter([n]*len(points),points,fc='white',ec=color,s=24,zorder=3)
    decoration(a,'B   Synchrony and individual irregularity','Network size','Dimensionless index')
    a.legend(fontsize=9,loc='center right')
    for a,k,title,ylabel in [(axes[1,0],'S_q99_M400','C   Size at the 99th percentile','Spikes'),
                            (axes[1,1],'T_q99_M400','D   Duration at the 99th percentile','Mean-ISI bins')]:
        for sd,c,m in zip(seeds,[BLUE,ORANGE,TEAL],['o-','s--','^-.' ]):
            vals=[next(float(r[k]) for r in runs if int(r['seed'])==sd and int(r['N'])==n) for n in ns]
            a.plot(ns,vals,m,c=c,label=f'Seed {sd}',lw=1.6,ms=5)
        decoration(a,title,'Network size',ylabel)
        a.legend(fontsize=9)
    for a in [axes[0,1],axes[1,0],axes[1,1]]:
        a.set_xscale('log',base=2)
        a.set_xticks(ns,[f'{n//1000}k' for n in ns])
    fig.text(.02,.013,'B   Open circles are runs and lines are seed means.      '
             'C–D   Quantiles are averaged over all subsets of 400 avalanches within each run.',size=9)
    save(fig,'fig6_higher_gain.png')


if __name__=='__main__':
    statistics()
    dd=load('deep_dive.json')
    fig4(dd)
    fig5(dd)
    fig6()
