#!/usr/bin/env python3
"""Reconstruct the survey, control and endpoint tables from the CSV/JSON files.

By default this is a read-only comparison. --write refreshes WINDOWS.md and
the marked passages in solution.md and README.md. No simulation is needed.
"""
import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT/'data'
CUTS = ('2','3','5')


def load(name):
    return json.loads((DATA/name).read_text())


def rows(name):
    with (DATA/name).open() as f:
        return list(csv.DictReader(f))


def table(data, first_left=False):
    lines=[]
    for i,row in enumerate(data):
        lines.append('| '+' | '.join(map(str,row))+' |')
        if not i:
            aligns=['---:']*len(row)
            if first_left:
                aligns[0]=':---'
            lines.append('|'+ '|'.join(aligns)+'|')
        assert len(row)==len(data[0])
    return '\n'.join(lines)


def triple(counts,field):
    return '/'.join(str(counts[lo][field]) for lo in CUTS)


def headline(summary):
    counts=summary['survey']['combined']
    nseeds=len(summary['survey']['by_seed'])
    n=counts['2']['n']
    return (f'At lower endpoints **2, 3 and 5**, the {n} active runs across {nseeds} seeds '
            f'give **{triple(counts,"S")}** size hits, **{triple(counts,"T")}** duration hits '
            f'and **{triple(counts,"both")}** joint hits, respectively. '
            'The original 11 size and 5 joint hits among 26 active runs refer only to seed 1 '
            'at endpoint 2. Three of those 11 size hits have gains below one (0.983, 0.844, 0.932).')


def count_table(summary):
    def fields(label,d):
        return [label,d['2']['n'],*[triple(d,key) for key in ('S','T','both')],
                *[d['all'][key] for key in ('S','T','both')]]
    counts=summary['survey']
    results=[['Seed or subset','Active','$S$','$T$','Both','$S$ all','$T$ all','Both all']]
    results.extend(fields('Seed '+k,d) for k,d in counts['by_seed'].items())
    results.append(fields('All runs',counts['combined']))
    for label,key in [(r'$N=5{,}000, f=0.10$','N5000_f0.1'),
                      ('$G<1$','gain_below_1'),('$G>1$','gain_above_1'),
                      (r'$b/h\ge 4.3$','bin_over_step_at_least_4.3')]:
        results.append(fields(label,summary[key]['combined']))
    a=summary['audit']
    return '\n\n'.join([
        'Each triplet is the number of settings or runs passing at **2 / 3 / 5**, in that order. '
        '“All” in a column requires passing at every cutoff in the same run. The last four rows '
        'are overlapping subsets across seeds. Each setting–seed pair counts once within a row.',
        table(results,first_left=True),
        f"Across the {a['n_active_screens']} active marginal screens, evaluating KS on the full "
        f"integer support changed {a['observed_to_grid_changed_xmax']} selected upper endpoints "
        f"and {a['observed_to_grid_changed_hit']} one-decade classifications. "
        f"The lognormal fit returned $\\mu\\le -19.99$ in "
        f"{a['winning_ln_mu_near_lower_bound']} of {a['n_winning_intervals']} passing intervals. "
        'The lower bound on this competitor is important for interpreting the counts.'
    ])


def settings_table(states,nseeds):
    data=[['Row','$C_E$','$g$',r'$\eta$','$J$ (mV)','$D$ (ms)','$G$','Active','$S$','$T$','Both']]
    for r in states:
        def rep(k):
            return '/'.join(r[k+'_'+lo] for lo in CUTS) if int(r['n_active']) else '–'
        data.append([r['id'],r['CE'],f"{float(r['g']):g}",f"{float(r['eta']):.2f}",
                     f"{float(r['J']):.1f}",f"{float(r['D']):.1f}",f"{float(r['gain']):.3f}",
                     r['n_active'],rep('S'),rep('T'),rep('both')])
    stable={k:[r['id'] for r in states if r[k+'_all']==str(nseeds)] for k in ('S','T','both')}
    st=', '.join(stable['S'])
    return '\n\n'.join([
        'Here “Active” counts eligible seeds. Each triplet counts passing seeds at **2 / 3 / 5**. '
        'A dash marks a setting with no eligible run. [Window endpoints and widths by seed](WINDOWS.md) '
        'give the actual intervals.',
        table(data),
        f"Requiring all three cutoffs in all {nseeds} seeds leaves {len(stable['S'])} settings "
        f"for size{(' (rows '+st+')') if st else ''}, {len(stable['T'])} for duration and "
        f"{len(stable['both'])} for both. This intersection describes repeatability on this grid."
    ])


def higher_table(summary):
    diagnostics=[['$N$','Avalanches per run','Rate (Hz)',r'$\chi$','Median cell CV',
                  'Spectral peak (Hz)','$b$ (ms)']]
    quantiles=[['$N$','$S$ 99%','$T$ 99% (bins)','$T$ 99% (ms)','$S$ hits','$T$ hits','Both']]
    for n,d in summary['by_size'].items():
        def mean(key):
            return d[key]['mean']
        def span(key,digits):
            a,b=[f"{d[key][m]:,.{digits}f}" for m in ('min','max')]
            return a if a==b else a+'–'+b
        x=f'{int(n):,}'
        diagnostics.append([x,span('n_av',0),f"{mean('rate'):.2f}",f"{mean('chi'):.3f}",
                            f"{mean('cell_cv_median'):.3f}",span('peak_Hz',1),f"{mean('bin_ms'):.3f}"])
        quantiles.append([x,f"{mean('S_q99_M400'):.2f}",f"{mean('T_q99_M400'):.2f}",
                          f"{mean('T_q99_ms_M400'):.2f}",
                          *[triple(d['hits'],k) for k in ('S','T','both')]])
    out=['Avalanche counts and peak frequencies show the range across seeds. Other entries '
         'are means of the three run-level summaries.',table(diagnostics),
         'The 99th percentiles below average over all subsets of 400 avalanches within each run '
         'and then over seeds. Section 4 gives the order-statistic calculation. The millisecond '
         'conversion precedes seed averaging. Hit counts use the full record at **2 / 3 / 5**.',
         table(quantiles)]
    if summary['relation']:
        out.append('A size threshold in spikes need not equal a duration threshold in bins. '
                   'As a sensitivity check we compare **every pair of passing supports within '
                   'a recording**, including different lower endpoints. We keep the selected '
                   'marginal supports and use the conditional regression of Section 5, requiring '
                   'at least four duration points with 20 or more avalanches each. The paired '
                   'difference intervals use 500 block resamples. Regression durations are listed explicitly.')
        rel=[['Run','$S$ fit','$T$ fit',r'$\tau$',r'$\alpha$','Regression $T$',r'$\gamma$','$B$',
              r'95% interval for $\gamma-B$']]
        for key,screens in sorted(summary['relation'].items()):
            for lo,c in screens.items():
                if c['ok']:
                    rel.append([f'`{key}`',f"{c['s_min']}–{c['s_max']}",f"{c['t_min']}–{c['t_max']}",
                                f"{c['tau_S']:.3f}",f"{c['alpha_T']:.3f}",
                                ', '.join(map(str,c['T_vals'])),f"{c['gamma_wls']:.3f}",
                                f"{c['gamma_pred']:.3f}",'['+', '.join(f'{x:.3f}' for x in c['diff_ci95'])+']'])
                else:
                    rel.append([f'`{key}`',lo.split(',')[0]+'…',lo.split(',')[1]+'…','–','–',
                                f"Only {c['n_T_bins']} points",'–','–','–'])
        out.append(table(rel,first_left=True))
    else:
        out.append('No run has simultaneous one-decade size and duration windows at the same '
                   'tested lower endpoint. A comparison of exponents conditional on two passing '
                   'supports is therefore unavailable in this series.')
    return '\n\n'.join(out)


def silence_text():
    results=load('silence_summary.json')
    data=rows('silence.csv')
    off,on=results['no_pulse_ms'],results['pulse_ms']
    assert off['n']==on['n']==len(data)
    def times(key):
        v=[f'{float(r[key]):g}' for r in data]
        return ', '.join(v[:-1])+' and '+v[-1]
    return (f"Both conditions reach an empty bin in **{off['n']}/{len(data)} trials**. "
            f"The no-pulse waiting times in seed order are {times('no_pulse_ms')} ms "
            f"(median **{off['median']:.1f}**, mean {off['mean']:g}). With the pulse they "
            f"are {times('pulse_ms')} ms (median **{on['median']:.1f}**, mean {on['mean']:g}). "
            "Two long unperturbed waits have a large influence on the mean. "
            "See `data/silence.csv` and [Figure 5](figures/fig5_checks.png).")


def counterexamples():
    data=[['Row',r'$\eta$','$D$ (ms)','$G$','$F_1$',r'$\chi$','$z_1$','$S$ interval','Decades']]
    windows=rows('map_windows.csv')
    for i in (14,27,19):
        r=next(x for x in windows if x['run']==f'm{i:02}_s1' and x['variable']=='S' and x['xmin']=='3')
        assert int(r['hit'])
        data.append([i,f"{float(r['eta']):.2f}",f"{float(r['D']):.1f}",f"{float(r['gain']):.3f}",
                     f"{float(r['fano1_all']):.1f}",f"{float(r['chi']):.3f}",
                     f"{float(r['silent1_all']):.4f}",f"3–{r['xmax']}",f"{float(r['width']):.2f}"])
    return table(data)


def size_tables():
    family='SI_slow_c400_g5_e080_J04'
    widths={(r['N'],r['variable'],r['xmin']):r['xmax'] if int(r['hit']) else '–'
            for r in rows('fss_windows.csv') if r['family']==family}
    main=[['$N$','Seconds','$h$ (ms)',r'$n_{\rm av}$','$b$ (ms)',r'Mean $\chi$','$Q_S$',
           '$Q_T$ bins','$Q_T$ ms','$S$ upper ends','$T$ upper ends']]
    matched=[['$N$','$S$ 99%','$S$ 99.9%','$T$ 99% (bins)','$T$ 99.9% (bins)']]
    for r in rows('fss_audit.csv'):
        if r['family']!=family:
            continue
        n=f"{int(r['N']):,}"
        ends=['/'.join(widths[r['N'],v,lo] for lo in CUTS) for v in 'ST']
        q=[f"{float(r[k]):.2f}" for k in ('S_q999_original_mean','T_q999_original_mean',
                                          'T_q999_original_ms_mean')]
        main.append([n,f"{float(r['seconds']):g}",f"{float(r['dt']):g}",f"{int(r['n_av_s1']):,}",
                     f"{float(r['bin_ms_s1']):.4f}",f"{float(r['chi_mean']):.3f}",*q,*ends])
        matched.append([n,*[f"{float(r[v+'_'+x+'_M1000_s1']):.2f}" for v in 'ST' for x in ('q99','q999')]])
    return {'principal':table(main),'matched':table(matched)}


def support_table():
    fits=load('fit_supports.json')['fits']
    data=[['Support choice','$S$','$T$',r'$\hat\tau$',r'$\hat\alpha$','$B$','Both pass?']]
    for key,label in [('to_max','Automated, $l=2$'),('fixed_2','Earlier flank choice'),
                      ('fixed_3','Same upper ends'),('fixed_5','Same upper ends'),
                      ('crk_full','`crk_full`'),('crk_flank','`crk_flank`'),
                      ('short','Ends from populated conditional range')]:
        r=fits[key]
        support=[f"{r[v]['xmin']}–{r[v]['xmax']}" for v in 'ST']
        exps=[f"{r[v]['exponent']:.3f}" for v in 'ST']
        data.append([label,*support,*exps,f"{r['ratio']:.3f}",
                     'yes' if all(r[v]['hit'] for v in 'ST') else 'no'])
    return table(data,first_left=True)


def appendix(summary):
    data=rows('map_windows.csv')
    byid={(r['run'],r['variable'],r['xmin']):r for r in data}
    seeds=list(summary['survey']['by_seed'])
    out=['# Window endpoints by recording',
         'Each passing cell gives the upper endpoint $u$ and, in parentheses, the width '
         r'$\log_{10}(u/l)$ in decades. The lower endpoint $l$ is fixed by the heading or column. '
         'A dash means the one-decade rule was tested and failed. “Skip” means the run was '
         'ineligible. Size is in spikes and duration is in mean-ISI bins. All fits use '
         'the bounded lognormal comparison in [Section 1](solution.md#1-what-is-tested).',
         'The numbered settings and their diffusion gains are in [Section 2](solution.md#22-all-settings). '
         'The machine-readable files [map_windows.csv](data/map_windows.csv) and '
         '[higher_gain_windows.csv](data/higher_gain_windows.csv) include the shorter intervals, '
         'exponents and fit diagnostics.']
    def entry(r):
        if not int(r['active']):
            return 'Skip'
        return f"{r['xmax']} ({float(r['width']):.2f})" if int(r['hit']) else '–'
    for var,meaning in [('S','Size'),('T','Duration')]:
        for lo in CUTS:
            out.append(f'## {meaning}, lower endpoint {lo}')
            rows_out=[['Row',*['Seed '+s for s in seeds]]]
            for i in range(1,29):
                rows_out.append([i,*[entry(byid[f'm{i:02}_s{seed}',var,lo]) for seed in seeds]])
            out.append(table(rows_out))
    out.append(r'## Higher-gain comparison at $g=5$, $\eta=0.75$')
    data=rows('higher_gain_windows.csv')
    byid={(r['run'],r['variable'],r['xmin']):r for r in data}
    rows_out=[['$N$','Seed',*[f'{v}, {l}' for v in 'ST' for l in CUTS]]]
    for r in rows('higher_gain_runs.csv'):
        rows_out.append([f"{int(r['N']):,}", r['seed'],
                         *[entry(byid[r['run'],var,lo]) for var in 'ST' for lo in CUTS]])
    out.append(table(rows_out))
    return '\n\n'.join(out)+'\n'


def marked(src,key,content):
    start,stop=f'<!-- begin {key} -->',f'<!-- end {key} -->'
    assert src.count(start)==src.count(stop)==1
    return src.split(start)[0]+start+'\n'+content+'\n'+stop+src.split(stop)[1]


def render(write=False):
    summary=load('map_summary.json')
    content={'headline':headline(summary),'counts':count_table(summary),
             'survey':settings_table(rows('map_states.csv'),len(summary['survey']['by_seed'])),
             'higher':higher_table(load('higher_gain_summary.json')),
             'examples':counterexamples(),'supports':support_table(),
             'silence':silence_text(),**size_tables()}
    for filename in ('README.md','solution.md','WINDOWS.md'):
        f=ROOT/filename
        original=f.read_text() if f.exists() else ''
        if filename=='WINDOWS.md':
            new=appendix(summary)
        else:
            new=original
            for key,value in content.items():
                if key=='headline' or filename=='solution.md':
                    new=marked(new,key,value)
        if write:
            f.write_text(new)
        elif original!=new:
            raise ValueError(f'Outdated tables in {filename}. Use render_tables.py --write and review changes.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write',action='store_true')
    args=p.parse_args()
    render(args.write)
    print('Updated tables.' if args.write else 'Document tables agree with the numerical outputs.')
