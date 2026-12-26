#!/usr/bin/env python3
"""Analyze the fixed-indegree g=5 controls requested in the review."""
import json
from data_io import finite

import numpy as np
import analyze_runs as ar
import avalanche_stats as avs
from control_runs import load_controls, CONTROL_SEEDS, SIZES
from size_audit import matched_expectation
from window_audit import (DATA, CUTS, run_windows, read_gains, write_csv,
                          write_json, tally)


def first_empty(pop, start=1700, stop=2000):
    """Lag from t=850 ms to the start of the first empty half-ms bin."""
    z=np.flatnonzero(pop[start:stop]==0)
    return float(z[0]*.5) if len(z) else None


def silence():
    data=load_controls('silence')
    rows=[]
    for seed in range(200,208):
        off,on=[data[f'p{p}_s{seed}']['pop'] for p in (0,1)]
        # Same trajectory before the 800 ms pulse start.
        assert np.array_equal(off[:1600],on[:1600])
        rows.append(dict(seed=seed, no_pulse_ms=first_empty(off), pulse_ms=first_empty(on),
                         no_pulse_empty_fraction=float(np.mean(off[1700:2000]==0))))
    write_csv('silence.csv',rows)
    out={}
    for k in ('no_pulse_ms','pulse_ms'):
        valid=[r[k] for r in rows if r[k] is not None]
        out[k]=dict(n=len(valid),mean=float(np.mean(valid)),median=float(np.median(valid)))
    old=json.loads((DATA/'deep_dive.json').read_text())['relaxation'][0]
    assert out['pulse_ms']['mean']==old['mean_first_silence_ms']
    assert out['pulse_ms']['n']==old['n_with_silence']
    print('First empty bin',rows,out,flush=True)
    write_json('silence_summary.json',out)
    return rows,out


def cell_stats(cells):
    count,sums,sq=cells.T
    use=count>=10
    mean=sums[use]/count[use]
    cv=np.sqrt(np.maximum(0.,sq[use]/count[use]-mean**2))/mean
    a,b,c=np.quantile(cv,[.25,.5,.75])
    return dict(n_cells=len(count), n_eligible=int(use.sum()),
                cell_cv_q25=float(a), cell_cv_median=float(b), cell_cv_q75=float(c))


def analyze_higher_record(name,rec,gain,search=None):
    m, pair, pop = rec['meta'], rec['pair'], rec['pop']
    psd=ar.analyze_psd_and_ac(pop,m['dt_pop'])
    row=dict(run=name, N=m['N'], seed=m['seed'], gain=gain,
             rate=m['rate_all'], cv_rec=m['cv_rec'], chi=m['chi'],
             fano1=m['fano1_all'], silent1=m['silent1_all'],
             bin_ms=m['dt_bin'], bin_over_step=m['dt_bin']/m['dt'], n_av=m['n_av'],
             rate_h2_h1=m['rate_all_h2']/m['rate_all_h1'], **cell_stats(rec['cells']),
             peak_Hz=psd['f_peak_hz'], peak_over_median=psd['psd_peak_over_median'])
    for i,var in enumerate('ST'):
        x=pair[:,i]
        for p,q in [(.99,'q99'),(.999,'q999')]:
            row[var+'_'+q]=float(np.quantile(x,p))
            row[var+'_'+q+'_M400']=matched_expectation(x,400,p)
        row[var+'_max']=int(x.max())
    row['T_q99_ms_M400']=row['T_q99_M400']*m['dt_bin']
    row['T_q999_ms']=row['T_q999']*m['dt_bin']
    scans=run_windows(name,m,pair,gain,search)
    # Keep the same-cutoff counts, then compare all passing pairs in this
    # record. A lower endpoint in spikes need not equal one in bins.
    joint={}
    for s in (r for r in scans if r['variable']=='S' and r['hit']):
        for t in (r for r in scans if r['variable']=='T' and r['hit']):
            ck=avs.crackling_test(pair[:,0],pair[:,1],t_min=t['xmin'],t_max=t['xmax'],
                                  min_cnt=20,n_boot=500,seed=m['seed'],
                                  s_bounds=(s['xmin'],s['xmax']))
            if ck['ok']:
                assert abs(s['exponent']-ck['tau_S'])<1e-7
                assert abs(t['exponent']-ck['alpha_T'])<1e-7
            joint[f"{s['xmin']},{t['xmin']}"]=finite(ck)
    return row,scans,joint


def higher():
    data=load_controls('higher_gain')
    gain=read_gains()['g5_075']
    rows,windows,comparison=[],[],{}
    search=[]
    for n in SIZES:
        for sd in CONTROL_SEEDS:
            key=f'c{n}_s{sd}'
            row,scans,joint=analyze_higher_record(key,data[key],gain,search)
            rows.append(row)
            windows.extend(scans)
            if joint:
                comparison[key]=joint
            print(key,row['n_av'],row['cell_cv_median'],row['S_q99_M400'],
                  row['T_q99_M400'],[r['hit'] for r in scans],flush=True)
    by_size={}
    for n in SIZES:
        these=[r for r in rows if r['N']==n]
        fields=[k for k in rows[0] if k not in ('N','seed','run')]
        by_size[str(n)]=dict(
            hits=tally([r for r in windows if r['N']==n and r['active']]),
            **{f:{'min':float(min(r[f] for r in these)),
                  'mean':float(np.mean([r[f] for r in these])),
                  'max':float(max(r[f] for r in these))} for f in fields})
    write_csv('higher_gain_runs.csv',rows)
    write_csv('higher_gain_windows.csv',windows)
    write_csv('higher_gain_search.csv',search)
    write_json('higher_gain_summary.json',dict(by_size=by_size,relation=comparison))
    return rows,windows,by_size,comparison


if __name__=='__main__':
    silence()
    higher()
