#!/usr/bin/env python3
"""Read-only checks on the published records, fits, totals and document tables.

For each saved finite support the checks use direct sums over its integers.
The independent MLE check solves the two one-parameter score equations.
The search traces cover every longer candidate or all decade candidates
if a screen failed. The verifier checks the decisions on those supports.
"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erfcx, logsumexp

import control_audit as ca
import control_runs as cr
import loop_gains as lg
import review_runs as rr
import render_tables
import size_audit as sa
import window_audit as wa

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'


def reject_constant(value):
    raise ValueError(f'invalid JSON number {value}')


def read_json(name):
    return json.loads((DATA / name).read_text(), parse_constant=reject_constant)


def read_rows(name, strings=('run','variable','family','group','outcome')):
    def cast(k,v):
        if v == '':
            return None
        if k in strings:
            return v
        try:
            return int(v)
        except ValueError:
            x = float(v)
            assert np.isfinite(x)
            return x
    with (DATA/name).open() as f:
        return [{k:cast(k,v) for k,v in row.items()} for row in csv.DictReader(f)]


def moment_fit(stat,obs,low,high):
    """MLE for p proportional to exp(-parameter * stat), in a closed interval."""
    def score(par):
        l = -par*stat
        return np.exp(l-logsumexp(l)) @ stat - obs
    if score(low) <= 0:
        return low
    if score(high) >= 0:
        return high
    return brentq(score,low,high)


def lognormal_edge(logk, w, lp, n, recorded):
    """Independent bounded MLE on mu=-20, with a check of global optimality.

    For t=1/sigma**2 and c=mu*t the feasible region is convex, and
    the log likelihood is concave. At c=-20*t check both the score
    along that edge and the sign for motion into the feasible region.
    This test is specific to the fits here, not an assumption in the scan.
    """
    z=20*logk+.5*logk**2
    def model(t):
        mass=np.exp(-logk-t*(z-z[0]))
        return mass/mass.sum()
    t=brentq(lambda val:(model(val)-w)@z,1/15**2,1/.05**2,xtol=1.e-14)
    q=model(t)
    assert 1/15**2<t<1/.05**2 and abs((q-w)@z)<1.e-9
    assert (w-q)@logk<0
    d=lp-np.log(q)
    avg=w@d
    score=avg*np.sqrt(n/(w@(d-avg)**2))
    assert (score>2)==(recorded>2), (score,recorded)
    return float(score)


def check_fit(r,x,check_grid=True):
    lo,hi=r['xmin'],r['xmax']
    if hi is None:
        assert not r['hit']
        assert r['width'] == (0. if r.get('active',1) else None)
        return
    if check_grid:
        grid=np.unique(np.rint(np.geomspace(2*lo,x.max(),22)).astype(int))
        assert hi in grid
    assert abs(r['width']-np.log10(hi/lo))<1.e-10
    sample=np.asarray(x[(x>=lo)&(x<=hi)],int)
    n=len(sample)
    assert n==r['n_fit']
    k=np.arange(lo,hi+1,dtype=float)
    logk=np.log(k)
    weights=np.bincount(sample-lo,minlength=len(k))/n
    a=moment_fit(logk,weights@logk,.05,6.)
    lam=moment_fit(k,weights@k,np.exp(-20),np.exp(2))
    assert abs(a-r['exponent'])<2.e-6, (a,r)
    lp=-r['exponent']*logk
    lp-=logsumexp(lp)
    ks=np.max(np.abs(np.cumsum(weights)-np.cumsum(np.exp(lp))))
    assert abs(ks-r['ks'])<1.e-9
    mu,sig=r['ln_mu'],r['ln_sigma']
    assert -20 <= mu <= 20 and .05 <= sig <= 15
    def normalized_ratio(logq):
        d=(lp-logq+logsumexp(logq))[sample-lo]
        return np.sqrt(n)*d.mean()/d.std() if d.var()>1.e-18 else 0.
    exp_score=normalized_ratio(-lam*k)
    ln_score=normalized_ratio(-logk-.5*((logk-mu)/sig)**2)
    assert abs(exp_score-r['R_exp'])<.002, (exp_score,r)
    assert abs(ln_score-r['R_ln'])<2.e-7, (ln_score,r)
    assert bool(r['hit']) == (hi>=10*lo and n>=200 and ks<=.03
                              and r['R_exp']>2 and r['R_ln']>2)
    if check_grid:
        assert ks<=.03 and n>=200 and r['R_exp']>2 and r['R_ln']>2
    else:
        # The seven alternative support pairs at the largest size.
        return lognormal_edge(logk,weights,lp,n,r['R_ln'])


def check_search(filename, screens, sample):
    """Reconstruct each descending grid and check reasons for rejecting it."""
    ledger=read_rows(filename)
    def key(r):
        return (r.get('run'),r.get('family'),r.get('N') if 'family' in r else None,
                r['variable'],r['xmin'])
    traces={}
    edge_scores=[]
    for z in ledger:
        traces.setdefault(key(z),[]).append(z)
    for r in screens:
        seq=traces.pop(key(r),[])
        x=sample(r)
        lo=r['xmin']
        top=int(x.max(initial=0))
        if top<10*lo or not r.get('active',1):
            assert not seq and not r['hit']
            continue
        grid=np.unique(np.rint(np.geomspace(2*lo,top,22)).astype(int))[::-1]
        end=r['xmax'] if r['hit'] else 10*lo
        assert [z['xmax'] for z in seq]==list(grid[grid>=end]),key(r)
        assert sum(z['outcome']=='pass' for z in seq)==r['hit']
        assert (seq[-1]['outcome']=='pass')==bool(r['hit'])
        hist=np.bincount(x.astype(int))
        for z in seq:
            hi=z['xmax']
            counts=hist[lo:hi+1]
            n=counts.sum()
            assert n==z['n_fit']
            if n<200:
                assert z['outcome']=='sample' and z['exponent'] is None
                continue
            w=counts/n
            k=np.arange(lo,hi+1,dtype=float)
            logk=np.log(k)
            a=z['exponent']
            p=k**(-a)
            p/=p.sum()
            assert .05<=a<=6.
            # An interior optimum matches the empirical mean of log k.
            score=(p-w)@logk
            assert ((a<.050002 and score<=2.e-6) or (a>5.999998 and score>=-2.e-6)
                    or abs(score)<1.e-5), (a,score)
            dif=np.abs(np.cumsum(p)-np.cumsum(w))
            ks=dif.max()
            assert abs(ks-z['ks'])<1.e-9
            assert abs(dif[counts>0].max()-z['ks_observed'])<1.e-9
            if ks>.03:
                assert z['outcome']=='KS'
                continue
            def ratio(lq):
                peak=lq.max()
                d=np.log(p)-lq+peak+np.log(np.exp(lq-peak).sum())
                avg=w@d
                var=w@((d-avg)**2)
                return np.sqrt(n/var)*avg if var>1.e-18 else 0.
            mu,sig=z['ln_mu'],z['ln_sigma']
            assert -20<=mu<=20 and .05<=sig<=15
            exp=ratio(-z['lambda_exp']*k)
            ln=ratio(-logk-.5*((logk-mu)/sig)**2)
            assert abs(exp-z['R_exp'])<1.e-6 and abs(ln-z['R_ln'])<1.e-6
            assert z['outcome']==('pass' if exp>2 and ln>2 else 'likelihood')
            # A nonpositive likelihood difference cannot become positive
            # by improving the competitor. Refit every potentially decisive
            # bounded lognormal on the examined one-decade supports.
            if exp>2 and ln>0:
                edge_scores.append(lognormal_edge(logk,w,np.log(p),n,z['R_ln']))
    assert not traces
    print(f'Checked {len(ledger)} one-decade candidates in {filename}.')
    fail=[x for x in edge_scores if x<=2]
    passed=[x for x in edge_scores if x>2]
    print(f'Lognormal edge check on {len(edge_scores)} candidates. '
          f'{len(passed)} pass, {len(fail)} fail. '
          f'Nearest scores {max(fail):.6f} and {min(passed):.6f}.')


def check_gains():
    cases=list(lg.cases())
    rows=read_rows('loop_gains.csv',strings=('id',))
    assert len(cases)==len(rows)==30
    old=lg.old_gains()
    deltas,derivative_errors=[],[]
    for (tag,ce,g,eta,j,d),r in zip(cases,rows):
        key=(ce,g,eta,j,d)
        assert (r['CE'],r['g'],r['eta'],r['J'],r['D_ms'])==key and r['id']==tag
        assert (r['gain']>1)==(r['gain_refined']>1)==bool(r['above_one'])
        assert (key in old)==bool(r['also_in_theory_hopf'])
        if key in old:
            assert abs(r['gain']-old[key])<1.e-8
        deltas.append(abs(r['gain']-r['gain_refined']))
        assert 1<=r['crossing_Hz']<=400 and 1<=r['crossing_refined_Hz']<=400
        # DC cross-check from the two integration endpoints of the
        # stationary firing-rate formula. No frequency integration needed.
        nu=r['nu0_Hz']
        A=.020*ce*j*(1.-g/4.)
        B=.020*ce*j*j*(1.+g**2/4.)
        mu=20.*eta+A*nu
        var=20.*eta*j+B*nu
        a,b=(np.array([10.,20.])-mu)/np.sqrt(var)
        fac=.020*np.sqrt(np.pi)
        phi=1./(.002+fac*quad(lambda z:erfcx(-z),a,b,epsabs=1.e-11)[0])
        assert abs(phi-nu)<1.e-6
        dmu=phi**2*fac*(erfcx(-b)-erfcx(-a))/np.sqrt(var)
        dvar=phi**2*fac*(b*erfcx(-b)-a*erfcx(-a))/(2.*var)
        derivative_errors.append(abs(A*dmu+B*dvar-r['dc_fd']))
        assert abs(r['density_norm']-1.)<.0006
        assert abs(r['dc_fd']-r['dc_fp'])<.00154
    assert sum(r['also_in_theory_hopf'] for r in rows)==21
    assert max(deltas)<.000812
    assert max(derivative_errors)<1.e-5
    print(f'Gains checked for 28 survey settings and 2 controls. Max grid change {max(deltas):.7f}.')
    print(f'Max analytic vs finite-difference DC error {max(derivative_errors):.3g}.')


def check_screens(rows, meta, pairs, gains):
    expect={(name,var,lo) for name in meta for var in 'ST' for lo in wa.CUTS}
    assert len(rows)==len(expect)
    for r in rows:
        name,var,lo=r['run'],r['variable'],r['xmin']
        expect.remove((name,var,lo))
        m=meta[name]
        for k in m.keys() & r.keys():
            assert r[k]==m[k],(name,k)
        assert r['gain']==gains[name]
        assert r['active']==int(m['n_av']>=300 and m['rate_all']>=.05)
        if not r['active']:
            assert all(r[f] is None for f in ('hit','legacy_hit','xmax','width','n_fit'))
            continue
        for opt in ('ks_only','legacy'):
            assert r[opt+'_hit']==int((r[opt+'_xmax'] or 0)>=10*lo)
        assert r['hit']<=r['legacy_hit'] and r['hit']<=r['ks_only_hit']
        check_fit(r,pairs[name][:,'ST'.index(var)])
    assert not expect


def check_map():
    old=read_json('phase_map.json')
    meta,pairs=rr.load_pairs('map_pairs')
    assert list(meta)==[k for k,_ in rr.map_jobs()]
    for name,kw in rr.map_jobs():
        m=meta[name]
        assert all(m[k]==v for k,v in kw.items() if k in m)
        if m['seed']==1:
            rec=old[int(name[1:3])-1]
            assert all(rec['meta'][k]==v for k,v in m.items())
            assert rec['skipped']==(not wa.active_run(m))
    gains=wa.read_gains()
    rows=read_rows('map_windows.csv')
    check_screens(rows,meta,pairs,{k:gains[str(int(k[1:3]))] for k in meta})
    check_search('map_search.csv',rows,lambda r:pairs[r['run']][:,'ST'.index(r['variable'])])
    for r in rows:
        if r['seed']==1 and r['active'] and r['xmin'] in (2,3):
            archived=old[int(r['run'][1:3])-1][r['variable']][f"win_x{r['xmin']}_ks03"]
            assert (r['legacy_xmax'] or r['xmin']) == archived['xmax_strict']
            assert abs(r['legacy_width']-archived['decades_strict'])<1.e-10
    states=read_rows('map_states.csv')
    assert wa.state_summary(rows,old)==states
    for i,ns in ((5,5),(6,4),(9,5)):
        assert states[i-1]['S_2']==ns
    assert [r['id'] for r in states if r['S_all']==5]==[11,23]
    assert [states[22][f'T_{lo}'] for lo in wa.CUTS]==[3,0,0]
    assert [states[18][f'S_{lo}'] for lo in wa.CUTS]==[0,5,5]
    assert [states[18][f'both_{lo}'] for lo in wa.CUTS]==[0,5,0]
    for lab,ends in [('S',(214,244)),('T',(34,43))]:
        ext=[r['xmax'] for r in rows if r['run'].startswith('m19_')
             and r['variable']==lab and r['xmin']==3 and r['hit']]
        assert (min(ext),max(ext))==ends
    assert [round(states[18]['silent1_all_'+f],4) for f in ('min','max')]==[.0063,.0102]
    counts=wa.summary(rows)
    assert counts==read_json('map_summary.json')
    assert counts['survey']==read_json('summary_stats.json')['revised_survey']
    for lo,Ns,Nt,Nj in ((2,11,5,5),(3,14,1,1),(5,6,0,0)):
        assert counts['survey']['by_seed']['1'][str(lo)]==dict(n=26,S=Ns,T=Nt,both=Nj)
    chosen={r['run'] for r in rows if r['seed']==1 and r['variable']=='S'
            and r['hit'] and r['xmin']==2 and r['gain']<1}
    assert chosen=={'m05_s1','m06_s1','m09_s1'}
    for row,endpoint in ((14,82),(27,154),(19,215)):
        sub={r['xmin']:r for r in rows if r['run']==f'm{row:02}_s1' and r['variable']=='S'}
        assert sub[3]['xmax']==endpoint and sub[3]['hit'] and not sub[2]['hit']
    def seed1_ids(var,lo):
        return {int(r['run'][1:3]) for r in rows if r['seed']==1 and
                r['variable']==var and r['xmin']==lo and r['hit']}
    assert seed1_ids('S',3)==seed1_ids('S',2)|{14,19,27}
    assert seed1_ids('T',2)=={5,6,11,13,23} and seed1_ids('T',3)=={19}
    for key,hi,field,digits,value in [('m09_s3',111,'fano1_all',2,38.46),
                                      ('m25_s2',202,'chi',3,.344)]:
        r=next(r for r in rows if r['run']==key and r['variable']=='S' and r['xmin']==2)
        assert r['hit'] and r['xmax']==hi and round(r[field],digits)==value
        assert r['N']==5000 and r['frac']==.1 and r['dt_bin']/r['dt']>11
    print(f'Survey checked for {len(pairs)} records and {len(rows)} screens. '
          f"{counts['audit']['n_winning_intervals']} passing intervals.")


def check_controls():
    data=cr.load_controls('silence')
    summary=read_json('silence_summary.json')
    rows=read_rows('silence.csv')
    assert [r['seed'] for r in rows]==list(range(200,208))
    for r in rows:
        off,on=[data[f"p{p}_s{r['seed']}"]['pop'] for p in (0,1)]
        assert np.array_equal(off[:1600],on[:1600])
        for x,k in ((off,'no_pulse_ms'),(on,'pulse_ms')):
            waits=np.where(x[1700:2000]==0)[0]
            assert r[k]==(float(.5*waits[0]) if len(waits) else None)
    for k in ('no_pulse_ms','pulse_ms'):
        v=[r[k] for r in rows if r[k] is not None]
        assert summary[k]==dict(n=len(v),mean=np.mean(v),median=np.median(v))
    data=cr.load_controls('higher_gain')
    gain=wa.read_gains()['g5_075']
    windows=read_rows('higher_gain_windows.csv')
    check_screens(windows,{k:r['meta'] for k,r in data.items()},
                  {k:r['pair'] for k,r in data.items()},{k:gain for k in data})
    check_search('higher_gain_search.csv',windows,
                 lambda r:data[r['run']]['pair'][:,'ST'.index(r['variable'])])
    higher=read_json('higher_gain_summary.json')
    runs=read_rows('higher_gain_runs.csv')
    assert len(runs)==len(data)==len(cr.SIZES)*len(cr.CONTROL_SEEDS)
    for row in runs:
        d=data[row['run']]
        assert row['gain']==gain and row['n_av']==len(d['pair'])
        assert row['cell_cv_median']==ca.cell_stats(d['cells'])['cell_cv_median']
        for i,v in enumerate('ST'):
            x=d['pair'][:,i]
            for p,q in ((.99,'q99'),(.999,'q999')):
                assert abs(np.quantile(x,p)-row[f'{v}_{q}'])<1.e-8
                assert abs(sa.matched_expectation(x,400,p)-row[f'{v}_{q}_M400'])<1.e-8
    for n in cr.SIZES:
        bysize=higher['by_size'][str(n)]
        assert bysize['hits']==wa.tally([r for r in windows if r['active'] and r['N']==n])
        for field,d in bysize.items():
            if field=='hits':
                continue
            vals=[r[field] for r in runs if r['N']==n]
            assert d==dict(min=min(vals),max=max(vals),mean=np.mean(vals))
    for name in data:
        passing=[r for r in windows if r['run']==name and r['hit']]
        expected={}
        for s in (r for r in passing if r['variable']=='S'):
            for t in (r for r in passing if r['variable']=='T'):
                expected[f"{s['xmin']},{t['xmin']}"]=(s,t)
        actual=higher['relation'].get(name,{})
        assert set(actual)==set(expected)
        for key,(s,t) in expected.items():
            c=actual[key]
            if c['ok']:
                assert abs(c['alpha_T']-t['exponent'])<1.e-7
                assert abs(c['tau_S']-s['exponent'])<1.e-7
                assert c['s_max']==s['xmax'] and c['t_max']==t['xmax']
                assert len(c['T_vals'])>=4 and min(c['cnt_S'])>=20
    print(f'Checked {len(rows)} paired pulse controls and re-binned {len(data)} higher-gain recordings.')


def check_sizes():
    sa.test_matching()
    runs=read_rows('fss_audit.csv')
    hists={}
    for r in runs:
        key=r['family'],r['N']
        hists[key]=sa.arrays(*key)
        for v,x in hists[key].items():
            assert len(x)==r['n_av_s1']
            assert abs(np.quantile(x,.999)-r[v+'_q999_raw_s1'])<1.e-8
    rows=read_rows('fss_windows.csv')
    check_search('fss_search.csv',rows,lambda r:hists[r['family'],r['N']][r['variable']])
    for r in rows:
        check_fit(r,hists[r['family'],r['N']][r['variable']])
    supp=read_json('fit_supports.json')
    for label,record in supp['fits'].items():
        for v in 'ST':
            value=check_fit(record[v],hists[sa.MAIN,128000][v],check_grid=False)
            if label=='fixed_2' and v=='T':
                print(f'128k duration on [2,73], edge fit R_LN = {value:.8f}.')
        actual=(record['T']['exponent']-1)/(record['S']['exponent']-1)
        assert abs(record['ratio']-actual)<1.e-10
    assert 1.9976<supp['fits']['fixed_2']['T']['R_ln']<1.9978
    c=supp['conditional_full']
    assert c['T_vals']==list(range(2,11))+[12]
    assert abs(np.polyfit(np.log(c['T_vals']),np.log(c['mean_S']),1)[0]-c['gamma_ols'])<1.e-10
    print(f'Checked {len(runs)} historical histogram pairs, {len(rows)} screens and '
          f"{len(supp['fits'])} alternative support pairs.")


def verify():
    if not __debug__:
        raise RuntimeError('Run without -O to enable assertions')
    for f in [ROOT/'result.json',*DATA.glob('*.json')]:
        json.loads(f.read_text(),parse_constant=reject_constant)
    # With missing integers, the empirical and fitted CDFs can differ most
    # immediately before the last jump. The observed-only KS would be 0.15.
    assert abs(wa.grid_ks(np.array([2,5]),np.array([1,9]),0.,2,5)-.65)<1.e-12
    check_gains()
    check_map()
    check_controls()
    check_sizes()
    render_tables.render()
    result=json.loads((ROOT/'result.json').read_text())
    assert result['problem_id']=='PC-002132'
    assert result['survey_counts']==read_json('map_summary.json')['survey']['combined']
    by_size=read_json('higher_gain_summary.json')['by_size']
    assert result['higher_gain_counts']=={k:d['hits'] for k,d in by_size.items()}
    print('All saved-data and table checks passed.')


if __name__=='__main__':
    verify()
