"""Check the numerical record independently of the multi-start optimizer.

Rebuild noise and injections, use the original frequency-loop waveform and
PSD to re-evaluate the saved likelihoods, and differentiate that waveform
by ordinary two-sided differences for selected final widths. No sampling
or maximization is run here. Default output is data/verification.json.
"""
import argparse
import json
import math
from pathlib import Path
import numpy as np
import lisa_model as lm
import run_experiments as re
import experiment_c as c
import confirm_starts
import relocation as b

DATA = Path(__file__).resolve().parent / 'data'


def read(file):
    return json.loads((DATA / file).read_text(),parse_constant=lambda s: (_ for _ in ()).throw(ValueError(s)))


def close(a,b,atol=1.e-8,rtol=1.e-8):
    np.testing.assert_allclose(a,b,atol=atol,rtol=rtol)


def spectra(f,K,entry):
    eta = np.asarray(entry['eta'])
    assert len(eta)==K+3 and np.max(abs(eta[:3]))<=2.5 and np.all(abs(eta[3:])<=4.)
    B = lm.make_bspline_basis(f,K)
    S = lm.noise_psd_aet(f,*eta[:3],eta[3:],B)
    penalty = .5*(eta[:3]@eta[:3]+np.sum((eta[3:]/.8)**2)+np.sum((np.diff(eta[3:])/.35)**2))
    return S,penalty


def model(f,x,key,target):
    pars = np.array(x)[int(key is not None):].reshape(-1,11)
    return sum(np.asarray(lm.mbhb_tdi_demod(f,p,{key:x[0]} if i==target and key else None))
               for i,p in enumerate(pars))


def logp(d,f,df,s,entry,key=None,target=0,nom=None,penalty=0.,use_t=True):
    h = model(f,entry['x'],key,target)
    r = d-h
    if not use_t:
        r[2] = 0.
    ll = lm.whittle_loglike(r,*s,df,include_logdet=False)
    if nom is not None:
        ll -= 2*np.log(s[0]/nom[0]).sum()+np.log(s[1]/nom[1]).sum()
    drift = float(abs(ll-penalty-entry['logpost']))
    if 'loglike' in entry:
        close(ll,entry['loglike'],atol=2.e-5,rtol=0.)
    assert drift < 2.e-5, (drift,entry['logpost'])
    if key:
        close(entry['mu'],entry['x'][0],atol=1.e-13)
        close(entry['z'],entry['x'][0]/entry['sigma'])
    return drift


def fd_width(f,df,s,entry,key,target=0,scale=.25,use_t=True):
    """Source-only conditional width via finite differences and a projection.
    No optimized Jacobian, normal-matrix inverse, or fitting code is used.
    """
    x = np.asarray(entry['x'])
    pars = x[1:].reshape(-1,11)
    w = np.sqrt(4*df/np.asarray([s[0],s[0],s[1]]))
    if not use_t:
        w[2] = 0.
    def white(h):
        return (w*h).view(float).ravel()
    def difference(i,j,eps):
        def val(step):
            p = pars[i].copy()
            v = x[0]
            if j is None:
                v += step
            else:
                p[j] += step
            return np.asarray(lm.mbhb_tdi_demod(f,p,{key:v} if i==target else None))
        return white((val(eps)-val(-eps))/(2*eps))
    a = difference(target,None,re.TGR_FD_STEPS[key]*scale)
    X = np.array([difference(i,j,st*scale) for i in range(len(pars))
                  for j,st in enumerate(re.MBHB_FD_STEPS)])
    X /= np.linalg.norm(X,axis=1)[:,None]
    coeff = np.linalg.lstsq(X.T,a,rcond=None)[0]
    sigma = float(1./np.linalg.norm(a-coeff@X))
    return {'sigma':sigma,'z':float(x[0]/sigma),
            'rel_error_width':abs(sigma/entry['sigma']-1.),
            'abs_delta_z':abs(x[0]/sigma-entry['z'])}


def c_checks(all_fd=False):
    rows = read('expC.json')['rows']
    audits = read('expC_fits.json')
    assert [r['id'] for r in rows]==list(map(c.name,c.cases()))==list(audits)
    direct, repeats, fitted = [],[],[]
    widths = {}
    z_spread = []
    score = []
    checks = {}
    missed_gr = {}
    injection_hits = 0
    above_tolerance = {}
    for case,r in zip(c.cases(),rows):
        days,key,K,m = case
        d,f,df,nom,src,vinj,R,lo,hi = c.generate(case)
        close(vinj,r['injected'],atol=1.e-13)
        close(R,r['R_true_PSD'])
        assert r['seed']==3000+days and hi-lo==r['N_B_90']
        group = audits[r['id']]
        gr,_ = spectra(f,K,group['GR'])
        close(r['psd_ratio_band'],np.mean(gr[0][lo:hi]/nom[0][lo:hi]))
        close(r['psd_ratio_max'],np.max(gr[0]/nom[0]))
        dpp = d - lm.mbhb_tdi_demod(f,np.asarray(group['GR']['x'][11:]))
        for tag in ['GR','GF','fixed','noT','PP']:
            best = group[tag]
            members = best['starts']
            assert len(members)>=3
            assert best['selected'] in members
            chosen = members[best['selected']]
            for field in ['x','eta','logpost','score_norm','loglike']:
                close(chosen[field],best[field],rtol=0.,atol=1.e-12)
            close(max(t['logpost'] for t in members.values()),best['logpost'],rtol=0.)
            if best['score_norm'] > 4.e-4:
                above_tolerance[r['id']+'_'+tag] = best['score_norm']
            start = np.concatenate(([vinj] if tag!='GR' else [],src[0],src[1] if tag!='PP' else []))
            inj_label = 'injection_GR' if tag=='GR' else 'injection'
            close(members[inj_label]['x0'],start,atol=1.e-12,rtol=0.)
            labels = [k for k,t in members.items() if best['logpost']-t['logpost'] < c.TOL_LOG]
            assert set(labels)==set(best['agree']) and len(labels)>=3,(r['id'],tag,labels)
            assert len(set(best['primary_starts'])) == 3
            near = [members[k] for k in labels]
            if tag=='GR':
                if set(labels).isdisjoint(best['primary_starts']):
                    missed_gr[r['id']] = best['logpost']-max(members[k]['logpost'] for k in best['primary_starts'])
                for label,initial in c.sky_starts(case):
                    close(members[label]['x0'],initial,atol=1.e-9,rtol=0.)
                spread_psd = max(float(np.max(np.abs(np.log(np.array(spectra(f,K,t)[0])/gr)))) for t in near)
                close(spread_psd,best['delta_logPSD_agree'])
            elif inj_label in labels:
                injection_hits += 1
            close(np.ptp([t['loglike'] for t in near]),best['delta_loglike_agree'])
            spread = float(np.ptp([t['logpost'] for t in near]))
            close(spread,best['delta_logpost_agree'])
            repeats.append(spread)
            score.append(best['score_norm'])
            if tag!='GR':
                z_spread.append(float(np.ptp([t['z'] for t in near])))
                close(z_spread[-1],best['delta_z_agree'])
                close([chosen[k] for k in ['mu','sigma','z']],[best[k] for k in ['mu','sigma','z']],rtol=0.,atol=1.e-12)
            # Re-evaluate every terminal point, including lower optima.
            for label,t in members.items():
                s,p = spectra(f,K,t) if tag in ('GR','GF') else (gr,0.)
                drift = logp(dpp if tag=='PP' else d,f,df,s,t,key if tag!='GR' else None,
                              nom=nom if tag in ('GR','GF') else None,penalty=p,use_t=tag!='noT')
                direct.append(drift)
            if tag in ('GR','GF'):
                fitted.append(best['psd_score_norm'])
            if tag!='GR':
                suffix = {'GF':'GF','fixed':'allS_fixedPSD','noT':'allS_fixedPSD_noT','PP':'PP_fixedPSD'}[tag]
                for prefix,param in [('z_','z'),('sig_','sigma'),('mu_','mu')]:
                    close(r[prefix+suffix],best[param],atol=1.e-12)
                close((best['mu']-vinj)/best['sigma'],r['error_sigma_'+suffix])
                if all_fd or (tag in ['fixed','GF'] and K==12 and
                              ((key=='dphi_m2' and m==30) or (days==2 and key=='df_220' and m==50))):
                    s = spectra(f,K,best)[0] if tag=='GF' else gr
                    widths[r['id']+'_'+tag] = fd_width(f,df,s,best,key,use_t=tag!='noT')
        a,g = group['fixed'],group['GF']
        close(r['bias_shift_sigma_allS'],(a['mu']-vinj)/a['sigma'])
        close(r['shift_fixed_minus_GF_sigma_fixed'],(a['mu']-g['mu'])/a['sigma'])
        close(r['sig_ratio_PSD_loss'],g['sigma']/a['sigma'])
        if m:
            close(r['z_ratio_allS_vs_GF'],a['z']/g['z'])
        else:
            assert r['z_ratio_allS_vs_GF'] is None
        assert r['min_agree']==min(len(t['agree']) for t in group.values())
        close(r['max_score_norm'],max(t['score_norm'] for t in group.values()))
        close(r['max_delta_logpost_agree'],max(t['delta_logpost_agree'] for t in group.values()))
        checks[r['id']] = {'n_agree_min':r['min_agree'],'max_score_norm':r['max_score_norm'],
                           'max_delta_logpost':r['max_delta_logpost_agree']}
        print('C',r['id'],checks[r['id']],flush=True)
    assert max(fitted)<2.e-7 and max(score)<.002
    return dict(rows=len(rows),fits=len(score),endpoints=len(direct),max_abs_delta_logpost=max(direct),
                gr_gain_over_primary_when_all_missed=missed_gr,
                free_deviation_injection_hits=injection_hits,above_source_tolerance=above_tolerance,
                max_score_norm=max(score),max_noise_score_norm=max(fitted),
                max_spread_in_agreeing_logpost=max(repeats),max_spread_in_agreeing_z=max(z_spread),
                fd_widths=widths,checks=checks)


def confirm_checks():
    audits = read('expC_fits.json')
    extra = read('independent_starts.json')
    expected = {(c.name(case),tag) for case,tag in confirm_starts.needed(audits)}
    assert expected=={(i,tag) for i,g in extra.items() for tag in g}
    delta,drift,spread = [],[],[]
    for case,tag in confirm_starts.needed(audits):
        i = c.name(case)
        d,f,df,nom,src,v,*_ = c.generate(case)
        g = audits[i]
        saved = extra[i][tag]
        ref = g[tag]['logpost']
        close(saved['reference_logpost'],ref,rtol=0.)
        if tag=='PP':
            d = d-lm.mbhb_tdi_demod(f,np.array(g['GR']['x'][11:]))
        good = 0
        for t in saved['trials']:
            vary = tag in ('GR','GF')
            s,p = spectra(f,case[2],t if vary else g['GR'])
            drift.append(logp(d,f,df,s,t,case[1] if tag!='GR' else None,
                              nom=nom if vary else None,penalty=p if vary else 0.,use_t=tag!='noT'))
            diff = t['logpost']-ref
            close(diff,t['delta_logpost'])
            assert diff < c.TOL_LOG
            if abs(diff)<c.TOL_LOG and t['score_norm']<.001:
                delta.append(abs(diff))
                if tag!='GR':
                    spread.append(abs(t['z']-g[tag]['z']))
                good += 1
        assert good>=2,(i,tag,good)
    return dict(fits=len(expected),trials=len(drift),agreeing=len(delta),
                max_logpost_drift=max(drift,default=0.),max_abs_delta_logpost=max(delta,default=0.),
                max_abs_delta_z=max(spread,default=0.))


def b_checks(all_fd=False):
    case = b.make_case()
    f,df,src,psd,sig,R2,rho,white,u = case
    results = {}
    for label,summary in read('expB.json')['relocation_ensemble'].items():
        amp = int(label[:-3])
        data = read('relocation_'+label+'.json')
        close([sig,R2,rho],[data['sigma_GF_1'],data['R2'],data['rho']])
        records = data['records']
        assert [r['seed'] for r in records]==list(range(9000+100*amp,9040+100*amp))
        assert summary==data['summary']
        for k,v in b.summary(records,amp,R2,rho).items():
            if isinstance(v,dict):
                assert v==summary[k]
            else:
                close(v,summary[k])
        h = b.signals(f,src,sig*amp)
        drifts,fd,counts = [],{},{}
        sky = read('gr_sky.json') if amp==8 else {}
        if amp==8:
            assert sorted(map(int,sky))==list(range(9800,9840))
        sky_diff = []
        repeats,prerate,ngood = [],[],0
        for row in records:
            assert row['checked']
            for k in ('GR','PP','joint'):
                t = row[k]
                near = [q for q in t['starts'].values() if abs(q['logpost']-t['logpost'])<1.e-4]
                repeats.append(len(near))
                ngood += t['status']=='score'
                if amp==8:
                    assert len(near)>=2,(row['seed'],k)
            jj = row['joint']['starts']
            prev = max((v for k,v in jj.items() if k in ('GR','catalog','polish')),
                       key=lambda v:v['logpost'])
            prerate.append(abs(prev['z'])>3)
        if amp==8:
            assert ngood==120 and summary['max_score_norm']<.0005
        for method in ['PP','joint']:
            z = np.array([rr[method]['mu']/rr[method]['sigma'] for rr in records])
            counts[method] = int((abs(z)>3).sum())
            close(summary[method.lower()+'_fpr_3sig'],counts[method]/40)
        for r in records:
            n = lm.generate_noise_aet(np.random.default_rng(r['seed']),*psd,df)
            d = h + n
            zlin = rho*amp + u@white(n)
            close([zlin,zlin*R2],[r['linear_joint'],r['linear_PP']])
            if sky:
                q = sky[str(r['seed'])]
                close(q['x0'][11:22],r['joint']['starts']['sky_offset']['x0'][12:23])
                close(q['reference_logpost'],r['GR']['logpost'],rtol=0.)
                drifts.append(logp(d,f,df,psd,q))
                gain = q['logpost']-q['reference_logpost']
                close(gain,q['delta'])
                assert gain < 1.e-4
                sky_diff.append(gain)
            fitted = np.asarray(r['GR']['x'])
            dpp = d-lm.mbhb_tdi_demod(f,fitted[:11])-lm.mbhb_tdi_demod(f,fitted[22:])
            for k in ['GR','PP','joint']:
                t = r[k]
                best = max(v['logpost'] for v in t['starts'].values())
                assert best-t['logpost']<1e-6
                drifts.append(logp(dpp if k=='PP' else d,f,df,psd,t,
                                   'df_220' if k!='GR' else None,int(k=='joint')))
                if k!='GR' and (all_fd or (amp==8 and
                                abs(abs(t['z'])-3.)<=summary[k.lower()+'_min_distance_to_3']+1e-9)):
                    test = fd_width(f,df,psd,t,'df_220',int(k=='joint'))
                    assert (abs(test['z'])>3)==(abs(t['z'])>3)
                    fd[f"{r['seed']}_{k}"] = test
        results[label] = dict(seeds=len(records),counts=counts,max_abs_delta_logpost=max(drifts),
                              min_agree=min(repeats),source_tolerance_met=ngood,
                              joint_before_sky_check=sum(prerate),
                              extra_gr_sky_fits=len(sky_diff),
                              extra_gr_sky_max_gain=max(sky_diff,default=None),
                              extra_gr_sky_max_abs_diff=max(map(abs,sky_diff),default=None),
                              max_score_norm=summary['max_score_norm'],fd_widths=fd)
        print('B',label,counts,flush=True)
    assert '8sig' in results
    return results


def transfer_checks():
    audit = read('expC_fits.json')
    checks = read('gr_continuation.json')
    cases = {c.name(case):case for case in c.cases()}
    drift, gain = [],[]
    for ident,group in checks.items():
        d,f,df,nom,src,v,*_ = c.generate(cases[ident])
        for k,t in group.items():
            spec,penalty = spectra(f,12,t)
            drift.append(logp(d,f,df,spec,t,nom=nom,penalty=penalty))
            delta = t['logpost']-audit[ident]['GR']['logpost']
            close(delta,t['delta_logpost'])
            gain.append(delta)
            assert delta<c.TOL_LOG,(ident,k,delta)
    assert len(gain)==30
    return dict(trials=len(gain),max_delta_logpost=max(gain),max_logpost_drift=max(drift))


def replay_checks():
    """Compare both optimizers at the very same saved legacy weights."""
    old = read('old_psd_check.json')
    fits = read('expC_fits.json')
    expected = [(t,'dphi_m2',12,30) for t in (2,5,10)]+[(2,'df_220',12,50)]
    assert set(old)==set(map(c.name,expected))
    drift = []
    for case in expected:
        ident = c.name(case)
        t = old[ident]
        d,f,df,nom,src,v,_,lo,hi = c.generate(case)
        gr = dict(x=t['original_GR'],eta=t['original_eta'],logpost=t['original_GR_logpost'])
        s,p = spectra(f,case[2],gr)
        drift.append(logp(d,f,df,s,gr,nom=nom,penalty=p))
        close(fits[ident]['GR']['logpost']-gr['logpost'],t['GR_gain_logpost'])
        close(t['psd_ratio_band'],np.mean(s[0][lo:hi]/nom[0][lo:hi]))
        close(t['psd_ratio_max'],np.max(s[0]/nom[0]))
        for k in ('five_step','five_step_injected'):
            u = t[k]
            h = model(f,u['x'],case[1],0)
            ll = lm.whittle_loglike(d-h,*s,df,include_logdet=False)
            drift.append(abs(u['loglike']-ll))
            close(ll,u['loglike'],atol=2.e-5,rtol=0.)
            close(u['error_sigma'],(u['x'][0]-v)*u['z']/u['x'][0])
        best = t['audit']
        drift.append(logp(d,f,df,s,best,case[1]))
        close(best['z'],t['refit']['z'])
        close((best['mu']-v)/best['sigma'],t['refit']['error_sigma'])
        close(best['logpost']-t['five_step']['loglike'],t['refit']['delta_loglike'],atol=2.e-5)
        assert len(best['agree'])>=3 and t['refit']['delta_loglike']>0.
    return dict(cases=len(expected),max_logpost_drift=max(drift))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--full-fd',action='store_true',help='also differentiate all other source fits')
    args = ap.parse_args()
    results = {'C':c_checks(args.full_fd),'B':b_checks(args.full_fd),
               'independent_starts':confirm_checks(),'replay':replay_checks(),
               'transfers':transfer_checks()}
    tests = list(results['C']['fd_widths'].values())
    for obj in results['B'].values():
        tests.extend(obj['fd_widths'].values())
    results.update(n_width_checks=len(tests),max_rel_error_width=max(t['rel_error_width'] for t in tests),
                   max_abs_delta_z=max(t['abs_delta_z'] for t in tests))
    if args.full_fd:
        assert len(results['C']['fd_widths'])==88 and len(results['B']['8sig']['fd_widths'])==80
    assert results['max_rel_error_width']<.001 and results['max_abs_delta_z']<.01
    print('Maximum relative width difference',results['max_rel_error_width'])
    b.write_json(DATA/('verification_full.json' if args.full_fd else 'verification.json'),results)
    print('Likelihood, normalization, convergence and count checks passed.')


if __name__=='__main__':
    main()
