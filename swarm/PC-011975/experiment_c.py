"""Experiment C. Refit all 22 original cases and save multi-start diagnostics."""
import argparse
from functools import lru_cache
import json
import math
from pathlib import Path
import time
import numpy as np
import lisa_model as lm
import run_experiments as re
from refit import NoiseProfile, Problem
from relocation import write_json

DATA = Path(__file__).resolve().parent / 'data'
TOL_LOG = 1.e-4


def cases():
    for days in (2,5,10):
        for key in ('df_220','dphi_m2'):
            for K in ([0,6,12,24,40] if days == 2 and key == 'df_220' else [12]):
                amps = ([0,15,30,50] if key == 'df_220' else [30,50]) if K == 12 else [30]
                for mult in amps:
                    yield days,key,K,mult


def name(case):
    days,key,K,mult = case
    return f'{days}d_{key}_K{K}_{mult}sig'


@lru_cache(maxsize=6)
def setup(days,key):
    t,df,f = re.make_grid(float(days),3.e-4,2.e-2)
    sae,st = lm.noise_psd_aet(f)
    p1,p2,*_ = re.canonical_sources(t,40.,dl_scale=.5)
    p1[0] = math.log(5.e6*(2./9.)**.6)
    p2[0] = math.log(4.4e6*.234375**.6)
    src = [p1,p2]
    noise = np.array(lm.generate_noise_aet(np.random.default_rng(3000+days),sae,st,df))
    # Keep the original FD definition of the injected multiple and band.
    _,G,sc,derivs = re.build_mbhb_fisher(f,sae,st,df,src,[key])
    r = lm.duque_gair_ratios(G,[0],list(range(1,12)),list(range(12,23)))
    sig = float(r['sig_cv'][0]/sc[0])
    a,e,_ = derivs[0]
    pwr = 4*df*(np.abs(a)**2+np.abs(e)**2)/sae
    lo,hi = np.searchsorted(np.cumsum(pwr)/pwr.sum(),[.05,.95]).tolist()
    # Unprojected derivative band. The upper bin is excluded as in the submission.
    return f,df,(sae,st),src,noise,sig,r['R_dir'],lo,hi


def generate(case):
    days,key,K,mult = case
    f,df,psd,src,noise,sig,R,lo,hi = setup(days,key)
    vinj = mult*sig
    data = noise + lm.mbhb_tdi_demod(f,src[0],{key:vinj}) + lm.mbhb_tdi_demod(f,src[1])
    return data,f,df,psd,src,vinj,R,lo,hi


def shifted(x,nb=0,sgn=1.):
    # A distinct, deterministic catalog perturbation, common to the methods.
    alt = x.copy()
    alt[nb:nb+11] += sgn*np.array([.00025,-.001,.003,-.006,2.,.035,.021,.012,-.003,.005,.002])
    if len(alt) > nb+11:
        alt[nb+11:] += sgn*np.array([-.0001,.0004,-.002,.01,-3.,-.041,-.03,-.016,.004,-.002,.008])
    return alt


def multistart(prob,starts,tag,seed=807,extra=(),verbose=False):
    """All independent starts and any lower peaks are retained in the audit.
    If fewer than three agree, retest the best peak from offset positions.
    """
    results = {}
    logs = {}
    def attempt(label,x,damping,eta=None,tol=4.e-4,limit=90):
        t = time.perf_counter()
        ans = prob.fit(x,eta,tol=tol,maxiter=limit,damping=damping)
        results[label] = ans
        info = ans.summary(gr=prob.nb==0,vectors=True)
        penalty = 0. if prob.noise is None else .5*ans.eta@prob.noise.P@ans.eta
        info.update(loglike=float(penalty-ans.obj))
        info.update(x0=x.tolist(), damping=damping)
        if eta is not None:
            info['eta0'] = eta.tolist()
        logs[label] = info
        if verbose:
            print(f'  {tag:9s} {label:14s}  logp={-ans.obj:.8f} score={ans.score:.2g}'
                  f'  it={ans.iterations:2d} {ans.status} {time.perf_counter()-t:.1f}s',flush=True)

    for label,(x,damping) in starts.items():
        attempt(label,x,damping)
    for label,x in extra:
        attempt(label,x,0.)

    def leader():
        label = min(results, key=lambda k:results[k].obj)
        best = results[label]
        near = [k for k,r in results.items() if r.obj-best.obj < TOL_LOG]
        return label,best,near

    rng = np.random.default_rng(seed)
    for retry in range(5):
        label,best,near = leader()
        if len(near)>=3 and best.score < .002:
            break
        # A Fisher-scale perturbation of the best solution checks local
        # reproducibility. Keep its provenance distinct from a catalog start.
        delta = np.linalg.cholesky(best.cov)@rng.normal(size=len(best.x))
        x = np.clip(best.x+.45*delta,prob.lo+1.e-9,prob.hi-1.e-9)
        attempt(f'restart_{retry+1}',x,1.e-7,best.eta,limit=120)
    label,best,near = leader()
    summary = best.summary(gr=prob.nb==0,vectors=True)
    summary.update(selected=label,starts=logs,agree=near,
                   loglike=logs[label]['loglike'],
                   delta_loglike_agree=float(np.ptp([logs[k]['loglike'] for k in near])),
                   primary_starts=list(starts),
                   corner_bins=[float(prob._ring(best.x,i)[0]/prob.df) for i in range(len(prob.sources))],
                   delta_logpost_agree=max(results[k].obj-best.obj for k in near),
                   delta_logpost_all=max(r.obj-best.obj for r in results.values()),
                   active_bounds=np.flatnonzero((best.x-prob.lo < 1e-8)|(prob.hi-best.x < 1e-8)).tolist())
    if prob.nb:
        summary['delta_z_agree'] = float(np.ptp([results[k].z for k in near]))
    if best.eta.size:
        summary['active_psd_bounds'] = np.flatnonzero(prob.noise.bound-abs(best.eta)<1e-8).tolist()
        summary['delta_logPSD_agree'] = max(float(np.max(abs(results[k].q-best.q))) for k in near)
    return best,summary


def ratio_at(J,psd,df):
    W = np.sqrt(4*df/np.array([psd[0],psd[0],psd[1]]))
    D = (J*W).view(float).reshape(len(J),-1)
    G = D@D.T
    sc = np.sqrt(np.diag(G))
    G = G/np.outer(sc,sc)
    return lm.duque_gair_ratios(G,[0],list(range(1,12)),list(range(12,23)))['R_dir']


def sky_starts(case):
    """Additional catalog modes seen in the independent ten-day transfer runs.

    Fixed coordinates, rounded and shared by all the two-day spline counts.
    A catalogue seed is a starting point only. Each trial re-fits every
    signal and noise parameter under GR for the actual data in that row.
    """
    days,key,K,m = case
    found = json.loads((DATA/'sky_seeds.json').read_text())
    if key=='dphi_m2' and name(case) in found:
        return [('sky_transfer',np.array(found[name(case)]))]
    if days==10 or key!='df_220' or not m:
        return []
    starts = []
    for amp in ([m,30] if m==50 else [m]):
        x = np.array(found[f'{days}d_df_220_K12_{amp}sig'])
        starts.append((f'sky_{amp}',x))
    if days==2 and m==30:
        x = np.array(found['5d_df_220_K12_30sig'])
        x[[4,15]] -= .7*3*86400
        starts.append(('sky_5d',x))
    if days==5 and m>=30:
        x = np.array(found['2d_df_220_K12_30sig'])
        x[[4,15]] += .7*3*86400
        starts.append(('sky_2d',x))
    return starts


def fit_case(case,verbose=False):
    days,key,K,mult = case
    d,f,df,nom,src,v,R,lo,hi = generate(case)
    kernel = NoiseProfile(f,K)
    audits = {}
    gr = Problem(d,f,df,src,noise=kernel)
    x0 = gr.pack()
    # A distinct signal-first route. This initializer is never a reported
    # fit. Each trial below profiles its own noise model to convergence.
    warm = Problem(d,f,df,src,psd=nom).fit(x0,maxiter=6,damping=1.e-5)
    starts = {'injection_GR':(x0,0.),'signal_first':(warm.x,0.),
              'offset':(shifted(x0),1.e-5)}
    g, audits['GR'] = multistart(gr,starts,'GR',extra=sky_starts(case),verbose=verbose)
    fixed = (nom[0]*np.exp(g.q[0]),nom[1]*np.exp(g.q[1]))
    full = Problem(d,f,df,src,key,noise=kernel)
    inj = full.pack(v)
    alt = shifted(inj,1,-1.)
    alt[0] = .85*v if v else .0005
    gf_starts = {'injection':(inj,0.),'offset':(alt,1.e-6),
                 'GR_zero':(np.r_[0.,g.x],0.)}
    # For RD cases with competing sky solutions use separated catalog
    # starts instead of taking two paths from the same GR solution.
    wide = bool(sky_starts(case)) or (key=='df_220' and days==10 and mult>=30)
    if wide:
        del gf_starts['GR_zero']
        gf_starts['GR_injected_b'] = (np.r_[v,g.x],0.)
    gf, audits['GF'] = multistart(full,gf_starts,'GF',verbose=verbose)
    starts = {'injection':(inj,0.),'GR_injected_b':(np.r_[v,g.x],0.)}
    if mult and not wide:
        starts['GR_zero'] = (np.r_[0.,g.x],1.e-6)
    else:
        starts['offset'] = (alt,1.e-6)
    fix = Problem(d,f,df,src,key,psd=fixed)
    fs, audits['fixed'] = multistart(fix,starts,'fixed',verbose=verbose)
    ae = Problem(d,f,df,src,key,psd=fixed,use_t=False)
    ae_starts = starts.copy()
    if wide:
        del ae_starts['GR_injected_b']
        other = shifted(inj,1,1.)
        other[0] *= 1.15
        ae_starts['offset_plus'] = (other,1.e-6)
    noT, audits['noT'] = multistart(ae,ae_starts,'noT',verbose=verbose)
    dpp = d - lm.mbhb_tdi_demod(f,g.x[11:])
    pp = Problem(dpp,f,df,[g.x[:11]],key,psd=fixed)
    pp_starts = {'injection':(inj[:12],0.),'GR_zero':(pp.pack(),0.)}
    if mult:
        pp_starts['GR_scaled_b'] = (pp.pack(v*R**2),1.e-6)
    else:
        pp_starts['offset'] = (alt[:12],1.e-6)
    rp, audits['PP'] = multistart(pp,pp_starts,'PP',verbose=verbose)

    # The original R comparison changed both the source position and the
    # weights. Also report the change of metric alone, with both b=0.
    J0 = full.signal(full.pack())[1]
    Jg = full.signal(np.r_[0.,g.x])[1]
    row = dict(id=name(case),T_days=days,df_hz=df,n_f=len(f),seed=3000+days,
               tgr_param=key,K_splines=K,mult_sig=mult,injected=v,N_B_90=hi-lo,
               band_bins=[lo,hi],psd_ratio_band=float(np.exp(g.q[0,lo:hi]).mean()),
               psd_ratio_max=float(np.exp(g.q[0]).max()),
               psd_GR_to_GF_mean_band=float(np.exp(g.q[0,lo:hi]-gf.q[0,lo:hi]).mean()),
               psd_GR_to_GF_max=float(np.exp(g.q[0]-gf.q[0]).max()),
               R_true_PSD=R,R_nominal_chainrule=ratio_at(J0,nom,df),
               R_PSD_only=ratio_at(J0,fixed,df),R_inflated_PSD=ratio_at(Jg,fixed,df))
    for label,fit in [('GF',gf),('allS_fixedPSD',fs),('allS_fixedPSD_noT',noT),('PP_fixedPSD',rp)]:
        row['z_'+label] = fit.z
        row['sig_'+label] = fit.sigma
        row['mu_'+label] = float(fit.x[0])
        row['error_sigma_'+label] = float((fit.x[0]-v)/fit.sigma)
    row.update(sig_ratio_PSD_loss=gf.sigma/fs.sigma,
               z_ratio_allS_vs_GF=fs.z/gf.z if mult else None,
               bias_shift_sigma_allS=float((fs.x[0]-v)/fs.sigma),
               shift_fixed_minus_GF_sigma_fixed=float((fs.x[0]-gf.x[0])/fs.sigma),
               min_agree=min(len(x['agree']) for x in audits.values()),
               max_delta_logpost_agree=max(x['delta_logpost_agree'] for x in audits.values()),
               max_score_norm=max(x['score_norm'] for x in audits.values()))
    return row,audits


def save(rows,audits):
    ids = [name(c) for c in cases() if name(c) in rows]
    write_json(DATA/'expC_fits.json', {i:audits[i] for i in ids})
    out = {'meta':{'width':'conditional source Fisher at the selected fit',
                   'score':'norm of free source score in inverse Fisher metric',
                   'logpost':'Whittle plus original log priors with data-independent logdet constants omitted',
                   'agreement_tolerance':TOL_LOG,
                   'band':'nominal A,E unprojected deviation derivative 5%-95% cumulative power indices [lo,hi)'},
           'rows':[rows[i] for i in ids]}
    write_json(DATA/'expC.json',out)


def run(resume=False,only=None,verbose=False):
    rows,audits = {},{}
    if resume and (DATA/'expC_fits.json').exists():
        rows = {row['id']:row for row in json.loads((DATA/'expC.json').read_text())['rows']}
        audits = json.loads((DATA/'expC_fits.json').read_text())
    start = time.perf_counter()
    todo = list(cases())
    # Put the four examples in the review first, leave final rows in their
    # original order. Checkpoints make it easy to repeat an individual case.
    front = [(t,'dphi_m2',12,30) for t in (2,5,10)] + [(2,'df_220',12,50)]
    for case in front+[c for c in todo if c not in front]:
        ident = name(case)
        if only and ident not in only or not only and ident in rows:
            continue
        print(ident,flush=True)
        row,a = fit_case(case,verbose)
        rows[ident],audits[ident] = row,a
        save(rows,audits)
        print(f"  {ident} z {row['z_GF']:.5f} -> {row['z_allS_fixedPSD']:.5f}, "
              f"e={row['bias_shift_sigma_allS']:.5f} GR peak={row['psd_ratio_max']:.3f} "
              f"n={row['min_agree']} max score={row['max_score_norm']:.3g} "
              f"t={time.perf_counter()-start:.1f}s",flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--resume',action='store_true',help='retain saved results for completed cases')
    ap.add_argument('--only',nargs='+',choices=[name(c) for c in cases()],
                    help='replace named cases, retaining the others')
    ap.add_argument('--verbose',action='store_true')
    args = ap.parse_args()
    run(args.resume or args.only,args.only,args.verbose)
