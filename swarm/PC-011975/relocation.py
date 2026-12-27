"""Paired conditional false flags on the GR neighbour, same seeds as experiment B."""
from pathlib import Path
import argparse
import json
import time
import numpy as np
from scipy.stats import norm
import lisa_model as lm
import run_experiments as re
from refit import Problem

DATA = Path(__file__).resolve().parent / 'data'


def write_json(path, data):
    tmp = path.with_suffix('.part')
    tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    tmp.replace(path)


def make_case():
    t, df, f = re.make_grid(5., 4.e-4, 2.e-2)
    psd = lm.noise_psd_aet(f)
    src = list(re.canonical_sources(t,50.,5.)[:3])
    _, G, sc, tangents = re.build_mbhb_fisher(f,*psd,df,src,['df_220'])
    r = lm.duque_gair_ratios(G,[0],list(range(1,12)),list(range(12,34)))
    sig = float(r["sig_cv"][0]/sc[0])
    w = np.sqrt(4*df/np.array([psd[0],psd[0],psd[1]]))

    def white(h):
        return (np.asarray(h)*w).view(float).ravel()

    def perp(x,J):
        Q = J/np.linalg.norm(J,axis=1)[:,None]
        return x-Q.T@np.linalg.solve(Q@Q.T,Q@x)

    # Leave the TGR directions OUT of the GR projection.
    d1 = white(tangents[0])
    d2 = white(re.mbhb_deriv(f,src[1],None,'df_220'))
    J = np.array([white(d) for d in tangents[1:]])
    a, b, bpp = perp(d1,J), perp(d2,J), perp(d2,J[11:22])
    R2 = float(np.linalg.norm(b)/np.linalg.norm(bpp))
    u = b/np.linalg.norm(b)
    rho = float(a@u/np.linalg.norm(a))
    np.testing.assert_allclose(sig*np.linalg.norm(a),1.,rtol=1e-7)
    return f, df, src, psd, sig, R2, rho, white, u


def signals(f,src,vinj):
    return (np.array(lm.mbhb_tdi_demod(f,src[0],{'df_220':vinj}))
            + lm.mbhb_tdi_demod(f,src[1]) + lm.mbhb_tdi_demod(f,src[2]))


def trials(prob, starts, tol=5e-4):
    fits = {}
    for label,x0 in starts.items():
        fit = prob.fit(x0,tol=tol,maxiter=80,secants=False)
        fits[label] = fit
    best = min(fits,key=lambda k:fits[k].obj)
    b = fits[best]
    if b.score > .002:
        b = prob.fit(b.x,tol=tol,maxiter=120,damping=1.e-6,secants=False)
        fits['polish'] = b
        best = 'polish'
    audit = b.summary(gr=prob.nb==0,vectors=True)
    audit.update(selected=best, starts={k:v.summary(gr=prob.nb==0) for k,v in fits.items()})
    return b,audit


def one_seed(case,h,amp,seed):
    f,df,src,psd,sig,R2,rho,white,u = case
    noise = lm.generate_noise_aet(np.random.default_rng(seed),*psd,df)
    d = h + noise
    gr = Problem(d,f,df,src)
    start = gr.pack()
    # Different initial phase, sky/timing, spin and inclination of #2.
    alt = start.copy()
    alt[11:22] += np.array([.0002,-.001,.003,-.025,10.,-.07,.012,.055,-.02,-.015,-.025])
    rg,ag = trials(gr,{'catalog':start,'offset':alt})
    dpp = (d-lm.mbhb_tdi_demod(f,rg.x[:11])-lm.mbhb_tdi_demod(f,rg.x[22:]))
    pp = Problem(dpp,f,df,[src[1]],'df_220')
    rp,ap = trials(pp, {'GR':np.r_[0.,rg.x[11:22]], 'catalog':pp.pack()})
    joint = Problem(d,f,df,src,'df_220',target=1)
    rj,aj = trials(joint, {'GR':np.r_[0.,rg.x], 'catalog':joint.pack()})
    z = float(amp*rho+u@white(noise))
    return dict(seed=seed, GR=ag, PP=ap, joint=aj, linear_PP=R2*z, linear_joint=z)



def refine(case,h,amp,r):
    """Check the extra sky/phase solution seen in the 8-sigma search.

    Use the same angular seed for every noise draw. Optimize freely and keep
    the best likelihood, regardless of which side of the threshold it gives.
    Repeat a fit from a perturbed optimum when the initial starts disagree.
    """
    f,df,src,psd,*_ = case
    noise = lm.generate_noise_aet(np.random.default_rng(r['seed']),*psd,df)
    d = h + noise
    gr = Problem(d,f,df,src)
    joint = Problem(d,f,df,src,'df_220',target=1)
    rng = np.random.default_rng(20000+r['seed'])
    def check(label,prob,alt=None):
        old = r[label]
        history = old['starts']
        def try_start(k,x):
            result = prob.fit(x,tol=2.e-4,maxiter=100)
            info = result.summary(gr=prob.nb==0)
            info['x0'] = x.tolist()
            history[k] = info
            if -result.obj>old['logpost'] or (
                    -result.obj>=old['logpost']-5.e-8 and result.score<old['score_norm']):
                old.update(result.summary(gr=prob.nb==0,vectors=True),selected=k)
        if alt is not None:
            try_start('sky_offset',alt)
        if old['score_norm'] > .0005:
            try_start('refine',np.array(old['x']))
        if sum(abs(t['logpost']-old['logpost'])<1.e-4 for t in history.values()) < 2:
            x = np.array(old['x'])
            cov = prob.point(x,np.empty(0))[5]
            delta = np.linalg.cholesky(cov)@rng.normal(size=len(x))
            try_start('perturb',np.clip(x+.25*delta,prob.lo+1e-8,prob.hi-1e-8))
    prev_gr = np.array(r['GR']['x'])
    check('GR',gr)
    xgr = np.array(r['GR']['x'])
    dpp = d-lm.mbhb_tdi_demod(f,xgr[:11])-lm.mbhb_tdi_demod(f,xgr[22:])
    pp = Problem(dpp,f,df,[src[1]],'df_220')
    if np.any(prev_gr!=xgr):
        _,r['PP'] = trials(pp,{'GR':np.r_[0.,xgr[11:22]], 'catalog':pp.pack()})
    check('PP',pp)
    alt = None
    if amp==8:
        # Second region in inclination and sky relative to the catalog.
        # Rounded coordinates from the first pass. All 34 entries are free.
        alt = np.r_[.0022,xgr]
        alt[12:23] = [13.5329,-1.4456,.219,-.184,302556.,1.89,8.97,
                      -.075,1.034,.278,.84]
    check('joint',joint,alt)
    r['checked'] = True


def wilson(k,n):
    a = norm.ppf(.975)
    p = k/n
    m = (p+a*a/(2*n))/(1+a*a/n)
    e = a*np.sqrt(p*(1-p)/n+a*a/(4*n*n))/(1+a*a/n)
    return [float(max(0,m-e)),float(min(1,m+e))]


def summary(records,amp,R2,rho):
    n = len(records)
    out = dict(n_real=n)
    both = []
    for k,scale in [('PP',R2),('joint',1.)]:
        z = np.array([r[k]['z'] for r in records])
        zl = np.array([r['linear_'+k] for r in records])
        a = k.lower()+'_'
        out[a+'z_mean'] = float(z.mean())
        out[a+'z_std'] = float(z.std(ddof=1))
        for cut in [2,3]:
            j = int(np.count_nonzero(abs(z)>cut))
            out[a+f'n_gt_{cut}'] = j
            out[a+f'fpr_{cut}sig'] = j/n
        out[a+'wilson95_gt_3'] = wilson(j,n)
        out[a+'min_distance_to_3'] = float(np.min(abs(abs(z)-3.)))
        out[a+'linear_population_fpr_3sig'] = float(norm.sf(3/scale-rho*amp)+norm.cdf(-3/scale-rho*amp))
        out[a+'linear_same_seeds_n_gt_3'] = int(np.count_nonzero(abs(zl)>3))
        both.append(abs(z)>3)
    out['paired_counts'] = {name:int(np.sum((both[0]==i)&(both[1]==j)))
                            for name,i,j in [('neither',0,0),('PP_only',1,0),('joint_only',0,1),('both',1,1)]}
    out['max_score_norm'] = max(r[k]['score_norm'] for r in records for k in ['GR','PP','joint'])
    out['max_loglike_range'] = max(np.ptp([x['logpost'] for x in r[k]['starts'].values()])
                                    for r in records for k in ['GR','PP','joint'])
    return out


def run(amps=(8,),resume=False):
    case = make_case()
    f,df,src,psd,sig,R2,rho,white,u = case
    t0 = time.perf_counter()
    all_amps = {}
    for amp in amps:
        path = DATA/f'relocation_{amp}sig.json'
        data = dict(amp=amp,sigma_GF_1=sig,injected_1=amp*sig,R2=R2,rho=rho,records=[])
        if resume and path.exists():
            data = json.loads(path.read_text())
        records = data['records']
        h = signals(f,src,sig*amp)
        for i in range(len(records),40):
            seed = 9000+100*amp+i
            r = one_seed(case,h,amp,seed)
            records.append(r)
            write_json(path,data)
            print(seed,*(f"{r[k]['z']:.6f}" for k in ['PP','joint']), 'scores',
                  *(f"{r[k]['score_norm']:.2g}" for k in ['GR','PP','joint']),
                  'ranges',*(f"{np.ptp([x['logpost'] for x in r[k]['starts'].values()]):.2g}"
                             for k in ['GR','PP','joint']),f'{time.perf_counter()-t0:.1f}s',flush=True)
        for r in records:
            if not r.get('checked'):
                refine(case,h,amp,r)
                write_json(path,data)
                print('check',r['seed'],r['joint']['selected'],r['joint']['z'],
                      f'{time.perf_counter()-t0:.1f}s',flush=True)
        data['summary'] = summary(records,amp,R2,rho)
        write_json(path,data)
        all_amps[f'{amp}sig'] = data['summary']
        print(amp,data['summary'],flush=True)
    return all_amps


def update_b():
    path = DATA/'expB.json'
    out = json.loads(path.read_text())
    out['meta'].pop('runtime_s',None)
    out['meta']['relocation_method'] = 'nonlinear multi-start MAP and final source Fisher, known PSD'
    out['relocation_ensemble'] = {}
    for amp in [0,4,8]:
        f = DATA/f'relocation_{amp}sig.json'
        if f.exists():
            data = json.loads(f.read_text())
            if len(data['records'])==40:
                d = summary(data['records'],amp,data['R2'],data['rho'])
                data['summary'] = d
                write_json(f,data)
                out['relocation_ensemble'][f'{amp}sig'] = d
    write_json(path,out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--amps',nargs='+',type=int,default=[8])
    ap.add_argument('--resume',action='store_true',help='continue after the last saved seed')
    ap.add_argument('--summarize',action='store_true')
    args = ap.parse_args()
    if not args.summarize:
        run(args.amps,args.resume)
    update_b()
