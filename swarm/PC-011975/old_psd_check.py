"""Controlled reproduction of the four examples in the review.

Use the *original* four GR/noise alternations, five-step initialization
and their fitted PSD. Compare only signal optimizers, holding data, PSD and
priors identical. These results diagnose the original error and are not
the revised experiment C results. The original implementation computed an
unused PSD Hessian after each fit, skipped here for speed.
"""
import argparse
import json
import numpy as np
import lisa_model as lm
import run_experiments as re
from experiment_c import DATA, generate, multistart, name, write_json
from refit import Problem


def reconstruct(case):
    d,f,df,psd,src,v,*_ = generate(case)
    B = lm.make_bspline_basis(f,case[2])
    lo,hi = re.make_bounds_multi(src,[])
    ml = src
    for _ in range(4):
        x,_,_,_,unpack,model = re.fast_gn_map_and_cov(
            d,f,df,*psd,ml,[],np.zeros(0),prior_lo=lo,prior_hi=hi,n_iter=5)
        _,ml = unpack(x)
        eta,_,_,_ = re.fit_psd_map(d-model(x),f,df,B,.8,.35,compute_cov=False)
        psd = lm.noise_psd_aet(f,*eta[:3],eta[3:],B)
    return x,eta


def compare(case,initial=None):
    d,f,df,nom,src,v,R,lo,hi = generate(case)
    x,eta = reconstruct(case) if initial is None else initial
    B = lm.make_bspline_basis(f,case[2])
    psd = lm.noise_psd_aet(f,*eta[:3],eta[3:],B)
    key = case[1]
    lower,upper = re.make_bounds_multi(src,[key])
    short,cov,lp,_,_,_ = re.fast_gn_map_and_cov(
        d,f,df,*psd,[x[:11],x[11:]],[key],np.array([v]),prior_lo=lower,prior_hi=upper,n_iter=5)
    injected,cov_i,lp_i,_,_,_ = re.fast_gn_map_and_cov(
        d,f,df,*psd,src,[key],np.array([v]),prior_lo=lower,prior_hi=upper,n_iter=5)
    sig_i = float(np.sqrt(cov_i[0,0]))
    prob = Problem(d,f,df,src,key,psd=psd)
    starts = {'injection':(prob.pack(v),0.),'GR_injected_b':(np.r_[v,x],0.),
              'GR_zero':(np.r_[0.,x],1.e-6)}
    best,audit = multistart(prob,starts,'old_psd')
    def like(y):
        h,_ = prob.signal(y,jac=False,reference=True)
        return lm.whittle_loglike(d-h,*psd,df,include_logdet=False)
    # Map the old GR solution onto the same penalized Whittle objective
    # as the revised optimization. Do not compare log likelihoods across
    # different noise spectra with the determinant term suppressed.
    gr = Problem(d,f,df,src,psd=psd)
    hgr = gr.signal(x,jac=False,reference=True)[0]
    lp_gr = lm.whittle_loglike(d-hgr,*psd,df,include_logdet=False)
    lp_gr -= 2*np.log(psd[0]/nom[0]).sum()+np.log(psd[1]/nom[1]).sum()
    lp_gr -= .5*(eta[:3]@eta[:3]+np.sum((eta[3:]/.8)**2)+np.sum((np.diff(eta[3:])/.35)**2))
    lp_new = json.loads((DATA/'expC_fits.json').read_text())[name(case)]['GR']['logpost']
    sig = float(np.sqrt(cov[0,0]))
    assert abs(like(short)-lp)<1e-6
    return dict(id=name(case),injected=v,original_GR=x.tolist(),original_eta=eta.tolist(),
                psd_ratio_max=float(np.max(psd[0]/nom[0])),
                psd_ratio_band=float(np.mean(psd[0][lo:hi]/nom[0][lo:hi])),
                original_GR_logpost=float(lp_gr), GR_gain_logpost=float(lp_new-lp_gr),
                five_step_injected=dict(x=injected.tolist(),z=float(injected[0]/sig_i),
                                        error_sigma=float((injected[0]-v)/sig_i),loglike=lp_i),
                five_step=dict(x=short.tolist(),z=float(short[0]/sig),
                               error_sigma=float((short[0]-v)/sig),loglike=lp),
                refit=dict(z=best.z,error_sigma=float((best.x[0]-v)/best.sigma),
                           loglike=like(best.x),delta_loglike=like(best.x)-lp),
                audit=audit)


def run(reuse=False,resume=False):
    out = DATA/'old_psd_check.json'
    old = json.loads(out.read_text()) if reuse or (resume and out.exists()) else {}
    result = {}
    peaks = json.loads((DATA/'expC_fits.json').read_text())
    for case in [(t,'dphi_m2',12,30) for t in [2,5,10]]+[(2,'df_220',12,50)]:
        label = name(case)
        if resume and label in old:
            result[label] = old[label]
            result[label]['GR_gain_logpost'] = peaks[label]['GR']['logpost']-old[label]['original_GR_logpost']
            continue
        initial = None
        if reuse:
            initial = tuple(np.array(old[label][k]) for k in ['original_GR','original_eta'])
        row = compare(case,initial)
        result[label] = row
        print(label,row['five_step']['z'],row['refit'],flush=True)
        if not reuse:
            write_json(out,result)
    if resume:
        write_json(out,result)
    if reuse:
        for label in old:
            np.testing.assert_allclose(result[label]['refit']['z'],old[label]['refit']['z'],atol=.01)
        print('Fixed-PSD replay checks passed.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--reuse',action='store_true',help='start from saved old GR and noise parameters')
    ap.add_argument('--resume',action='store_true',help='keep completed replay rows')
    opts = ap.parse_args()
    run(opts.reuse,opts.resume)
